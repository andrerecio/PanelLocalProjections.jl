"""Run the Stata cross-checks with Rustata and compare them with the committed Stata results.

Usage (from the repository root):
    .venv/bin/python crosscheck/run_rustata.py [p1_fe p6_lpiv ...] [--keep DIR]

Rustata (a Rust implementation of Stata) is a second, fast check that needs no Stata. Stata
stays the reference: the do-files run in a temporary copy of the tree, so nothing is written
to test/fixtures. Each do-file runs in one or both of Rustata's modes:
    ado     the authors' ado-files, from crosscheck/ado;
    native  Rustata's own versions of the community commands it knows (reghdfe, ivreghdfe, …),
            the ado-files for the others (xtlp, xtscc, …).
Commands that Rustata does not run are removed from the copy, and the rows that they would
write are counted as "not run". The exit code is 1 when a do-file fails, a row is missing or
a number differs from Stata's.
"""

import argparse
import csv
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from collections import Counter
from pathlib import Path

RUSTATA = os.environ.get("RUSTATA", "rustata")
ROOT = Path(__file__).resolve().parent.parent
FIXTURES = ROOT / "test" / "fixtures"
RTOL, ATOL = 1e-9, 1e-12

# do-file: (modes, text removed from the copy, specs that are then absent)
FILES = {
    "p1_fe": (("ado", "native"), None, None),
    # xtspj: a compiled Mata library
    "p2_spj": (("ado",), r"(?m)^.*xtspj.*\n", r"xtspj_"),
    "p3_xtarsim": (("ado",), None, None),
    "p3_cdols": (("ado",), r"(?m)^.*locproj.*\n", r"locproj_"),
    # section B: regress …, vce(hc2, dfadjust), and harreg (a compiled Mata library)
    "p4_tlahr": (("ado", "native"), r"(?s)\* --- B\. .*?(?=file close)", r"syn_"),
    # ivreghdfe and ivreg2 run only as native commands
    "p6_lpiv": (("native",), None, None),
    "p6b_lpiv_la": (("native",), None, None),
    "p6c_firststage": (("native",), None, None),
    "p7_general": (("native",), None, None),
    # lpdid runs only on the ado reghdfe; its regression adjustment needs listreg
    "p7_lpdid": (("ado",), r"(?m)^.*_lp .*_ra(_|\s).*\n", r"\w+_ra(_|$)"),
}
# Stata refuses to post reghdfe's repaired matrix on some rows and reports zero standard
# errors (crosscheck/README.md, Phase 1)
NOT_POSTED = "reghdfe_noabs_cl_regt"


def _rows(path):
    """The rows of a result file as {key: {column: text}}; the key is what precedes the results."""
    with open(path, newline="") as f:
        reader = csv.reader(f)
        cols = next(reader)
        nkey = next(i for i, c in enumerate(cols) if c in ("b", "value", "y"))
        rows = {}
        for r in reader:
            key = tuple(r[:nkey])
            if key in rows:
                raise ValueError(f"{path}: duplicate row {key}")
            rows[key] = dict(zip(cols[nkey:], r[nkey:]))
    return rows


def _num(s):
    s = s.strip()
    return math.nan if s in ("", ".") else float(s)


def _reldiff(a, b):
    """Relative difference; 0 for two missing values or a round-off absolute difference."""
    if math.isnan(a) or math.isnan(b):
        return 0.0 if math.isnan(a) and math.isnan(b) else math.inf
    d = abs(a - b)
    return 0.0 if d <= ATOL else d / max(abs(a), abs(b))


def _compare(got, ref, absent):
    """Print the comparison of two result files; return the number of problems."""
    worst, bad = Counter(), []
    notrun = notposted = compared = 0
    for key, r in ref.items():
        if key not in got:
            if absent and re.match(absent, key[1]):
                notrun += 1
            else:
                bad.append((math.inf, key, "row", "absent", ""))
            continue
        compared += 1
        for c, s in r.items():
            a, b = _num(got[key][c]), _num(s)
            if c == "se" and key[1] == NOT_POSTED and b == 0:
                notposted += 1
                continue
            d = _reldiff(a, b)
            worst[c] = max(worst[c], d)
            if d > RTOL:
                bad.append((d, key, c, got[key][c].strip(), s.strip()))
    bad += [(math.inf, key, "row", "not in the Stata file", "") for key in got.keys() - ref.keys()]
    most = max(worst.values(), default=0.0)
    print(f"{compared} of {len(ref)} rows, "
          + (f"largest relative difference {most:.0e}" if most > 0 else f"no difference above {ATOL:.0e}")
          + (f", {notrun} not run" if notrun else "")
          + (f", {notposted} standard errors that Stata does not post" if notposted else ""))
    for d, key, c, a, b in sorted(bad, key=lambda x: -x[0])[:10]:
        print(f"    {'/'.join(key)} {c}: rustata {a}, Stata {b} ({d:.1e})")
    if len(bad) > 10:
        print(f"    … {len(bad) - 10} more")
    return len(bad)


def _run(stem, mode, base):
    """Run one do-file in a fresh copy of the tree; return the number of problems."""
    _, drop, absent = FILES[stem]
    root = base / f"{stem}_{mode}"
    shutil.copytree(ROOT / "crosscheck" / "stata", root / "crosscheck" / "stata")
    (root / "crosscheck" / "ado").symlink_to(ROOT / "crosscheck" / "ado")
    shutil.copytree(FIXTURES / "synthetic", root / "test" / "fixtures" / "synthetic")
    out = root / "test" / "fixtures" / "stata"
    out.mkdir()
    if stem == "p3_cdols":  # the drawn panels are its input
        for f in (FIXTURES / "stata").glob("xtarsim_*.csv"):
            shutil.copy(f, out)
    dofile = root / "crosscheck" / "stata" / f"{stem}.do"
    if drop:
        text, n = re.subn(drop, "", dofile.read_text())
        if n == 0:
            raise ValueError(f"{stem}.do: nothing matches {drop!r}")
        dofile.write_text(text)
    wrapper = root / "run.do"
    wrapper.write_text(f'global PLP_ROOT "{root}"\ndo "{dofile}"\n')
    start = time.perf_counter()
    p = subprocess.run(
        [RUSTATA, "run", "--offline", f"--prefer-{mode}", "--working-directory", dofile.parent, wrapper],
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, errors="replace", check=False)
    seconds = time.perf_counter() - start
    (root / "run.log").write_text(p.stdout)
    print(f"{stem:15s} {mode:7s} {seconds:5.1f}s  ", end="")
    problems = 0
    if p.returncode != 0:
        print(f"stopped (exit code {p.returncode}):")
        print("".join(f"    {line}\n" for line in p.stdout.strip().splitlines()[-4:]), end="")
        problems += 1
    names = [f.name for f in (FIXTURES / "stata").glob("xtarsim_*.csv")] if stem == "p3_xtarsim" else [f"{stem}.csv"]
    for i, name in enumerate(sorted(names)):
        if i > 0:
            print(" " * 32, end="")
        if not (out / name).is_file():
            print(f"{name}: not written")
            problems += 1
            continue
        problems += _compare(_rows(out / name), _rows(FIXTURES / "stata" / name), absent)
    return problems


def main() -> int:
    ap = argparse.ArgumentParser(description="Compare Rustata with the committed Stata results.")
    ap.add_argument("files", nargs="*", metavar="do-file", help=f"any of: {', '.join(FILES)} (default: all)")
    ap.add_argument("--keep", type=Path, help="keep the copies, the outputs and the logs in this new directory")
    args = ap.parse_args()
    stems = [Path(f).stem for f in args.files] or list(FILES)
    unknown = [s for s in stems if s not in FILES]
    if unknown:
        ap.error(f"no comparison for {', '.join(unknown)}")
    if shutil.which(RUSTATA) is None:
        ap.error(f"{RUSTATA} is not on the PATH")
    if not (ROOT / "crosscheck" / "ado" / "plus").is_dir():
        ap.error("crosscheck/ado is not installed (see crosscheck/README.md)")

    print(subprocess.run([RUSTATA, "--version"], capture_output=True, text=True, check=True).stdout.strip())
    problems = 0
    with tempfile.TemporaryDirectory(prefix="plp_rustata_") as tmp:
        base = Path(tmp)
        if args.keep:
            base = args.keep.resolve()
            base.mkdir(parents=True)
        for stem in stems:
            for mode in FILES[stem][0]:
                problems += _run(stem, mode, base)
    print("all compared rows agree" if problems == 0 else f"{problems} problems")
    return min(problems, 1)


if __name__ == "__main__":
    sys.exit(main())
