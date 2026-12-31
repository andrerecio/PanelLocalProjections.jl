# The figure of the README's example on output after crises: the Romer–Romer (2017) and
# Cerra–Saxena (2008) applications of Mei, Sheng & Shi (2026), with the fixed-effects
# estimator and the split-panel jackknife (their Figures 4A and 7).
#
#     julia --project=docs examples/mss2026/figure.jl    # docs env: CairoMakie
#
# The data are two files of the authors' replication package,
# github.com/metricshilab/panel-lp-replication (MIT licence), downloaded once into
# docs/data/mss2026/ (gitignored: the data are not committed).
#
# Prints the estimates and writes docs/src/assets/mss_crises_irf.png.

using PanelLocalProjections, CairoMakie, Downloads   # @formula is re-exported
include(joinpath(@__DIR__, "..", "us_states", "csv.jl"))

const REPO = normpath(joinpath(@__DIR__, "..", ".."))
const DATA = joinpath(REPO, "docs", "data", "mss2026")
const KIT = "https://raw.githubusercontent.com/metricshilab/panel-lp-replication/" *
            "882b04659a277bfbea887b404a1d6ceba0f64c39/applications/"

function readkit(file)
    path = joinpath(DATA, file)
    isfile(path) || Downloads.download(KIT * file, (mkpath(DATA); path))
    return readtable(path)
end

rr = readkit("empirical_RR_f4_lngdp_1980.csv")
f_rr = @formula(leads(f0LNGDP) ~ CRISIS / 7 + l1CRISIS + l2CRISIS + l3CRISIS + l4CRISIS +
                                 l1LNGDP + l2LNGDP + l3LNGDP + l4LNGDP + fe(COUNTDUMS) +
                                 fe(halfyear))
cs = readkit("empirical_CS_f3.csv")
f_cs = @formula(cumul(lags(cf1GRRT_WB, 1) - l1GRRT_WB) ~ CRISIS + l1CRISIS + l2CRISIS +
                                                         l3CRISIS + l4CRISIS + l1GRRT_WB +
                                                         l2GRRT_WB + l3GRRT_WB + l4GRRT_WB +
                                                         fe(cntyNUM))

fig = Figure(; size = (1000, 400), fontsize = 14)
panels = (
    ("Romer–Romer: financial distress, moderate crisis", "half-years after the crisis",
        "real GDP, percent", f_rr, rr, (; id = :COUNTDUMS, time = :halfyear, horizon = 10)),
    ("Cerra–Saxena: currency crisis", "years after the crisis",
        "real GDP, percent, cumulative", f_cs, cs,
        (; id = :cntyNUM, time = :obs, horizon = 1:10)))
estimators = (("fixed effects", WithinFE(), :steelblue),
    ("split-panel jackknife", SplitPanelJackknife(), :firebrick))
for (c, (title, xlabel, ylabel, f, d, kw)) in enumerate(panels)
    ax = Axis(fig[1, c]; title, xlabel, ylabel, xticks = 0:2:10)
    for (lab, estimator, color) in estimators
        s = summarize(panellp(f, d; kw..., estimator), Clustered(:unit; ssc = :none))
        println("\n", title, ", ", lab)
        display(s)
        irfplot!(ax, s; color, bandalpha = 0.18)
    end
    axislegend(ax, [LineElement(; color) for (_, _, color) in estimators],
        [lab for (lab, _, _) in estimators]; position = :lb, framevisible = false)
end
out = joinpath(REPO, "docs", "src", "assets", "mss_crises_irf.png")
save(out, fig; px_per_unit = 2)
println("wrote ", relpath(out, REPO))
