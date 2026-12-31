# The figures of the README's example on output after crises: the Romer–Romer (2017) and
# Cerra–Saxena (2008) applications of Mei, Sheng & Shi (2026).
#
# 1. mss_crises_irf.png: the fixed-effects estimator and the split-panel jackknife (their
#    Figures 4A and 7).
# 2. mss_crises_methods.png: cumulative-difference OLS (Ugarte-Ruiz 2026) beside those two,
#    and the fixed-effects response with bands from three variances.
#
#     julia --project=docs examples/mss2026/figure.jl    # docs env: CairoMakie
#
# The data are two files of the authors' replication package,
# github.com/metricshilab/panel-lp-replication (MIT licence), downloaded once into
# docs/data/mss2026/ (gitignored: the data are not committed).
#
# Prints the estimates and writes the two figures to docs/src/assets/.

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

# CD-OLS: the long difference of log GDP, pooled, without country effects. The growth rate
# of the first period comes from the file's own lag, so the rows are those of the other
# estimators. The index is not rescaled in the formula, because CDOLS checks that the first
# lag of the shock is a regressor.
rr = merge(rr, (; growth = rr.f0LNGDP .- rr.l1LNGDP))
f_rr_cd = @formula(cumul(growth) ~ CRISIS + l1CRISIS + l2CRISIS + l3CRISIS + l4CRISIS +
                                   (l1LNGDP - l2LNGDP) + (l2LNGDP - l3LNGDP) +
                                   (l3LNGDP - l4LNGDP) + fe(halfyear))
# validate = false: the response is built from l1GRRT_WB, which is also a regressor
f_cs_cd = @formula(cumul(lags(cf1GRRT_WB, 1) - l1GRRT_WB) ~ CRISIS + l1CRISIS + l2CRISIS +
                                                            l3CRISIS + l4CRISIS +
                                                            l1GRRT_WB + l2GRRT_WB +
                                                            l3GRRT_WB + l4GRRT_WB)
cdols = ((f_rr_cd, rr, CDOLS(), 7), (f_cs_cd, cs, CDOLS(validate = false), 1))
# TLAHR(refine = false) is the variance clustered by period (CR0). t-LAHR inference is for an
# aggregate shock, and a crisis is dated country by country: here it is a comparison
variances = (("clustered by country", Clustered(:unit; ssc = :none)),
    ("clustered by period (CR0)", TLAHR(refine = false)),
    ("Driscoll–Kraay", DriscollKraaySE()))

styles = (nothing, :solid, :dot)      # of the bands: the first one is shaded

fig = Figure(; size = (1000, 850), fontsize = 14)
for (c, (title, xlabel, ylabel, f, d, kw)) in enumerate(panels)
    f_cd, d_cd, cd, scale = cdols[c]
    top = Axis(fig[1, c]; title, xlabel, ylabel, xticks = 0:2:10)
    s = summarize(panellp(f_cd, d_cd; kw..., estimator = cd), Clustered(:unit; ssc = :none);
        scale)
    println("\n", title, ", CD-OLS")
    display(s)
    irfplot!(top, s; color = :seagreen, bandalpha = 0.18)
    for (_, estimator, color) in estimators
        r = panellp(f, d; kw..., estimator)
        lines!(top, horizons(r), coefpath(r); color, linewidth = 2, linestyle = :dash)
    end

    # one fit, three variances: they are computed after estimation
    bottom = Axis(fig[3, c]; title = first(split(title, ":")) * ": fixed effects, three variances",
        xlabel, ylabel, xticks = 0:2:10)
    r = panellp(f, d; kw...)
    for ((lab, spec), linestyle) in zip(variances, styles)
        s = summarize(r, spec)
        println("\n", title, ", fixed effects, ", lab)
        display(s)
        if linestyle === nothing
            irfplot!(bottom, s; color = :steelblue, bandalpha = 0.25)
        else
            for b in (s.lower, s.upper)
                lines!(bottom, s.horizon, b; color = :black, linestyle, linewidth = 1.2)
            end
        end
    end
end
Legend(fig[2, 1:2],
    [LineElement(; color = :seagreen);
     [LineElement(; color, linestyle = :dash) for (_, _, color) in estimators]],
    ["cumulative-difference OLS, 95% band"; [lab for (lab, _, _) in estimators]];
    orientation = :horizontal, framevisible = false)
Legend(fig[4, 1:2],
    [PolyElement(; color = (:steelblue, 0.25));
     [LineElement(; color = :black, linestyle) for linestyle in styles[2:3]]],
    ["95% band: " * variances[1][1]; [lab for (lab, _) in variances[2:3]]];
    orientation = :horizontal, framevisible = false)
out = joinpath(REPO, "docs", "src", "assets", "mss_crises_methods.png")
save(out, fig; px_per_unit = 2)
println("wrote ", relpath(out, REPO))
