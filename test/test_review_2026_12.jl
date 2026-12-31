# Regression tests for the review of 2026-12-28. The weighted two-way PSD repair is also
# compared with reghdfe in test_crosscheck_p7.jl (specs pw_cl_id_t and pw_cl_st_t).
# JuliaFormatter (sciml) mangles `@testitem ... setup = [...]`; this file is formatted by hand.
#! format: off

@testitem "PSD repair does not depend on the scale of the weights" tags = [:core, :vcov] setup = [PLPSupport] begin
    using .PLPSupport: fixture
    using StatsModels
    d = fixture(:fx_lpdid_unbal)
    kw = (; id = :id, time = :t, horizon = 0:3, weights = :w, clusters = (:st, :reg))
    for f in (@formula(leads(y) ~ x + lags(y, 1:2) + lags(x, 1:3) + fe(id) + fe(t)),
        @formula(leads(y) ~ x + xs + lags(y, 1) + lags(x, 1:3)))        # an intercept; xs below the 1e-3 floor
        dd = merge(d, (; xs = 1e-4 .* d.xb .* d.x))
        a = panellp(f, dd; kw...)
        fixed = 0
        for c in (1e-6, 1e4)
            b = panellp(f, merge(dd, (; w = c .* d.w)); kw...)
            for spec in (Clustered(:st, :time), Clustered(:reg, :time))
                va, vb = vcov(spec, a), vcov(spec, b)
                fixed += count(i -> i.psdfixed, va.info)
                @test [i.psdfixed for i in va.info] == [i.psdfixed for i in vb.info]
                @test all(isapprox(filter(isfinite, va.V[k]), filter(isfinite, vb.V[k]); rtol = 1e-7) for k in 1:4)
            end
        end
        @test fixed > 0          # the repair is what is tested
    end
end

@testitem "LP-DiD: covariates that the controls do not identify" tags = [:lpdid] begin
    using StatsModels, StableRNGs, Logging
    rng = StableRNG(2)
    N, T = 60, 20
    id, t = repeat(1:N; inner = T), repeat(1:T; outer = N)
    g = [rand(rng) < 0.3 ? 1000 : rand(rng, 6:15) for _ in 1:N][id]
    D = Float64.(t .>= g)
    x = randn(rng, N * T)
    y = randn(rng, N * T) .+ 0.5 .* D .+ 0.3 .* x
    d = (; id, t, D, x, y,
        xc = D .* x,                                   # constant among the controls
        x2 = 2 .* x .+ D .* (1 .+ sin.(1:(N * T))),    # collinear with x among them
        x3 = 3 .* x,                                   # collinear with x everywhere
        agg = cos.(t),                                 # absorbed by the time effects everywhere
        late = ifelse.((D .== 1) .| (t .>= T - 1), x, 0.0))   # constant among the controls for h ≥ 2
    fit(f; est = LPDiD(reweight = true), horizon = 0:3) = panellp(f, d; id = :id, time = :t, horizon, estimator = est)
    # the prediction of the treated rows needs a coefficient that the controls do not give:
    # NaN with a note, also when it is every horizon (or the only one), whatever the order of
    # the covariates
    for (f, note) in ((@formula(ldiff(y) ~ firstdiff(D) + xc + fe(t)), r"do not identify the prediction.*\(xc: constant or collinear.*NaN"),
        (@formula(ldiff(y) ~ firstdiff(D) + x + x2 + fe(t)), r"do not identify the prediction.*\(x2: constant or collinear.*NaN"),
        (@formula(ldiff(y) ~ firstdiff(D) + x2 + x + fe(t)), r"do not identify the prediction.*\(x: constant or collinear.*NaN"))
        for horizon in (-3:3, 0:0)
            r = @test_logs (:warn, note) fit(f; horizon)
            @test all(f -> f.status === :unpredicted, r.fits) && all(isnan, coefpath(r))
            @test all(>(0), nobspath(r)) && occursin(note, sprint(show, MIME"text/plain"(), r))
            s = summarize(r, Clustered(:unit; ssc = :none))
            @test all(isnan, s.coef) && all(isnan, s.se) && all(isnan, s.lower)
            @test all(isnan, averageeffect(r).coef) && isnan(pretrendtest(r).F)
        end
        rp = @test_logs (:warn, note) panellp(f, d; id = :id, time = :t, horizon = 0:3, pooled = true,
            estimator = LPDiD(reweight = true))
        @test rp.fits[1].status === :unpredicted && isnan(coefpath(rp)[1])
    end
    # at some horizons only: NaN there, with a note
    r = @test_logs (:warn, r"do not identify the prediction of the treated rows at h = 2, 3 \(late: .*NaN") fit(
        @formula(ldiff(y) ~ firstdiff(D) + late + fe(t)))
    @test [f.status for f in r.fits] == [:ok, :ok, :unpredicted, :unpredicted]
    @test isnan.(coefpath(r)) == [false, false, true, true]
    @test nobs(r, 2) > 0 && occursin("late: constant", sprint(show, MIME"text/plain"(), r))
    @test isnan.(summarize(r, Clustered(:unit; ssc = :none)).se) == [false, false, true, true]
    @test isnan(averageeffect(r).coef[1])
    # a covariate that is redundant in the treated rows as well changes nothing: a note only
    r0 = fit(@formula(ldiff(y) ~ firstdiff(D) + x + fe(t)))
    s0 = summarize(r0, Clustered(:unit; ssc = :none))
    for (f, note) in ((@formula(ldiff(y) ~ firstdiff(D) + x + x3 + fe(t)), r"omitted, collinear.*x3"),
        (@formula(ldiff(y) ~ firstdiff(D) + x + agg + fe(t)), r"omitted, absorbed.*agg"))
        rr = @test_logs (:warn, note) fit(f)
        @test all(f -> f.status === :ok, rr.fits)
        s = summarize(rr, Clustered(:unit; ssc = :none))
        @test s.coef ≈ s0.coef rtol = 1e-10
        @test s.se ≈ s0.se rtol = 1e-9
    end
    # the command omits the covariate whatever the treated rows (checked against lpdid
    # 1.1.0), so its estimate depends on the order; the note names what was left out
    lp = LPDiD(reweight = true, compat = :lpdid)
    a = @test_logs (:warn, r"omitted, collinear.*x2") fit(@formula(ldiff(y) ~ firstdiff(D) + x + x2 + fe(t)); est = lp)
    b = with_logger(() -> fit(@formula(ldiff(y) ~ firstdiff(D) + x2 + x + fe(t)); est = lp), NullLogger())
    @test coefpath(a) ≈ coefpath(r0) rtol = 1e-10
    @test all(abs.(coefpath(a) .- coefpath(b)) .> 1e-4)

    # treated rows whose fixed-effect levels the controls do not connect: region 1 is
    # treated from t = 8 (half of it) and t = 13 on, region 2 is observed from t = 12 only
    reg = ifelse.(id .<= 30, 1, 2)
    gr = ifelse.(reg .== 1, ifelse.(isodd.(id), 8, 13), ifelse.(id .<= 40, 16, 1000))
    keep = (reg .== 1) .| (t .>= 12)
    c = map(v -> v[keep], (; id, t, y, reg, D = Float64.(t .>= gr)))
    f2 = @formula(ldiff(y) ~ firstdiff(D) + fe(t) + fe(reg))
    r = @test_logs (:warn, r"treated rows whose combination of fixed-effect levels is not connected.*NaN") panellp(
        f2, c; id = :id, time = :t, horizon = 0, estimator = LPDiD(reweight = true))
    @test r.fits[1].status === :unpredicted && isnan(coef(r, 0)[1])
end

@testitem "t-LAHR: units of the regressors, exposures absorbed within a period" tags = [:core, :tlahr] setup = [PLPSupport] begin
    using .PLPSupport: fixture
    using StatsModels, StableRNGs
    const PLP = PanelLocalProjections
    # the synthetic design is scaled before its rank is judged
    X = randn(StableRNG(3), 40, 3)
    u = [1.0, 1e9, 1e-9]
    a, b = PLP._ikdesign(X), PLP._ikdesign(X .* u')
    @test size(b.U, 2) == 3
    @test a.d ≈ b.d rtol = 1e-10
    @test all(PLP._iknu(a, k) ≈ PLP._iknu(b, k) for k in 1:3)
    # an outcome in units and a shock in small decimals: only the units of the results change
    d = fixture(:fx_tlahr_unbal)
    fit(d) = summarize(panellp(@formula(leads(y) ~ s & X + fe(id) + fe(t)), d; id = :id, time = :t,
        horizon = 2, estimator = LagAugmented(ConstantLags(2))), TLAHR())
    r, q = fit(d), fit(merge(d, (; y = 1e9 .* d.y, X = 1e-9 .* d.X)))
    @test q.coef ≈ 1e18 .* r.coef rtol = 1e-8
    @test q.se ≈ 1e18 .* r.se rtol = 1e-8
    @test q.df ≈ r.df rtol = 1e-8

    # two time-type fixed effects absorb the second exposure in half of the periods: adding
    # to it what they absorb changes nothing, and its round-off there is no direction to
    # residualise the shock's exposure on
    rng = StableRNG(6)
    N, T = 16, 30
    id, t = repeat(1:N; inner = T), repeat(1:T; outer = N)
    sec, reg = mod1.(id, 3), mod1.(7 .* id .÷ 3, 4)
    s, X = randn(rng, T)[t], randn(rng, N)[id]
    Z = [k <= T ÷ 2 ? 0.0 : randn(rng) for k in t]
    as, br = randn(rng, 3, T), randn(rng, 4, T)
    shift = [as[sec[k], t[k]] + br[reg[k], t[k]] for k in eachindex(t)]
    y = randn(rng, N * T) .+ 0.3 .* s .* X
    f = @formula(leads(y) ~ s & X + s & Z + fe(id) + fe(sec) & fe(t) + fe(reg) & fe(t))
    run(Z) = summarize(panellp(f, (; id, t, s, X, Z, y, sec, reg); id = :id, time = :t, horizon = 0,
        shock = "s & X"), TLAHR())
    m, n = run(Z), run(Z .+ shift)
    @test m.coef ≈ n.coef rtol = 1e-9
    @test m.se ≈ n.se rtol = 1e-9
    @test m.df ≈ n.df rtol = 1e-8
end

@testitem "LagAugmented: a path term does not stand for a lag" tags = [:core, :tlahr, :lpiv, :cdols] setup = [PLPSupport] begin
    using .PLPSupport: fixture
    using StatsModels
    d = fixture(:fx_tlahr)
    kw = (; id = :id, time = :t)
    la(f, rule, hs; data = d, k...) = panellp(f, data; kw..., horizon = hs, estimator = LagAugmented(rule), k...)
    # F1.L2.y is L1.y and F1.L2.(s & X) is L1.(s & X), in the regressions of h ≥ 1 only: the
    # lag must be added for h = 0, and gives way where the path has it
    plain = @formula(leads(y) ~ s & X + fe(id) + fe(t))
    for (f, twin, lag) in ((@formula(leads(y) ~ s & X + leads(lags(y, 2:2)) + fe(id) + fe(t)), "F1.L2.y", "L1.y"),
        (@formula(leads(y) ~ s & X + leads(lags(s & X, 2:2)) + fe(id) + fe(t)), "F1.(L2.(s & X))", "L1.(s & X)"))
        r = la(f, ConstantLags(1), 0:1; shock = "s & X")
        j(nm) = findfirst(==(nm), r.coefnames)
        p = la(plain, ConstantLags(1), 0:1)
        cv, cp = summarize(r, TLAHR()), summarize(p, TLAHR())
        @test cv.coef ≈ cp.coef rtol = 1e-10
        @test cv.se ≈ cp.se rtol = 1e-8
        @test r.fits[1].keep[j(lag)] && !r.fits[1].active[j(twin)]
        @test r.fits[2].keep[j(twin)] && !r.fits[2].keep[j(lag)]
        @test isempty(PanelLocalProjections._fitnotes(r))
        # the criterion and p̂ do not depend on the horizons asked for either
        a = la(f, ICLags(pmax = 2), 0:0; shock = "s & X")
        b = la(f, ICLags(pmax = 2), 0:1; shock = "s & X")
        @test a.lags.p == b.lags.p && a.lags.ic ≈ b.lags.ic
        @test coef(b, 0)[j("s & X")] ≈ coef(a, 0)[1] rtol = 1e-10
    end
    # LP-IV: the lag of the endogenous shock, instrumented, at h = 0
    v = fixture(:fx_lpiv)
    fi = @formula(leads(y) ~ (s & ffr ~ s & mp) + leads(lags(s & ffr, 2:2)) + fe(id) + fe(t))
    a, b = la(fi, ConstantLags(1), 0:0; data = v), la(fi, ConstantLags(1), 0:1; data = v)
    @test coef(b, 0)[1] ≈ coef(a, 0)[1] rtol = 1e-10
    @test firststage(b).nendo[1] == 2
    # CD-OLS: the lag it requires must be in the regression of every horizon
    c = fixture(:fx_cdols)
    @test_throws ArgumentError panellp(@formula(ldiff(y) ~ s + leads(lags(s, 2:2))), c; kw...,
        horizon = 0:1, estimator = CDOLS())
    @test panellp(@formula(ldiff(y) ~ s + lags(s, 1)), c; kw..., horizon = 0:1,
        estimator = CDOLS()) isa PanelLocalProjection
end

@testitem "loose absorption tolerance: split-panel halves, regression adjustment" tags = [:core, :spj, :lpdid, :absorb] begin
    using StatsModels, StableRNGs
    # chains of units observed 7 periods each: the two-way transformation converges slowly
    rng = StableRNG(3)
    N = 80
    id, t = Int[], Int[]
    for i in 1:N, k in max(1, i - 3):min(N, i + 3)
        push!(id, i)
        push!(t, k)
    end
    n = length(id)
    a, b = cumsum(randn(rng, N)), cumsum(randn(rng, N))
    ab = a[id] .+ b[t]
    x = randn(rng, n)
    y = x .+ randn(rng, n)
    # z is a_i + b_t in the first half of each unit's rows, so absorbed inside that half only
    z = copy(ab)
    for i in 1:N
        rows = findall(==(i), id)
        z[rows[(cld(length(rows), 2) + 1):end]] .+= randn(rng, length(rows) - cld(length(rows), 2))
    end
    for tol in (1e-12, 1e-6, 1e-5, 1e-4)
        e = try
            panellp(@formula(leads(y) ~ x + z + fe(id) + fe(t)), (; id, t, x, y, z); id = :id, time = :t,
                horizon = 0, estimator = SplitPanelJackknife(), absorb = AlternatingProjections(tol = tol))
        catch e
            e
        end
        @test e isa ArgumentError && occursin("z absorbed by the fixed effects inside a half", e.msg)
    end
    # the outcome model of a regression adjustment: ab is absorbed, and changes nothing
    g = [rand(rng) < 0.5 ? 10_000 : i for i in 1:N]           # treated in the middle of the unit's rows
    c = (; id, t, x, y, ab, D = Float64.(t .>= g[id]))
    r0 = panellp(@formula(ldiff(y) ~ firstdiff(D) + x + fe(t) + fe(id)), c; id = :id, time = :t, horizon = 0,
        estimator = LPDiD(reweight = true))
    for tol in (1e-12, 1e-5, 1e-4)
        fit(f) = panellp(f, c; id = :id, time = :t, horizon = 0, estimator = LPDiD(reweight = true),
            absorb = AlternatingProjections(tol = tol))
        r1 = @test_logs (:warn, r"omitted, absorbed.*ab") fit(@formula(ldiff(y) ~ firstdiff(D) + x + ab + fe(t) + fe(id)))
        @test coef(r1, 0)[1] ≈ coef(r0, 0)[1] rtol = 1e-10
        # nor does the identification check depend on `tol`: x2 is redundant everywhere, x3
        # only among the controls
        c2 = merge(c, (; x2 = 2 .* x, x3 = 2 .* x .+ c.D .* (1 .+ sin.(1:n))))
        fit2(f) = panellp(f, c2; id = :id, time = :t, horizon = 0, estimator = LPDiD(reweight = true),
            absorb = AlternatingProjections(tol = tol))
        r2 = @test_logs (:warn, r"omitted, collinear.*x") fit2(@formula(ldiff(y) ~ firstdiff(D) + x + x2 + fe(t) + fe(id)))
        @test coef(r2, 0)[1] ≈ coef(r0, 0)[1] rtol = 1e-8
        r3 = @test_logs (:warn, r"do not identify the prediction.*NaN") fit2(@formula(ldiff(y) ~ firstdiff(D) + x + x3 + fe(t) + fe(id)))
        @test r3.fits[1].status === :unpredicted && isnan(coef(r3, 0)[1])
    end
end

@testitem "slowly mixing panels: regressors collinear through the fixed effects" tags = [:core, :ols, :spj, :lpdid, :lpiv, :absorb] begin
    using StatsModels, StableRNGs
    # chains of units observed 7 periods each: the two-way transformation converges slowly,
    # and at a loose `tol` leaves a part of a_i + b_t in the columns
    rng = StableRNG(5)
    N = 80
    id, t = Int[], Int[]
    for i in 1:N, k in max(1, i - 3):min(N, i + 3)
        push!(id, i)
        push!(t, k)
    end
    n = length(id)
    ab = cumsum(randn(rng, N))[id] .+ cumsum(randn(rng, N))[t]
    x, w, z = randn(rng, n), randn(rng, n), randn(rng, n)
    q = z .+ randn(rng, n)
    y = x .+ w .+ q .+ randn(rng, n)
    second = falses(n)                                        # the second half of each unit's rows
    for i in 1:N
        rows = findall(==(i), id)
        second[rows[(cld(length(rows), 2) + 1):end]] .= true
    end
    g = [rand(rng) < 0.5 ? 10_000 : i for i in 1:N]
    d = (; id, t, x, w, z, q, y, x2 = 2 .* x .+ ab, w2 = 2 .* w .+ ab, z2 = 2 .* z .+ ab, q2 = 2 .* q .+ ab,
        whalf = 2 .* w .+ ab .+ second .* randn(rng, n),      # collinear in the first half only
        wnear = 2 .* w .+ ab .+ 1e-3 .* randn(rng, n),        # nearly collinear, but identified
        ow = exp.(randn(rng, n) ./ 2), D = Float64.(t .>= g[id]))
    fit(f, tol; kw...) = panellp(f, d; id = :id, time = :t, horizon = 0, absorb = AlternatingProjections(tol = tol), kw...)
    function msg(f, tol; kw...)
        try
            fit(f, tol; kw...)
            return ""
        catch e
            return e isa ArgumentError ? e.msg : rethrow()
        end
    end
    did = LPDiD(reweight = true)
    ref = fit(@formula(leads(y) ~ x + w + fe(id) + fe(t)), 1e-12)
    refw = fit(@formula(leads(y) ~ x + w + fe(id) + fe(t)), 1e-12; weights = :ow)
    refiv = fit(@formula(leads(y) ~ (q ~ z) + w + fe(id) + fe(t)), 1e-12)
    refdid = fit(@formula(ldiff(y) ~ firstdiff(D) + w + fe(t) + fe(id)), 1e-12; estimator = did)
    refnear = fit(@formula(leads(y) ~ w + wnear + fe(id) + fe(t)), 1e-12; shock = "w")
    for tol in (1e-12, 1e-8, 1e-6, 1e-4)
        # a shock: not identified, whatever the order of the formula
        for f in (@formula(leads(y) ~ x + x2 + fe(id) + fe(t)), @formula(leads(y) ~ x2 + x + fe(id) + fe(t)))
            @test occursin("collinear with the other regressors", msg(f, tol; shock = "x"))
            @test occursin("collinear with the other regressors", msg(f, tol; shock = "x", weights = :ow))
        end
        # controls: one is omitted, with a note, and the shock's fit is the one without it
        f = @formula(leads(y) ~ x + w + w2 + fe(id) + fe(t))
        r = @test_logs (:warn, r"omitted, collinear.*w") fit(f, tol; shock = "x")
        @test coef(r, 0)[1] ≈ coef(ref, 0)[1] rtol = 1e-9
        @test vcov(Robust(), r).V[1][1, 1] ≈ vcov(Robust(), ref).V[1][1, 1] rtol = 1e-9
        r = @test_logs (:warn, r"omitted, collinear.*w") fit(f, tol; shock = "x", weights = :ow)
        @test coef(r, 0)[1] ≈ coef(refw, 0)[1] rtol = 1e-9
        # nearly collinear regressors are kept, with the coefficients of the default tolerance
        r = @test_logs fit(@formula(leads(y) ~ w + wnear + fe(id) + fe(t)), tol; shock = "w")
        @test coef(r, 0) ≈ coef(refnear, 0) rtol = 1e-6
        # instruments, and endogenous regressors
        r = @test_logs (:warn, r"z2") fit(@formula(leads(y) ~ (q ~ z + z2) + w + fe(id) + fe(t)), tol)
        @test r.fits[1].instkeep == [true, false]
        @test coef(r, 0)[1] ≈ coef(refiv, 0)[1] rtol = 1e-9
        @test occursin("underidentified", msg(@formula(leads(y) ~ (q + q2 ~ z + x) + w + fe(id) + fe(t)), tol))
        # inside a split-panel half
        @test occursin("split-panel half is rank-deficient",
            msg(@formula(leads(y) ~ x + w + whalf + fe(id) + fe(t)), tol; shock = "x", estimator = SplitPanelJackknife()))
        # the outcome model of a regression adjustment
        r = @test_logs (:warn, r"omitted, collinear.*w") fit(
            @formula(ldiff(y) ~ firstdiff(D) + w + w2 + fe(t) + fe(id)), tol; estimator = did)
        @test coef(r, 0)[1] ≈ coef(refdid, 0)[1] rtol = 1e-5
    end
    # a looser `tol` is the default one
    r = fit(@formula(leads(y) ~ x + w + fe(id) + fe(t)), 1e-4)
    @test coef(r, 0) == coef(ref, 0) && r.fits[1].iterations == ref.fits[1].iterations
    # two pairs of units that share the periods only through tiny weights: a sweep moves the
    # contrast between the pairs by 4e-5 of its size, which a loose rule takes for
    # convergence, with most of the contrast left in x2
    p = (; id = repeat(1:4, inner = 2), t = repeat(1:2, 4), w = [1, 1e-5, 1, 1e-5, 1e-5, 1, 1e-5, 1],
        x = [0.0, 1, 0, -1, 1, 0, -1, 0])
    p = merge(p, (; x2 = 2 .* p.x .+ p.t .- (1 .+ (p.id .> 2)), y = p.x))
    for tol in (1e-12, 1e-4, 1e-2)
        @test_throws r"collinear with the other regressors" panellp(@formula(leads(y) ~ x + x2 + fe(id) + fe(t)), p;
            id = :id, time = :t, horizon = 0, shock = "x", weights = :w, absorb = AlternatingProjections(tol = tol))
    end
    # longer chains mix more slowly: the default tolerance alone is not enough either
    for N in (120, 160), seed in 1:5
        rng = StableRNG(seed)
        id = [i for i in 1:N for _ in max(1, i - 3):min(N, i + 3)]
        t = [k for i in 1:N for k in max(1, i - 3):min(N, i + 3)]
        x = randn(rng, length(id))
        c = (; id, t, x, y = x .+ randn(rng, length(id)),
            x2 = 2 .* x .+ cumsum(randn(rng, N))[id] .+ cumsum(randn(rng, N))[t])
        @test_throws r"collinear with the other regressors" panellp(@formula(leads(y) ~ x + x2 + fe(id) + fe(t)), c;
            id = :id, time = :t, horizon = 0, shock = "x")
    end
end

# The review of 2026-12-31: the t-LAHR code and the lag augmentation (0.2.4).

@testmodule Gaps begin
    using StableRNGs
    # an unbalanced panel with time-varying exposures s, u of the series X (Xs = −3.4 X), and Z
    function panel(seed; N = 9, T = 26, drop = 0.12)
        rng = StableRNG(seed)
        id, t = repeat(1:N, T), repeat(1:T; inner = N)
        X, Z = randn(rng, T)[t], randn(rng, T)[t]
        s, u = randn(rng, N)[id] .+ 0.4 .* randn(rng, N * T), randn(rng, N)[id] .+ 0.5 .* randn(rng, N * T)
        x, z = randn(rng, N * T), randn(rng, N * T)
        q = z .+ randn(rng, N * T)
        y = 0.25 .* s .* X .+ 0.3 .* u .* Z .+ x .+ q .+ randn(rng, N * T) .+ randn(rng, N)[id]
        for k in (N + 1):(N * T)
            y[k] += 0.57 * y[k - N]
        end
        ok = rand(rng, N * T) .>= drop
        return map(v -> v[ok], (; id, t, X, Xs = -3.4 .* X, Z, s, u, x, z, q, y))
    end
    "x at (i, t + k), NaN where that row is absent"
    function shift(d, x, k)
        at = Dict(zip(zip(d.id, d.t), x))
        return [get(at, (i, p + k), NaN) for (i, p) in zip(d.id, d.t)]
    end
end

@testitem "t-LAHR: the error of the absorption is not a synthetic regressor" tags = [:core, :tlahr] begin
    using LinearAlgebra, StableRNGs
    rng = StableRNG(1)
    A = randn(rng, 30, 3)
    # a fourth column spanned by the others up to 1e-13: a leverage of its own would be noise
    des = PanelLocalProjections._ikdesign(hcat(A, A * [1.0, -2.0, 0.5] .+ 1e-13 .* randn(rng, 30)))
    @test des.h ≈ diag(A * inv(A'A) * A') rtol = 1e-10
    # but a regressor nearly collinear, at 1e-6, is one
    B = hcat(A, A * [1.0, -2.0, 0.5] .+ 1e-6 .* randn(rng, 30))
    @test sum(PanelLocalProjections._ikdesign(B).h) ≈ 4 rtol = 1e-8
end

@testitem "t-LAHR: degrees of freedom with a period of leverage near one" tags = [:core, :tlahr] begin
    using LinearAlgebra
    x = [1.0, 9.321411197670516e-5, -0.00014040330206729494, 0.00016861513811923718, 3.8074042143539602e-6]
    r = panellp(@formula(leads(y) ~ 0 + x), (; id = ones(Int, 5), t = 1:5, x, y = [2.0, 0.3, 0.2, -0.5, 0.4]);
        id = :id, time = :t, horizon = 0)
    ν = setprecision(BigFloat, 128) do
        xb = BigFloat.(x)
        M = I - xb * xb' / dot(xb, xb)
        G = M * Diagonal((xb / dot(xb, xb)) ./ sqrt.(diag(M)))
        Float64(tr(G'G)^2 / sum(abs2, G'G))
    end
    @test vcov(TLAHR(), r).df[1][1] ≈ ν rtol = 1e-6
end

@testitem "t-LAHR: owners and exposures do not depend on labels, spelling or excluded rows" tags = [:core, :tlahr] setup = [Gaps] begin
    using .Gaps: panel, shift
    d = panel(3)
    kw = (; id = :id, time = :t)
    function inference(f, d, term; h = 0, horizon = h:h, kws...)
        r = panellp(f, d; kw..., horizon, kws...)
        cv = vcov(TLAHR(), r)
        j = findfirst(==(term), coefnames(r))
        k = h - first(horizon) + 1
        return [sqrt(cv.V[k][j, j]), cv.df[k][j]]
    end
    # s & X and s & Z share an exposure, but only X has another one (u): each has the
    # inference of its own synthetic regression, whichever is the shock
    f = @formula(leads(y) ~ s & X + s & Z + u & X + fe(t))
    for nm in ("s & X", "s & Z")
        own = inference(f, d, nm; shock = nm)
        for shock in ("s & X", "s & Z", ["s & X", "s & Z"])
            @test inference(f, d, nm; shock) ≈ own rtol = 1e-10
        end
    end
    # the lag of the shock written with a pre-built lagged exposure, or added
    dl = merge(d, (; sl = shift(d, d.s, -1)))
    @test inference(@formula(leads(y) ~ s & X + u & X + lags(y, 1) + sl & lags(X, 1) + fe(id) + fe(t)), dl,
        "sl & L1.X"; shock = "s & X") ≈
          inference(@formula(leads(y) ~ s & X + u & X + fe(id) + fe(t)), dl, "L1.(s & X)";
        shock = "s & X", estimator = LagAugmented(ConstantLags(1))) rtol = 1e-8
    # u_{t+1} X_t is an exposure of X_t, as a path term or as a pre-built column
    du = merge(d, (; u1 = shift(d, d.u, 1)))
    @test inference(@formula(leads(y) ~ s & X + leads(u & lags(X, 1)) + fe(id) + fe(t)), du, "s & X"; h = 1,
        shock = "s & X") ≈
          inference(@formula(leads(y) ~ s & X + u1 & X + fe(id) + fe(t)), du, "s & X"; h = 1, shock = "s & X") rtol = 1e-8
    # two series proportional in the rows of the regression only
    keep = d.t .> 8
    db = merge(d, (; Xb = ifelse.(keep, d.Xs, 2 .* d.X)))
    g = @formula(leads(y) ~ s & X + u & Xb + x + fe(id) + fe(t))
    @test inference(g, db, "s & X"; shock = "s & X", subset = keep) ≈
          inference(g, map(v -> v[keep], db), "s & X"; shock = "s & X") rtol = 1e-10
    # nested lags across absent rows, in the criterion and in the variance
    a = @formula(leads(y) ~ lags(lags(s, 2:2) & lags(X, 2:2), 1) + x + fe(id) + fe(t))
    b = @formula(leads(y) ~ lags(s, 3:3) & lags(X, 3:3) + x + fe(id) + fe(t))
    na, nb = "L1.(L2.s & L2.X)", "L3.s & L3.X"
    est = LagAugmented(ICLags(pmax = 3))
    ra, rb = panellp(a, d; kw..., horizon = 3, shock = na, estimator = est),
    panellp(b, d; kw..., horizon = 3, shock = nb, estimator = est)
    @test ra.lags.periods == rb.lags.periods && ra.lags.ic ≈ rb.lags.ic
    @test inference(a, d, na; h = 1, horizon = 0:1, shock = na, estimator = LagAugmented(ConstantLags(1))) ≈
          inference(b, d, nb; h = 1, horizon = 0:1, shock = nb, estimator = LagAugmented(ConstantLags(1))) rtol = 1e-8
end

@testitem "LagAugmented: a lag shared by two columns enters at its lowest order" tags = [:core, :tlahr, :lpiv] setup = [Gaps] begin
    using .Gaps: panel
    d = panel(5)
    kw = (; id = :id, time = :t)
    est = LagAugmented(CappedLags(2))
    same(r, s, nm, h) = coef(r, h)[findfirst(==(nm), coefnames(r))] ≈ coef(s, h)[findfirst(==(nm), coefnames(s))] &&
                        nobs(r, h) == nobs(s, h)
    # lag 2 of z is lag 1 of the instrument L1.z: at h = 1, with one lag, it is needed
    f = @formula(leads(y) ~ (q ~ z + lags(z, 1)) + x + fe(id) + fe(t))
    r = panellp(f, d; kw..., horizon = 0:3, estimator = est)
    byhand = panellp(@formula(leads(y) ~ (q + lags(q, 1) ~ z + lags(z, 1:2)) + x + lags(y, 1) + fe(id) + fe(t)), d;
        kw..., horizon = 1:1, shock = "q")
    @test same(r, byhand, "q", 1)
    @test same(r, panellp(f, d; kw..., horizon = 1:1, estimator = est), "q", 1)
    @test vcov(vcov(Clustered(:unit), r), 1)[1, 1] ≈ vcov(vcov(Clustered(:unit), byhand), 1)[1, 1]
    # the same for two shocks, x and its first lag
    g = @formula(leads(y) ~ x + lags(x, 1) + z + fe(id) + fe(t))
    r = panellp(g, d; kw..., horizon = 0:3, shock = ["x", "L1.x"], estimator = est)
    byhand = panellp(@formula(leads(y) ~ x + lags(x, 1:2) + z + lags(y, 1) + fe(id) + fe(t)), d; kw..., horizon = 1:1, shock = "x")
    for nm in ("x", "L1.x")
        @test same(r, byhand, nm, 1)
        @test same(r, panellp(g, d; kw..., horizon = 1:1, shock = ["x", "L1.x"], estimator = est), nm, 1)
    end
end

@testitem "IV: an endogenous regressor dominated by a control is judged on what is left of it" tags = [:core, :lpiv] begin
    # orthogonal ±1 columns: x is the control c plus 5e-5 times v, so the regressions on x and
    # on v are the same one in other units
    t = collect(1:32)
    c, z, u, e = ([isodd(j ÷ k) ? 1.0 : -1.0 for j in t] for k in (1, 2, 4, 8))
    fit(v) = panellp.((@formula(y ~ (x ~ z) + c), @formula(y ~ (v ~ z) + c)),
        Ref((; id = ones(Int, 32), t, c, z, v, x = c .+ 5e-5 .* v, y = z .+ e)); id = :id, time = :t, horizon = 0)
    # a first-stage partial R² of 2.5e-9: not identified, instead of a coefficient of 4e8
    @test_throws "underidentified" fit(u .+ 5e-5 .* z)
    # a strong instrument: the same regression, with the first-stage diagnostics
    rx, rv = fit(u .+ z)
    @test 5e-5 * coef(rx, 0)[2] ≈ coef(rv, 0)[2] rtol = 1e-8
    @test firststage(rx; vcov = Robust()).kpF[1] ≈ firststage(rv; vcov = Robust()).kpF[1] rtol = 1e-6
end

@testitem "LagAugmented IV: a redundant added lag needs no instrument" tags = [:core, :tlahr, :lpiv] setup = [Gaps] begin
    using .Gaps: panel, shift
    d = panel(7)
    d = merge(d, (; twice = 2 .* shift(d, d.q, -1), z2 = d.z .* d.x))
    kw = (; id = :id, time = :t)
    est = LagAugmented(CappedLags(1))
    function same(f, byhand, nm; shock)
        r = panellp(f, d; kw..., horizon = 0:1, shock, estimator = est)
        s = panellp(byhand, d; kw..., horizon = 1:1, shock)
        a, b = findfirst(==(nm), coefnames(r)), findfirst(==(nm), coefnames(s))
        return r.fits[2].status === :ok && nobs(r, 1) == nobs(s, 1) && coef(r, 1)[a] ≈ coef(s, 1)[b] &&
               vcov(vcov(Clustered(:unit), r), 1)[a, a] ≈ vcov(vcov(Clustered(:unit), s), 1)[b, b] &&
               firststage(r; vcov = Robust()).kpF[2] ≈ firststage(s; vcov = Robust()).kpF[1]
    end
    # spanned by a control, a multiple of it
    @test same(@formula(leads(y) ~ (q ~ z) + twice + lags(z, 1) + fe(id)),
        @formula(leads(y) ~ (q ~ z) + twice + lags(z, 1) + lags(y, 1) + fe(id)), "q"; shock = "q")
    # spanned by the endogenous regressors: L1.q = q − D.q
    @test same(@formula(leads(y) ~ (q + firstdiff(q) ~ z + z2) + fe(id)),
        @formula(leads(y) ~ (q + firstdiff(q) + lags(firstdiff(q), 1) ~ z + z2 + lags(z, 1) + lags(z2, 1)) + lags(y, 1) + fe(id)),
        "q"; shock = ["q", "D.q"])
end

@testitem "Driscoll–Kraay: more lags than observed periods" tags = [:core, :vcov] begin
    using StableRNGs, Statistics
    rng = StableRNG(4)
    ts = [1, 4, 5]                                 # two periods absent for every unit
    id, t = repeat(1:16; inner = 3), repeat(ts; outer = 16)
    x = randn(rng, 48)
    y = 0.4 .* x .+ randn(rng, 48)
    r = panellp(@formula(y ~ x + fe(id)), (; id, t, x, y); id = :id, time = :t, horizon = 0)
    w(v) = v .- [mean(v[id .== i]) for i in id]
    s = [sum((w(x) .* (w(y) .- w(x) .* coef(r, 0)[1]))[t .== p]) for p in ts]
    # Bartlett weights 1 − |a − b|/(m + 1) at the dates `at`
    V(m, at) = sum(max(0, 1 - abs(at[i] - at[j]) / (m + 1)) * s[i] * s[j] for i in 1:3, j in 1:3) / sum(abs2, w(x))^2
    dk(m; kw...) = vcov(DriscollKraaySE(m; ssc = :none, kw...), r).V[1][1, 1]
    for m in 1:4
        @test dk(m) ≈ V(m, ts) rtol = 1e-10
    end
    # at most the longest lag between two periods of the sample: 4 by calendar, 2 by position
    # (reghdfe and xtlp, which lag by position, stop at T − 1 too)
    @test dk(9) == dk(4)
    @test dk(9; timelags = :position) == dk(2; timelags = :position)
    @test dk(2; timelags = :position) ≈ V(2, 1:3) rtol = 1e-10
end

@testitem "`- 1` in the formula removes the intercept" tags = [:core, :formula, :lpiv] begin
    using StableRNGs
    rng = StableRNG(8)
    id, t = repeat(1:20, inner = 15), repeat(1:15, 20)
    x, w, z = randn(rng, 300), 1 .+ randn(rng, 300), randn(rng, 300)
    d = (; id, t, x, w, z, q = z .+ randn(rng, 300), y = 3 .+ x .+ randn(rng, 300), g = mod1.(id, 4))
    fit(f; kw...) = panellp(f, d; id = :id, time = :t, horizon = 0:1, kw...)
    # each formula against the same one written with `0 +`: names, order and numbers
    for (f, g, shock) in ((@formula(leads(y) ~ x - 1), @formula(leads(y) ~ 0 + x), "x"),
        (@formula(leads(y) ~ x + w - 1), @formula(leads(y) ~ 0 + x + w), "x"),
        (@formula(leads(y) ~ x - 1 + w), @formula(leads(y) ~ 0 + x + w), "x"),
        (@formula(leads(y) ~ x * w - 1), @formula(leads(y) ~ 0 + x * w), "x"),
        (@formula(leads(y) ~ x + x & w + lags(x, 1:2) - 1), @formula(leads(y) ~ 0 + x + x & w + lags(x, 1:2)), "x"),
        (@formula(leads(y) ~ x + w + fe(g) & fe(t) - 1), @formula(leads(y) ~ x + w + fe(g) & fe(t)), "x"),
        (@formula(leads(y) ~ (q ~ z) + w - 1), @formula(leads(y) ~ 0 + (q ~ z) + w), "q"))
        r, s = fit(f; shock), fit(g; shock)
        @test r.coefnames == s.coefnames && !("(Intercept)" in r.coefnames)
        @test all(coef(r, h) == coef(s, h) for h in 0:1)
    end
    # by hand
    @test coef(fit(@formula(leads(y) ~ x - 1)), 0) ≈ [sum(x .* d.y) / sum(abs2, x)]
    # inside a function, `- 1` is arithmetic; `x - w` is one regressor
    @test fit(@formula(leads(y) ~ x + exp(w - 1))).coefnames == ["(Intercept)", "x", "exp(w - 1)"]
    @test fit(@formula(leads(y) ~ (x - w))).coefnames == ["(Intercept)", "x - w"]
    # an instrument side has no intercept to remove
    @test_throws "a constant cannot be an instrument" fit(@formula(leads(y) ~ (q ~ z - 1) + w))
end

@testitem "firststage leaves out an endogenous regressor that the exogenous ones span" tags = [:core, :lpiv] setup = [PLPSupport] begin
    using .PLPSupport: fixture
    using StatsModels
    d = fixture(:fx_lpiv_unbal)
    kw = (; id = :id, time = :t, horizon = 0:2, shock = "s & ffr")
    r = panellp(@formula(leads(y) ~ (s & ffr ~ s & mp + sv & mp) + w + fe(id) + fe(t)), d; kw...)
    q = @test_logs (:warn, r"omitted, collinear") panellp(
        @formula(leads(y) ~ (s & ffr + w2 ~ s & mp + sv & mp) + w + fe(id) + fe(t)), merge(d, (; w2 = 2 .* d.w)); kw...)
    @test coefpath(q) ≈ coefpath(r) rtol = 1e-9
    for spec in (Robust(), Clustered(:time), TLAHR(refine = false))
        a, b = firststage(r; vcov = spec), firststage(q; vcov = spec)
        @test b.nendo == [1, 1, 1] && b.endogenous[1] == ["s & ffr"]
        # the same first stage, with the same degrees of freedom
        @test b.kpF ≈ a.kpF rtol = 1e-8
        @test b.effF ≈ a.effF rtol = 1e-8
        @test b.cdF ≈ a.cdF rtol = 1e-8
        @test b.se ≈ a.se rtol = 1e-8
    end
end
