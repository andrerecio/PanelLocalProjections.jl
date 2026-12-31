# Tests from the mutation run of 2026-12-31 on the t-LAHR code and the lag augmentation: each
# one fails under a change of the source that the rest of the suite did not notice. Expected
# values are computed in the test, by hand or with explicit dummies.
# JuliaFormatter (sciml) mangles some of these items; this file is formatted by hand.
#! format: off

@testitem "omitted controls do not residualize synthetic exposures" tags = [:core, :tlahr] begin
    using StableRNGs, StatsModels
    rng = StableRNG(100)
    id = repeat(1:4, 12)
    t = repeat(1:12; inner = 4)
    s = repeat([-3.0, -1.0, 1.0, 3.0], 12)
    w = repeat([-1.0, -1.0, 1.0, 1.0], 12)
    X = repeat(randn(rng, 12); inner = 4)
    q = w .* X
    y = randn(rng, 48)
    r = panellp(@formula(leads(y) ~ 0 + q + s & X + w & X), (; id, t, s, w, X, q, y);
        id = :id, time = :t, horizon = 0, shock = "s & X")
    @test isnan(coef(r, 0)[findfirst(==("w & X"), coefnames(r))])
    @test synthetic(r, 0).weight ≈ fill(20.0, 12) rtol = 1e-12
end

@testitem "a small but genuine within-period exposure" tags = [:core, :tlahr] begin
    using StableRNGs, Statistics, StatsModels
    rng = StableRNG(101)
    t = repeat(1:10; inner = 4)
    id = repeat(1:4, 10)
    v = [-3.0, -1.0, 1.0, 3.0]
    s = repeat(v, 10)
    s[13:16] = 1 .+ 1e-8 .* v
    X = repeat(randn(rng, 10); inner = 4)
    y = randn(rng, 40)
    r = panellp(@formula(leads(y) ~ s & X + fe(t)), (; id, t, s, X, y);
        id = :id, time = :t, horizon = 0)
    e = s[13:16] .- mean(s[13:16])
    syn = synthetic(r, 0)
    @test syn.weight[4] ≈ sum(abs2, e) rtol = 1e-7
    @test syn.x[4] ≈ X[13] rtol = 1e-7
end

@testitem "small and nearly parallel exposures do not lose their span" tags = [:core, :tlahr] begin
    using LinearAlgebra, StableRNGs
    p = PanelLocalProjections
    rng = StableRNG(102)
    Q = Matrix(qr(randn(rng, 8, 3)).Q)[:, 1:3]
    w = Q * [2.0, -1.0, 3.0]
    Z = hcat(Q[:, 1], 1e-14 .* (Q[:, 1] + 1e-7 .* Q[:, 2]))
    @test p._projresid!(copy(w), Z) ≈ 3 .* Q[:, 3] rtol = 1e-8
end

@testitem "synthetic response uses the residualized rather than raw exposure" tags = [:core, :tlahr] begin
    using LinearAlgebra, StableRNGs, Statistics, StatsModels
    rng = StableRNG(103)
    id = repeat(1:5, 12)
    t = repeat(1:12; inner = 5)
    s = randn(rng, 60) .+ 3
    w = s + randn(rng, 60)
    X = repeat(randn(rng, 12); inner = 5)
    y = randn(rng, 60)
    r = panellp(@formula(leads(y) ~ s & X + w & X + fe(t)), (; id, t, s, w, X, y);
        id = :id, time = :t, horizon = 0, shock = "s & X")
    expected = map(1:12) do q
        i = findall(==(q), t)
        A = hcat(ones(length(i)), w[i])
        z = s[i] - A * (A \ s[i])
        dot(z, y[i]) / dot(z, z)
    end
    @test synthetic(r, 0).y ≈ expected rtol = 1e-12
end

@testitem "weak synthetic contrasts and exposure units" tags = [:core, :tlahr] begin
    using StableRNGs, StatsModels
    rng = StableRNG(104)
    id = repeat(1:4, 12)
    t = repeat(1:12; inner = 4)
    v = repeat([-1.0, -1.0, 1.0, 1.0], 12)
    u = repeat([-1.0, 1.0, -1.0, 1.0], 12)
    X = repeat(randn(rng, 12); inner = 4)
    A = repeat(randn(rng, 12); inner = 4)
    w = u .+ 1e-7 .* v .* A
    s = 1e12 .* v
    y = randn(rng, 48)
    r = panellp(@formula(leads(y) ~ s & X + w + fe(t)), (; id, t, s, X, w, y);
        id = :id, time = :t, horizon = 0, shock = "s & X")
    @test synthetic(r, 0).x ≈ X[1:4:end] rtol = 1e-12
    @test synthetic(r, 0; term = "w").x ≈ 1e-19 .* A[1:4:end] rtol = 1e-8
end

@testitem "an omitted lag can still change the candidate sample" tags = [:core, :tlahr] begin
    using LinearAlgebra, StableRNGs, Statistics, StatsModels
    rng = StableRNG(106)
    N, T = 5, 12
    id = repeat(1:N, T)
    t = repeat(1:T; inner = N)
    y = randn(rng, N * T)
    q = [zeros(N); 2 .* y[1:(end - N)]]
    s = repeat(collect(-2.0:2.0), T)
    X = repeat(randn(rng, T); inner = N)
    r = panellp(@formula(leads(y) ~ s & X + q + fe(id)), (; id, t, y, q, s, X);
        id = :id, time = :t, horizon = 2, shock = "s & X",
        estimator = LagAugmented(ICLags(; pmax = 1)))
    expected = map((1:T, 2:T)) do periods
        rows = findall(in(periods), t)
        A = hcat(s[rows] .* X[rows], q[rows], [i == j for i in id[rows], j in 1:N])
        ξ = y[rows] - A * (A \ y[rows])
        mean(sum(s[rows[t[rows] .== day]] .* ξ[t[rows] .== day])^2 for day in periods) / 100
    end
    @test r.lags.periods == [T, T - 1]
    @test r.lags.sigma2 ≈ collect(expected) rtol = 1e-10
    @test r.lags.ic ≈ log.(collect(expected)) rtol = 1e-10
end

@testitem "the IC penalty uses the period count of the zero-lag regression" tags = [:core, :tlahr] begin
    using LinearAlgebra, StableRNGs, StatsModels
    rng = StableRNG(120)
    N, T = 6, 14
    id = repeat(1:N, T)
    t = repeat(1:T; inner = N)
    s = repeat([-2.0, -1.0, 0.0, 0.0, 1.0, 2.0], T)
    w = repeat([1.0, -1.0, 0.0, 0.0, -1.0, 1.0], T)
    w[t .∈ Ref((2, 3))] = s[t .∈ Ref((2, 3))]
    X = repeat(randn(rng, T); inner = N)
    y = randn(rng, N * T)
    y[1] = y[N + 2] = NaN
    q = w .* X
    q[N + 1] += 1
    q[2N + 2] += 1
    r = panellp(@formula(leads(y) ~ q + s & X + w & X + fe(id) + fe(t)),
        (; id, t, s, w, X, y, q); id = :id, time = :t, horizon = 2,
        subset = t .> 1, shock = "s & X", estimator = LagAugmented(ICLags(; pmax = 1)))
    # The first candidate has two zero-weight periods (2 and 3). The second
    # candidate loses the two rows that distinguish q from w & X. The kept q
    # has no aggregate term structure, so its exposure is not partialled out.
    @test r.lags.periods == [T - 3, T - 1]
    rows = [i for i in (N + 1):(N * T) if isfinite(y[i]) && isfinite(y[i - N])]
    A = hcat(q[rows], s[rows] .* X[rows], y[rows .- N],
        [i == j for i in id[rows], j in 1:N], [i == j for i in t[rows], j in 3:T])
    e = y[rows] - A * (A \ y[rows])
    energy = sum(2:T) do day
        m = t[rows] .== day
        v = s[rows[m]]
        v = v .- sum(v) / length(v)
        sum(v .* e[m])^2 / sum(abs2, v)
    end
    total_weight = sum(2:T) do day
        v = s[rows[t[rows] .== day]]
        sum(abs2, v .- sum(v) / length(v))
    end
    @test r.lags.ic[2] ≈ log(energy / total_weight) + 2 / (T - 3) rtol = 1e-10
end

@testitem "a highly leveraged period still has a finite correction" tags = [:core, :tlahr] begin
    using LinearAlgebra, StableRNGs
    rng = StableRNG(107)
    x = [1.0; 1e-4 .* randn(rng, 7)]
    design = PanelLocalProjections._ikdesign(reshape(x, :, 1))
    expected = [sum(abs2, x[setdiff(eachindex(x), [t])]) / dot(x, x) for t in eachindex(x)]
    @test design.d ≈ expected rtol = 1e-12
    @test design.d[1] ≈ expected[1] rtol = 1e-7
end

@testitem "nearby aggregate series are not proportional" tags = [:core, :tlahr] begin
    using StableRNGs, StatsModels
    rng = StableRNG(109)
    id = repeat(1:4, 12)
    t = repeat(1:12; inner = 4)
    s = repeat([-3.0, -1.0, 1.0, 3.0], 12)
    w = repeat([-1.0, -1.0, 1.0, 1.0], 12)
    X = repeat(randn(rng, 12); inner = 4)
    Z = X + 1e-6 .* repeat(randn(rng, 12); inner = 4)
    r = panellp(@formula(leads(y) ~ s & X + w & Z + fe(t)),
        (; id, t, s, w, X, Z, y = randn(rng, 48)); id = :id, time = :t,
        horizon = 0, shock = "s & X")
    @test synthetic(r, 0).weight ≈ fill(20.0, 12) rtol = 1e-12
end

@testitem "an opposite exposure owns its synthetic response" tags = [:core, :tlahr] begin
    using StableRNGs, StatsModels
    rng = StableRNG(110)
    id = repeat(1:4, 12)
    t = repeat(1:12; inner = 4)
    s = repeat([-3.0, -1.0, 1.0, 3.0], 12)
    w = -s
    X = repeat(randn(rng, 12); inner = 4)
    Z = repeat(randn(rng, 12); inner = 4)
    y = randn(rng, 48)
    r = panellp(@formula(leads(y) ~ s & X + w & Z + fe(t)), (; id, t, s, w, X, Z, y);
        id = :id, time = :t, horizon = 0, shock = "s & X")
    expected = [sum(w[t .== q] .* y[t .== q]) / 20 for q in 1:12]
    @test synthetic(r, 0; term = "w & Z").y ≈ expected rtol = 1e-12
end

@testitem "a partly observed higher lag cannot replace a lower lag" tags = [:core, :tlahr] begin
    using LinearAlgebra, StableRNGs, StatsModels
    rng = StableRNG(111)
    N, T = 6, 14
    id = repeat(1:N, T)
    t = repeat(1:T; inner = N)
    y = randn(rng, N * T)
    a = [randn(rng, N); y[1:(end - N)]]
    y[4N + 1] = NaN
    d = (; id, t, y, a)
    r = panellp(@formula(leads(y) ~ a + fe(id)), d; id = :id, time = :t,
        horizon = 1:2, estimator = LagAugmented(CappedLags(2)))
    rows = [i for i in (N + 1):(length(y) - N) if isfinite(y[i + N])]
    A = hcat(a[rows], a[rows .- N], [i == j for i in id[rows], j in 1:N])
    expected = A \ y[rows .+ N]
    @test coefpath(r)[1] ≈ expected[1] rtol = 1e-10
end

@testitem "near-duplicate outcome lags retain separate slopes" tags = [:core, :tlahr] begin
    using LinearAlgebra, StableRNGs, StatsModels
    rng = StableRNG(112)
    N, T = 7, 14
    id = repeat(1:N, T)
    t = repeat(1:T; inner = N)
    y, x = randn(rng, N * T), randn(rng, N * T)
    lag = [fill(NaN, N); y[1:(end - N)]]
    q = lag .* (1 .+ 1e-6 .* sign.(randn(rng, N * T)))
    r = panellp(@formula(leads(y) ~ x + q + fe(id)), (; id, t, y, x, q);
        id = :id, time = :t, horizon = 0, shock = "x", estimator = LagAugmented(ConstantLags(1)))
    rows = (N + 1):length(y)
    A = hcat(x[rows], q[rows], lag[rows], x[rows .- N], [i == j for i in id[rows], j in 1:N])
    expected = A \ y[rows]
    @test coef(r, 0)[findfirst(==("L1.y"), coefnames(r))] ≈ expected[3] rtol = 1e-7
end

@testitem "an entirely unavailable calendar lag empties the sample" tags = [:core, :tlahr] begin
    using StableRNGs, StatsModels
    rng = StableRNG(113)
    id = repeat(1:5, 6)
    t = repeat(2:2:12; inner = 5)
    d = (; id, t, y = randn(rng, 30), x = randn(rng, 30))
    f = @formula(leads(y) ~ x + fe(id))
    @test_throws ArgumentError panellp(f, d; id = :id, time = :t, horizon = 0,
        estimator = LagAugmented(ConstantLags(1)))
    q = panellp(f, d; id = :id, time = :t, horizon = 0, estimator = LagAugmented(ConstantLags(0)))
    @test nobs(q, 0) == 30
end

@testitem "a duplicate added lag does not narrow the estimation sample" tags = [:core, :tlahr] begin
    using LinearAlgebra, StableRNGs, StatsModels
    rng = StableRNG(114)
    N, T = 6, 14
    id = repeat(1:N, T)
    t = repeat(1:T; inner = N)
    y = randn(rng, N * T)
    a = copy(y)
    a[4N + 1] = NaN
    r = panellp(@formula(leads(y) ~ a + fe(id)), (; id, t, y, a); id = :id, time = :t,
        horizon = 1:1, estimator = LagAugmented(ConstantLags(1)))
    rows = [i for i in (N + 1):(length(y) - N) if isfinite(a[i])]
    A = hcat(a[rows], y[rows .- N], [i == j for i in id[rows], j in 1:N])
    expected = A \ y[rows .+ N]
    @test nobs(r, 1) == length(rows)
    @test only(coefpath(r)) ≈ expected[1] rtol = 1e-10
end

@testitem "nested offsets cross absent intermediate rows" tags = [:core, :tlahr] begin
    using LinearAlgebra, StableRNGs, StatsModels
    rng = StableRNG(115)
    N, T = 6, 12
    t = repeat(setdiff(1:T, [3]); inner = N)
    id = repeat(1:N, length(t) ÷ N)
    x, y = randn(rng, length(t)), randn(rng, length(t))
    row = Dict((id[i], t[i]) => i for i in eachindex(t))
    getlag(v, i, l, default) = haskey(row, (id[i], t[i] - l)) ? v[row[(id[i], t[i] - l)]] : default
    q = [getlag(x, i, 1, 0.0) for i in eachindex(t)]
    r = panellp(@formula(leads(lags(y, 1)) ~ x + q + fe(id)), (; id, t, x, y, q);
        id = :id, time = :t, horizon = 1:1, shock = "x", estimator = LagAugmented(ConstantLags(1)))
    rows = [i for i in eachindex(t) if haskey(row, (id[i], t[i] - 2))]
    A = hcat(x[rows], q[rows], [getlag(y, i, 2, NaN) for i in rows],
        [i == j for i in id[rows], j in 1:N])
    expected = A \ y[rows]
    @test nobs(r, 1) == length(rows)
    @test only(coefpath(r)) ≈ expected[1] rtol = 1e-10
end

@testitem "an exact tie between different IC regressions selects the smaller order" tags = [:core, :tlahr] begin
    using StableRNGs, StatsModels
    rng = StableRNG(116)
    N, T = 4, 16
    id = repeat(1:N; inner = T)
    t = repeat(1:T, N)
    s = Float64.(id .== 1)
    X = repeat(randn(rng, T), N)
    y = ifelse.(id .== 1, 0.0, randn(rng, N * T))
    r = panellp(@formula(leads(y) ~ s & X + fe(id)), (; id, t, s, X, y);
        id = :id, time = :t, horizon = 2,
        estimator = LagAugmented(ICLags(; sample = :common, pmax = 2)))
    @test r.lags.sigma2[1:2] == [0.0, 0.0]
    @test r.lags.p == 0
end

@testitem "two aggregate series with one common period are not classified as proportional" tags = [:core, :tlahr] begin
    using StableRNGs, StatsModels
    rng = StableRNG(117)
    id = repeat(1:4, 3)
    t = repeat(1:3; inner = 4)
    s = repeat([-3.0, -1.0, 1.0, 3.0], 3)
    w = repeat([-1.0, -1.0, 1.0, 1.0], 3)
    X = repeat([1.0, 2.0, NaN]; inner = 4)
    Z = repeat([NaN, 3.0, 2.0]; inner = 4)
    r = panellp(@formula(leads(y) ~ 0 + s & X + w & Z), (; id, t, s, w, X, Z, y = randn(rng, 12));
        id = :id, time = :t, horizon = 0, shock = "s & X")
    @test synthetic(r, 0).weight ≈ [20.0] rtol = 1e-12
end

@testitem "formula rank and lag rank use the retained raw span" tags = [:core, :ols, :tlahr] begin
    using LinearAlgebra, StableRNGs
    rng = StableRNG(118)
    p = PanelLocalProjections
    e = Matrix{Float64}(I, 5, 5)
    y = e * [2.0, 3.0, 4.0, randn(rng), 0.0]
    # The duplicate formula column does not consume a dimension of the added lag.
    A = e[:, [1, 1, 2, 3]]
    f = p._ols(A, y, nothing, false, false, [3], [4]; absorbed = falses(4))
    @test f.keep == Bool[1, 0, 1, 1]
    @test f.β ≈ [2.0, 3.0, 4.0]
    # Scaling the added lag's rank tolerance by its *remaining* norm retains a lag
    # almost completely spanned by the formula, even when there is only one added lag.
    B = hcat(e[:, 1:2], e[:, 1] + 1e-12 .* e[:, 3])
    f = p._ols(B, y, nothing, false, false, [2], [3]; absorbed = falses(3))
    @test f.keep == Bool[1, 1, 0]
    @test f.β ≈ [2.0, 3.0]
end

@testitem "a leading exogenous shock does not displace the endogenous shock's instrument" tags = [:core, :tlahr, :lpiv] begin
    using LinearAlgebra, StableRNGs, Statistics, StatsModels
    rng = StableRNG(119)
    N, T = 6, 14
    t = repeat(1:T; inner = N)
    id = repeat(1:N, T)
    s = repeat([-2.0, -1.0, 0.0, 0.0, 1.0, 2.0], T)
    w = repeat([1.0, -1.0, 0.0, 0.0, -1.0, 1.0], T)
    X, Z, D = (repeat(randn(rng, T); inner = N) for j in 1:3)
    D += Z
    x, z = s .* X, w .* Z
    y = 0.7x .+ 0.8z .+ randn(rng, N * T)
    d = (; id, t, s, w, y, X, Z, D)
    r = panellp(@formula(leads(y) ~ s & X + (w & D ~ w & Z) + fe(id)), d;
        id = :id, time = :t, horizon = 2, shock = ["s & X", "w & D"],
        estimator = LagAugmented(ICLags(; pmax = 1, vars = :outcome_and_shock)))
    rows = (N + 1):(N * T)
    A = hcat(x[rows], z[rows], y[rows .- N], x[rows .- N], z[rows .- N],
        [i == j for i in id[rows], j in 1:N])
    e = y[rows] - A * (A \ y[rows])
    v = [sum(s[rows][t[rows] .== k] .* e[t[rows] .== k]) / 10 for k in 2:T]
    @test r.lags.ic[2] ≈ log(mean(abs2, v)) + 6 / T rtol = 1e-10
end

@testitem "high-leverage cancellation cannot give a negative off-diagonal squared norm" tags = [:core, :tlahr] begin
    # Fixed rank-one synthetic design: with two periods the residual maker has
    # rank one. Its scaled Gram therefore has just one nonzero eigenvalue, so ν = 1.
    # Construct the SVD factors directly to avoid platform-specific SVD roundoff signs.
    u = 0.9999999962222222
    U = reshape([u, sqrt(1 - u^2)], :, 1)
    h = abs2.(vec(U))
    des = (; d = 1 .- h, h, U, V = ones(1, 1), Sr = [1.0])
    @test PanelLocalProjections._iknu(des, 1) ≈ 1.0 rtol = 3e-8
end
