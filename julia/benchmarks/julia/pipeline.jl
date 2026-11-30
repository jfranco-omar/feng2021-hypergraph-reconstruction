# Same stages as profile_pipeline.py (GEO proxy), in Julia: JuMP + HiGHS (same solver as scipy).
# Run twice in one process: pass 1 = cold (includes JIT compilation), pass 2 = warm.
const T0 = time()
t_using = @elapsed begin
    using CSV, DataFrames, CodecZlib, XLSX, JuMP, HiGHS, SparseArrays, LinearAlgebra, Statistics
end
println(rpad("using CSV DataFrames XLSX JuMP HiGHS ...", 45), round(t_using, digits=2), " s")

const REPO = ARGS[1]
const DATA = joinpath(REPO, "data")

function read_sheets()
    xf = XLSX.readxlsx(joinpath(DATA, "paper", "additional_file_1.xlsx"))
    out = Dict{String,Dict{String,Any}}()
    for name in XLSX.sheetnames(xf)
        tbl = xf[name][:]
        d = Dict{String,Any}()
        for i in axes(tbl, 1)
            g = uppercase(string(tbl[i, 1]))
            haskey(d, g) || (d[g] = tbl[i, 2])
        end
        out[name] = d
    end
    out
end

function read_geo(name)
    f = CSV.File(transcode(GzipDecompressor, read(joinpath(DATA, "geo", name))))
    df = DataFrame(f)
    genes = String.(df.gene)
    conds = names(df)[2:end]
    M = Matrix{Float64}(coalesce.(Matrix(df[:, 2:end]), NaN))
    genes, conds, M
end

function margins(fc, p)
    m = similar(fc)
    for j in axes(fc, 2)
        col = filter(!isnan, @view fc[:, j])
        μ, σ = mean(col), std(col)
        for i in axes(fc, 1)
            f, q = fc[i, j], p[i, j]
            m[i, j] = (isnan(f) || isnan(q)) ? -Inf : min(abs((f - μ) / σ) / 2, log(max(q, 1e-300)) / log(0.05))
        end
    end
    m
end

function select_vertices(m, conds, k_all; nv=179)
    Bf = m .>= 1
    keep = [j for j in axes(Bf, 2) if any(@view Bf[:, j])]
    rows = [i for i in axes(Bf, 1) if any(@view Bf[i, keep]) || k_all[i] > 0]
    B = sparse(Float64.(Bf[rows, keep]))
    k = Float64.(k_all[rows])
    G, n = size(B)
    cn = conds[keep]
    groups = Dict{String,Vector{Int}}()
    for (j, c) in enumerate(cn)
        startswith(c, "IM103@") && push!(get!(groups, replace(c, r"@GSE\d+" => ""), Int[]), j)
    end
    model = Model(HiGHS.Optimizer); set_silent(model); set_time_limit_sec(model, 300.0)
    @variable(model, x[1:n], Bin)
    @variable(model, u[1:G] >= 0)
    @variable(model, w[1:G] >= 0)
    @constraint(model, B * x .- u .+ w .== k)
    @constraint(model, sum(x) == nv)
    for g in values(groups)
        length(g) > 1 && @constraint(model, sum(x[g]) <= 1)
    end
    @objective(model, Min, sum(u) + sum(w))
    optimize!(model)
    xs = value.(x) .> 0.5
    keep[xs], Int(round(sum(abs.(B * xs .- k))))
end

function exact_sizes(m, k; lam=0.25, J=60, maxdeg=566)
    G, n = size(m)
    x0 = m .>= 1
    D0 = vec(sum(x0, dims=1))
    tgt = min.(D0, maxdeg)
    fixed = (argmin(D0), argmax(D0))
    cells = findall(isfinite, m)
    N = length(cells)
    model = Model(HiGHS.Optimizer); set_silent(model)
    @variable(model, 0 <= y[1:N] <= 1)
    @variable(model, 0 <= ex[1:n, 1:J] <= 1)
    @variable(model, 0 <= de[1:n, 1:J] <= 1)
    for v in 1:n
        free = max(0, min(J, maxdeg - tgt[v]))
        for j in free+1:J; set_upper_bound(ex[v, j], 0); end
        if v in fixed
            for j in 1:J; set_upper_bound(ex[v, j], 0); set_upper_bound(de[v, j], 0); end
        end
    end
    cost = [(x0[c] ? -1.0 : 1.0) * (1 + abs(m[c] - 1)) for c in cells]
    @objective(model, Min, sum(cost[i] * y[i] for i in 1:N) + lam * sum(j * (ex[v, j] + de[v, j]) for v in 1:n, j in 1:J))
    byrow = [Int[] for _ in 1:G]; bycol = [Int[] for _ in 1:n]
    for (i, c) in enumerate(cells); push!(byrow[c[1]], i); push!(bycol[c[2]], i); end
    for g in 1:G; @constraint(model, sum(y[byrow[g]]) == k[g]); end
    for v in 1:n; @constraint(model, sum(y[bycol[v]]) - sum(ex[v, :]) + sum(de[v, :]) == tgt[v]); end
    optimize!(model)
    st = termination_status(model)
    Y = x0
    if st == MOI.OPTIMAL
        Y = falses(G, n); yv = value.(y)
        for (i, c) in enumerate(cells); Y[c] = yv[i] > 0.5; end
    end
    Y, st
end

function numbers(Y)
    A = Float32.(Y)
    I = A * A'
    I[diagind(I)] .= 0
    (pairs=count(>(0), I) / 2 / 1e6, max50=mean(vec(maximum(I, dims=2)) .>= 50))
end

function pipeline(pass)
    println("--- pass $pass")
    lap(name, f) = (t = @elapsed(r = f()); println(rpad("  " * name, 45), round(t, digits=2), " s"); r)
    sh = lap("Excel: 7 sheets (XLSX.jl)", read_sheets)
    genes, conds, fc = lap("GEO tables: 2 x csv.gz (CSV.jl)", () -> read_geo("log2fc.csv.gz"))
    _, _, p = read_geo("padj.csv.gz")
    m = lap("margins", () -> margins(fc, p))
    hs = sh["Hyperedge size"]
    k_all = [Int(get(hs, g, 0)) for g in genes]
    V, L1 = lap("MILP: choose 179 vertices (JuMP+HiGHS)", () -> select_vertices(m, conds, k_all))
    println("    L1 at thresholds = $L1")
    gi = findall(>(0), k_all)
    Y, st = lap("flow LP: exact sizes (JuMP+HiGHS)", () -> exact_sizes(m[gi, V], k_all[gi]))
    println("    status = $st")
    r = lap("verify: A*A' at thresholds (9.7k genes)", () -> numbers(m[:, V] .>= 1))
    println("    ", r)
end

pipeline(1)
pipeline(2)
println(rpad("TOTAL wall (process)", 45), round(time() - T0, digits=2), " s")
