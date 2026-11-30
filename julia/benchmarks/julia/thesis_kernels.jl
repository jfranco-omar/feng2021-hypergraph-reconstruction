# Same kernels as thesis_kernels.py, in Julia.
t_using = @elapsed using CSV, DataFrames, SparseArrays, Random, LinearAlgebra
H = CSV.read(ARGS[1], DataFrame)
genes = sort(unique(H.gene)); conds = sort(unique(H.condition))
gi = Dict(g => i for (i, g) in enumerate(genes)); ci = Dict(c => j for (j, c) in enumerate(conds))
eg = [gi[g] for g in H.gene]; ec = [ci[c] for c in H.condition]
G, C, E = length(genes), length(conds), length(eg)
const SWAPS = 2_000_000

function swaps!(eg, ec, G, C, n, rng)
    M = falses(G, C)
    for k in eachindex(eg); M[eg[k], ec[k]] = true; end
    c = copy(ec); E = length(eg); acc = 0
    for _ in 1:n
        i, j = rand(rng, 1:E), rand(rng, 1:E)
        g1, c1, g2, c2 = eg[i], c[i], eg[j], c[j]
        (g1 == g2 || c1 == c2 || M[g1, c2] || M[g2, c1]) && continue
        M[g1, c1] = false; M[g2, c2] = false; M[g1, c2] = true; M[g2, c1] = true
        c[i], c[j] = c2, c1
        acc += 1
    end
    acc
end

t1 = @elapsed swaps!(eg, ec, G, C, 10, Xoshiro(1))
t2 = @elapsed(acc = swaps!(eg, ec, G, C, SWAPS, Xoshiro(1)))
println("(a) Julia (first call incl. JIT $(round(t1, digits=2)) s)  $(round(t2, digits=3)) s   accepted $acc")

# (b) RWR with edge-dependent vertex weights, factorized
rng = Xoshiro(0)
w = exp.(randn(rng, E))
R = sparse(ec, eg, w, C, G)
Wt = sparse(eg, ec, ones(E), G, C)
P_gc = Diagonal(1 ./ vec(sum(Wt, dims=2))) * Wt
P_cg = Diagonal(1 ./ vec(sum(R, dims=2))) * R
A1, A2 = sparse(P_gc'), sparse(P_cg')
seeds = zeros(G, 200); for (k, s) in enumerate(randperm(rng, G)[1:200]); seeds[s, k] = 1; end
function rwr(A1, A2, seeds, iters)
    p = copy(seeds)
    for _ in 1:iters
        p = 0.85 .* (A2 * (A1 * p)) .+ 0.15 .* seeds
    end
    p
end
rwr(A1, A2, seeds, 1)                       # compile
tr = @elapsed(p = rwr(A1, A2, seeds, 100))
println("(b) RWR Julia: 200 seeds x 100 iters  $(round(tr, digits=3)) s   col-sum check $(round(sum(p) / 200, digits=6))")
# Idiomatic layout: walkers as rows (200 x G), dense * sparse-CSC from the right, preallocated buffers.
function rwr_t(Pgc, Pcg, sT, iters)
    pT = copy(sT); tmp = zeros(size(sT, 1), size(Pgc, 2)); nxt = similar(pT)
    for _ in 1:iters
        mul!(tmp, pT, Pgc)                  # 200 x C
        mul!(nxt, tmp, Pcg)                 # 200 x G
        @. pT = 0.85 * nxt + 0.15 * sT
    end
    pT
end
sT = permutedims(seeds)
rwr_t(P_gc, P_cg, sT, 1)
tr2 = @elapsed(pT = rwr_t(P_gc, P_cg, sT, 100))
println("(b') RWR Julia, transposed layout     $(round(tr2, digits=3)) s   same result: $(isapprox(pT', p))")
println("    `using` took $(round(t_using, digits=2)) s; threads = $(Threads.nthreads())")
