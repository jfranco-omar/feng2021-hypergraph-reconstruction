#!/usr/bin/env julia
"""
    distancia_hipergrafos.jl

Distancia RWR entre dos hipergrafos (sección "RWR distance between hypergraphs"
de HRWR/PageRankFromPython.ipynb), en un solo archivo y sin dependencias
externas (solo LinearAlgebra y SparseArrays de la biblioteca estándar).

Para cada semilla s se calcula la distribución estacionaria r de la caminata
con reinicio en s, se quita la semilla y se renormaliza:
    R̃(i) = r(i) / (1 - r(s))  (i ≠ s),   R̃(s) = 0.
Luego
    H_s = ‖√R̃₁ - √R̃₂‖ / √2          (distancia de Hellinger)
    d(H₁, H₂) = promedio de H_s sobre las semillas s ∈ V'
donde V' excluye las semillas sin vecinos en alguno de los dos hipergrafos.

La caminata es la de Carletti et al.: T = D⁻¹K con
K[i,j] = Σ_{E ∋ i,j} (|E| - 1)^σ, y R = γ (I - (1-γ)Tᵀ)⁻¹ (columna s = semilla s).

Ojo: la caminata solo ve la proyección K, así que hipergrafos distintos con
la misma T (p. ej. {1,2,3} contra {1,2},{2,3},{1,3}) quedan a distancia 0.

# Uso desde la terminal
    julia distancia_hipergrafos.jl H1.txt H2.txt [γ] [σ]
Cada archivo tiene una hiperarista por línea, con los vértices separados por
espacios o comas (se ignoran líneas vacías y las que empiezan con #).
Valores por omisión: γ = 0.1, σ = 1.

# Uso desde Julia
    include("distancia_hipergrafos.jl")
    d = distancia_rwr([[1,2,3],[3,4]], [[1,2],[2,3],[3,4]]; γ=0.1)
"""

using LinearAlgebra, SparseArrays

"Matriz de transición T = D⁻¹K. Un vértice sin vecinos recibe un lazo."
function matriz_transicion(aristas::Vector{Vector{Int}}, n; σ=1)
    filas, cols, pesos = Int[], Int[], Float64[]
    for e in aristas
        w = float(length(e) - 1)^σ
        for a in e, b in e
            a == b && continue
            push!(filas, a); push!(cols, b); push!(pesos, w)
        end
    end
    K = sparse(filas, cols, pesos, n, n)   # las entradas repetidas se suman
    grado = vec(sum(K; dims=2))
    for v in findall(iszero, grado)
        K[v, v] = grado[v] = 1.0
    end
    return Diagonal(1 ./ grado) * K
end

"PageRank personalizado desde todas las semillas: columna s de R = γ (I - (1-γ)Tᵀ)⁻¹."
function matriz_pagerank(aristas, n; γ, σ=1)
    0 < γ ≤ 1 || throw(ArgumentError("γ debe estar en (0, 1], se recibió $γ"))
    T = matriz_transicion(aristas, n; σ)
    return γ * inv(I - (1 - γ) * Matrix(permutedims(T)))
end

"""
√R̃ para cada semilla (columna s), y `valida[s] = false` si s no tiene vecinos
(ahí r = e_s y R̃ no está definida).
"""
function raiz_sin_semilla(R; tol=1e-9)
    n = size(R, 1)
    S = copy(R)
    valida = falses(n)
    for s in 1:n
        rs = R[s, s]
        if 1 - rs > tol
            valida[s] = true
            S[s, s] = 0
            S[:, s] ./= (1 - rs)
        else
            S[:, s] .= 0
        end
    end
    clamp!(S, 0, Inf)                      # el redondeo puede dejar negativos diminutos
    return sqrt.(S), valida
end

"""
    distancia_rwr(H1, H2; γ, σ=1) -> d

Distancia RWR entre dos hipergrafos. Cada hipergrafo es una colección de
hiperaristas y cada hiperarista una colección de etiquetas de vértice
(Int, String, ...). Ambos se reetiquetan con la unión de sus vértices, así que
un vértice que solo aparece en uno queda sin vecinos en el otro y se excluye
como semilla. Devuelve NaN si no hay ninguna semilla válida en común.
"""
function distancia_rwr(H1, H2; γ, σ=1)
    etiquetas = sort!(unique(Iterators.flatten(Iterators.flatten((H1, H2)))))
    indice = Dict(v => i for (i, v) in enumerate(etiquetas))
    n = length(etiquetas)
    function reetiquetar(H)
        A = [sort!(unique([indice[v] for v in e])) for e in H]
        any(isempty, A) && throw(ArgumentError("hay una hiperarista vacía"))
        return A
    end
    S1, v1 = raiz_sin_semilla(matriz_pagerank(reetiquetar(H1), n; γ, σ))
    S2, v2 = raiz_sin_semilla(matriz_pagerank(reetiquetar(H2), n; γ, σ))
    ambas = v1 .& v2
    any(ambas) || return NaN
    hellinger = [norm(S1[:, s] - S2[:, s]) / sqrt(2) for s in 1:n if ambas[s]]
    return sum(hellinger) / length(hellinger)
end

"Lee un hipergrafo: una hiperarista por línea, vértices separados por espacios o comas."
function leer_hipergrafo(ruta)
    aristas = Vector{Vector{String}}()
    for linea in eachline(ruta)
        l = strip(linea)
        (isempty(l) || startswith(l, "#")) && continue
        push!(aristas, String.(split(l, r"[\s,]+"; keepempty=false)))
    end
    # si todas las etiquetas son enteros, se usan como enteros
    if all(v -> tryparse(Int, v) !== nothing, Iterators.flatten(aristas))
        return [parse.(Int, e) for e in aristas]
    end
    return aristas
end

if abspath(PROGRAM_FILE) == @__FILE__
    if !(2 ≤ length(ARGS) ≤ 4)
        println(stderr, "uso: julia distancia_hipergrafos.jl H1.txt H2.txt [γ=0.1] [σ=1]")
        exit(1)
    end
    γ = length(ARGS) ≥ 3 ? parse(Float64, ARGS[3]) : 0.1
    σ = length(ARGS) ≥ 4 ? parse(Float64, ARGS[4]) : 1
    d = distancia_rwr(leer_hipergrafo(ARGS[1]), leer_hipergrafo(ARGS[2]); γ, σ)
    println(d)
end
