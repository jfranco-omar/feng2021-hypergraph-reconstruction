#!/usr/bin/env julia
"""
    distancia_hipergrafos.jl

Distancia RWR entre hipergrafos y su evolución bajo la cadena MCMC del modelo
configuracional (Chodrow 2020), en un solo archivo y solo con la biblioteca
estándar (LinearAlgebra, Random).

# Distancia RWR
Caminata de Carletti et al.: K[i,j] = Σ_{e ∋ i,j} (|e| - 1)^σ, T = D⁻¹K (un
vértice sin vecinos recibe un lazo) y R = γ (I - (1-γ)Tᵀ)⁻¹; la columna s de R es
el PageRank personalizado r_s con semilla s. Se quita la semilla y se renormaliza:
    R̃_s(i) = r_s(i) / (1 - r_s(s))  (i ≠ s),   R̃_s(s) = 0,
    Hel_s  = ‖√R̃_s(H₁) - √R̃_s(H₂)‖ / √2,
    d(H₁, H₂) = promedio de Hel_s sobre las semillas con vecinos en ambos.
La caminata solo ve K, así que hipergrafos con la misma T quedan a distancia 0
(p. ej. {1,2,3} contra {1,2},{2,3},{1,3}).

# Cadena MCMC
Cada paso elige una hiperarista Δ al azar y otra Γ del mismo tamaño, junta sus
vértices y los reparte de nuevo al azar: los comunes se quedan en ambas y cada una
conserva su tamaño. La propuesta es simétrica, así que la cadena converge a la
distribución uniforme sobre las listas de hiperaristas con los mismos grados y
tamaños. Como un vértice solo cambia de una arista de tamaño k a otra de tamaño k,
también se conserva su grado por tamaño (y por eso nunca cambia qué semillas son
válidas).

# Uso desde la terminal (desde la raíz del repo)
    julia julia/distancia_hipergrafos.jl [modo] [clave=valor ...]
Toma el hipergrafo sin interferón (hiperarista = gen, vértice = condición).
Tres modos:
- `cadena` (por omisión): una cadena de `pasos=1000000`, con una muestra cada
  `h=1000`: H_0 (el original), H_1, ..., H_{pasos/h}. Salida `julia/salidas/mcmc`.
- `abanico`: `cadenas=200` cadenas independientes desde H_0, de `pasos=10000`
  cada una, con `muestras=19` tiempos espaciados logarítmicamente entre 10 y
  `pasos`. Los nodos son H_0 más cada (cadena, tiempo). Salida `julia/salidas/abanico`.
- `grafo`: `cadenas=100` cadenas desde H_0 de `pasos=1000`, en los tiempos
  1, 2, 5, 10, 20, 50, ... hasta `pasos`. Además guarda cada nodo como su diferencia
  contra H_0 y la distancia de incidencias entre nodos. Salida `julia/salidas/grafo`.
  Usa las mismas semillas que `abanico`: la cadena c de `grafo` es el principio de
  la cadena c de `abanico`.
Claves comunes: `gamma=0.1`, `sigma=1`, `semilla=0`,
`entrada=results/hypergraph.csv`, `salida=...`. Escribe en `salida`:
- `muestras.csv`: nodo, cadena, paso y d(H_0, nodo) calculada directamente
  (en el modo `cadena`, la cadena es 1 y el nodo 0 es H_0);
- `distancias.npy`: la matriz D[a, b] = d(nodo a, nodo b) (simétrica, diagonal 0;
  Float64 en `cadena`, Float32 en `abanico` para que pese la mitad);
- `hellinger_por_semilla.npy`: Hel_s(H_0, nodo), nodos × semillas (Float64);
- `vertices.csv`: semilla (columna de la matriz anterior), condición y grado;
- `parametros.json`: parámetros, tiempos y comprobaciones.
Solo en `grafo`:
- `diferencias.npy` y `diferencias_inicio.npy`: cada nodo como su diferencia contra
  H_0. Los códigos del nodo a (base 0) están en `diferencias[inicio[a]:inicio[a+1]]`;
  cada código es ±((g - 1) * n + v) con g = renglón de `genes.csv`, v = renglón de
  `vertices.csv` (ambos base 1) y signo + si la incidencia se añadió, - si se quitó.
  Con H_0 y estos dos archivos se reconstruye cada nodo (Int32);
- `genes.csv`: hiperarista (gen) de cada g;
- `distancia_incidencias.npy`: |X_a Δ X_b|, el número de incidencias gen-condición
  en que difieren los nodos a y b (Int32; X_a = incidencias cambiadas de a).

# Uso desde Julia
    include("julia/distancia_hipergrafos.jl")
    distancia_rwr([[1,2,3],[3,4]], [[1,2],[2,3],[3,4]]; γ=0.1)
"""

using LinearAlgebra, Random, Printf

# ── Caminata y distancia ─────────────────────────────────────────────────────

"Matriz de pesos K (densa, n × n) de la caminata de Carletti et al."
function matriz_pesos(aristas, n; σ=1)
    K = zeros(n, n)
    for e in aristas
        w = float(length(e) - 1)^σ
        for a in e, b in e
            a == b || (K[a, b] += w)
        end
    end
    return K
end

"T = D⁻¹K; un vértice sin vecinos recibe un lazo."
function matriz_transicion(K)
    T = copy(K)
    for i in axes(T, 1)
        s = sum(@view T[i, :])
        s > 0 ? (T[i, :] ./= s) : (T[i, i] = 1.0)
    end
    return T
end

"PageRank personalizado desde todas las semillas: columna s de R = γ (I - (1-γ)Tᵀ)⁻¹."
function matriz_pagerank(T; γ)
    0 < γ ≤ 1 || throw(ArgumentError("γ debe estar en (0, 1], se recibió $γ"))
    return γ * inv(I - (1 - γ) * permutedims(T))
end

"""
√R̃ para cada semilla (columna s) y `valida[s] = false` si s no tiene vecinos
(ahí r_s = e_s y R̃_s no está definida; su columna queda en 0).
"""
function raiz_sin_semilla(R; tol=1e-9)
    S = copy(R)
    valida = falses(size(R, 1))
    for s in axes(R, 2)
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

"√R̃ y semillas válidas de un hipergrafo con vértices 1:n."
huella(aristas, n; γ, σ=1) = raiz_sin_semilla(matriz_pagerank(matriz_transicion(matriz_pesos(aristas, n; σ)); γ))

"Distancia entre dos huellas (S, válidas); NaN si no hay semillas válidas en común."
function distancia(S1, v1, S2, v2)
    ambas = findall(v1 .& v2)
    isempty(ambas) && return NaN
    return sum(norm(@view(S1[:, s]) .- @view(S2[:, s])) for s in ambas) / (sqrt(2) * length(ambas))
end

"""
    distancia_rwr(H1, H2; γ, σ=1) -> d

Distancia RWR entre dos hipergrafos dados como colecciones de hiperaristas con
etiquetas cualesquiera (Int, String, ...). Ambos se reetiquetan con la unión de sus
vértices: un vértice que solo aparece en uno queda sin vecinos en el otro y se
excluye como semilla.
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
    return distancia(huella(reetiquetar(H1), n; γ, σ)..., huella(reetiquetar(H2), n; γ, σ)...)
end

# ── Cadena MCMC ──────────────────────────────────────────────────────────────

"Índices de las hiperaristas agrupados por tamaño."
function por_tamano(aristas)
    clases = Dict{Int,Vector{Int}}()
    for (i, e) in enumerate(aristas)
        push!(get!(clases, length(e), Int[]), i)
    end
    return clases
end

"""
Un paso de la cadena. `marca` (longitud n, en ceros) y `resto` son espacio de
trabajo. Devuelve `true` si el hipergrafo cambió.
"""
function paso!(aristas, clases, marca, resto, rng)
    i = rand(rng, eachindex(aristas))
    clase = clases[length(aristas[i])]
    length(clase) < 2 && return false
    j = clase[rand(rng, 1:length(clase)-1)]  # uniforme en la clase sin i
    j == i && (j = clase[end])
    Δ, Γ = aristas[i], aristas[j]
    for v in Δ; marca[v] += 1; end
    for v in Γ; marca[v] += 1; end
    empty!(resto)
    for v in Δ; marca[v] == 1 && push!(resto, v); end
    for v in Γ; marca[v] == 1 && push!(resto, v); end
    nΔ = length(resto) ÷ 2                   # mismo tamaño: la mitad para cada una
    cambio = false
    if !isempty(resto)
        shuffle!(rng, resto)
        comunes = [v for v in Δ if marca[v] == 2]
        nuevaΔ = sort!(vcat(comunes, @view resto[1:nΔ]))
        cambio = nuevaΔ != Δ
        aristas[i] = nuevaΔ
        aristas[j] = sort!(vcat(comunes, @view resto[nΔ+1:end]))
    end
    for v in Δ; marca[v] = 0; end
    for v in Γ; marca[v] = 0; end
    return cambio
end


"""
    recorrer!(A, validas, columnas, H, tiempos; γ, σ=1, rng) -> cambios

Corre la cadena sobre `H` (lo modifica) y, al llegar a cada paso de `tiempos`
(creciente, puede incluir 0), guarda en la columna `columnas[k]` la huella:
`A[:, columna, s]` es √R̃_s y `validas[columna, s]` dice si s es válida.
Si se da `al_muestrear(columna, H)`, se llama en cada muestra.
"""
function recorrer!(A, validas, columnas, H, tiempos; γ, σ=1, rng, al_muestrear=nothing)
    n = size(A, 1)
    clases = por_tamano(H)
    marca, resto = zeros(Int, n), Int[]
    cambios, hecho = 0, 0
    for (k, t) in enumerate(tiempos)
        for _ in hecho+1:t
            cambios += paso!(H, clases, marca, resto, rng)
        end
        hecho = t
        S, v = huella(H, n; γ, σ)
        for s in 1:n
            A[:, columnas[k], s] = @view S[:, s]
        end
        validas[columnas[k], :] = v
        al_muestrear === nothing || al_muestrear(columnas[k], H)
    end
    return cambios
end

"""
Matriz de distancias entre todas las muestras. Usa Hel² = 1 - BC: por cada semilla,
un solo producto AᵀA da el coeficiente de Bhattacharyya de todos los pares.
"""
function matriz_distancias(A, validas)
    n, m, _ = size(A)
    D, C = zeros(m, m), zeros(m, m)
    G = zeros(m, m)
    for s in 1:n
        v = float.(validas[:, s])
        any(!iszero, v) || continue
        As = @view A[:, :, s]
        mul!(G, transpose(As), As)
        @. D += sqrt(max(0.0, 1.0 - G)) * v * v'
        @. C += v * v'
    end
    D ./= C                                  # NaN donde no hay semillas en común
    D[diagind(D)] .= 0
    return D
end

# ── Diferencias contra H_0 ───────────────────────────────────────────────────

"""
Incidencias en que `H` difiere de `H0`, como códigos `(g - 1) * n + v` ordenados
(con signo: +1 si `H` tiene la incidencia y `H0` no, -1 al revés).
"""
function diferencia(H0, H, n)
    codigos, signos = Int[], Int8[]
    for g in eachindex(H0)
        H[g] == H0[g] && continue
        for v in setdiff(H[g], H0[g]); push!(codigos, (g - 1) * n + v); push!(signos, 1); end
        for v in setdiff(H0[g], H[g]); push!(codigos, (g - 1) * n + v); push!(signos, -1); end
    end
    orden = sortperm(codigos)
    return codigos[orden], signos[orden]
end

"Aplica una diferencia a `H0` y devuelve el hipergrafo resultante."
function aplicar(H0, codigos, signos, n)
    H = deepcopy(H0)
    for (c, s) in zip(codigos, signos)
        g, v = divrem(c - 1, n) .+ 1
        s > 0 ? push!(H[g], v) : filter!(!=(v), H[g])
    end
    foreach(sort!, H)
    return H
end

"|X_a Δ X_b| para vectores ordenados sin repetidos."
function tam_diferencia_simetrica(a, b)
    i, j, comunes = 1, 1, 0
    while i ≤ length(a) && j ≤ length(b)
        if a[i] == b[j]
            comunes += 1; i += 1; j += 1
        elseif a[i] < b[j]
            i += 1
        else
            j += 1
        end
    end
    return length(a) + length(b) - 2comunes
end

"Distancia de incidencias entre todos los nodos, a partir de sus diferencias contra H_0."
function distancia_incidencias(X)
    m = length(X)
    M = zeros(Int32, m, m)
    for a in 1:m, b in a+1:m
        M[a, b] = M[b, a] = tam_diferencia_simetrica(X[a], X[b])
    end
    return M
end

# ── Lectura y escritura ──────────────────────────────────────────────────────

"Lee `gene,condition`: cada gen es una hiperarista y cada condición un vértice."
function leer_incidencias(ruta)
    pares = [split(l, ',') for l in Iterators.drop(eachline(ruta), 1) if !isempty(l)]
    vertices = sort!(unique(String(p[2]) for p in pares))
    indice = Dict(v => i for (i, v) in enumerate(vertices))
    genes = Dict{String,Vector{Int}}()
    for p in pares
        push!(get!(genes, String(p[1]), Int[]), indice[p[2]])
    end
    nombres = sort!(collect(keys(genes)))
    return [sort!(unique(genes[g])) for g in nombres], vertices, nombres
end

"Escribe una matriz Float32, Float64 o Int32 en formato .npy (lo lee numpy.load)."
function escribir_npy(ruta, M::Matrix{T}) where {T<:Union{Float32,Float64,Int32}}
    tipo = T == Float32 ? "<f4" : T == Int32 ? "<i4" : "<f8"
    cabecera = "{'descr': '$tipo', 'fortran_order': True, 'shape': ($(size(M, 1)), $(size(M, 2))), }"
    relleno = 64 - (10 + length(cabecera) + 1) % 64
    cabecera *= " "^relleno * "\n"
    open(ruta, "w") do io
        write(io, UInt8[0x93], "NUMPY", UInt8[1, 0], htol(UInt16(length(cabecera))), cabecera)
        write(io, htol.(vec(M)))
    end
end

json(x::AbstractString) = "\"$x\""
json(x::AbstractVector) = "[" * join(json.(x), ", ") * "]"
json(x) = string(x)

# ── Programa principal ───────────────────────────────────────────────────────

function main(args)
    modo = !isempty(args) && !occursin('=', args[1]) ? args[1] : "cadena"
    modo in ("cadena", "abanico", "grafo") || throw(ArgumentError("modo desconocido: $modo"))
    op = Dict(String(k) => String(v) for (k, v) in (split(a, '='; limit=2) for a in args if occursin('=', a)))
    leer(clave, defecto) = (v = pop!(op, clave, nothing); v === nothing ? defecto : parse(typeof(defecto), v))
    abanico = modo in ("abanico", "grafo")    # varias cadenas desde H_0
    grafo = modo == "grafo"
    pasos   = leer("pasos", grafo ? 1000 : abanico ? 10_000 : 1_000_000)
    γ       = leer("gamma", 0.1)
    σ       = leer("sigma", 1.0)
    semilla = leer("semilla", 0)
    if grafo
        R = leer("cadenas", 100)
        tiempos = sort!(unique([filter(≤(pasos), [d * 10^e for e in 0:9 for d in (1, 2, 5)]); pasos]))
    elseif abanico
        R = leer("cadenas", 200)
        nt = leer("muestras", 19)
        tiempos = unique(round.(Int, exp10.(range(1, log10(pasos), length=nt))))
    else
        R = 1
        h = leer("h", 1000)
        pasos % h == 0 || throw(ArgumentError("pasos debe ser múltiplo de h"))
        tiempos = collect(h:h:pasos)
    end
    entrada = pop!(op, "entrada", "results/hypergraph.csv")
    salida  = pop!(op, "salida", joinpath(@__DIR__, "salidas", grafo ? "grafo" : abanico ? "abanico" : "mcmc"))
    isempty(op) || throw(ArgumentError("claves desconocidas: $(join(keys(op), ", "))"))

    aristas, vertices, genes = leer_incidencias(entrada)
    n = length(vertices)
    T = length(tiempos)
    m = 1 + R * T                            # nodo 1 = H_0; luego cadena por cadena
    println("$entrada: $(length(aristas)) hiperaristas, $n vértices, $(sum(length, aristas)) incidencias")
    println("modo $modo: $R cadena(s) de $pasos pasos, $T muestras por cadena, $m nodos, γ = $γ, σ = $σ, semilla $semilla")

    A = zeros(n, m, n)
    validas = falses(m, n)
    cadena_de = [0; repeat(1:R; inner=T)]
    paso_de = [0; repeat(tiempos; outer=R)]
    finales = Vector{Vector{Vector{Int}}}(undef, R)
    X = [Int[] for _ in 1:m]                 # incidencias cambiadas de cada nodo (solo `grafo`)
    signos = [Int8[] for _ in 1:m]
    guardar = grafo ? ((a, H) -> ((X[a], signos[a]) = diferencia(aristas, H, n))) : nothing
    cambios = 0
    t_cadena = @elapsed begin
        recorrer!(A, validas, [1], deepcopy(aristas), [0]; γ, σ, rng=Xoshiro(semilla))
        for c in 1:R
            H = deepcopy(aristas)
            rng = abanico ? Xoshiro(UInt64[semilla, c]) : Xoshiro(semilla)
            cambios += recorrer!(A, validas, 1 .+ (c-1)*T .+ (1:T), H, tiempos; γ, σ, rng, al_muestrear=guardar)
            finales[c] = H
            c % 20 == 0 && println("  cadena $c / $R")
        end
    end
    t_dist = @elapsed D = matriz_distancias(A, validas)
    # Hellinger por semilla contra H_0 (NaN si la semilla no es válida en ambos)
    hel = [validas[1, s] && validas[a, s] ? norm(@view(A[:, 1, s]) .- @view(A[:, a, s])) / sqrt(2) : NaN
           for a in 1:m, s in 1:n]
    curva = [distancia(A[:, 1, :], validas[1, :], A[:, a, :], validas[a, :]) for a in 1:m]

    # Comprobaciones
    grados(H) = [count(e -> v in e, H) for v in 1:n]
    for H in finales
        @assert sort(length.(H)) == sort(length.(aristas)) "cambió la secuencia de tamaños"
        @assert grados(H) == grados(aristas) "cambió la secuencia de grados"
    end
    error_bc = maximum(abs.(D[1, :] .- curva))
    d_final = distancia_rwr(aristas, finales[end]; γ, σ)   # desde cero, sin reutilizar nada
    @assert isapprox(d_final, curva[end]; atol=1e-12)
    @assert all(validas .== validas[1:1, :]) "cambió el conjunto de semillas válidas"
    if grafo
        Dinc = distancia_incidencias(X)
        @assert aplicar(aristas, X[end], signos[end], n) == finales[end] "la diferencia no reconstruye el nodo"
        @assert Dinc[1, :] == length.(X)
        D[Dinc .== 0] .= 0                   # hipergrafos idénticos: quita el ruido de BC (~1e-9)
    end

    mkpath(salida)
    open(joinpath(salida, "muestras.csv"), "w") do io
        println(io, "nodo,cadena,paso,distancia_al_original")
        for a in 1:m
            println(io, a - 1, ",", cadena_de[a], ",", paso_de[a], ",", repr(curva[a]))
        end
    end
    escribir_npy(joinpath(salida, "distancias.npy"), abanico && !grafo ? Float32.(D) : D)
    if grafo
        escribir_npy(joinpath(salida, "distancia_incidencias.npy"), Dinc)
        codigos = Int32.(reduce(vcat, [X[a] .* signos[a] for a in 1:m]))
        inicio = Int32.(cumsum([0; length.(X)]))
        escribir_npy(joinpath(salida, "diferencias.npy"), reshape(codigos, :, 1))
        escribir_npy(joinpath(salida, "diferencias_inicio.npy"), reshape(inicio, :, 1))
        open(joinpath(salida, "genes.csv"), "w") do io
            println(io, "g,gen")
            foreach(((g, nombre),) -> println(io, g, ",", nombre), enumerate(genes))
        end
    end
    escribir_npy(joinpath(salida, "hellinger_por_semilla.npy"), hel)
    open(joinpath(salida, "vertices.csv"), "w") do io
        println(io, "semilla,condicion,grado")
        for v in 1:n
            println(io, v - 1, ",", vertices[v], ",", count(e -> v in e, aristas))
        end
    end
    campos = [
        "modo" => json(modo), "entrada" => json(entrada), "hiperaristas" => length(aristas),
        "vertices" => n, "incidencias" => sum(length, aristas), "cadenas" => R, "pasos" => pasos,
        "tiempos" => json(tiempos), "nodos" => m, "gamma" => γ, "sigma" => σ, "semilla" => semilla,
        "semillas_validas" => count(validas[1, :]), "pasos_con_cambio" => cambios,
        "error_max_bhattacharyya_vs_directo" => error_bc,
        "incidencias_cambiadas_max" => maximum(length, X),
        "segundos_cadenas" => round(t_cadena; digits=2), "segundos_distancias" => round(t_dist; digits=2),
        "julia" => json(string(VERSION)),
    ]
    open(joinpath(salida, "parametros.json"), "w") do io
        println(io, "{\n", join(["  \"$k\": $v" for (k, v) in campos], ",\n"), "\n}")
    end
    @printf("pasos con cambio: %d de %d (%.1f %%)\n", cambios, R * pasos, 100cambios / (R * pasos))
    @printf("semillas válidas: %d de %d\n", count(validas[1, :]), n)
    @printf("d(H_0, último nodo) = %.6f; máx. |D[0,:] - directo| = %.1e\n", curva[end], error_bc)
    @printf("tiempos: cadenas %.1f s, matriz %d × %d %.1f s\n", t_cadena, m, m, t_dist)
    println("escrito en $salida")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS)
end
