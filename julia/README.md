# ¿Reescribir el repo en Julia? Pruebas ligeras y revisión

Investigación del 2026-11-30. Nada de lo que hay en esta carpeta modifica `data/`, `results/`
ni `src/`. Los scripts solo leen el repo.

## Veredicto

**No reescribir este repo en Julia.** El tiempo se va en un LP genérico (57 %) y en leer CSV de
texto (19 %). Ambos se arreglan en Python con cambios pequeños:

| Arreglo, sin cambiar de lenguaje | Antes | Después | ¿Mismo resultado? |
|---|---|---|---|
| Paso 4 como **flujo de costo mínimo** (OR-tools) en vez de LP genérico | 14.66 s | **1.15 s** (13×) | **Sí: 0 de 62,993 incidencias distintas, mismo objetivo** |
| Tablas GEO en **Parquet** en vez de csv.gz con `round_trip` | 2.47 s/tabla | **0.10 s** (25×) | **Sí: idénticas bit a bit** |

Con ambos, el pipeline sustituto bajaría de ~26 s a **~8 s**. Es una estimación sumando las
etapas, no una corrida completa.

La traducción fiel a Julia (JuMP + HiGHS) fue **más lenta**: el LP tardó 29 s contra 14.7 s y usó
3.0 GB de RAM contra 2.0 GB. Además, instalar el entorno costó 3 min 22 s de precompilación.

**Julia sí ayuda en el cómputo posterior de la tesis**, si se escribe de forma idiomática.
- MCMC de intercambios (modelo nulo): ~61× más rápido que Python puro, pero solo ~1.9× más
  rápido que numba.
- Caminata aleatoria con reinicio: 2.5× más rápido que scipy. La traducción literal fue 2× *más
  lenta* que scipy.

La decisión de lenguaje conviene tomarla para el **código de análisis de la tesis** (modelos
nulos, caminatas), no para esta reconstrucción.

## Qué hace el repo

El artículo de Feng et al. (2021) publica el tamaño de cada hiperarista (gen), pero no qué
179 condiciones son los vértices ni las incidencias. El repo las reconstruye en cuatro pasos:
1. **Candidatos** (`src/candidates.py`): comparaciones de PNNL DataHub, más condiciones GEO
   propias donde PNNL no tiene equivalente.
2. **Vértices** (`src/vertices.py`): un MILP elige 179 condiciones que minimizan la L1 contra
   los tamaños del Excel.
3. **Tamaños exactos** (`src/exact_sizes.py`): un LP de flujo cambia el mínimo de incidencias
   (3,037) para igualar cada tamaño.
4. **Verificación** (`src/verify.py`): compara con todo número publicado comprobable.

Según `../propuesta_tesis.tex`, el hipergrafo alimentará caminatas aleatorias con pesos
dependientes de hiperarista (Chitra & Raphael 2019) y modelos configuracionales nulos (Chodrow
2020).

## Cómo se midió

- **Máquina:** Fedora 43, 8 núcleos, 11 GB RAM (~3 GB libres).
- **Python:** 3.14.10 con numpy 2.3.5, pandas 2.3.3, scipy 1.16.2, numba 0.68.1, OR-tools 9.15 y
  pyarrow 20.0.
- **Julia:** 1.13.3 con JuMP 1.32.1, HiGHS.jl 1.27.0 (HiGHS_jll 1.16.0), CSV 1.3.0 y XLSX 0.13.4.
  Las versiones exactas están en `benchmarks/julia/Manifest.toml`.
- **Sin zips de DataHub** (0.9 GB, no descargados). Para el pipeline uso un **sustituto**: solo
  las 382 condiciones GEO de `data/geo/` (335 con genes), los mismos 9,760 genes y los mismos
  tamaños del Excel. El MILP y el LP tienen la misma forma y tamaño que los reales, pero **no son
  los datos reales**.
- Los kernels de la tesis usan el **`results/hypergraph.csv` real**.
- Cada número es **una sola corrida**, sin repeticiones ni intervalos.

## Resultados

### 1. Pipeline del repo: Python vs Julia (sustituto GEO, máquina en reposo)

| Etapa | Python (repo) | Julia, 1.ª pasada (con JIT) | Julia, 2.ª pasada |
|---|---|---|---|
| Cargar librerías | (incluido en el total) | 2.81 s | — |
| Excel, 7 hojas | 1.79 s | 0.41 s | 0.29 s |
| csv.gz, **2 tablas** | 4.80 s | ~2.7 s + 2.ª tabla sin medir¹ | ~1.2 s + 2.ª tabla sin medir¹ |
| margins | 0.19 s | 0.12 s | 0.14 s |
| MILP (HiGHS) | 2.39 s | 4.13 s | 2.97 s |
| **LP de flujo (HiGHS)** | **14.66 s** | **29.68 s** | **29.03 s** |
| verify | 0.94 s | 0.98 s² | 0.70 s² |
| **Total del proceso** | **25.8 s** | 93.1 s (las dos pasadas) | |
| RAM máxima | 2.0 GB³ | **3.0 GB** | |

1. El script de Julia solo cronometró `log2fc.csv.gz`; `padj.csv.gz` quedó fuera.
2. Solo el producto A·Aᵀ y dos conteos, no todas las cifras de `verify.py`.
3. Medido en `flow_vs_lp.py`, que incluye el mismo LP de HiGHS.

Ambos dan el mismo L1 en el MILP (4,678) y el LP termina `OPTIMAL`, así que la traducción es
fiel. La diferencia en el MILP y el LP viene de JuMP (construir un modelo de ~1.4 M variables
cuesta tiempo y memoria) y de una versión distinta de HiGHS. No separé construcción y solución.

### 2. Algoritmo y formato, en Python (`flow_vs_lp.py`)

| Lectura de log2fc (9,760 × 382) | Tiempo | Valores |
|---|---|---|
| csv.gz con `round_trip` (repo) | 2.47 s | referencia |
| csv.gz con parser por defecto | 1.00 s | **2,063,627 celdas distintas** (último bit) |
| Parquet zstd | **0.10 s** | idéntico; 30.0 MB contra 32.3 MB |

`round_trip` es necesario: el parser rápido cambia valores y puede voltear incidencias en el
umbral. Parquet da exactitud y velocidad.

| Paso 4, mismas restricciones (λ, 60 unidades, techo 566, 2 vértices fijos) | Tiempo | Objetivo |
|---|---|---|
| LP genérico, `scipy.optimize.linprog(method="highs")` | 14.66 s | 4954.5892 |
| Flujo de costo mínimo, `ortools.graph.SimpleMinCostFlow` (costos × 10⁶ a entero) | **1.15 s** | 4954.5892 |

Las dos soluciones son idénticas incidencia por incidencia (0 diferencias). Ver
`exact_by_flow()` en `benchmarks/python/flow_vs_lp.py` para la red. Cada gen es una fuente con
oferta igual a su tamaño, cada celda tiene capacidad 1, y cada condición va al sumidero con
costos marginales `−λj` (déficit) y `+λj` (exceso). La parte forzada del grado lleva un costo
de −10¹².

### 3. Kernels de la tesis, sobre `results/hypergraph.csv` real

| Kernel | Python puro | numba | Julia |
|---|---|---|---|
| (a) MCMC de intercambios que preserva grados, 2 M intentos (~1.5 M aceptados) | 3.40 s | 0.106 s (+0.83 s JIT) | **0.056 s** (+0.08 s JIT) |
| (b) Caminata con reinicio y pesos por hiperarista, 200 semillas × 100 iteraciones, factorizada gen→condición→gen | — | — | literal: 5.94 s; **idiomática: 1.22 s** |
| (b) igual, scipy CSR | 3.04 s | — | — |

- (a) es un bucle con ramas que no se vectoriza. Julia y numba compilan; Python puro no.
- (b) es álgebra dispersa. La versión de Julia que gana pone las semillas como filas (200 × G),
  multiplica la dispersa por la derecha y reutiliza buffers. No intenté optimizar scipy (p. ej.
  float32), así que el 2.5× es una cota optimista para Julia.

### 4. El MILP de vértices no tiene óptimo único (sustituto GEO)

Tras resolver, añadí un corte que prohíbe el conjunto encontrado y exige la misma L1
(`profile_pipeline.py`, parte final):
- Alternativa 1: **L1 = 4,678, igual al óptimo**; difiere en 1 de los 179 vértices.
- Alternativa 2: infactible, así que hay exactamente 2 óptimos.

Con los candidatos reales puede haber más, menos o ninguno empate; hace falta DataHub para
saberlo. Ver `salidas/python_pipeline_1_con_carga.txt`.

## Hallazgos de la revisión del código

Ordenados por importancia. Los números de línea son los de entonces.

> **Estado al cierre del 2026-11-30.** Resueltos: 1 (desempate por la suma de márgenes en
> `src/vertices.py`; con los datos reales hay exactamente dos óptimos), 2 (`np.nanmax` y `else`
> explícito), 3 (columna *Kind* en la tabla del README), 4 (`exact_hypergraph()` exige grado
> mínimo 1), 7 (descarga por bloques, verificada contra `data/MANIFEST.txt`) y, de 9, el tiempo
> de `run.py`, el docstring del z-score y los `assert`. Lo pendiente está en `CLAUDE.md`. Los
> pasos se numeran ahora como en el README: 3 = vértices (MILP), 4 = tamaños exactos (LP).

1. **Empates en el MILP.** Ver resultado 4. Consecuencias:
   - `tests/test_reproduce.py:60-74` exige igualdad exacta de incidencias, que depende de cómo
     desempata HiGHS. Puede fallar con otra versión de scipy aunque el método sea correcto.
     `requirements.txt` fija scipy 1.18.1 y Python 3.15.2 (macOS); esta máquina tiene scipy
     1.16.2 y Python 3.14.
   - Propuestas:
     - Un desempate explícito, como un objetivo secundario lexicográfico (preferir DataHub, o la
       suma de márgenes).
     - Reportar el "núcleo" de vértices presentes en todos los óptimos.
     - Que el test compare el valor del objetivo además del conjunto.
2. **Bug latente con NaN en `src/candidates.py:53-58`.**
   - `r = max(r_all)` con NaN depende del orden: `max([nan, 0.95])` da `nan`, pero
     `max([0.95, nan])` da `0.95`.
   - Si la primera comparación PNNL de un estudio es constante (correlación NaN), `r` es NaN. Ni
     `r > 0.9` ni `r <= 0.9` se cumplen y la condición GEO **se descarta en silencio** (líneas
     64-72).
   - Las líneas 60-62 sí usan `dropna()`, así que el código es inconsistente consigo mismo.
   - Arreglo: `r = np.nanmax(r_all)` y un `else` explícito.
   - No verifiqué si ocurre con los zips reales.
3. **La tabla del README mezcla cifras ajustadas con verificaciones independientes.**
   - Salen directamente del ajuste o de restricciones: L1 = 0, 7,782 hiperaristas, 1,247 de
     tamaño 1, 62,993 incidencias, 179 vértices y los extremos 1/566.
   - Son independientes: IFIT1∩USP18, ~6 M de pares, <1 %, Pearson-CLR, histograma de la
     Fig. 3b, AFC y centralidad.
   - `src/verify.py` lo dice en su docstring; el README debería marcarlo con una columna
     "¿ajustado?".
4. **`src/exact_sizes.py:66-69` asume que el vértice de grado mínimo tiene grado 1.**
   - El docstring dice "the minimum-degree vertex keeps degree 1", pero solo se fija su grado
     actual `D0.min()`.
   - Si con otros datos `D0.min() > 1`, la Fig. 3b no se cumpliría sin aviso.
   - Arreglo: `assert D0.min() == 1` o forzar el objetivo a 1.
5. **Paso 4 con un LP genérico.** Ver resultado 2. Cambiarlo a OR-tools da 13× con solución
   idéntica (requiere una dependencia nueva).
6. **CSV de texto como formato de trabajo.** Ver resultado 2. Opciones: Parquet en el repo, o
   CSV para transparencia más una caché Parquet.
7. **Descarga de DataHub** (`src/datahub.py:40-41`):
   - `f.write(r.read())` carga cada zip completo en memoria; mejor `shutil.copyfileobj`.
   - El sha256 se compara contra `data/MANIFEST.txt` solo en un test, no al descargar.
8. **Tests.**
   - Sin los zips solo corren 4 regresiones sobre `results/` (4 pasan y 2 se omiten).
   - Faltan tests unitarios baratos: `margins` en el umbral, `comparison_name`, `read_de_results`
     con un zip sintético, `exact_sizes.solve` en una instancia de juguete y el caso NaN del
     punto 2.
   - `tests/test_reproduce.py:18` usa `sys.path.insert`; mejor `pythonpath` en `pyproject.toml`.
9. **Detalles menores.**
   - `run.py:3` dice "about one minute"; el README dice ~15 s.
   - `src/inputs.py:4-10` dice que el z-score es "over the 9,760 compendium genes"; en
     condiciones PNNL es sobre los genes medidos (los NaN se excluyen).
   - Hay validaciones con `assert` (`src/exact_sizes.py:55,57,70`) que desaparecen con
     `python -O`.
10. **Para la tesis.**
    - Exportar, junto a cada incidencia, log2FC, q-valor y margen `m`. Son los pesos naturales
      dependientes de hiperarista que pide el enfoque de Chitra & Raphael.
    - Hacer un análisis de sensibilidad: métricas posteriores sobre X0 (umbrales) contra Y
      (ajustado) y sobre óptimos alternativos.

## Limitaciones de estas pruebas

- **Sustituto, no datos reales**, para el pipeline. Los zips de DataHub no se descargaron.
- **Una corrida por medición.** Los tiempos de la primera corrida de Python
  (`salidas/python_pipeline_1_con_carga.txt`) están **inflados**: corrió mientras Julia
  precompilaba con 8 núcleos. Las tablas usan la corrida limpia.
- En Julia no separé construcción del modelo JuMP y solución de HiGHS. Las versiones de HiGHS
  difieren entre scipy y HiGHS_jll.
- No comparé centralidad (NetworKit en C++, ~6 min) con Graphs.jl.

## Distancia RWR bajo la cadena MCMC (`distancia_hipergrafos.jl`)

Un solo archivo, solo con la biblioteca estándar. Junta la distancia RWR entre hipergrafos (antes en la raíz del
repo) con la cadena del modelo configuracional (Chodrow 2020, aristas del mismo tamaño), sobre
`results/hypergraph.csv` (sin interferón). Las gráficas están en `notebooks/mcmc_distancia.ipynb` (Python).

```
julia --startup-file=no julia/distancia_hipergrafos.jl cadena
julia --startup-file=no julia/distancia_hipergrafos.jl abanico
julia --startup-file=no julia/distancia_hipergrafos.jl grafo
```

| Modo | Qué corre | Nodos | Tiempo | Salida |
|---|---|---|---|---|
| `cadena` | 1 cadena de 1,000,000 de pasos, una muestra cada 1000 | 1,001 | ~4 s | `salidas/mcmc/` |
| `abanico` | 200 cadenas de 10,000 pasos desde H₀, 19 tiempos logarítmicos (10 … 10,000) | 3,801 | ~17 s | `salidas/abanico/` |
| `grafo` | 100 cadenas de 1000 pasos desde H₀, tiempos 1, 2, 5, …, 1000; cada nodo guardado como su diferencia contra H₀ | 1,001 | ~10 s | `salidas/grafo/` |

Se cambian con `clave=valor`: `pasos`, `h`, `cadenas`, `muestras`, `gamma`, `sigma`, `semilla`, `entrada`,
`salida`. Cada salida tiene `muestras.csv` (nodo, cadena, paso, distancia al original), `distancias.npy` (todos los
pares), `hellinger_por_semilla.npy`, `vertices.csv` y `parametros.json`. `grafo` añade `diferencias.npy` +
`diferencias_inicio.npy` + `genes.csv` (cada nodo como incidencias ± contra H₀: 2.4 M códigos Int32, 3.8 % de guardar
los 1,001 hipergrafos completos) y `distancia_incidencias.npy` (|Xₐ Δ X_b|, exacta). Las salidas no se versionan
(`.gitignore`); el notebook las regenera si faltan.

Resultados con γ = 0.1, σ = 1 y semilla 0:
- d(H₀, ·) llega a una meseta de ≈ 0.019 en 20,000–50,000 pasos. Dos muestras estacionarias están a ≈ 0.0065, así
  que el hipergrafo reconstruido queda ~3 veces más lejos de la nube del modelo que dos de sus muestras entre sí.
- En el abanico, las cadenas salen de H₀ en direcciones casi perpendiculares y, a 10,000 pasos, ya están entre sí a
  ≈ 0.0065, como dos muestras estacionarias, aunque todavía a ≈ 0.015 de H₀.
- En el plano (MDS clásico; stress 0.20, 76 % de la estructura en 2D), el eje 1 es la distancia a H₀ (r = 0.998).
  El eje 2 separa las cadenas que ya repartieron la única hiperarista del vértice de grado 1,
  `EHUH001|PNNL|mucin_VS_mock_8h`: 13 de 200 no lo han hecho a 10,000 pasos (≈ 15 esperadas). El dibujo no conserva
  los vecinos locales (3 %).
- `grafo` (§7 del notebook): un `nx.Graph` con aristas a los 10 vecinos más cercanos por D más el árbol de
  expansión mínima, dibujado con `spring_layout(seed=42)`. El **grafo** es fiel (camino más corto contra D:
  Spearman 0.992); el **dibujo** conserva la distancia a H₀ (Spearman radial 0.96) y el orden global (0.93), pero no
  los vecinos locales (trustworthiness 0.60, igual que MDS): las cadenas se alejan en direcciones casi
  perpendiculares y no caben en el plano. La distancia de incidencias ordena los pares casi igual que la RWR
  (Spearman 0.97).
- Comprobaciones del script: grados y tamaños conservados; en `grafo`, la diferencia reconstruye el último nodo; la matriz (atajo de Bhattacharyya) coincide con el
  cálculo directo (error ≤ 3e-10); la distancia final recalculada desde cero coincide.

## Cómo reproducir

Desde la raíz del repo:

```
# Python: venv que reutiliza los paquetes del sistema
python -m venv --system-site-packages .venv-bench
.venv-bench/bin/pip install pytest numba ortools pyarrow
.venv-bench/bin/python -I julia/benchmarks/python/profile_pipeline.py .        # ~1.5 min con la prueba de unicidad
.venv-bench/bin/python -I julia/benchmarks/python/thesis_kernels.py results/hypergraph.csv
.venv-bench/bin/python -I julia/benchmarks/python/flow_vs_lp.py . "$(mktemp -d)"

# Julia (la primera vez descarga y precompila ~3.5 min)
julia --project=julia/benchmarks/julia -e 'import Pkg; Pkg.instantiate()'
julia --startup-file=no --project=julia/benchmarks/julia julia/benchmarks/julia/thesis_kernels.jl results/hypergraph.csv
julia --startup-file=no --project=julia/benchmarks/julia julia/benchmarks/julia/pipeline.jl .   # ~1.5 min, ~3 GB RAM
```

## Contenido

| Ruta | Qué es |
|---|---|
| `benchmarks/python/profile_pipeline.py` | Tiempos por etapa con los módulos de `src/` sin cambios, más la prueba de unicidad del MILP |
| `benchmarks/python/flow_vs_lp.py` | Parquet contra CSV, y LP contra flujo de costo mínimo (OR-tools) |
| `benchmarks/python/thesis_kernels.py` | MCMC de intercambios (Python puro, numba) y caminata con reinicio (scipy) |
| `benchmarks/julia/pipeline.jl` | El mismo pipeline en Julia (JuMP + HiGHS), pasadas fría y caliente |
| `benchmarks/julia/thesis_kernels.jl` | Los mismos kernels en Julia, versión literal e idiomática |
| `benchmarks/julia/Project.toml`, `Manifest.toml`, `setup.jl` | Entorno de Julia exacto |
| `distancia_hipergrafos.jl` | Distancia RWR entre hipergrafos y su evolución bajo la cadena MCMC |
| `salidas/mcmc/`, `salidas/abanico/`, `salidas/grafo/` | Salidas de `distancia_hipergrafos.jl` (no versionadas) |
| `salidas/` | Salida cruda de cada corrida, tal cual |
