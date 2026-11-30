"""Genera las figuras de la presentación en PDF (vectoriales) a partir de los notebooks.

Ejecuta cada notebook en memoria, con el kernel `feng2021`, después de pedir al backend inline de
matplotlib que entregue cada figura también como PDF:
`%config InlineBackend.figure_formats = ['png', 'pdf']`. Los `.ipynb` en disco no se modifican.

Cada figura se identifica por un fragmento único del código de su celda, no por su índice, así que
insertar celdas no rompe el script. Si un fragmento no aparece exactamente una vez, o la celda no
produce una figura, el script se detiene con un error.

La Fig. 3 publicada es una imagen escaneada del paper: se copia tal cual, en PNG.

Uso, desde la raíz del repo (unos minutos: corre los dos notebooks completos):
    .venv/bin/python presentacion/extraer_figuras.py
"""
import base64
import shutil
import sys
from pathlib import Path

import nbformat
from nbclient import NotebookClient

RAIZ = Path(__file__).resolve().parent.parent
SALIDA = Path(__file__).resolve().parent / "figuras"
KERNEL = "feng2021"

FIGURAS = {
    "notebooks/results.ipynb": {
        "hipergrafo_juguete": 'juguete = {"IFIT1"',
        "vertices": "por_estudio = (vertices.assign(",
        "procesamiento": 'a = genes.dropna(subset=["afc_excel"',
        "milp": "con_genes = cands[cands.genes_at_thresholds > 0]",
        "tamanos_exactos": "dif = (g.size_at_thresholds - g.size_excel)",
        "incidencia": "arriba_400 = tamanos.nlargest(400).index",
        "fig2": 'fig2 = ["USP18"',
        "fig3_nuestra": "sizes = pd.Series({e: H.size(e)",
        "centralidad": 'hojas = {"betweenness": "Hypergraph betweenness"',
        "ranking": "lugar = lambda s: s.rank(",
    },
    "notebooks/mcmc_distancia.ipynb": {
        "mcmc_curva": "meseta = curva.distancia[curva.paso >= 200_000].mean()",
        "mcmc_banda": "perfil = np.array([np.diagonal(",
        "mcmc_separacion": "entre = DA[np.ix_(idx, idx)]",
        "mcmc_abanico": "segmentos = []",
        "mcmc_grafo": "pos = nx.spring_layout(G, weight='weight', seed=42",
    },
}
COPIAS = {"fig3_paper.png": "data/paper/fig3_published.png"}


def ejecutar(cuaderno):
    """Ejecuta el notebook en memoria con salida PDF además de PNG; devuelve sus celdas de código."""
    nb = nbformat.read(RAIZ / cuaderno, as_version=4)
    nb.cells.insert(0, nbformat.v4.new_code_cell("%config InlineBackend.figure_formats = ['png', 'pdf']"))
    print(f"ejecutando {cuaderno} ...", flush=True)
    NotebookClient(nb, timeout=3600, kernel_name=KERNEL,
                   resources={"metadata": {"path": str((RAIZ / cuaderno).parent)}}).execute()
    return [c for c in nb.cells[1:] if c.cell_type == "code"]


def main():
    SALIDA.mkdir(exist_ok=True)
    for cuaderno, figuras in FIGURAS.items():
        celdas = ejecutar(cuaderno)
        for nombre, fragmento in figuras.items():
            hallazgos = [c for c in celdas if fragmento in c.source]
            if len(hallazgos) != 1:
                sys.exit(f"{cuaderno}: el fragmento de '{nombre}' aparece en {len(hallazgos)} celdas, no en 1")
            pdfs = [o["data"]["application/pdf"] for o in hallazgos[0].get("outputs", [])
                    if "application/pdf" in o.get("data", {})]
            if not pdfs:
                sys.exit(f"{cuaderno}: la celda de '{nombre}' no produjo una figura")
            (SALIDA / f"{nombre}.pdf").write_bytes(base64.b64decode(pdfs[-1]))
            print(f"  {nombre}.pdf")
    for nombre, ruta in COPIAS.items():
        shutil.copyfile(RAIZ / ruta, SALIDA / nombre)
        print(f"  {nombre}  <-  {ruta}")


if __name__ == "__main__":
    main()
