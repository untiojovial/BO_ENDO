# ENDO-GAUGE

**The Unobservable Geometry of Near-Field Monocular and Deformable SLAM.** Qué no determinan las imágenes de una cámara que lleva la luz pegada a la lente: forma, escala métrica y movimiento en tejido deformable. El manuscrito está en [`paper/main.pdf`](paper/main.pdf) (en inglés).

## Resultados

| | Enunciado | Dónde |
|---|---|---|
| T1 | Con la fuente en la lente hay pares de lúmenes distintos con la misma imagen, el mismo albedo y la misma ganancia, en forma cerrada y con un perfil azimutal arbitrario | `paper` §3, `docs/THEORY.md` §2 |
| T2 | Banda exacta de profundidades compatibles. Todo término de suavidad isótropo de primer orden elige la superficie más lejana, con cualquier peso | §4 |
| T3 | El error de escala crece como $d/\delta$ con un LED desplazado y como $(d/\delta)^2$ con un anillo simétrico encendido a la vez: decide el primer multipolo no nulo | §5 |
| T4 | Razones entre LED: sin ambigüedad si no son coplanares, un parámetro si lo son, dimensión infinita si están alineados. Diseño óptimo con cuatro LED de alturas alternas | §6 |
| T5 | Error de pose minimax con presupuesto elástico y certificados sin *ground truth* | §7 |

**Alcance.** Son resultados sobre un modelo de imagen idealizado. Los experimentos usan geometría escaneada con fotometría simulada; **no hay validación con imágenes reales**. Una de las hipótesis congeladas (H2.3) no se sostuvo y se comunica como tal en [`docs/CAMPAIGN_RESULTS.md`](docs/CAMPAIGN_RESULTS.md).

## Estructura

| Ruta | Contenido |
|---|---|
| `docs/THEORY.md` | Enunciados y demostraciones, cada uno con su etiqueta de evidencia |
| `docs/PRIORITY_AUDIT.md` | Qué era conocido, de quién y con qué nivel de lectura se comprobó |
| `docs/ERRATA_AND_KILLS.md` | Hipótesis refutadas, acotadas o reatribuidas |
| `docs/PHASE1_DISCOVERY.md`, `docs/ADVERSARIAL_MATH_AUDIT.md` | Exploración y auditoría de la teoría |
| `docs/LEAN_STATUS.md` | Qué está formalizado y qué no |
| `docs/PROTOCOL_EXPERIMENTS.md`, `docs/CAMPAIGN_RESULTS.md` | Protocolo congelado y resultados |
| `docs/REUSE_AND_OVERLAP.md`, `upstream/` | Relación con `NEW_BO_IDEA`, consultado en modo de solo lectura |
| `src/endogauge/`, `tests/` | Biblioteca y pruebas |
| `lean/` | Formalización en Lean 4.20 y Mathlib |
| `experiments/`, `results/` | Código, configuración y resultados crudos |
| `paper/` | Manuscrito, generadores de cifras y figuras, [informe del árbitro hostil](paper/REVIEWER_2_AUDIT.md) y [lista de envío](paper/SUBMISSION_CHECKLIST.md) |

Etiquetas: `[DEM]` demostrado en papel, `[LEAN]` verificado en Lean con la cobertura indicada, `[ARB]` certificado con aritmética de bolas, `[NUM]` numérico, `[CONJ]` conjetura, `[CONOCIDO]` resultado anterior.

## Reproducción

```bash
uv sync                                                   # Python ≥ 3.12
uv run pytest -n 4

cd lean && lake exe cache get && lake build && cd ..      # Lean 4.20

uv run python experiments/fetch_defcol.py                 # C3VD-DEFCOL, comprueba SHA-256
for b in bench1 bench2 bench3 bench4; do uv run python experiments/run_phase4.py $b; done
uv run python experiments/analyse_phase4.py               # se niega si el protocolo ha cambiado
uv run python experiments/posthoc_h23.py                  # análisis posteriores, exploratorios
uv run python experiments/posthoc_window.py
uv run python experiments/build_campaign_docs.py

cd paper
uv run python make_numbers.py && uv run python make_figures.py
latexmk -pdf main.tex && uv run python check_numbers.py   # falla ante cualquier cifra obsoleta o sin declarar
```

## Datos

Las mallas y trayectorias proceden de [C3VD-DEFCOL](https://huggingface.co/datasets/ethan-luk/C3VD-DEFCOL) (Luk, Golhar et al., arXiv:2606.07891), con licencia CC BY 4.0. Se descargan con el script anterior y no se redistribuyen aquí.

## Licencia

Pendiente de elección por el autor. Mientras no haya un fichero `LICENSE`, no se concede ningún permiso de uso.
