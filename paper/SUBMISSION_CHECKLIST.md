# Lista de envío

## Comprobado de forma automática

- [x] `paper/check_numbers.py`: cifras regeneradas desde `results/`, literales declarados, citas completas, resumen ≤ 250 palabras, entre 24 y 34 páginas.
- [x] `lake build` sin `sorry` ni axiomas propios; auditoría en `docs/LEAN_STATUS.md`.
- [x] Protocolo congelado sin modificar: `python experiments/phase4_lock.py`.
- [x] Figuras vectoriales y deterministas.

## Solo puede hacerlo una persona

- [ ] **Autoría**, afiliaciones, ORCID, correo de contacto y contribuciones de cada autor. El PDF lleva un marcador en su lugar.
- [ ] **Declaración de uso de IA** según la política de la revista. El código, las pruebas, los experimentos y el texto se elaboraron con un asistente de IA. Los autores responden del contenido y deben poder defender cada demostración.
- [ ] **Leer los originales consultados solo a través de resumen o de terceros** (nivel R en `docs/PRIORITY_AUDIT.md`). Los que sostienen afirmaciones de prioridad son:
  - [ ] Prados y Faugeras 2005: enunciado exacto de existencia y unicidad.
  - [ ] Okatani y Deguchi 1997: modelo de atenuación.
  - [ ] Mecca et al. 2014: resultados de unicidad con dos y más fuentes.
  - [ ] Bartoli y Sengupta 2025: qué hipótesis hacen recuperable la pose.
  - [ ] Liu et al. 2018, Drbohlav y Chantler 2005, Parot et al. 2013, Collins y Bartoli 2012.
- [ ] **Revisión experta** de las pruebas que no están en Lean: teoremas 3.4, 4.2(b, c), 4.5(a), 5.1, 6.4, 6.6 y 7.1.
- [ ] **Licencia** del repositorio. No se ha elegido ninguna. Condicionan la elección que el proyecto hermano usa GPL-3.0-or-later y que los datos son CC BY 4.0.
- [ ] **Experimento con imágenes reales**, si se apunta a IJCV, T-PAMI o T-RO.
- [ ] Autocita a BIFROST-BO: confirmar título, autoría y versión, y si procede en una revista con revisión anónima.
- [ ] Plantilla y límite de extensión de la revista elegida. El documento usa `article`.
- [ ] Conflictos de interés, financiación y ausencia de datos de pacientes.
- [ ] Depósito permanente del código (por ejemplo, Zenodo) y su DOI en «Data and code».
- [ ] Título definitivo: véase la nota.

## Nota sobre el título

El título provisional prometía «Exact Hamilton–Jacobi Gauge Manifolds» y «Non-Rigid Quotient Certificates». Los conjuntos hallados no son órbitas de un grupo y las deformaciones acotadas no admiten cociente (K-07 en `docs/ERRATA_AND_KILLS.md`), así que el subtítulo se cambió a «Exact Ambiguity Families, Metric-Scale Conditioning, Budgeted Non-Rigid Certificates, and Multi-LED Design».

## Revista

| Opción | A favor | En contra |
|---|---|---|
| SIIMS | Es la revista de Breuß et al. y de Mecca et al.; peso teórico | Pilar de deformación menos central |
| Inverse Problems | Identificabilidad y estabilidad | Menor alcance en robótica |
| IJCV, T-PAMI, T-RO | Mayor audiencia | Esperable exigencia de imágenes reales |

Recomendación: **SIIMS** con el contenido actual.
