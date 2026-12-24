# Reutilización y solapamiento con `NEW_BO_IDEA`

**Fase 0.** Registro de lo consultado en el repositorio de referencia y de la frontera entre ambos trabajos. Los SHA-256 están en [`upstream/NEW_BO_IDEA_MANIFEST.json`](../upstream/NEW_BO_IDEA_MANIFEST.json).

## 1. Condiciones de acceso

| Concepto | Valor |
|---|---|
| Repositorio | `untiojovial/NEW_BO_IDEA` (BIFROST-BO) |
| Commit fijado | `d68151ee0b548f68d9496616f2685800a8a41101` |
| Acceso | Solo lectura; clon fuera de este repositorio (`/tmp/new_bo_idea_ref`) |
| Licencia de origen | GPL-3.0-or-later |
| Archivos copiados aquí | Ninguno |

No se ha trasladado código, texto ni demostraciones. La licencia GPL-3.0 de origen, por tanto, no condiciona la elección de licencia de este repositorio. Si en el futuro se copiara algún archivo, esa conclusión dejaría de ser válida.

## 2. Contenido consultado y uso

| Enunciado de origen | Contenido real | Uso aquí |
|---|---|---|
| `Prism.quotient_triangle_certificate` | En una pseudométrica `T → T → Nat` arbitraria, `d(a,b) ≤ η` implica `d(a,z) ≤ d(b,z) + η` | Caso límite (presupuesto elástico nulo) del certificado deformable |
| `Prism.quotient_bound_sharp` | La cota anterior se alcanza en `z = b` | Se conserva como caso límite |
| `Prism.cycle_hysteresis_lower_bound` | `2δ ≤ d(f,b)` implica `δ ≤ d(f,z)` o `δ ≤ d(b,z)` | Caso límite del certificado de ciclo |
| `Prism.cycle_detects_smooth_drift` | Identidad aritmética sobre un modelo aditivo entero | No se reutiliza |

Dos observaciones delimitan lo que puede llamarse «generalización»:

1. **[DEM]** Los enunciados de origen usan solo los axiomas de pseudométrica. La estructura $SE(3)$ interviene en la documentación (alineamiento de Kabsch), no en el código Lean. La generalización con contenido no es, por tanto, sustituir un grupo por otro, sino determinar qué ocurre cuando el conjunto de transformaciones admisibles **no es un grupo**.
2. **[DEM]** El conjunto $\mathrm{Diff}_{\le\Lambda}$ de deformaciones con energía acotada por $\Lambda>0$ no es cerrado bajo composición. En consecuencia, «el cociente por $\mathrm{Diff}_{\le\Lambda}\ltimes SE(3)$», tal como se formula en la especificación, no está definido como espacio cociente. La formulación corregida se registra en `ERRATA_AND_KILLS.md` (K-07) y se desarrolla en `THEORY.md` §5.

## 3. Frontera entre ambos trabajos

| Tema | `NEW_BO_IDEA` | Este repositorio |
|---|---|---|
| Objeto | Ajuste de hiperparámetros de SLAM sin *ground truth* | Identificabilidad de geometría, escala y pose a partir de imagen |
| Observación | Trayectorias estimadas | Irradiancia, reproyección, razones entre fuentes |
| Herramientas | Emparejamientos bipartitos, optimización bayesiana | EDP de primer orden, información de Fisher, diseño óptimo |
| Crítica de GTF-ATE | Contribución central | **No se repite ni se resume** |
| Lean | 4.19.0, biblioteca estándar | 4.20.0, Mathlib v4.20.0 |

## 4. Autocitación

El manuscrito debe citar BIFROST-BO al introducir los certificados sin *ground truth* e indicar que el caso rígido procede de ese trabajo. El certificado deformable no debe presentarse como resultado principal independiente: su demostración es una desigualdad triangular con contabilidad de presupuestos.
