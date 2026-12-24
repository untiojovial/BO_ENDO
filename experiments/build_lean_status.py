"""Runs the Lean axiom audit and writes docs/LEAN_STATUS.md."""
import hashlib
import json
import os
import re
import subprocess
import sys

from common import ROOT

LEAN = ROOT / "lean"
env = dict(os.environ, PATH=f"{os.path.expanduser('~')}/.elan/bin:{os.environ['PATH']}")
run = lambda *c: subprocess.run(c, cwd=LEAN, env=env, capture_output=True, text=True)

b = run("lake", "build")
if b.returncode:
    sys.exit(b.stdout + b.stderr)
a = run("lake", "env", "lean", "EndoGauge/Axioms.lean")
if a.returncode:
    sys.exit(a.stdout + a.stderr)
text = re.sub(r"\n\s+", " ", a.stdout)
ax = re.findall(r"'([^']+)' depends on axioms: \[([^\]]*)\]", text)
none = re.findall(r"'([^']+)' does not depend on any axioms", text)
allowed = {"propext", "Classical.choice", "Quot.sound"}
extra = {n: s for n, s in ax if set(x.strip() for x in s.split(",")) - allowed}
files = sorted(LEAN.glob("EndoGauge/*.lean")) + [LEAN / "EndoGauge.lean"]
bad = [f.name for f in files if re.search(r"\b(sorry|admit|native_decide)\b|^\s*axiom\s", f.read_text(), re.M)]
if extra or bad:
    sys.exit(f"unexpected axioms {extra} or placeholders {bad}")
n_dec = sum(len(re.findall(r"^(?:theorem|lemma)\s", f.read_text(), re.M)) for f in files)
arb = json.loads((ROOT / "results/arb_certificates.json").read_text())
ver = run("lake", "env", "lean", "--version").stdout.strip()
mani = json.loads((LEAN / "lake-manifest.json").read_text())
mrev = next(p for p in mani["packages"] if p["name"] == "mathlib")["rev"]

MAP = [
    ("1.1", "Identidad de la normal esférica y reducción a $|\\nabla v|^2+4v^2=Q^2$", "`outwardNormal_orthogonal_curve`, `cos_incidence`, `hamilton_jacobi`, `same_image_iff`", "Completa. La ortogonalidad se prueba para toda curva derivable sobre el grafo radial"),
    ("2.1", "Polarización", "`polarization`", "Completa"),
    ("2.2", "Par fantasma en forma cerrada en $\\mathbb R^3$", "`ghost_colon_same_image`, `ghost_colon_distinct`, `ghost_implicit`, `hasDerivAt_ghostDepth_θ`, `hasDerivAt_ghostDepth_φ`, `ghost_energy`, `profile_recovered`", "Completa, con perfil $\\gamma$ arbitrario y derivadas parciales verificadas"),
    ("3.2(a)", "Cota superior de la banda, por meridianos", "`band_upper`", "La comparación de EDO es completa. No se formaliza el paso de Fubini ni la existencia de $v_{\\rm up}$"),
    ("3.4", "Identidad de contracción (3.2)", "`contraction_identity`", "Solo la identidad. La cota integrada (3.1) se certifica con Arb"),
    ("3.5", "Aumento máximo puntual", "`depth_sq_le`", "Completa en el caso lambertiano"),
    ("3.6(b)", "Selección por suavidad", "`gradient_strictAnti`, `log_gradient_strictAnti`, `maximal_minimises_smoothness`", "Versión discreta, para cualquier familia finita de píxeles. No se formaliza el método de Perron"),
    ("3.8", "Mapa albedo–profundidad de pérdida cero", "`zero_loss`, `matchingAlbedo_pos`, `photometric_loss_zero`", "Completa"),
    ("4.1", "Invariancia multivista bajo $G_\\lambda$", "`multiview_scale_gauge`, `bearing_scale`, `signal_scale`, `scale_changes_lengths`", "Completa, para cualquier familia de poses y puntos"),
    ("4.2", "Factorización (4.1) en $\\delta/d$", "`irradiance_offset`", "Solo la factorización exacta. No se formaliza la serie de Gegenbauer"),
    ("4.4", "Información de escala como energía de interacción", "`interaction_energy_le`, `interaction_energy_attained`, `no_information_single_frame`, `no_information_colocated`", "Completa como problema de mínimos cuadrados. No se formaliza la información de Fisher como concepto estadístico"),
    ("4.6(c)", "Intervalo exacto de escala con albedo Lipschitz", "`lipschitz_approx_iff`, `scale_indistinguishable_iff`", "Completa en el modelo linealizado"),
    ("5.0", "Cancelación de albedo y ganancia en $I_1/I_2$", "`ratio_cancels`", "Completa"),
    ("5.2", "Ambigüedad residual de las razones", "`noncoplanar_no_gauge`, `coplanar_gauge`, `coplanar_gauge_trivial`, `coplanar_gauge_realised`", "Casos (a) y (b). El caso (c) no se formaliza"),
    ("5.6", "Diseño coplanar", "`planar_design_bound`, `two_led_blind_direction`, `equilateral_optimal`", "Cota y caso $K=3$. No se formaliza la unicidad"),
    ("6.3", "Certificados con presupuesto", "`BudgetAction.bdist_triangle`, `bdist_symm_le`, `cycle_certificate`, `dist_sub_le_bdist`, `linearBudget`", "Completa. `linearBudget` prueba que las hipótesis no son vacías"),
]
rows = "\n".join(f"| {a_} | {b_} | {c_} | {d_} |" for a_, b_, c_, d_ in MAP)
sha = "\n".join(f"| `{f.relative_to(ROOT)}` | `{hashlib.sha256(f.read_bytes()).hexdigest()}` |" for f in files)
out = "\n".join(f"'{n}' depends on axioms: [{s}]" for n, s in ax) + "".join(f"\n'{n}' does not depend on any axioms" for n in none)

(ROOT / "docs/LEAN_STATUS.md").write_text(f"""# Estado de la verificación formal

**Fase 3.** Documento generado por `experiments/build_lean_status.py`, que ejecuta `lake build` y la auditoría de axiomas.

## Resumen

- `lake build`: correcto. {ver}. Mathlib `v4.20.0`, revisión `{mrev}`.
- {n_dec} teoremas; {len(ax) + len(none)} resultados exportados y auditados.
- Sin `sorry`, `admit`, `native_decide` ni axiomas propios. Axiomas usados: `propext`, `Classical.choice`, `Quot.sound`.
- Certificados Arb: {arb['n_checks']} comprobaciones con veredicto, {'todas verificadas' if arb['all_verified'] else 'CON FALLOS'}; {arb['meta']['precision_bits']} bits.

## Correspondencia con la teoría

| Enunciado | Contenido | Declaraciones | Cobertura |
|---|---|---|---|
{rows}

## Lo que no está formalizado

- 2.4 y 2.5: transporte y método de las características. Prueba en papel y comprobación numérica.
- 3.1, 3.2(b), 3.2(c) y 3.6(a): existencia, cota inferior, sobreyectividad y método de Perron.
- 4.2: serie multipolar y sus órdenes. 4.6(a) y (b): argumento minimax general.
- 5.1, 5.3 a 5.5 y 5.7: resto, ganancias desconocidas, información píxel a píxel y diseño escalonado.
- 6.1 y 7.1.

Un enunciado marcado `[LEAN]` en `THEORY.md` lo está con la cobertura indicada en esta tabla, no más.

## Certificados con aritmética de bolas

`results/arb_certificates.json`, generado por `experiments/arb_certificates.py`. Cada par $[a,b]$ contiene el valor exacto, con redondeo hacia fuera.

| Bloque | Qué certifica |
|---|---|
| `band_ratio` | Extremos de la banda exacta por integración validada de la EDO (Taylor de orden 12 con resto encerrado) y que las cotas cerradas (3.1) la contienen |
| `clinical` | Incidencias mínimas para cada aumento, sesgo en el borde y franja angular donde un cociente 2,5 es posible |
| `scale` | Desviación típica de la escala y exponente local en $\\delta$ para ocho configuraciones |
| `pixel_depth` | Información píxel a píxel del anillo coplanar y del cuadrado escalonado |
| `harmonics` | Cota inferior (7.1) del residuo de armónicos esféricos |

## Salida de `#print axioms`

```
{out}
```

## Huellas SHA-256

| Fichero | SHA-256 |
|---|---|
{sha}
""")
print("theorems", n_dec, "audited", len(ax) + len(none))
