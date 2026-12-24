# Estado de la verificación formal

**Fase 3.** Documento generado por `experiments/build_lean_status.py`, que ejecuta `lake build` y la auditoría de axiomas.

## Resumen

- `lake build`: correcto. Lean (version 4.20.0, x86_64-unknown-linux-gnu, commit 77cfc4d1a4f6, Release). Mathlib `v4.20.0`, revisión `c211948581bde9846a99e32d97a03f0d5307c31e`.
- 67 teoremas; 50 resultados exportados y auditados.
- Sin `sorry`, `admit`, `native_decide` ni axiomas propios. Axiomas usados: `propext`, `Classical.choice`, `Quot.sound`.
- Certificados Arb: 18 comprobaciones con veredicto, todas verificadas; 160 bits.

## Correspondencia con la teoría

| Enunciado | Contenido | Declaraciones | Cobertura |
|---|---|---|---|
| 1.1 | Identidad de la normal esférica y reducción a $|\nabla v|^2+4v^2=Q^2$ | `outwardNormal_orthogonal_curve`, `cos_incidence`, `hamilton_jacobi`, `same_image_iff` | Completa. La ortogonalidad se prueba para toda curva derivable sobre el grafo radial |
| 2.1 | Polarización | `polarization` | Completa |
| 2.2 | Par fantasma en forma cerrada en $\mathbb R^3$ | `ghost_colon_same_image`, `ghost_colon_distinct`, `ghost_implicit`, `hasDerivAt_ghostDepth_θ`, `hasDerivAt_ghostDepth_φ`, `ghost_energy`, `profile_recovered` | Completa, con perfil $\gamma$ arbitrario y derivadas parciales verificadas |
| 3.2(a) | Cota superior de la banda, por meridianos | `band_upper` | La comparación de EDO es completa. No se formaliza el paso de Fubini ni la existencia de $v_{\rm up}$ |
| 3.4 | Identidad de contracción (3.2) | `contraction_identity` | Solo la identidad. La cota integrada (3.1) se certifica con Arb |
| 3.5 | Aumento máximo puntual | `depth_sq_le` | Completa en el caso lambertiano |
| 3.6(b) | Selección por suavidad | `gradient_strictAnti`, `log_gradient_strictAnti`, `maximal_minimises_smoothness` | Versión discreta, para cualquier familia finita de píxeles. No se formaliza el método de Perron |
| 3.8 | Mapa albedo–profundidad de pérdida cero | `zero_loss`, `matchingAlbedo_pos`, `photometric_loss_zero` | Completa |
| 4.1 | Invariancia multivista bajo $G_\lambda$ | `multiview_scale_gauge`, `bearing_scale`, `signal_scale`, `scale_changes_lengths` | Completa, para cualquier familia de poses y puntos |
| 4.2 | Factorización (4.1) en $\delta/d$ | `irradiance_offset` | Solo la factorización exacta. No se formaliza la serie de Gegenbauer |
| 4.4 | Información de escala como energía de interacción | `interaction_energy_le`, `interaction_energy_attained`, `no_information_single_frame`, `no_information_colocated` | Completa como problema de mínimos cuadrados. No se formaliza la información de Fisher como concepto estadístico |
| 4.6(c) | Intervalo exacto de escala con albedo Lipschitz | `lipschitz_approx_iff`, `scale_indistinguishable_iff` | Completa en el modelo linealizado |
| 5.0 | Cancelación de albedo y ganancia en $I_1/I_2$ | `ratio_cancels` | Completa |
| 5.2 | Ambigüedad residual de las razones | `noncoplanar_no_gauge`, `coplanar_gauge`, `coplanar_gauge_trivial`, `coplanar_gauge_realised` | Casos (a) y (b). El caso (c) no se formaliza |
| 5.6 | Diseño coplanar | `planar_design_bound`, `two_led_blind_direction`, `equilateral_optimal` | Cota y caso $K=3$. No se formaliza la unicidad |
| 6.3 | Certificados con presupuesto | `BudgetAction.bdist_triangle`, `bdist_symm_le`, `cycle_certificate`, `dist_sub_le_bdist`, `linearBudget` | Completa. `linearBudget` prueba que las hipótesis no son vacías |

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
| `scale` | Desviación típica de la escala y exponente local en $\delta$ para ocho configuraciones |
| `pixel_depth` | Información píxel a píxel del anillo coplanar y del cuadrado escalonado |
| `harmonics` | Cota inferior (7.1) del residuo de armónicos esféricos |

## Salida de `#print axioms`

```
'EndoGauge.outwardNormal_orthogonal_curve' depends on axioms: [propext, Classical.choice, Quot.sound]
'EndoGauge.cos_incidence' depends on axioms: [propext, Classical.choice, Quot.sound]
'EndoGauge.hamilton_jacobi' depends on axioms: [propext, Classical.choice, Quot.sound]
'EndoGauge.same_image_iff' depends on axioms: [propext, Classical.choice, Quot.sound]
'EndoGauge.depth_sq_le' depends on axioms: [propext, Classical.choice, Quot.sound]
'EndoGauge.polarization' depends on axioms: [propext, Classical.choice, Quot.sound]
'EndoGauge.hasDerivAt_ghostV_θ' depends on axioms: [propext, Classical.choice, Quot.sound]
'EndoGauge.hasDerivAt_ghostV_φ' depends on axioms: [propext, Classical.choice, Quot.sound]
'EndoGauge.ghost_energy' depends on axioms: [propext, Classical.choice, Quot.sound]
'EndoGauge.sphGrad_represents' depends on axioms: [propext, Classical.choice, Quot.sound]
'EndoGauge.hasDerivAt_ghostDepth_θ' depends on axioms: [propext, Classical.choice, Quot.sound]
'EndoGauge.hasDerivAt_ghostDepth_φ' depends on axioms: [propext, Classical.choice, Quot.sound]
'EndoGauge.ghost_implicit' depends on axioms: [propext, Classical.choice, Quot.sound]
'EndoGauge.ghost_colon_same_image' depends on axioms: [propext, Classical.choice, Quot.sound]
'EndoGauge.ghost_colon_distinct' depends on axioms: [propext, Classical.choice, Quot.sound]
'EndoGauge.profile_recovered' depends on axioms: [propext, Classical.choice, Quot.sound]
'EndoGauge.band_upper' depends on axioms: [propext, Classical.choice, Quot.sound]
'EndoGauge.gradient_strictAnti' depends on axioms: [propext, Classical.choice, Quot.sound]
'EndoGauge.log_gradient_strictAnti' depends on axioms: [propext, Classical.choice, Quot.sound]
'EndoGauge.maximal_minimises_smoothness' depends on axioms: [propext, Classical.choice, Quot.sound]
'EndoGauge.contraction_identity' depends on axioms: [propext, Classical.choice, Quot.sound]
'EndoGauge.bearing_scale' depends on axioms: [propext, Classical.choice, Quot.sound]
'EndoGauge.signal_scale' depends on axioms: [propext, Classical.choice, Quot.sound]
'EndoGauge.multiview_scale_gauge' depends on axioms: [propext, Classical.choice, Quot.sound]
'EndoGauge.scale_changes_lengths' depends on axioms: [propext, Classical.choice, Quot.sound]
'EndoGauge.irradiance_offset' depends on axioms: [propext, Classical.choice, Quot.sound]
'EndoGauge.zero_loss' depends on axioms: [propext, Classical.choice, Quot.sound]
'EndoGauge.matchingAlbedo_pos' depends on axioms: [propext, Classical.choice, Quot.sound]
'EndoGauge.photometric_loss_zero' depends on axioms: [propext, Classical.choice, Quot.sound]
'EndoGauge.interaction_energy_le' depends on axioms: [propext, Classical.choice, Quot.sound]
'EndoGauge.interaction_energy_attained' depends on axioms: [propext, Classical.choice, Quot.sound]
'EndoGauge.no_information_of_additive' depends on axioms: [propext, Classical.choice, Quot.sound]
'EndoGauge.no_information_single_frame' depends on axioms: [propext, Classical.choice, Quot.sound]
'EndoGauge.no_information_colocated' depends on axioms: [propext, Classical.choice, Quot.sound]
'EndoGauge.lipschitz_approx_iff' depends on axioms: [propext, Classical.choice, Quot.sound]
'EndoGauge.scale_indistinguishable_iff' depends on axioms: [propext, Classical.choice, Quot.sound]
'EndoGauge.ratio_cancels' depends on axioms: [propext, Classical.choice, Quot.sound]
'EndoGauge.inverse_depth_from_datum' depends on axioms: [propext, Classical.choice, Quot.sound]
'EndoGauge.noncoplanar_no_gauge' depends on axioms: [propext, Classical.choice, Quot.sound]
'EndoGauge.coplanar_gauge' depends on axioms: [propext, Classical.choice, Quot.sound]
'EndoGauge.coplanar_gauge_trivial' depends on axioms: [propext, Classical.choice, Quot.sound]
'EndoGauge.coplanar_gauge_realised' depends on axioms: [propext, Classical.choice, Quot.sound]
'EndoGauge.planar_design_bound' depends on axioms: [propext, Classical.choice, Quot.sound]
'EndoGauge.two_led_blind_direction' depends on axioms: [propext, Classical.choice, Quot.sound]
'EndoGauge.equilateral_optimal' depends on axioms: [propext, Classical.choice, Quot.sound]
'EndoGauge.BudgetAction.bdist_triangle' depends on axioms: [propext, Classical.choice, Quot.sound]
'EndoGauge.BudgetAction.bdist_symm_le' depends on axioms: [propext, Classical.choice, Quot.sound]
'EndoGauge.BudgetAction.cycle_certificate' depends on axioms: [propext, Classical.choice, Quot.sound]
'EndoGauge.BudgetAction.dist_sub_le_bdist' depends on axioms: [propext, Classical.choice, Quot.sound]
'EndoGauge.linearBudget' depends on axioms: [propext, Classical.choice, Quot.sound]
```

## Huellas SHA-256

| Fichero | SHA-256 |
|---|---|
| `lean/EndoGauge/Axioms.lean` | `74d29691d2e2ebc13dd969d761f2d3f01b84174e33384cfc4a3980e2a6c07c7a` |
| `lean/EndoGauge/Band.lean` | `44861de357ddd25d2d9acbc8f9fdad6b34bcf57ac583a88f5b6144c37421f121` |
| `lean/EndoGauge/Certificates.lean` | `c69d12c982aac0444693f001d4eefdb876b215a59bb4aa6580e7d5860b9c338a` |
| `lean/EndoGauge/Ghost.lean` | `1044cd147b0b128be515b2e71bab90cee5187b7436cfcbce64ffccacc19ab997` |
| `lean/EndoGauge/Information.lean` | `cda850be28e4b28a99fb21ef90a6b416dbf282c24bb23426398e0c70b5390033` |
| `lean/EndoGauge/Ratio.lean` | `ab2fbc27f25490739ce549de33fca0941defdb15982ffcdfaaba8b9394672797` |
| `lean/EndoGauge/ScaleGauge.lean` | `60a4c9dc320f005a422ac75012a63494905daf88cd7b2f4582f88110765cf31b` |
| `lean/EndoGauge/Shading.lean` | `ccdf183bcbf7b716b2e7adc509511d267db071747a9474f3bf55ba3e0b8a5d66` |
| `lean/EndoGauge.lean` | `d9b3735dd69ad43eb7260649216e01be66adfa34364105cfb0734036f1b48635` |
