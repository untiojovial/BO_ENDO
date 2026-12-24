"""Builds docs/PHASE1_DISCOVERY.md and docs/ERRATA_AND_KILLS.md from results/phase1/*.json."""
import json
from common import ROOT

L = {k: json.loads((ROOT / f"results/phase1/exp1{k}.json").read_text()) for k in "abcde"}
A, B, C, D, E = (L[k] for k in "abcde")


def es(x, n=2):
    return f"{x:.{n}f}".replace(".", ",")


def band(tm, th):
    return next(r for r in A["band_ratio"] if r["theta_max"] == tm and r["theta"] == th)


b6050, b7050 = band(60, 50), band(70, 50)
bt = "\n".join(f"| {tm}° | {th}° | {es(band(tm, th)['low_dmin3'], 3)} | {es(band(tm, th)['up'], 3)} |" for tm, th in ((60, 15), (60, 30), (60, 50), (70, 30), (70, 50), (80, 50)))
T = B["table"]
i3 = B["deltas"].index(3.0)
st = "\n".join(f"| {n} | {es(T['lateral/'+k]['exponent_std'])} | {es(T['axial/'+k]['exponent_std'])} | {es(100*T['lateral/'+k]['std_scale'][i3],1)} % | {es(100*T['lateral/'+k]['bounded_error'][i3],0)} % |" for n, k in (("Un LED", "single"), ("Dos opuestos, fundidos", "pair"), ("Anillo de tres, fundido", "ring3"), ("Anillo de cuatro, fundido", "ring4")))
sh = "\n".join(f"| {l} | " + " | ".join(f"{es(x,1)} / {es(y,1)}" for x, y in zip(D["normalised"]["train_psnr"][str(l)], D["normalised"]["test_psnr"][str(l)])) + " |" for l in range(4))
sf = E["surface_reconstruction"]; j3 = sf["deltas"].index(3.0)
sft = "\n".join(f"| {n} | {es(sf['layouts'][k]['exponent'])} | {es(100*sf['layouts'][k]['median_std_log_depth'][j3],1)} % |" for n, k in (("Anillo coplanar, K = 3", "K3"), ("Anillo coplanar, K = 4", "K4"), ("Anillo coplanar, K = 6", "K6"), ("K = 4 con un LED desplazado δ/2 en el eje", "K4_staggered")))
c3 = next(r for r in E["scale_std_comparison"] if r["delta"] == 3.0)
an = C["anchored"]
ant = "\n".join(f"| {es(r['ell'],0)} | {es(r['axial'],1)} | {es(r['lateral'],1)} | {es(r['roll_deg'],1)}° |" for r in an)
pp = A["polyp_pair"]; W = pp["transverse_width_mm"]
inc = A["incidence_needed_deg"]
fit = "\n".join(f"| {r['theta_max']}° | {es(r['gap_deg'],1)}° | {es(r['angular_diameter_4mm_deg'],1)}° | {'sí' if r['fits'] else 'no'} |" for r in A["ratio_2p5_location"])
fa = A["free_albedo_limit"][0]

disc = f"""# Fase 1 — Descubrimiento, falsación y decisión

Documento generado por `experiments/build_phase1_docs.py` a partir de `results/phase1/`. Las hipótesis descartadas están en [`ERRATA_AND_KILLS.md`](ERRATA_AND_KILLS.md). Escenario de referencia: tubo de radio 20 mm.

## Dictamen

**GO, con alcance corregido.** Se fijan cinco teoremas. Tres afirmaciones centrales de la especificación resultan falsas y se sustituyen por enunciados más precisos.

| | Teorema retenido | Sustituye a |
|---|---|---|
| T1 | Pares de «colones fantasma» en forma cerrada, con perfil azimutal arbitrario | 1B |
| T2 | Banda exacta de ambigüedad y selección de la solución maximal por el término de suavidad | 1B.3 y 1C |
| T3 | La información de escala la fija el primer multipolo no nulo de la constelación de LED | 2B |
| T4 | Clasificación de la ambigüedad residual de las razones y diseño del anillo | 4A.2 y 4B |
| T5 | Error de pose minimax bajo anclaje elástico | 3A |

Como resultados secundarios quedan los certificados con presupuesto (3B) y la ley de compensación por armónicos esféricos (3C).

## Exp. 1A — Colones fantasma

**Forma cerrada. [DEM] [NUM]** Para todo perfil $g\\in C^1(S^1)$ suficientemente pequeño, las dos superficies
$$\\frac{{R^2}}{{x^2+y^2}}\\pm\\frac{{g(\\varphi)}}{{z^2}}=1$$
producen exactamente la misma imagen con el mismo albedo constante, la misma potencia y la misma ganancia. Residuo relativo máximo de la ecuación a 60 dígitos: {A['closed_form_pair_max_relative_residual']}.

- La construcción no requiere características ni argumentos de perturbación, y la familia es de dimensión infinita. Responde a la cuestión que Breuß et al. (2012) dejan indicada sobre ambigüedades no axisimétricas.
- EDO axisimétrica: coherencia entre 35 y 45 dígitos de {A['axisymmetric_ode']['self_consistency']}.
- Problema de Cauchy bidimensional con borde perturbado un 4 %: residuo relativo {A['cauchy_2d']['max_relative_equation_residual']:.1e}, discrepancia independiente del gradiente {A['cauchy_2d']['max_relative_gradient_mismatch']:.1e}, jacobiano mínimo {es(A['cauchy_2d']['min_jacobian'])} (sin cáusticas).

**Banda exacta. [DEM] [NUM]** Cociente entre la profundidad de un fantasma y la real, con la pared a 3 mm o más de la lente en el borde del campo:

| Semicampo | θ | Mínimo | Máximo |
|---|---|---|---|
{bt}

La anchura relativa decae como $\\tan^p\\theta$ con $p={es(A['decay_exponent_width_vs_tan'])}$ (teórico: 2). **La ambigüedad se concentra cerca de la cámara y desaparece en profundidad.** Este hecho limita el alcance de la tesis de partida.

**Pólipos. [NUM]** Un par exacto de colones con pólipo no crítico tiene anchuras transversales de {es(W['near'],1)} mm y {es(W['far'],1)} mm (cociente {es(pp['width_ratio'])}), con discrepancia relativa de imagen {pp['max_relative_image_mismatch']:.1e}. La ambigüedad basta para cruzar el umbral de 10 mm, no para confundir 4 mm con 10 mm.

**Selección. [DEM] [NUM]** Sobre el conjunto de pérdida nula, el término de suavidad de LightDepth decrece estrictamente hasta la solución **maximal**, con cualquier peso positivo. El sesgo en el borde es $1/\\sqrt{{\\sin\\theta_{{\\max}}}}-1$: {es(100*A['selection'][0]['rim_depth_bias'],1)} % para 45°, {es(100*A['selection'][2]['rim_depth_bias'],1)} % para 60° y {es(100*A['selection'][4]['rim_depth_bias'],1)} % para 70°. Con albedo libre y peso tendente a cero se llega al mismo límite: sesgo logarítmico {es(fa['log_shape_bias'],4)} frente a {es(fa['maximal_ghost'],4)}.

## Exp. 1B — Condicionamiento de la escala

Cuatro vistas rígidas, {B['n_points']} puntos, ruido relativo del {es(100*B['sigma'],0)} %, ganancia libre por fotograma y albedo libre por punto. Errores para δ = 3 mm y vistas no axiales.

| Iluminación | Exponente de δ (no axial) | Exponente de δ (axial) | Desv. típica de escala | Error con sesgo acotado del {es(100*B['eps'],0)} % |
|---|---|---|---|---|
{st}

**[DEM] [NUM]** El paso de $d/\\delta$ a $(d/\\delta)^2$ existe, pero su causa no es la geometría tubular axial, sino la **anulación del momento dipolar** cuando varias fuentes simétricas se encienden a la vez. Un único LED conserva el orden 1 también en vista axial.

- Una sola vista con albedo libre: información {B['single_view_information']:.0f}.
- Tres vistas genéricas con normales desconocidas: información {B['three_generic_views_free_normals']:.0f}, frente a {es(B['three_generic_views_known_normals'],0)} con normales conocidas.
- Con la distancia, a fuente fija: exponentes {es(B['std_vs_distance']['exponent_single'])} (un LED) y {es(B['std_vs_distance']['exponent_ring3'])} (anillo fundido).

## Exp. 1C — Pose y deformación

**Sin anclaje [CONOCIDO]:** los movimientos rígidos tienen energía elástica nula, por lo que el error de pose no está acotado. **Con anclaje a distancia ℓ [DEM] [NUM]:** el radio minimax es $\\sup\\{{\\|\\xi\\|:\\tfrac12\\xi^\\top K\\xi\\le\\Lambda\\}}$, con $K$ la rigidez condensada. Presupuesto equivalente a una deformación axial uniforme del 5 %:

| ℓ (mm) | Axial (mm) | Lateral (mm) | Giro |
|---|---|---|---|
{ant}

Exponentes del error axial: Λ {es(C['exponents']['axial_budget'])}, ℓ {es(C['exponents']['axial_length'])}, R {es(C['exponents']['axial_radius'])}, h {es(C['exponents']['axial_thickness'])}. La pose de mínima energía alcanza el óptimo (cociente {es(C['estimator_worst_case_over_radius']['minimum_energy'],3)}). Los desplazamientos laterales grandes de la tabla exceden el régimen lineal y solo indican el orden de magnitud.

## Exp. 1D — Compensación por armónicos esféricos

PSNR óptimo en dB (entrenamiento / vistas nuevas) con toda la geometría desplazada en profundidad:

| Grado L | 0 % | 5 % | 10 % | 20 % | 30 % |
|---|---|---|---|---|---|
{sh}

**[DEM] [NUM]** El residuo escala con la apertura angular α como $\\alpha^{{p}}$, con p = {es(D['residual_exponent_in_aperture']['0'])}, {es(D['residual_exponent_in_aperture']['1'])} y {es(D['residual_exponent_in_aperture']['2'])} para L = 0, 1 y 2 (teórico: 1, 3 y 5). Estos exponentes corresponden a direcciones de vista contenidas en un círculo máximo; con apertura bidimensional el exponente es L + 1 (véase K-13).

## Exp. 1E — Razones entre LED

Dimensión de la ambigüedad residual a primer orden, en malla 12 × 12:

| Constelación | Dimensión |
|---|---|
| K = 2 | {E['first_order_gauge_dimension']['K2/m12']} (crece con la malla: infinita) |
| K = 3, 4, 6 coplanares | {E['first_order_gauge_dimension']['K3/m12']} (modo $1/d\\mapsto 1/d+C/\\cos^2\\theta$) |
| K = 4 con un LED desplazado en el eje | {E['first_order_gauge_dimension']['K4_staggered/m12']} |

Superficie completamente libre, albedo libre, una sola imagen por LED, ruido del {es(100*sf['sigma'],0)} % y exposición total fija; δ = 3 mm:

| Constelación | Exponente de δ | Desv. típica mediana de profundidad |
|---|---|---|
{sft}

**La coplanaridad es la obstrucción.** Desplazar una sola fuente {es(1.5,1)} mm a lo largo del eje reduce el error mediano en un factor {es(sf['layouts']['K4']['median_std_log_depth'][j3]/sf['layouts']['K4_staggered']['median_std_log_depth'][j3],1)} frente al anillo coplanar de cuatro.

Si la forma se conoce salvo escala, un solo fotograma modulado (K = 3, δ = 3 mm) da un error de escala del {es(100*c3['modulated_K3_one_frame'],1)} %, comparable al {es(100*c3['single_led_4_rigid_views'],1)} % de un LED con cuatro vistas rígidas e inferior al {es(100*c3['fused_ring3_4_rigid_views'],1)} % del anillo fundido.

## Límites

- Todo es sintético, lambertiano, sin interreflexiones ni sombras proyectadas.
- Los porcentajes de 1B y 1E dependen del número de puntos y del ruido supuesto; los exponentes no.
- La Fase 1 aporta evidencia numérica. Las demostraciones completas corresponden a la Fase 2.
"""

kill = f"""# Errores, descartes y acotaciones

Documento generado por `experiments/build_phase1_docs.py`. Registro de afirmaciones de la especificación que se han refutado, acotado o reatribuido. Las correcciones bibliográficas A-01 a A-09 están en [`PRIORITY_AUDIT.md`](PRIORITY_AUDIT.md).

| N.º | Afirmación de partida | Estado | Motivo |
|---|---|---|---|
| K-01 | La reducción esférica es un resultado nuevo | **Reatribuida** | Breuß et al. (2012), ec. (3.6). Se conserva como lema |
| K-02 | Con albedo conocido, un pólipo de 4 mm puede confundirse con otro de más de 10 mm | **Refutada** | Ver detalle |
| K-03 | El sesgo de LightDepth procede del intercambio libre entre albedo y profundidad, regido por $\\lambda_\\rho/\\lambda_d$ | **Refutada** | LightDepth fija la luminancia del albedo; con peso tendente a cero el sesgo no desaparece |
| K-04 | En vista tubular axial, un LED descentrado se degrada a $(\\delta/d)^2$ | **Refutada** | Exponente medido {es(T['axial/single']['exponent_std'])}. La degradación procede de la simetría de las fuentes fundidas |
| K-05 | La imposibilidad de escala con luz colocalizada es nueva | **Reatribuida** | EndoMetric (2025), §3 |
| K-06 | El error de pose está acotado en función de $(\\Lambda,R/L,h)$ | **Refutada sin anclaje** | Los movimientos rígidos no almacenan energía |
| K-07 | Existe el cociente por $\\mathrm{{Diff}}_{{\\le\\Lambda}}\\ltimes SE(3)$ | **Refutada** | El conjunto no es cerrado bajo composición |
| K-08 | Con K ≥ 2 LED se rompen simultáneamente todas las ambigüedades | **Refutada** | K = 2: dimensión infinita. K ≥ 3 coplanares: queda un parámetro a primer orden |
| K-09 | El polígono regular en el borde es el óptimo para K = 2, 3, 4 | **Acotada** | Óptimo en el plano para K ≥ 3; con K = 2 el valor mínimo es nulo. Ningún anillo coplanar fija la profundidad a primer orden |
| K-10 | Con grado L ≥ 1 la pérdida de renderizado permanece arbitrariamente cerca del óptimo mientras el error crece | **Acotada** | Depende de la apertura angular y de la frecuencia de la textura; compatible con la ventana de Wang y Miller (2026) |
| K-11 | Linealizar el sesgo de regularización alrededor del cilindro | **Descartada** | Hipótesis propia. Sobrestimaba el sesgo en un factor cercano a cinco; el límite correcto es la solución maximal |
| K-12 | Tres vistas o menos anulan siempre la información si las normales son libres | **Acotada** | Hipótesis propia. Solo para centros de cámara no alineados; con trayectoria rectilínea la información es positiva |
| K-13 | El residuo de los armónicos escala como $\\alpha^{{2L+1}}$ | **Acotada** | Hipótesis propia, detectada en la Fase 2. Solo para vistas en un círculo máximo; con apertura bidimensional el exponente es $L+1$, por los modos azimutales de orden superior a $L$ |
| K-14 | Un fotograma con el anillo modulado informa más que ocho vistas del anillo fusionado, siempre (H2.3) | **Refutada** | Hipótesis propia, congelada en el protocolo. Falla en 1 de 5 vídeos: una sola vista cercana domina la información del anillo fusionado. Véase `CAMPAIGN_RESULTS.md` |
| K-15 | La ambigüedad fotométrica hace inútil un solo LED colocalizado para medir pólipos | **Refutada en el caso calibrado** | Con radiometría conocida y albedo constante el error mediano de diámetro es de un 3 %. El daño grave exige albedo o ganancia desconocidos, incidencia rasante o cercanía al borde |
| K-16 | El banco 1 mide el diámetro dentro de la ventana reconstruida en todas las escenas | **Defecto propio** | En 3 de 30 semillas un borde del pólipo cae fuera y se extrapola. Detectado tras congelar; se comunica sin excluir casos |
| K-17 | La cota superior de la banda vale en cualquier punto de una pared escaneada | **Acotada** | Hipótesis propia, corregida antes de congelar. Los pliegues que ocluyen rompen la continuidad (corolario 3.9(c)) |
| K-18 | Que tres LED coplanares dejan a lo sumo un parámetro libre es nuevo | **Reatribuida** | Se deduce de Mecca et al. (2014), teorema 7.1, leído en texto completo en la Fase 5. Se conserva que el parámetro existe, su forma y el caso no coplanar |
| K-19 | La selección de la solución maximal es nueva o se debe a Breuß et al. | **Reatribuida** | Es la restricción de estado de Prados y Faugeras (2005). Su condición suficiente, profundidad creciente hacia el borde, falla en un tubo. Se conserva que la regularización elige la misma solución |

## K-02 en detalle

A potencia, ganancia y albedo conocidos, toda superficie compatible cumple $d'/d\\le(\\cos\\alpha)^{{-1/2}}$, con $\\alpha$ el ángulo de incidencia real. **[DEM]** Aumentar el tamaño aparente exige por tanto una incidencia mínima:

| Aumento | Incidencia necesaria |
|---|---|
| 4 → 5 mm | {es(inc['4->5'],1)}° |
| 9 → 10 mm | {es(inc['9->10'],1)}° |
| 4 → 10 mm | {es(inc['4->10'],1)}° |
| 4 → 11 mm | {es(inc['4->11'],1)}° |

También se comprobó la confusión máxima entre dos fantasmas cualesquiera de la banda. Un cociente de 2,5 solo se alcanza junto al borde del campo, donde un pólipo de 4 mm no cabe:

| Semicampo | Franja disponible | Diámetro angular de 4 mm | ¿Cabe? |
|---|---|---|---|
{fit}

**Qué sigue siendo cierto.** Si el producto $\\rho L_0 g$ es desconocido, la confusión 4 ↔ 11 mm es inmediata: basta multiplicarlo por $(11/4)^2\\approx{es((11/4)**2)}$. Esa ambigüedad es la escala global, ya conocida. El manuscrito debe distinguir ambos casos en toda figura o frase sobre pólipos.
"""
(ROOT / "docs/PHASE1_DISCOVERY.md").write_text(disc)
(ROOT / "docs/ERRATA_AND_KILLS.md").write_text(kill)
print("ok")
