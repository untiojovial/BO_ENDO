"""Builds docs/ADVERSARIAL_MATH_AUDIT.md from results/phase2/audit.json."""
import json
from common import ROOT

A = json.loads((ROOT / "results/phase2/audit.json").read_text())


def es(x, n=2):
    return f"{x:.{n}f}".replace(".", ",")


def sci(x):
    m, e = f"{x:.1e}".split("e")
    return f"${m.replace('.', '{,}')}\\cdot10^{{{int(e)}}}$" if x else "0"


B, D, P = A["band"], A["design"], A["pixel_information"]
br = "\n".join(f"| {('lambertiana' if r['ks'] == 0 else 'lóbulo ' + es(100*r['ks'],0) + ' %, exponente ' + str(r['exponent']))} | {sci(r['image'])} | {sci(r['strip'])} | {es(r['min_jac'])} | {es(100*r['depth_change'],1)} % |" for r in A["brdf_ghosts"])
mx = "\n".join(f"| {r['n']} | {es(100*r['axisymmetric_error'],2)} % | {sci(r['pair_min_excess'])} |" for r in A["maximal"])
cy = "\n".join(f"| {r['theta']}° | {es(r['normalised'],4)} | {es(r['predicted'],4)} |" for r in P["cylinder"])
shr = "\n".join(f"| {r['L']} | {es(r['exponent'])} | {r['L']+1} | {es(r['great_circle'])} | {2*r['L']+1} |" for r in A["sh"]["aperture"])
nu = A["unknown_gain_nullity"]
dv = P["max_deviation_relative_to_K6"]
so = A["sensitivity_remainder_order"]

doc = f"""# Auditoría matemática adversarial

**Fase 2.** Documento generado por `experiments/build_phase2_docs.py` a partir de `results/phase2/audit.json`. Cada demostración de [`THEORY.md`](THEORY.md) se examina con la pregunta «¿qué paso podría fallar?». Donde el paso falla, se corrige el enunciado, no la redacción.

## Dictamen

**GO.** Los cinco teoremas y las dos proposiciones secundarias resisten el examen con las hipótesis que ahora se declaran. Ocho enunciados se modificaron durante la auditoría.

## 1. Correcciones introducidas por la auditoría

| N.º | Dónde | Problema detectado | Corrección |
|---|---|---|---|
| M-01 | 2.5 | Con $\\bar v\\in C^2$ la imagen es solo $C^1$ y el hamiltoniano no basta para un flujo característico $C^1$ | Se exige $\\bar v\\in C^3$ |
| M-02 | 3.2(a) | La prueba inicial usaba el máximo de $v-v_{{\\rm up}}$ y exigía $v\\in C^1$ | Prueba por meridianos; ahora admite superficies Lipschitz con pliegues |
| M-03 | 3.2(b) | La cota inferior es falsa sin fijar la topología: existe la rama creciente | Hipótesis $\\partial_\\theta v\\le0$ en el borde interior |
| M-04 | 3.6 | La selección maximal solo estaba probada en la clase axisimétrica | Se prueba para cualquier imagen; el término anisótropo de LightDepth queda restringido a la clase axisimétrica |
| M-05 | 4.4 | «Una sola vista da información nula» es falso si se encienden varias emisiones por separado | Se enuncia por fotograma (fila), no por pose |
| M-06 | 5.3 | Con $K=2$, una ganancia relativa desconocida **añade** ambigüedad | Se da la solución explícita |
| M-07 | 5.4 | La cota del resto no acota su derivada | Se usa la analiticidad de su desarrollo |
| M-08 | 7.1 | El exponente $2L+1$ de la Fase 1 no vale con apertura bidimensional | Exponente $L+1$ y cota inferior exacta de Bessel (K-13) |

## 2. Examen por enunciado

### 1.1–1.3. Reducción esférica
- *Regularidad.* Solo interviene $\\nabla d$: basta diferenciabilidad. No se usa la curvatura.
- *Orientación.* $c>0$ es automático en un grafo radial, de modo que no hay sombras propias con fuente colocalizada.
- *Punto débil.* 1.3 exige $Q\\in C^1$. Con pliegues, la incidencia frontal puede ocurrir sin punto crítico de $Q$; por eso 1.3 no se usa en 3.2(a) ni en 3.6.

### 2.1–2.4. Pares fantasma
- *¿Se oculta una condición de contorno?* No. La identidad es puntual, algebraica en las primeras derivadas.
- *¿Hay choques?* La forma cerrada no usa características, luego la cuestión no se plantea.
- *¿Es trivial la familia?* $b$ no es múltiplo de $a$: no es un cambio de escala. Breuß et al. (2012) dan una familia uniparamétrica y dejan abierta la existencia de soluciones no axisimétricas.
- *Límite real.* $|g|<R^2\\cot^2\\theta_{{\\max}}$ se anula cuando $\\theta_{{\\max}}\\to90^\\circ$: en ópticas de gran angular la familia (2.2) es pequeña.

### 2.5. Imagen prescrita y BRDF general
- *Choques.* El teorema es local en $h$: garantiza ausencia de cáusticas para perturbaciones pequeñas en **todo** el anillo, no para perturbaciones arbitrarias. El tamaño admisible no se cuantifica en general.
- *Comprobación directa* con borde no axisimétrico y tres reflectancias:

| Reflectancia | Discrepancia de imagen | Condición de banda | Jacobiano mínimo | Cambio máximo de profundidad |
|---|---|---|---|---|
{br}

- *Especularidad.* La conclusión cubre lóbulos colocalizados. No cubre agua o moco con normales distintas de la del tejido.
- *Viñeteo.* Es un factor $V(u)$ común a todas las superficies candidatas. Un error en su calibración equivale a un error en $Q$, no a una ambigüedad nueva.

### 3.1–3.4. Banda exacta
- *Singularidad de la raíz en $2v=Q$.* $\\mathcal G$ no es Lipschitz allí. La unicidad se obtiene por monotonía, y solo hacia dentro; hacia fuera es falsa.
- *Fubini.* La cota por meridianos usa que una función Lipschitz satisface la desigualdad c.t.p. en casi todo meridiano, y la continuidad la extiende.
- *Falsación.* {B['random_ghosts']} superficies no axisimétricas aleatorias con la imagen exacta del cilindro: {B['violations']} violaciones de la banda.
- *Cotas (3.1).* Holgura mínima frente a la banda exacta, para semicampos de 30° a 85°: {sci(B['closed_form_min_slack'][0])} (inferior) y {sci(B['closed_form_min_slack'][1])} (superior), es decir, igualdad en el borde salvo redondeo y ninguna violación.
- *Límite real.* No se admiten oclusiones. Las haustras profundas quedan fuera del teorema.

### 3.5–3.8. Aumento y selección
- *¿Existe $v_{{\\max}}$ en la clase?* Sí: Perron da una solución Lipschitz. No es necesariamente $C^1$; el minimizador puede tener pliegues.
- *¿Es una tautología que la suavidad prefiera la superficie lejana?* No: $|\\nabla d|$ decrece con $v$ **porque** la imagen está fijada. Sin esa restricción el mínimo es $d$ constante.
- *Comprobación.* Esquema monótono de primer orden, independiente de la prueba. Error frente a $v_{{\\rm up}}$ y exceso mínimo relativo de $v_{{\\max}}$ sobre un par fantasma no axisimétrico:

| Nodos en θ | Error axisimétrico | Exceso mínimo sobre el par |
|---|---|---|
{mx}

  El error se reduce a la mitad al doblar la malla. El último exceso es negativo por debajo del error de discretización.
- *Límite real.* El resultado describe minimizadores globales. No predice el comportamiento de una red ni de un optimizador detenido antes de converger.

### 4.1–4.5. Escala
- *Orden del resto de (4.2), medido.* Un LED: {es(so['single'])} (teórico 2). Anillo de tres: {es(so['ring3'])} (teórico 3). Pareja opuesta: {es(so['pair'])}; la simetría central anula además el orden 3.
- *Hipótesis favorable.* 4.4 supone conocidas la forma y las poses. Es una cota superior de la información: ningún sistema SLAM con esas mismas ganancias y albedos libres puede superarla.
- *Independencia del ruido.* El suavizado, la compresión y la cuantificación correlacionan el ruido. Cambian las constantes, no los exponentes.
- *4.5 es exacta, no infinitesimal.* Escenas con escala alterada un 10 % y tres fotogramas: discrepancia de imagen {sci(A['free_normals']['image_mismatch'])}. El precio es un giro de normales de hasta {es(A['free_normals']['max_normal_change_deg'],0)}°, incompatible con la forma real: la proposición afecta a métodos que estiman normales por punto sin imponer integrabilidad.

### 4.6. Error minimax
- *Dualidad.* La forma cerrada (4.4) coincide con el programa lineal en todos los casos probados; error relativo máximo {sci(A['radius']['max_rel_error'])}.
- *Límite real.* (4.4) es exacta para el modelo linealizado. Valores de $E_{{\\min}}$ cercanos a la unidad indican pérdida de la escala, no una cifra de error.

### 5.1–5.4. Razones
- *Cota (5.2).* {A['remainder']['samples']} configuraciones aleatorias: cociente máximo entre resto y cota {es(A['remainder']['max_ratio_to_bound'],3)}.
- *Ganancias desconocidas.* Dimensión del núcleo con ganancias conocidas y libres: $K=3$: {nu['K3']['known_gains']} y {nu['K3']['free_gains']}; $K=4$: {nu['K4']['known_gains']} y {nu['K4']['free_gains']}; escalonado: {nu['staggered']['known_gains']} y {nu['staggered']['free_gains']}. Para $K=2$, la solución explícita satisface la ecuación con residuo {sci(A['two_led_gain_ghost_residual'])}.
- *¿Ambigüedad exacta o de primer orden?* De primer orden. Con $\\delta$ finito la familia $C_0/(m\\cdot x)^2$ se rompe a orden $\\delta^2$. El manuscrito no debe llamarla ambigüedad exacta.

### 5.5–5.7. Información y diseño
- *Fórmulas frente al jacobiano exacto.* Desviación máxima relativa: $K=3$ {sci(dv['3'])}; $K=4$ {sci(dv['4'])}; $K=5$ {sci(dv['5'])}; $K=6$ {sci(dv['6'])}. La de $K=5$ es mayor porque el armónico 3 se confunde con el $-2$ a orden siguiente.
- *Ángulo ciego del cilindro.* Información normalizada por $(\\delta/d)^4$:

| θ | Exacta | Predicha |
|---|---|---|
{cy}

- *Diseño.* {D['samples']} constelaciones aleatorias: mejor $\\lambda_{{\\min}}$ {es(D['best_random_lambda_min'],3)} frente al óptimo 0,5; mejor cociente con la cota (5.6) {es(D['best_random_ratio_to_bound'],3)}, nunca por debajo de 1.
- *Punto débil.* La optimalidad se refiere al criterio píxel a píxel con exposición total fija. No incluye sombras, saturación ni la geometría del cabezal.

### 6.1–6.4. Pose y certificados
- *Radio minimax.* {A['pose']['trials']} problemas aleatorios: el error del estimador de mínima energía no supera el radio (máximo {es(A['pose']['max_error_over_radius'],3)}) y el caso extremal lo alcanza ({es(A['pose']['attained'],6)}).
- *Punto débil.* $B$ representa lo observable. Si las imágenes no fijan la forma visible, el radio crece: 6.1 con $K$ condensada es una cota inferior del error real.
- *Certificados.* {A['certificates']['trials']} ternas aleatorias con presupuestos aleatorios: {sum(A['certificates']['violations'].values())} violaciones de las cuatro desigualdades.
- *Trivialidad.* La proposición 6.3 es elemental. Se presenta como herramienta, no como aportación principal.

### 7.1. Armónicos esféricos

| L | Exponente, apertura 2D | Teórico | Exponente, círculo máximo | Teórico |
|---|---|---|---|---|
{shr}

- *Cota (7.1).* Cociente residuo/cota en aperturas amplias entre {es(A['sh']['wide_min_ratio'],3)} y {es(A['sh']['wide_max_ratio'],3)}: nunca inferior a 1 y poco conservadora.
- *Redondeo.* El exponente medido para $L=3$ en el círculo máximo está afectado por la precisión doble.

## 3. Lo que esta teoría no demuestra

1. Que un sistema concreto (LightDepth, LightNeuS, NR-SLAM, EndoGSLAM) falle en datos clínicos.
2. Que la ambigüedad persista con interreflexiones. En una cavidad la luz indirecta depende de la forma global y podría romperla o deformarla.
3. Que la constelación óptima sea fabricable en un colonoscopio comercial.
4. Unicidad de la reconstrucción con LED no coplanares fuera del régimen $\\delta\\ll d$.
"""
(ROOT / "docs/ADVERSARIAL_MATH_AUDIT.md").write_text(doc)
print("ok")
