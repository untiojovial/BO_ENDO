"""Generates docs/CAMPAIGN_RESULTS.md from results/phase4/ (every hypothesis, supported or not)."""
import json

import phase4_lock
from common import ROOT

L = lambda n: json.loads((ROOT / f"results/phase4/{n}.json").read_text())
S, H23, WIN = L("summary"), L("posthoc_h23"), L("posthoc_window")
B1, B2, B3, B4, H = S["bench1"], S["bench2"], S["bench3"], S["bench4"], S["hypotheses"]


def es(x, n=2):
    return f"{x:.{n}f}".replace(".", ",")


def pc(x, n=1):
    return es(100 * x, n) + " %"


def bands(v):
    return " / ".join(pc(x, 0) for x in v)


lay = {l: B1["layouts"][f"{l}/0.1"] for l in ("one_known", "K2", "K3", "K4", "K4_staggered")}
name = dict(one_known="1 LED, radiometría conocida", K2="2 LED", K3="3 coplanares", K4="4 coplanares", K4_staggered="4 escalonados")
G, C, O, P, F = B1["real_geometry"], B1["certified"], B3["odometry"], B3["power"], B3["false_alarm"]
obs = {
    "H1.1": " > ".join(pc(lay[l]["diameter_error"]) for l in ("K2", "K3", "K4", "K4_staggered")),
    "H1.2": f"{C['contained']} de {C['n']}",
    "H1.3": f"{es(G['pointwise_violations'], 0)} violaciones; {pc(G['lower_coverage'], 2)}; {pc(G['upper_coverage_clear'], 3)}",
    "H1.4": f"{pc(G['upper_coverage'])} frente a {pc(G['upper_coverage_clear'], 3)}",
    "H2.1": "; ".join(f"{k} {es(v)}" for k, v in B2["exponents"].items()),
    "H2.2": f"{pc(B2['efficiency_fraction'], 0)} de {B2['efficiency_n']} casos; cociente mediano {es(B2['efficiency_median'], 3)}",
    "H2.4": pc(B2["specular_fraction"], 0) + " de los vídeos, justo en el umbral",
    "H3.1": f"máximo {es(max(t['minimum_energy_max'] for t in B3['tube'].values()), 4)} del radio; la peor lo alcanza",
    "H3.2": f"{O['rigid']['rigid_ate']:.1e} mm",
    "H3.3": " < ".join(es(O[l]["rigid_ate"], 3) for l in ("low", "med", "high")) + " mm (medianas)",
    "H3.4": f"{es(B3['centreline_hidden_rms_median'])} mm frente a {es(O['high']['hidden_rms'])} mm (mediana de `high`)",
    "H3.5": f"{B3['false_alarms_within_budget'][0]} de {B3['false_alarms_within_budget'][1]} falsas alarmas; {B3['certified_violations']} de {B3['certified_statements']} afirmaciones falsas; rígido en `high`: {pc(F['high']['alarm'][0], 0)}",
    "H3.6": f"{pc(P['outliers/0.1']['detect'][2], 0)} y {pc(P['scale/0.1']['detect'][2], 0)}",
    "H4.1": f"pérdida máxima {es(B4['worst_loss_H41'])} dB",
    "H4.2": f"{pc(B4['inversion_fraction']['train_psnr'], 0)} en entrenamiento, {pc(B4['inversion_fraction']['heldout_psnr'], 0)} en vistas reservadas",
    "H4.3": f"pérdida mínima {es(B4['pose_loss_min'])} dB",
}
row23 = {x["clip"]: x for x in H23}
R2 = [x for x in L("bench2")["scale"] if x["delta"] == 3.0]
dev = json.loads((ROOT / "experiments/phase4_config.json").read_text())["clips"]["development"]
clips = sorted({x["clip"] for x in R2} - set(dev))
cr = {c: {x["layout"]: x["crlb"] for x in R2 if x["clip"] == c} for c in clips}
wins = sum(v["ring3_modulated"] < v["ring3"] for v in cr.values())
obs["H2.3"] = f"{wins} de {len(clips)} vídeos"
stmt = {
    "H1.1": "El error de diámetro ordena K2 > K3 > K4 > escalonado", "H1.2": "El intervalo certificado contiene el diámetro", "H1.3": "Banda válida en geometría escaneada (superior, en puntos despejados)", "H1.4": "Las oclusiones rompen la cota superior",
    "H2.1": "Exponentes 1 y 2 en δ", "H2.2": "El estimador alcanza la cota de Cramér–Rao", "H2.3": "Un fotograma modulado supera a 8 vistas del anillo fusionado, en todos los vídeos", "H2.4": "Los cocientes modulados sesgan menos ante brillo especular",
    "H3.1": "El estimador de mínima energía no supera el radio y éste se alcanza", "H3.2": "Sin deformación, odometría exacta", "H3.3": "El ATE crece con la deformación radial", "H3.4": "La línea central oculta más pose que la contracción radial intensa", "H3.5": "Con presupuesto suficiente, sin falsas alarmas", "H3.6": "Con r = 0,1 se ve el fallo local y no la escala",
    "H4.1": "Radio 20 % erróneo casi gratis con recorrido corto", "H4.2": "Geometría errónea y grado 3 superan a la correcta y grado 0", "H4.3": "El ruido de pose sí se ve"}
D = ["# Resultados de la campaña congelada (Fase 4)", "",
     "Documento generado por `experiments/build_campaign_docs.py` a partir de `results/phase4/`. Protocolo: [`PROTOCOL_EXPERIMENTS.md`](PROTOCOL_EXPERIMENTS.md).", "",
     f"- Huella del protocolo: `{phase4_lock.verify()}`. Verificada antes de ejecutar y antes de analizar.",
     f"- **{sum(H.values())} de {len(H)} hipótesis se sostienen. No se sostiene: {', '.join(k for k, v in H.items() if not v)}.**", "- No se ha modificado ningún umbral ni ha habido enmiendas al protocolo.", "",
     "## Dictamen", "", "**GO a la Fase 5.** El núcleo teórico (ambigüedad, órdenes de escala, diseño y radio minimax) se comporta como se predijo. El manuscrito debe comunicar H2.3 como predicción fallida y no puede presentar ningún resultado como validación con imágenes reales: la fotometría es simulada.", "",
     "## Hipótesis", "", "| | Enunciado | Observado | ¿Se sostiene? |", "|---|---|---|---|"]
D += [f"| {k} | {stmt[k]} | {obs[k]} | {'sí' if v else '**no**'} |" for k, v in H.items()]
D += ["", "## H2.3: por qué falla", "",
      f"La predicción se cumple en {wins} de {len(clips)} vídeos. Análisis posterior a la campaña, exploratorio (`experiments/posthoc_h23.py`):", "",
      "| Vídeo | Anillo fusionado, 8 vistas | Modulado, 1 fotograma | Profundidad media de la vista más cercana | Información que aporta la vista dominante |", "|---|---|---|---|---|"]
D += [f"| `{c}` | {pc(cr[c]['ring3'])} | {pc(cr[c]['ring3_modulated'])} | {es(row23[c]['mean_depth_nearest_view'], 1)} mm | {pc(row23[c]['dominant_view_share'], 0)} |" for c in clips]
D += ["", "En el vídeo que falla la cámara pasa muy cerca de la pared en una vista. Con una ley $(d/\\delta)^2$ esa vista pesa más que muchas lejanas, mientras que el fotograma modulado se fijó en el centro del vídeo. La hipótesis pasaba por alto una consecuencia del propio teorema 4.4. No se reformula a posteriori.", "",
      "## Banco 1", "", "| Configuración | Error mediano de diámetro (IC 95 %) | Error máximo | Mal clasificados a 10 mm |", "|---|---|---|---|"]
D += [f"| {name[l]} | {pc(v['diameter_error'])} ({pc(v['diameter_error_ci'][0])}–{pc(v['diameter_error_ci'][1])}) | {es(v['diameter_error_max'])} × | {v['misclassified_at_10mm']} de {v['n']} |" for l, v in lay.items()]
D += ["", f"**Valores extremos.** En las semillas {', '.join(map(str, WIN['outside']))} un borde del pólipo cae fuera de la ventana de reconstrucción. Allí el diámetro se extrapola y el error llega a {es(WIN['staggered_max_error_outside'], 0)} veces el diámetro incluso con el diseño escalonado; en el resto su error máximo es {pc(WIN['staggered_max_error_inside'])}. Es un defecto del banco, detectado después de congelarlo; no se corrige ni se excluyen esos casos.", "",
      f"**Un LED con radiometría conocida** funciona bien ({pc(lay['one_known']['diameter_error'])}). Con albedo constante exacto y una ventana acotada, los fantasmas suaves quedan casi excluidos. Este resultado limita la tesis inicial del proyecto: la ambigüedad grave exige albedo o ganancia desconocidos, incidencia rasante o cercanía al borde.", "",
      f"**Intervalo certificado.** Cociente mediano entre extremos: {es(C['ratio_high_low'])}. A 10 mm no decide en el {pc(C['undecidable_10mm'], 0)} de los pólipos ({pc(C['undecidable_10mm_near'], 0)} de los que están a 2 mm o menos del umbral).", "",
      "## Banco 3", "", "| Nivel | ATE rígido | Pose oculta (rms) | Pose oculta (máx.) | Movimiento no rígido visible (máx.) |", "|---|---|---|---|---|"]
D += [f"| `{k}` | {es(v['rigid_ate'], 3)} mm | {es(v['hidden_rms'])} mm | {es(v['hidden_max'])} mm | {es(v['nonrigid_max'])} mm |" for k, v in O.items()]
D += ["", "| Error inyectado | r = 0 | 0,05 | 0,1 | 0,2 | 0,3 |", "|---|---|---|---|---|---|"]
D += [f"| {k} | " + " | ".join(pc(x, 0) for x in v["detect"]) + " |" for k, v in P.items()]
D += ["", "## Banco 4", "", "Pérdida de PSNR de entrenamiento (dB) respecto a la geometría correcta, mediana de tres semillas. Valor negativo: la geometría errónea da **mejor** imagen.", "", "| Recorrido / luz / grado | Referencia | Radio 5 % | 10 % | 20 % | Pose 1,5 mm | Estirado 10 % | 20 % |", "|---|---|---|---|---|---|---|---|"]
D += [f"| {k} | {es(c['reference_train'], 1)} | " + " | ".join(es(c[q][0]) for q in ("depth0.05", "depth0.1", "depth0.2", "pose1.5", "stretch0.1", "stretch0.2")) + " |" for k, c in B4["cells"].items()]
s = B4["cells"]["B24/lit/L3"]["stretch0.1"]
D += ["", f"Con 24 mm de recorrido, fuente solidaria y grado 3, estirar un 10 % la escena y la trayectoria **mejora** el PSNR en {es(-s[0])} dB con un ATE de {es(s[2])} mm. No era una hipótesis; se comunica como observación.", "",
      "## Límites", "", "- Fotometría simulada sobre geometría escaneada. Ninguna imagen real.", "- Dos colones de silicona y cuatro segmentos: los intervalos no describen variabilidad entre pacientes.", "- El banco 4 es un modelo reducido con geometría congelada, no la implementación de referencia de 3DGS.", "- Los umbrales se fijaron con conocimiento de los ensayos de desarrollo declarados en el protocolo.", ""]
(ROOT / "docs/CAMPAIGN_RESULTS.md").write_text("\n".join(D))
print("wrote docs/CAMPAIGN_RESULTS.md")
