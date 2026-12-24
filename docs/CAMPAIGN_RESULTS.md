# Resultados de la campaña congelada (Fase 4)

Documento generado por `experiments/build_campaign_docs.py` a partir de `results/phase4/`. Protocolo: [`PROTOCOL_EXPERIMENTS.md`](PROTOCOL_EXPERIMENTS.md).

- Huella del protocolo: `f4e54d21ad55b32200f6f814329c27432c345bcb38af31cdca51461f8109dfd6`. Verificada antes de ejecutar y antes de analizar.
- **16 de 17 hipótesis se sostienen. No se sostiene: H2.3.**
- No se ha modificado ningún umbral ni ha habido enmiendas al protocolo.

## Dictamen

**GO a la Fase 5.** El núcleo teórico (ambigüedad, órdenes de escala, diseño y radio minimax) se comporta como se predijo. El manuscrito debe comunicar H2.3 como predicción fallida y no puede presentar ningún resultado como validación con imágenes reales: la fotometría es simulada.

## Hipótesis

| | Enunciado | Observado | ¿Se sostiene? |
|---|---|---|---|
| H1.1 | El error de diámetro ordena K2 > K3 > K4 > escalonado | 68,9 % > 26,8 % > 11,7 % > 0,4 % | sí |
| H1.2 | El intervalo certificado contiene el diámetro | 200 de 200 | sí |
| H1.3 | Banda válida en geometría escaneada (superior, en puntos despejados) | 0 violaciones; 100,00 %; 99,998 % | sí |
| H1.4 | Las oclusiones rompen la cota superior | 94,2 % frente a 99,998 % | sí |
| H2.1 | Exponentes 1 y 2 en δ | pair -1,92; ring3 -2,03; ring3_modulated -1,00; single -1,00; staggered_modulated -1,06 | sí |
| H2.2 | El estimador alcanza la cota de Cramér–Rao | 100 % de 102 casos; cociente mediano 1,000 | sí |
| H2.3 | Un fotograma modulado supera a 8 vistas del anillo fusionado, en todos los vídeos | 4 de 5 vídeos | **no** |
| H2.4 | Los cocientes modulados sesgan menos ante brillo especular | 80 % de los vídeos, justo en el umbral | sí |
| H3.1 | El estimador de mínima energía no supera el radio y éste se alcanza | máximo 1,0000 del radio; la peor lo alcanza | sí |
| H3.2 | Sin deformación, odometría exacta | 8.8e-14 mm | sí |
| H3.3 | El ATE crece con la deformación radial | 0,049 < 0,116 < 0,166 mm (medianas) | sí |
| H3.4 | La línea central oculta más pose que la contracción radial intensa | 2,02 mm frente a 0,32 mm (mediana de `high`) | sí |
| H3.5 | Con presupuesto suficiente, sin falsas alarmas | 0 de 548 falsas alarmas; 0 de 3288 afirmaciones falsas; rígido en `high`: 100 % | sí |
| H3.6 | Con r = 0,1 se ve el fallo local y no la escala | 100 % y 0 % | sí |
| H4.1 | Radio 20 % erróneo casi gratis con recorrido corto | pérdida máxima 0,59 dB | sí |
| H4.2 | Geometría errónea y grado 3 superan a la correcta y grado 0 | 100 % en entrenamiento, 67 % en vistas reservadas | sí |
| H4.3 | El ruido de pose sí se ve | pérdida mínima 4,32 dB | sí |

## H2.3: por qué falla

La predicción se cumple en 4 de 5 vídeos. Análisis posterior a la campaña, exploratorio (`experiments/posthoc_h23.py`):

| Vídeo | Anillo fusionado, 8 vistas | Modulado, 1 fotograma | Profundidad media de la vista más cercana | Información que aporta la vista dominante |
|---|---|---|---|---|
| `c1_descending_p3_v3_rigid_w0000_reff_043` | 8,4 % | 3,6 % | 36,6 mm | 53 % |
| `c1_sigmoid2_p3_v2_rigid_w0000_reff_019` | 5,6 % | 2,5 % | 36,3 mm | 20 % |
| `c1_transverse2_p2_v1_rigid_w0001_reff_017` | 4,3 % | 0,9 % | 24,5 mm | 48 % |
| `c2_sigmoid_p2_v3_rigid_w0001_reff_038` | 1,5 % | 3,9 % | 14,9 mm | 53 % |
| `c2_transverse2_p4_v1_rigid_w0000_reff_027` | 6,3 % | 2,0 % | 27,6 mm | 23 % |

En el vídeo que falla la cámara pasa muy cerca de la pared en una vista. Con una ley $(d/\delta)^2$ esa vista pesa más que muchas lejanas, mientras que el fotograma modulado se fijó en el centro del vídeo. La hipótesis pasaba por alto una consecuencia del propio teorema 4.4. No se reformula a posteriori.

## Banco 1

| Configuración | Error mediano de diámetro (IC 95 %) | Error máximo | Mal clasificados a 10 mm |
|---|---|---|---|
| 1 LED, radiometría conocida | 2,8 % (1,3 %–5,7 %) | 1,22 × | 0 de 30 |
| 2 LED | 68,9 % (66,4 %–69,9 %) | 5,78 × | 16 de 30 |
| 3 coplanares | 26,8 % (23,2 %–37,5 %) | 0,89 × | 14 de 30 |
| 4 coplanares | 11,7 % (8,3 %–18,0 %) | 0,92 × | 11 de 30 |
| 4 escalonados | 0,4 % (0,3 %–0,5 %) | 88,82 × | 0 de 30 |

**Valores extremos.** En las semillas 112, 116, 126 un borde del pólipo cae fuera de la ventana de reconstrucción. Allí el diámetro se extrapola y el error llega a 89 veces el diámetro incluso con el diseño escalonado; en el resto su error máximo es 1,6 %. Es un defecto del banco, detectado después de congelarlo; no se corrige ni se excluyen esos casos.

**Un LED con radiometría conocida** funciona bien (2,8 %). Con albedo constante exacto y una ventana acotada, los fantasmas suaves quedan casi excluidos. Este resultado limita la tesis inicial del proyecto: la ambigüedad grave exige albedo o ganancia desconocidos, incidencia rasante o cercanía al borde.

**Intervalo certificado.** Cociente mediano entre extremos: 1,69. A 10 mm no decide en el 67 % de los pólipos (95 % de los que están a 2 mm o menos del umbral).

## Banco 3

| Nivel | ATE rígido | Pose oculta (rms) | Pose oculta (máx.) | Movimiento no rígido visible (máx.) |
|---|---|---|---|---|
| `exp_tail_warp` | 0,186 mm | 1,10 mm | 1,37 mm | 1,11 mm |
| `exp_tail_warp_high` | 0,411 mm | 2,93 mm | 4,03 mm | 1,80 mm |
| `high` | 0,166 mm | 0,32 mm | 0,94 mm | 3,47 mm |
| `low` | 0,049 mm | 0,10 mm | 0,28 mm | 1,13 mm |
| `med` | 0,116 mm | 0,20 mm | 0,58 mm | 2,21 mm |
| `rigid` | 0,000 mm | 0,00 mm | 0,00 mm | 0,00 mm |
| `shift` | 0,631 mm | 3,15 mm | 7,89 mm | 0,34 mm |
| `warp` | 0,465 mm | 3,37 mm | 6,83 mm | 3,29 mm |

| Error inyectado | r = 0 | 0,05 | 0,1 | 0,2 | 0,3 |
|---|---|---|---|---|---|
| bend/10.0 | 100 % | 0 % | 0 % | 0 % | 0 % |
| bend/20.0 | 100 % | 83 % | 0 % | 0 % | 0 % |
| none/0.0 | 0 % | 0 % | 0 % | 0 % | 0 % |
| outliers/0.1 | 100 % | 100 % | 100 % | 96 % | 96 % |
| scale/0.1 | 100 % | 29 % | 0 % | 0 % | 0 % |
| scale/0.2 | 100 % | 100 % | 100 % | 0 % | 0 % |

## Banco 4

Pérdida de PSNR de entrenamiento (dB) respecto a la geometría correcta, mediana de tres semillas. Valor negativo: la geometría errónea da **mejor** imagen.

| Recorrido / luz / grado | Referencia | Radio 5 % | 10 % | 20 % | Pose 1,5 mm | Estirado 10 % | 20 % |
|---|---|---|---|---|---|---|---|
| B24/ambient/L0 | 32,3 | 1,90 | 4,57 | 8,24 | 11,36 | 4,38 | 8,34 |
| B24/ambient/L1 | 37,4 | 1,42 | 3,53 | 7,32 | 14,92 | 3,15 | 6,99 |
| B24/ambient/L3 | 43,1 | 1,20 | 3,29 | 7,67 | 19,14 | 4,16 | 8,09 |
| B24/lit/L0 | 29,9 | 0,51 | 1,55 | 3,71 | 5,07 | 1,47 | 3,85 |
| B24/lit/L1 | 33,4 | 0,38 | 0,90 | 2,03 | 7,14 | -0,18 | 0,64 |
| B24/lit/L3 | 38,3 | 0,29 | 0,64 | 1,66 | 9,90 | -0,54 | -0,05 |
| B4/ambient/L0 | 39,4 | 1,70 | 4,46 | 8,63 | 17,99 | 1,86 | 4,92 |
| B4/ambient/L1 | 43,3 | 1,16 | 3,34 | 7,66 | 19,99 | 2,64 | 6,13 |
| B4/ambient/L3 | 47,8 | 0,68 | 2,48 | 7,00 | 23,50 | 4,83 | 9,12 |
| B4/lit/L0 | 31,2 | -0,07 | 0,03 | 0,53 | 7,19 | 0,76 | 1,50 |
| B4/lit/L1 | 33,9 | 0,02 | 0,08 | 0,29 | 6,70 | 0,59 | 1,17 |
| B4/lit/L3 | 35,0 | 0,12 | 0,25 | 0,56 | 7,14 | 0,57 | 1,13 |

Con 24 mm de recorrido, fuente solidaria y grado 3, estirar un 10 % la escena y la trayectoria **mejora** el PSNR en 0,54 dB con un ATE de 0,75 mm. No era una hipótesis; se comunica como observación.

## Límites

- Fotometría simulada sobre geometría escaneada. Ninguna imagen real.
- Dos colones de silicona y cuatro segmentos: los intervalos no describen variabilidad entre pacientes.
- El banco 4 es un modelo reducido con geometría congelada, no la implementación de referencia de 3DGS.
- Los umbrales se fijaron con conocimiento de los ensayos de desarrollo declarados en el protocolo.
