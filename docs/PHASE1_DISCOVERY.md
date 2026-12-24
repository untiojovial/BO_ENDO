# Fase 1 — Descubrimiento, falsación y decisión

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

**Forma cerrada. [DEM] [NUM]** Para todo perfil $g\in C^1(S^1)$ suficientemente pequeño, las dos superficies
$$\frac{R^2}{x^2+y^2}\pm\frac{g(\varphi)}{z^2}=1$$
producen exactamente la misma imagen con el mismo albedo constante, la misma potencia y la misma ganancia. Residuo relativo máximo de la ecuación a 60 dígitos: 3.81e-61.

- La construcción no requiere características ni argumentos de perturbación, y la familia es de dimensión infinita. Responde a la cuestión que Breuß et al. (2012) dejan indicada sobre ambigüedades no axisimétricas.
- EDO axisimétrica: coherencia entre 35 y 45 dígitos de 2.54e-37.
- Problema de Cauchy bidimensional con borde perturbado un 4 %: residuo relativo 3.3e-13, discrepancia independiente del gradiente 1.3e-11, jacobiano mínimo 0,91 (sin cáusticas).

**Banda exacta. [DEM] [NUM]** Cociente entre la profundidad de un fantasma y la real, con la pared a 3 mm o más de la lente en el borde del campo:

| Semicampo | θ | Mínimo | Máximo |
|---|---|---|---|
| 60° | 15° | 0,981 | 1,002 |
| 60° | 30° | 0,911 | 1,007 |
| 60° | 50° | 0,619 | 1,032 |
| 70° | 30° | 0,950 | 1,001 |
| 70° | 50° | 0,792 | 1,005 |
| 80° | 50° | 0,889 | 1,000 |

La anchura relativa decae como $\tan^p\theta$ con $p=2,01$ (teórico: 2). **La ambigüedad se concentra cerca de la cámara y desaparece en profundidad.** Este hecho limita el alcance de la tesis de partida.

**Pólipos. [NUM]** Un par exacto de colones con pólipo no crítico tiene anchuras transversales de 8,7 mm y 10,7 mm (cociente 1,23), con discrepancia relativa de imagen 6.6e-13. La ambigüedad basta para cruzar el umbral de 10 mm, no para confundir 4 mm con 10 mm.

**Selección. [DEM] [NUM]** Sobre el conjunto de pérdida nula, el término de suavidad de LightDepth decrece estrictamente hasta la solución **maximal**, con cualquier peso positivo. El sesgo en el borde es $1/\sqrt{\sin\theta_{\max}}-1$: 18,9 % para 45°, 7,5 % para 60° y 3,2 % para 70°. Con albedo libre y peso tendente a cero se llega al mismo límite: sesgo logarítmico 0,0684 frente a 0,0703.

## Exp. 1B — Condicionamiento de la escala

Cuatro vistas rígidas, 128 puntos, ruido relativo del 2 %, ganancia libre por fotograma y albedo libre por punto. Errores para δ = 3 mm y vistas no axiales.

| Iluminación | Exponente de δ (no axial) | Exponente de δ (axial) | Desv. típica de escala | Error con sesgo acotado del 2 % |
|---|---|---|---|---|
| Un LED | -1,09 | -1,00 | 3,6 % | 33 % |
| Dos opuestos, fundidos | -2,00 | -1,99 | 6,6 % | 41 % |
| Anillo de tres, fundido | -2,00 | -2,01 | 9,2 % | 56 % |
| Anillo de cuatro, fundido | -2,00 | -1,99 | 9,2 % | 58 % |

**[DEM] [NUM]** El paso de $d/\delta$ a $(d/\delta)^2$ existe, pero su causa no es la geometría tubular axial, sino la **anulación del momento dipolar** cuando varias fuentes simétricas se encienden a la vez. Un único LED conserva el orden 1 también en vista axial.

- Una sola vista con albedo libre: información 0.
- Tres vistas genéricas con normales desconocidas: información 0, frente a 530 con normales conocidas.
- Con la distancia, a fuente fija: exponentes 1,13 (un LED) y 2,01 (anillo fundido).

## Exp. 1C — Pose y deformación

**Sin anclaje [CONOCIDO]:** los movimientos rígidos tienen energía elástica nula, por lo que el error de pose no está acotado. **Con anclaje a distancia ℓ [DEM] [NUM]:** el radio minimax es $\sup\{\|\xi\|:\tfrac12\xi^\top K\xi\le\Lambda\}$, con $K$ la rigidez condensada. Presupuesto equivalente a una deformación axial uniforme del 5 %:

| ℓ (mm) | Axial (mm) | Lateral (mm) | Giro |
|---|---|---|---|
| 40 | 1,9 | 5,7 | 9,8° |
| 80 | 3,9 | 15,9 | 19,5° |
| 160 | 7,9 | 55,0 | 39,0° |
| 320 | 15,9 | 210,9 | 78,1° |

Exponentes del error axial: Λ 0,50, ℓ 0,50, R -0,50, h -0,50. La pose de mínima energía alcanza el óptimo (cociente 1,000). Los desplazamientos laterales grandes de la tabla exceden el régimen lineal y solo indican el orden de magnitud.

## Exp. 1D — Compensación por armónicos esféricos

PSNR óptimo en dB (entrenamiento / vistas nuevas) con toda la geometría desplazada en profundidad:

| Grado L | 0 % | 5 % | 10 % | 20 % | 30 % |
|---|---|---|---|---|---|
| 0 | 62,1 / 36,7 | 37,4 / 34,2 | 31,7 / 30,5 | 26,5 / 25,9 | 23,8 / 23,2 |
| 1 | 64,3 / 37,7 | 58,5 / 37,8 | 50,7 / 37,7 | 41,0 / 34,8 | 35,6 / 30,8 |
| 2 | 61,9 / 38,3 | 62,8 / 38,1 | 58,4 / 38,3 | 46,7 / 36,5 | 40,1 / 32,7 |
| 3 | 62,4 / 38,7 | 63,1 / 38,2 | 64,2 / 38,5 | 53,6 / 38,0 | 45,8 / 35,1 |

**[DEM] [NUM]** El residuo escala con la apertura angular α como $\alpha^{p}$, con p = 1,00, 3,00 y 4,90 para L = 0, 1 y 2 (teórico: 1, 3 y 5). Estos exponentes corresponden a direcciones de vista contenidas en un círculo máximo; con apertura bidimensional el exponente es L + 1 (véase K-13).

## Exp. 1E — Razones entre LED

Dimensión de la ambigüedad residual a primer orden, en malla 12 × 12:

| Constelación | Dimensión |
|---|---|
| K = 2 | 12 (crece con la malla: infinita) |
| K = 3, 4, 6 coplanares | 1 (modo $1/d\mapsto 1/d+C/\cos^2\theta$) |
| K = 4 con un LED desplazado en el eje | 0 |

Superficie completamente libre, albedo libre, una sola imagen por LED, ruido del 1 % y exposición total fija; δ = 3 mm:

| Constelación | Exponente de δ | Desv. típica mediana de profundidad |
|---|---|---|
| Anillo coplanar, K = 3 | -2,02 | 108,8 % |
| Anillo coplanar, K = 4 | -1,98 | 17,9 % |
| Anillo coplanar, K = 6 | -1,99 | 21,2 % |
| K = 4 con un LED desplazado δ/2 en el eje | -1,05 | 1,3 % |

**La coplanaridad es la obstrucción.** Desplazar una sola fuente 1,5 mm a lo largo del eje reduce el error mediano en un factor 13,7 frente al anillo coplanar de cuatro.

Si la forma se conoce salvo escala, un solo fotograma modulado (K = 3, δ = 3 mm) da un error de escala del 3,4 %, comparable al 3,6 % de un LED con cuatro vistas rígidas e inferior al 9,2 % del anillo fundido.

## Límites

- Todo es sintético, lambertiano, sin interreflexiones ni sombras proyectadas.
- Los porcentajes de 1B y 1E dependen del número de puntos y del ruido supuesto; los exponentes no.
- La Fase 1 aporta evidencia numérica. Las demostraciones completas corresponden a la Fase 2.
