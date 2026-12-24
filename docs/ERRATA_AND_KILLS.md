# Errores, descartes y acotaciones

Documento generado por `experiments/build_phase1_docs.py`. Registro de afirmaciones de la especificación que se han refutado, acotado o reatribuido. Las correcciones bibliográficas A-01 a A-09 están en [`PRIORITY_AUDIT.md`](PRIORITY_AUDIT.md).

| N.º | Afirmación de partida | Estado | Motivo |
|---|---|---|---|
| K-01 | La reducción esférica es un resultado nuevo | **Reatribuida** | Breuß et al. (2012), ec. (3.6). Se conserva como lema |
| K-02 | Con albedo conocido, un pólipo de 4 mm puede confundirse con otro de más de 10 mm | **Refutada** | Ver detalle |
| K-03 | El sesgo de LightDepth procede del intercambio libre entre albedo y profundidad, regido por $\lambda_\rho/\lambda_d$ | **Refutada** | LightDepth fija la luminancia del albedo; con peso tendente a cero el sesgo no desaparece |
| K-04 | En vista tubular axial, un LED descentrado se degrada a $(\delta/d)^2$ | **Refutada** | Exponente medido -1,00. La degradación procede de la simetría de las fuentes fundidas |
| K-05 | La imposibilidad de escala con luz colocalizada es nueva | **Reatribuida** | EndoMetric (2025), §3 |
| K-06 | El error de pose está acotado en función de $(\Lambda,R/L,h)$ | **Refutada sin anclaje** | Los movimientos rígidos no almacenan energía |
| K-07 | Existe el cociente por $\mathrm{Diff}_{\le\Lambda}\ltimes SE(3)$ | **Refutada** | El conjunto no es cerrado bajo composición |
| K-08 | Con K ≥ 2 LED se rompen simultáneamente todas las ambigüedades | **Refutada** | K = 2: dimensión infinita. K ≥ 3 coplanares: queda un parámetro a primer orden |
| K-09 | El polígono regular en el borde es el óptimo para K = 2, 3, 4 | **Acotada** | Óptimo en el plano para K ≥ 3; con K = 2 el valor mínimo es nulo. Ningún anillo coplanar fija la profundidad a primer orden |
| K-10 | Con grado L ≥ 1 la pérdida de renderizado permanece arbitrariamente cerca del óptimo mientras el error crece | **Acotada** | Depende de la apertura angular y de la frecuencia de la textura; compatible con la ventana de Wang y Miller (2026) |
| K-11 | Linealizar el sesgo de regularización alrededor del cilindro | **Descartada** | Hipótesis propia. Sobrestimaba el sesgo en un factor cercano a cinco; el límite correcto es la solución maximal |
| K-12 | Tres vistas o menos anulan siempre la información si las normales son libres | **Acotada** | Hipótesis propia. Solo para centros de cámara no alineados; con trayectoria rectilínea la información es positiva |
| K-13 | El residuo de los armónicos escala como $\alpha^{2L+1}$ | **Acotada** | Hipótesis propia, detectada en la Fase 2. Solo para vistas en un círculo máximo; con apertura bidimensional el exponente es $L+1$, por los modos azimutales de orden superior a $L$ |

## K-02 en detalle

A potencia, ganancia y albedo conocidos, toda superficie compatible cumple $d'/d\le(\cos\alpha)^{-1/2}$, con $\alpha$ el ángulo de incidencia real. **[DEM]** Aumentar el tamaño aparente exige por tanto una incidencia mínima:

| Aumento | Incidencia necesaria |
|---|---|
| 4 → 5 mm | 50,2° |
| 9 → 10 mm | 35,9° |
| 4 → 10 mm | 80,8° |
| 4 → 11 mm | 82,4° |

También se comprobó la confusión máxima entre dos fantasmas cualesquiera de la banda. Un cociente de 2,5 solo se alcanza junto al borde del campo, donde un pólipo de 4 mm no cabe:

| Semicampo | Franja disponible | Diámetro angular de 4 mm | ¿Cabe? |
|---|---|---|---|
| 50° | 4,1° | 18,5° | no |
| 60° | 4,1° | 22,3° | no |
| 70° | 4,0° | 25,3° | no |
| 80° | 4,0° | 27,2° | no |

**Qué sigue siendo cierto.** Si el producto $\rho L_0 g$ es desconocido, la confusión 4 ↔ 11 mm es inmediata: basta multiplicarlo por $(11/4)^2\approx7,56$. Esa ambigüedad es la escala global, ya conocida. El manuscrito debe distinguir ambos casos en toda figura o frase sobre pólipos.
