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
| K-14 | Un fotograma con el anillo modulado informa más que ocho vistas del anillo fusionado, siempre (H2.3) | **Refutada** | Hipótesis propia, congelada en el protocolo. Falla en 1 de 5 vídeos: una sola vista cercana domina la información del anillo fusionado. Véase `CAMPAIGN_RESULTS.md` |
| K-15 | La ambigüedad fotométrica hace inútil un solo LED colocalizado para medir pólipos | **Refutada en el caso calibrado** | Con radiometría conocida y albedo constante el error mediano de diámetro es de un 3 %. El daño grave exige albedo o ganancia desconocidos, incidencia rasante o cercanía al borde |
| K-16 | El banco 1 mide el diámetro dentro de la ventana reconstruida en todas las escenas | **Defecto propio** | En 3 de 30 semillas un borde del pólipo cae fuera y se extrapola. Detectado tras congelar; se comunica sin excluir casos |
| K-17 | La cota superior de la banda vale en cualquier punto de una pared escaneada | **Acotada** | Hipótesis propia, corregida antes de congelar. Los pliegues que ocluyen rompen la continuidad (corolario 3.9(c)) |
| K-18 | Que tres LED coplanares dejan a lo sumo un parámetro libre es nuevo | **Reatribuida** | Se deduce de Mecca et al. (2014), teorema 7.1, leído en texto completo en la Fase 5. Se conserva que el parámetro existe, su forma y el caso no coplanar |
| K-19 | La selección de la solución maximal es nueva o se debe a Breuß et al. | **Reatribuida** | Es la restricción de estado de Prados y Faugeras (2005). Su condición suficiente, profundidad creciente hacia el borde, falla en un tubo. Se conserva que la regularización elige la misma solución |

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
