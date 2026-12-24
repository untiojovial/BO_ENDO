# Auditoría de prioridad científica

**Fase 0.** Contraste de cada teorema candidato con la bibliografía, previo a cualquier experimento.

Nivel de lectura de cada fuente: **T** = texto completo consultado; **R** = solo resumen, metadatos o descripción en fuente secundaria. Las afirmaciones apoyadas en nivel R requieren lectura directa por el autor antes del envío.

## 1. Correcciones a la especificación de partida

La especificación contiene atribuciones que no resisten el contraste con las fuentes. Se corrigen antes de continuar.

| N.º | Especificación | Comprobado | Fuente |
|---|---|---|---|
| A-01 | «Mecca, Tankus, Wetzler & Bruckstein (SIIMS 2014)» | Los autores son Mecca, Wetzler, Bruckstein y **Kimmel**, *SIIMS* 7(4), 2732–2770 | OpenAlex, 10.1137/140968100 |
| A-02 | *Photometric Single-View Dense 3D Reconstruction in Endoscopy*, «IEEE T-RO» | Publicado en **IROS 2022**, 4904–4910 | arXiv:2204.09083; bibliografía de EndoMetric |
| A-03 | *GPL-SLAM* atribuido a Civera y Montiel | El único trabajo localizado con ese nombre es de Balcı, Keyvan y Özkan: SLAM **láser** con procesos gaussianos. Se excluye | arXiv:2508.16459 |
| A-04 | *F²SLAM* como fusión de *3D Gaussian Splatting* y SLAM | Trata de geometría *feed-forward* convertida en factores persistentes. Se excluye del pilar de renderizado | arXiv:2610.05207 |
| A-05 | PPSNet entre los trabajos del grupo de Zaragoza | Es de Paruchuri, Ehrenstein, Wang, Fried, Pizer, Niethammer y Sengupta | arXiv:2403.17915 |
| A-06 | «Bartoli et al. (CVIU 2025)» | Bartoli y Sengupta, *CVIU* 261, 104488 | OpenAlex, 10.1016/j.cviu.2025.104488 |
| A-07 | LightDepth predice albedo sin restricciones | Fija el canal *Value* del albedo (`V = 100`) y predice solo tono y saturación. La ambigüedad albedo–profundidad **no actúa libremente** en ese método | arXiv:2308.10525, §3.2, T |
| A-08 | Se omite EndoMetric | Iranzo, Batlle, Tardós y Montiel estiman escala métrica con la línea de base cámara–luz. Es el **antecedente directo del Pilar 2** | arXiv:2410.15065 (MICCAI 2025), T |
| A-09 | Se omite Wang y Miller | Demuestran la ventana de identificabilidad de 3DGS según el grado de armónicos esféricos. Es el **antecedente directo del Teorema 3C** | arXiv:2608.30054, T |
| A-10 | Se omite Okatani y Deguchi | *Shape from shading* para endoscopio con la luz en el centro de proyección y atenuación con la distancia, ocho años antes de Prados y Faugeras. Localizado en la Fase 5 | OpenAlex, 10.1006/cviu.1997.0613, R; descrito en Prados y Faugeras 2005 y en Breuß et al. 2012, T |

A-07, A-08 y A-09 modifican el alcance del trabajo; no son erratas bibliográficas menores.

## 2. Contraste por pilar

### Pilar 1 — Sombreado en campo cercano con fuente colocalizada

| Contenido | Estado | Fuente |
|---|---|---|
| Modelo con la fuente en el centro de proyección y atenuación, para endoscopia | [CONOCIDO] | Okatani y Deguchi 1997, R |
| EDP de *perspective shape-from-shading* con atenuación $1/r^2$ | [CONOCIDO] | Prados y Faugeras 2005, T |
| Iluminación cercana en endoscopia con varias imágenes | [CONOCIDO] | Wu, Narasimhan y Jaramaz 2010, R |
| La ecuación por sí sola tiene muchas soluciones de viscosidad; unicidad si se da la profundidad en el borde o si se impone una restricción de estado, que elige la **mayor** y coincide con la superficie real cuando la profundidad crece hacia el borde | [CONOCIDO] | Prados y Faugeras 2005, §4.2, T; Prados, Faugeras y Camilli 2004 (RR-5297), teoremas 1 y 2, T |
| Ecuación en coordenadas esféricas; caso axisimétrico $r^2(r^2+r_\theta^2)=1/I^2$ | [CONOCIDO] | Breuß et al. 2012, ec. (3.6), T |
| Familia **uniparamétrica** de superficies con la misma imagen y albedo constante conocido, $r=\sqrt{\cos 2(\theta-\theta_0)}$ | [CONOCIDO] | Breuß et al. 2012, §3.1, T |
| La solución de viscosidad crece a lo largo de las características; las demás superficies no se recuperan con ella | [CONOCIDO] | Breuß et al. 2012, Prop. 3.1, T |
| Cota $u\le\bar u$, alcanzada donde $\omega\cdot n=1$ | [CONOCIDO] | Breuß et al. 2012, (3.12), T |
| Ausencia de unicidad sin puntos singulares ni datos de contorno | [CONOCIDO] en el caso ortográfico | Bruss 1982; Oliensis 1991; Kozera 1997, R |
| Existencia de ambigüedades no axisimétricas | **Abierto en la fuente**: «there could exist further solutions which are not circularly-symmetric» | Breuß et al. 2012, §3.1, T |

**Consecuencia.** La reducción esférica no puede presentarse como resultado principal: el cambio $v=d^2/2$ es una simplificación notacional de una ecuación conocida. Pueden ser nuevos (a) una familia **explícita de dimensión infinita** para lúmenes tubulares, (b) la banda de ambigüedad cuantitativa y (c) su efecto sobre el diámetro de pólipos. El punto (a) responde a una cuestión que Breuß et al. dejan indicada.

### Pilar 2 — Escala métrica multivista

| Contenido | Estado | Fuente |
|---|---|---|
| Con $b=0$, la escala no es observable | [CONOCIDO] | EndoMetric, §3, T |
| Con $b\neq0$, la escala es observable aunque se desconozcan intensidad, ganancia y albedo | [CONOCIDO] | EndoMetric, §3, T |
| La precisión empeora cuando la distancia es grande respecto a la línea de base | [CONOCIDO], **solo cualitativo** | EndoMetric, §3 y fig. 2 (≈1 % hasta 8 mm; ≈5 % a mayor distancia), T |
| Primera recuperación de escala con varias fuentes puntuales | [CONOCIDO] | Iwahori, Sugie e Ishii 1990, R (citado en EndoMetric) |
| Formulación simplificada de dos vistas | [CONOCIDO] | Fernandes-Araujo y Montiel 2022, R (citado en EndoMetric) |
| Orden exacto del condicionamiento y su dependencia de la **configuración** de las fuentes | No localizado | — |

**Consecuencia.** El Teorema 2A es [CONOCIDO] y se enuncia como lema. La aportación posible es la **ley de condicionamiento**, en particular el efecto de fundir varias fuentes simétricas en una emisión simultánea. EndoMetric usa tres fuentes simultáneas a unos 3 mm, por lo que la pregunta es directamente pertinente.

### Pilar 3 — SLAM deformable y espacio nulo de 3DGS

| Contenido | Estado | Fuente |
|---|---|---|
| El movimiento de cámara es indistinguible de un movimiento rígido del entorno (*floating map ambiguity*) | [CONOCIDO] | Gómez-Rodríguez et al. 2022, arXiv:2204.08309, T |
| La pose no es recuperable bajo isometría, ni en SfT ni en NRSfM; *prior* ASAP para fijarla | [CONOCIDO] | Bartoli y Sengupta 2025, R |
| Ajuste de haces y SLAM no rígido con luz cercana o *Gaussian splatting* en endoscopia; no analizan identificabilidad | [CONOCIDO] | Beltran et al. 2025 (NFL-BA), R; Shan et al. 2026 (NRGS-SLAM), R |
| Ambigüedad forma–radiancia con radiancia no restringida | [CONOCIDO] | Zhang et al. 2020 (NeRF++), T |
| Ventana de identificabilidad de 3DGS; pérdida nula con grado alto | [CONOCIDO] | Wang y Miller 2026, T |
| Ley cuantitativa residuo–desalineamiento para desplazamientos **pequeños** con grado $L$ fijo | No localizado; complementa a Wang y Miller | — |
| Cota de pose en función del presupuesto elástico y del anclaje | No localizado | — |

**Consecuencia.** El Teorema 3A tal como se enuncia queda en entredicho ya en esta fase: un movimiento rígido tiene energía elástica nula, de modo que sin anclaje el error de pose no está acotado para **ningún** $\Lambda\ge0$. Solo tiene sentido una cota con anclaje explícito.

### Pilar 4 — Iluminación modulada

| Contenido | Estado | Fuente |
|---|---|---|
| Las razones de irradiancia eliminan el albedo y dan EDP cuasilineales | [CONOCIDO] | Mecca et al. 2014, T; Quéau et al. 2018, T |
| Con **dos** imágenes hay unicidad (también para soluciones Lipschitz) si se da la profundidad en el borde | [CONOCIDO] | Mecca et al. 2014, §4, T; Quéau et al. 2018, §1, T |
| Con **tres** fuentes no alineadas en el plano óptico basta **una** profundidad semilla: las direcciones características de las razones nunca son paralelas. Implica a lo sumo un parámetro libre | [CONOCIDO] | Mecca et al. 2014, teorema 7.1 y §7.2, T |
| Estéreo fotométrico cercano en laparoscopia con tres fuentes de color | [CONOCIDO] | Collins y Bartoli 2012, R |
| Estéreo fotométrico en colonoscopia con fuentes alternadas en sincronía con el sensor | [CONOCIDO] | Parot et al. 2013, *J. Biomed. Opt.* 18(7), 076017, R |
| Reconstrucción con LED en anillo e imágenes diferenciales | [CONOCIDO] | Liu, Narasimhan y Dubrawski 2018, R |
| Configuraciones óptimas con fuentes **lejanas** | [CONOCIDO] | Drbohlav y Chantler 2005, R |
| Que ese parámetro existe a primer orden, con forma $C_0/(m\cdot u)^2$; que desaparece con fuentes no coplanares; forma explícita del caso alineado | No localizado | — |
| Diseño E-óptimo del anillo cercano y unicidad de la configuración | No localizado | — |

**Consecuencia.** La cancelación de albedo es [CONOCIDO]. La afirmación de que $K\ge2$ «rompe simultáneamente» todas las ambigüedades contradice la literatura para $K=2$ y debe someterse a falsación en la Fase 1.

## 3. Dictamen de la Fase 0

| Candidato | Dictamen |
|---|---|
| 1A reducción esférica | [CONOCIDO] en lo esencial; se rebaja a lema |
| 1B «colones fantasma» | **Continúa**, condicionado a superar la familia uniparamétrica de Breuß et al. y a cuantificar el efecto |
| 1C albedo–profundidad | Existencia trivial; **reformular** porque LightDepth fija la luminancia del albedo |
| 2A grupo de escala | [CONOCIDO]; se rebaja a lema |
| 2B condicionamiento | **Continúa** como resultado principal potencial |
| 3A peristalsis–odometría | **Reformular** con anclaje |
| 3B certificados deformables | **Reformular**: el cociente no está definido; resultado secundario |
| 3C espacio nulo 3DGS | **Acotar** a la ley cuantitativa; resultado secundario |
| 4A cancelación y ruptura de *gauge* | Cancelación [CONOCIDO]; **continúa** la clasificación de la ambigüedad residual |
| 4B diseño óptimo | **Continúa** como resultado principal potencial |

**Puerta Fase 0: superada con alcance corregido.** Frente a Breuß et al. (2012) la diferenciación exigible es la familia de dimensión infinita y su cuantificación. Frente a Mecca et al. (2014) es la forma de la ambigüedad residual, su desaparición con fuentes no coplanares y el diseño; que en el caso coplanar no hay más de un parámetro libre ya se deduce de su teorema 7.1 (corregido en la Fase 5 tras leer el original). Frente a Bartoli y Sengupta (2025) es la dependencia cuantitativa respecto a la energía con anclaje.

## 4. Límites de esta auditoría

- «No localizado» describe el resultado de las búsquedas realizadas (arXiv, OpenAlex y web), no una prueba de novedad.
- No se ha obtenido el texto completo de Okatani y Deguchi (1997), Bartoli y Sengupta (2025), Liu et al. (2018), Collins y Bartoli (2012) ni Parot et al. (2013). El dictamen sobre ellos se apoya en resúmenes y en descripciones de terceros.
- La tesis de V. M. Batlle (Universidad de Zaragoza, `zaguan.unizar.es/record/170369`) puede contener análisis de escala adicionales y no se ha podido consultar.

## 5. Ampliación previa a la Fase 2: estéreo fotométrico cercano

Búsqueda dirigida sobre T3 y T4, realizada tras fijar el alcance de la Fase 1.

| Fuente | Contenido | Relación con este trabajo | Nivel |
|---|---|---|---|
| Makabe, Guo, Santo, Okura y Matsushita, *Near-light Photometric Stereo with Symmetric Lights*, ICCP 2023, y arXiv:2603.16404 (2026) | Método lineal con pares simétricos de fuentes. Condición 1: con **offset global sin calibrar**, un anillo de radio único no determina la profundidad píxel a píxel; hacen falta al menos dos radios | **Antecedente más próximo de T4.** Trata fuentes sin calibrar, resuelve por píxel y no usa integrabilidad. No clasifica la ambigüedad de superficies integrables con fuentes calibradas, no estudia el desplazamiento axial ni el diseño óptimo | T |
| Papadhimitri y Favaro, *Uncalibrated Near-Light Photometric Stereo*, BMVC 2014 | Sin calibración, reconstrucción salvo rotación y escala | Ambigüedad distinta: aquí las fuentes son conocidas | R |
| Logothetis, Mecca y Cipolla, *Semi-Calibrated Near Field Photometric Stereo*, CVPR 2017 | Intensidades de las fuentes desconocidas, formulación variacional | Antecedente de 5.3 (ganancias entre LED). La identificabilidad según la dimensión de la constelación no se localiza | R |
| Quéau, Wu y Cremers, *Semi-calibrated near-light photometric stereo*, SSVM 2017 | Mismo problema, con garantías de convergencia | Antecedente de 5.3 | R |
| Sakaue y Sato 2011; Sasaki, Sakaue y Sato 2017 | Representación lineal con luz cercana y diferencias de intensidad | Antecedente de linealizar mediante **diferencias** entre fuentes próximas. Obliga a presentar 5.1 como lema | R |
| Gardi, Walter y Garbe, arXiv:2204.05218 (2022) | Diseño experimental óptimo de luces en estéreo fotométrico | Antecedente del criterio de diseño, con fuentes direccionales | R |
| Liu, Narasimhan y Dubrawski 2018 | Anillo de LED cercano e imágenes diferenciales | Antecedente del primer orden en $\delta$ para anillos | R |

**Efecto sobre el alcance.**

- El desarrollo de primer orden de la razón logarítmica (5.1) se presenta como lema, no como novedad.
- La Condición 1 de Makabe et al. debe citarse junto al teorema 5.2 y la diferencia debe explicarse: offset desconocido y análisis por píxel frente a fuentes calibradas y superficie integrable. Con fuentes calibradas, **varios radios en el mismo plano no bastan**: la ambigüedad de primer orden depende de la coplanaridad, no del número de radios.
- Sigue sin localizarse una fuente que enuncie la ley $\delta$ frente a $\delta^2$ para fuentes fundidas, la información de escala como energía de interacción, el ángulo ciego a 45° ni el óptimo escalonado.
