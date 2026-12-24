# Protocolo experimental congelado (Fase 4)

Este documento, la configuración `experiments/phase4_config.json`, el manifiesto de datos y todo el código que interviene se fijan por SHA-256 en `results/phase4/protocol_lock.json` **antes** de ejecutar la campaña. `experiments/run_phase4.py` y `experiments/analyse_phase4.py` se niegan a funcionar si alguna huella no coincide. Cualquier cambio posterior exige una enmienda en `docs/ERRATA_AND_KILLS.md`.

## 1. Qué se sabía al congelar

Los umbrales no son ciegos. Se fijaron tras la Fase 1 y tras ensayos de desarrollo con semillas $\ge 9000$ y con dos vídeos: `c1_transverse2_p2_v1_rigid_w0000_reff_003` y `c1_transverse2_p2_v1_high_w0000_reff_032`. La campaña usa semillas $100+$. En los bancos 1 y 2 el vídeo de desarrollo se ejecuta pero **no** cuenta para los dictámenes; en el banco 3 se declara que esos dos vídeos ya se habían visto. Los demás vídeos solo se han descargado y verificado; no se ha calculado nada con ellos.

## 2. Datos reales

C3VD-DEFCOL (Luk, Golhar et al., Johns Hopkins y Zaragoza; arXiv:2606.07891), publicado por su primer autor en HuggingFace con licencia CC BY 4.0. Se usan 18 vídeos de cuatro segmentos y dos colones, y de cada uno **solo** la malla deformada por fotograma y la trayectoria de la cámara. Las imágenes RGB no se usan: las genera un modelo de difusión y no obedecen una ley fotométrica conocida. La iluminación de los bancos 1 y 2 se calcula, por tanto, con el modelo de `docs/THEORY.md` sobre geometría escaneada.

La revisión del repositorio y el SHA-256 publicado de cada archivo están en `experiments/defcol_manifest.json`; `experiments/fetch_defcol.py` los descarga y comprueba. Los datos no se redistribuyen.

**Descartados.** C3VD original y SimCol3D: solo se alcanzan réplicas de terceros cuya licencia declarada no coincide con la original o falta, así que no se usan.

## 3. Banco 1: colones fantasma y diámetro de un pólipo

*Sintético.* Tubo de radio 16–24 mm con un pólipo de 8–14 mm, 30 semillas. Configuraciones: un LED coaxial con radiometría conocida y albedo supuesto constante; 2, 3 y 4 LED coplanares; 4 LED de alturas alternas ($h=\delta/2$). $\delta=3$ mm, ruido del 1 % a exposición total fija, albedo constante o con textura del 10 %. Mismo prior y mismo optimizador para todos. Métrica: error relativo del diámetro (cuerda entre bordes) y clasificación a 10 mm.
*Certificado.* 200 pólipos de 4–14 mm: intervalo de diámetro deducido solo de la imagen.
*Geometría escaneada.* 8 fotogramas por vídeo rígido: solución maximal y banda frente a la profundidad verdadera. Un punto es *despejado* si entre él y el borde del campo, por su meridiano, no hay huecos ni saltos de profundidad hacia fuera mayores que $\log d=0.08$ por paso.

| Hipótesis | Se sostiene si |
|---|---|
| H1.1 Con textura, el error de diámetro ordena K2 > K3 > K4 > K4 escalonado | además escalonado $\le2\%$ y K3 $\ge10\%$ (medianas) |
| H1.2 El intervalo certificado contiene el diámetro | 200 de 200 |
| H1.3 En geometría escaneada se cumplen $d^2\le Q$, la cota inferior y, en puntos despejados, la superior | 0 violaciones, $\ge99\%$, $\ge99\%$ |
| H1.4 Las oclusiones rompen la cota superior | cobertura global menor que en puntos despejados |

## 4. Banco 2: escala métrica

Puntos visibles en 8 vistas de cada vídeo rígido, ganancia libre por imagen, albedo libre por punto. Emisiones: LED desplazado, par y anillo de 3 fusionados; anillo de 3 y cuadrado escalonado modulados en **un solo** fotograma. $\delta\in\{1,1.5,2,3,4,6\}$ mm, ruido del 2 %, 200 repeticiones, estimador de máxima verosimilitud. Perturbaciones no modeladas: lóbulo especular del 10 % (exponente 30) y normales con error de 3°. Con un fotograma y albedo $\eta$-Lipschitz se tabula la fórmula cerrada (4.6c). Un vídeo con menos de 60 puntos comunes se excluye y se dice.

| Hipótesis | Se sostiene si |
|---|---|
| H2.1 Desviación típica $\propto\delta^{-1}$ (un LED, modulados) y $\propto\delta^{-2}$ (par y anillo fusionados) | exponente mediano en $[0.75,1.25]$ y $[1.7,2.3]$ |
| H2.2 El estimador alcanza la cota de Cramér–Rao | cociente en $[0.8,1.3]$ en $\ge90\%$ de los casos con cota $<0.05$ |
| H2.3 Un fotograma modulado informa más que 8 vistas del anillo fusionado, $\delta=3$ | en todos los vídeos |
| H2.4 Los cocientes modulados sesgan menos ante brillo especular que un LED con 8 vistas | en $\ge80\%$ de los vídeos |

## 5. Banco 3: odometría deformable y certificados

*Tubo anclado.* Lámina de Sanders–Koiter, 40 mm visibles, tramo oculto de 40–320 mm, modos axisimétrico y lateral. Deformaciones: la peor, gaussianas a energía fija, y bandas de contracción de 1–8 mm. El radio minimax usa la energía verdadera de cada caso.
*Colon escaneado.* Odometría rígida con correspondencias y profundidades **perfectas**, fotograma a fotograma, por mínimos cuadrados y recortada al 50 % más estático. Así, todo error procede de la deformación. *Pose oculta*: desplazamiento de la cámara que resulta de localizar el fotograma contra la anatomía en reposo.
*Certificados.* Hasta 12 parejas de instantes por vídeo, 250 puntos comunes, ruido de 0.1 mm. Presupuesto $r$: valor cuadrático medio del gradiente del desplazamiento. Errores inyectados: escala (10, 20 %), curvatura (10°, 20°), fallo local (10 % de puntos, 5 mm). Alarma: el certificado afirma un error $\ge0.5$ mm.

| Hipótesis | Se sostiene si |
|---|---|
| H3.1 El estimador de mínima energía no supera el radio y la peor deformación lo alcanza | en todos los casos |
| H3.2 Control: sin deformación la odometría es exacta | ATE $<10^{-6}$ mm |
| H3.3 El ATE crece con el nivel de deformación radial | en las dos ventanas |
| H3.4 El movimiento de la línea central oculta más pose que la contracción radial intensa | mediana mayor que el máximo de `high` |
| H3.5 Con $r\ge$ deformación real no hay falsas alarmas ni afirmaciones falsas; el certificado rígido da $\ge50\%$ de falsas alarmas en `high` | ambas |
| H3.6 Con $r=0.1$ se detecta el fallo local y no el error de escala del 10 % | $\ge90\%$ y $\le10\%$ |

## 6. Banco 4: PSNR frente a geometría

Tubo de 20 mm de radio con textura suave, 12 cámaras que avanzan 4 o 24 mm, 4 vistas reservadas dentro del recorrido, 3 semillas. Radiancia ambiente o fuente solidaria a la cámara con autoexposición y gamma. Gaussianas con geometría, opacidad y cámaras **congeladas**: el mejor color SH de grado 0, 1 o 3 es un problema lineal, de modo que el PSNR es el óptimo y no depende de un optimizador. Es un modelo reducido de 3DGS, no la implementación de referencia. Errores: radio (5, 10, 20 %), ruido de pose independiente (0.5, 1.5 mm), estiramiento axial conjunto de trayectoria y geometría (10, 20 %).

| Hipótesis | Se sostiene si |
|---|---|
| H4.1 Con recorrido de 4 mm, fuente solidaria y grado 3, un radio 20 % erróneo cuesta $\le2$ dB | en todas las semillas |
| H4.2 Geometría 20 % errónea con grado 3 supera en PSNR a la correcta con grado 0 | en $\ge80\%$ de las condiciones (entrenamiento) |
| H4.3 El ruido de pose independiente de 1.5 mm sí se ve | $\ge3$ dB en todas las condiciones |

## 7. Informe

Se comunican todas las hipótesis, también las que no se sostengan, y todas las tablas salen de `results/phase4/summary.json`. Los intervalos son del 95 %: Wilson para proporciones y *bootstrap* para medianas. No hay corrección por multiplicidad: cada hipótesis tiene un único criterio fijado aquí y el conjunto se lee como descriptivo.
