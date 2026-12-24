# Auditoría matemática adversarial

**Fase 2.** Documento generado por `experiments/build_phase2_docs.py` a partir de `results/phase2/audit.json`. Cada demostración de [`THEORY.md`](THEORY.md) se examina con la pregunta «¿qué paso podría fallar?». Donde el paso falla, se corrige el enunciado, no la redacción.

## Dictamen

**GO.** Los cinco teoremas y las dos proposiciones secundarias resisten el examen con las hipótesis que ahora se declaran. Ocho enunciados se modificaron durante la auditoría.

## 1. Correcciones introducidas por la auditoría

| N.º | Dónde | Problema detectado | Corrección |
|---|---|---|---|
| M-01 | 2.5 | Con $\bar v\in C^2$ la imagen es solo $C^1$ y el hamiltoniano no basta para un flujo característico $C^1$ | Se exige $\bar v\in C^3$ |
| M-02 | 3.2(a) | La prueba inicial usaba el máximo de $v-v_{\rm up}$ y exigía $v\in C^1$ | Prueba por meridianos; ahora admite superficies Lipschitz con pliegues |
| M-03 | 3.2(b) | La cota inferior es falsa sin fijar la topología: existe la rama creciente | Hipótesis $\partial_\theta v\le0$ en el borde interior |
| M-04 | 3.6 | La selección maximal solo estaba probada en la clase axisimétrica | Se prueba para cualquier imagen; el término anisótropo de LightDepth queda restringido a la clase axisimétrica |
| M-05 | 4.4 | «Una sola vista da información nula» es falso si se encienden varias emisiones por separado | Se enuncia por fotograma (fila), no por pose |
| M-06 | 5.3 | Con $K=2$, una ganancia relativa desconocida **añade** ambigüedad | Se da la solución explícita |
| M-07 | 5.4 | La cota del resto no acota su derivada | Se usa la analiticidad de su desarrollo |
| M-08 | 7.1 | El exponente $2L+1$ de la Fase 1 no vale con apertura bidimensional | Exponente $L+1$ y cota inferior exacta de Bessel (K-13) |

## 2. Examen por enunciado

### 1.1–1.3. Reducción esférica
- *Regularidad.* Solo interviene $\nabla d$: basta diferenciabilidad. No se usa la curvatura.
- *Orientación.* $c>0$ es automático en un grafo radial, de modo que no hay sombras propias con fuente colocalizada.
- *Punto débil.* 1.3 exige $Q\in C^1$. Con pliegues, la incidencia frontal puede ocurrir sin punto crítico de $Q$; por eso 1.3 no se usa en 3.2(a) ni en 3.6.

### 2.1–2.4. Pares fantasma
- *¿Se oculta una condición de contorno?* No. La identidad es puntual, algebraica en las primeras derivadas.
- *¿Hay choques?* La forma cerrada no usa características, luego la cuestión no se plantea.
- *¿Es trivial la familia?* $b$ no es múltiplo de $a$: no es un cambio de escala. Breuß et al. (2012) dan una familia uniparamétrica y dejan abierta la existencia de soluciones no axisimétricas.
- *Límite real.* $|g|<R^2\cot^2\theta_{\max}$ se anula cuando $\theta_{\max}\to90^\circ$: en ópticas de gran angular la familia (2.2) es pequeña.

### 2.5. Imagen prescrita y BRDF general
- *Choques.* El teorema es local en $h$: garantiza ausencia de cáusticas para perturbaciones pequeñas en **todo** el anillo, no para perturbaciones arbitrarias. El tamaño admisible no se cuantifica en general.
- *Comprobación directa* con borde no axisimétrico y tres reflectancias:

| Reflectancia | Discrepancia de imagen | Condición de banda | Jacobiano mínimo | Cambio máximo de profundidad |
|---|---|---|---|---|
| lambertiana | $8{,}1\cdot10^{-13}$ | $2{,}5\cdot10^{-12}$ | 0,95 | 2,1 % |
| lóbulo 40 %, exponente 20 | $1{,}1\cdot10^{-12}$ | $2{,}5\cdot10^{-12}$ | 0,95 | 2,1 % |
| lóbulo 70 %, exponente 50 | $9{,}3\cdot10^{-13}$ | $1{,}8\cdot10^{-12}$ | 0,95 | 2,1 % |

- *Especularidad.* La conclusión cubre lóbulos colocalizados. No cubre agua o moco con normales distintas de la del tejido.
- *Viñeteo.* Es un factor $V(u)$ común a todas las superficies candidatas. Un error en su calibración equivale a un error en $Q$, no a una ambigüedad nueva.

### 3.1–3.4. Banda exacta
- *Singularidad de la raíz en $2v=Q$.* $\mathcal G$ no es Lipschitz allí. La unicidad se obtiene por monotonía, y solo hacia dentro; hacia fuera es falsa.
- *Fubini.* La cota por meridianos usa que una función Lipschitz satisface la desigualdad c.t.p. en casi todo meridiano, y la continuidad la extiende.
- *Falsación.* 40 superficies no axisimétricas aleatorias con la imagen exacta del cilindro: 0 violaciones de la banda.
- *Cotas (3.1).* Holgura mínima frente a la banda exacta, para semicampos de 30° a 85°: 0 (inferior) y $-2{,}2\cdot10^{-16}$ (superior), es decir, igualdad en el borde salvo redondeo y ninguna violación.
- *Límite real.* No se admiten oclusiones. Las haustras profundas quedan fuera del teorema.

### 3.5–3.8. Aumento y selección
- *¿Existe $v_{\max}$ en la clase?* Sí: Perron da una solución Lipschitz. No es necesariamente $C^1$; el minimizador puede tener pliegues.
- *¿Es una tautología que la suavidad prefiera la superficie lejana?* No: $|\nabla d|$ decrece con $v$ **porque** la imagen está fijada. Sin esa restricción el mínimo es $d$ constante.
- *Comprobación.* Esquema monótono de primer orden, independiente de la prueba. Error frente a $v_{\rm up}$ y exceso mínimo relativo de $v_{\max}$ sobre un par fantasma no axisimétrico:

| Nodos en θ | Error axisimétrico | Exceso mínimo sobre el par |
|---|---|---|
| 60 | 2,59 % | $7{,}9\cdot10^{-5}$ |
| 120 | 1,28 % | $4{,}2\cdot10^{-5}$ |
| 240 | 0,63 % | $-9{,}2\cdot10^{-6}$ |

  El error se reduce a la mitad al doblar la malla. El último exceso es negativo por debajo del error de discretización.
- *Límite real.* El resultado describe minimizadores globales. No predice el comportamiento de una red ni de un optimizador detenido antes de converger.

### 4.1–4.5. Escala
- *Orden del resto de (4.2), medido.* Un LED: 2,02 (teórico 2). Anillo de tres: 3,00 (teórico 3). Pareja opuesta: 4,00; la simetría central anula además el orden 3.
- *Hipótesis favorable.* 4.4 supone conocidas la forma y las poses. Es una cota superior de la información: ningún sistema SLAM con esas mismas ganancias y albedos libres puede superarla.
- *Independencia del ruido.* El suavizado, la compresión y la cuantificación correlacionan el ruido. Cambian las constantes, no los exponentes.
- *4.5 es exacta, no infinitesimal.* Escenas con escala alterada un 10 % y tres fotogramas: discrepancia de imagen $4{,}9\cdot10^{-15}$. El precio es un giro de normales de hasta 68°, incompatible con la forma real: la proposición afecta a métodos que estiman normales por punto sin imponer integrabilidad.

### 4.6. Error minimax
- *Dualidad.* La forma cerrada (4.4) coincide con el programa lineal en todos los casos probados; error relativo máximo $5{,}6\cdot10^{-16}$.
- *Límite real.* (4.4) es exacta para el modelo linealizado. Valores de $E_{\min}$ cercanos a la unidad indican pérdida de la escala, no una cifra de error.

### 5.1–5.4. Razones
- *Cota (5.2).* 20000 configuraciones aleatorias: cociente máximo entre resto y cota 0,960.
- *Ganancias desconocidas.* Dimensión del núcleo con ganancias conocidas y libres: $K=3$: 1 y 1; $K=4$: 1 y 1; escalonado: 0 y 0. Para $K=2$, la solución explícita satisface la ecuación con residuo $1{,}7\cdot10^{-9}$.
- *¿Ambigüedad exacta o de primer orden?* De primer orden. Con $\delta$ finito la familia $C_0/(m\cdot x)^2$ se rompe a orden $\delta^2$. El manuscrito no debe llamarla ambigüedad exacta.

### 5.5–5.7. Información y diseño
- *Fórmulas frente al jacobiano exacto.* Desviación máxima relativa: $K=3$ $3{,}1\cdot10^{-14}$; $K=4$ $2{,}5\cdot10^{-5}$; $K=5$ $3{,}0\cdot10^{-3}$; $K=6$ $3{,}3\cdot10^{-5}$. La de $K=5$ es mayor porque el armónico 3 se confunde con el $-2$ a orden siguiente.
- *Ángulo ciego del cilindro.* Información normalizada por $(\delta/d)^4$:

| θ | Exacta | Predicha |
|---|---|---|
| 15° | 0,8438 | 0,8438 |
| 30° | 0,2813 | 0,2812 |
| 40° | 0,0339 | 0,0339 |
| 45° | 0,0000 | 0,0000 |
| 50° | 0,0339 | 0,0339 |
| 60° | 0,2813 | 0,2812 |
| 75° | 0,8438 | 0,8438 |

- *Diseño.* 60000 constelaciones aleatorias: mejor $\lambda_{\min}$ 0,434 frente al óptimo 0,5; mejor cociente con la cota (5.6) 1,055, nunca por debajo de 1.
- *Punto débil.* La optimalidad se refiere al criterio píxel a píxel con exposición total fija. No incluye sombras, saturación ni la geometría del cabezal.

### 6.1–6.4. Pose y certificados
- *Radio minimax.* 200 problemas aleatorios: el error del estimador de mínima energía no supera el radio (máximo 0,939) y el caso extremal lo alcanza (1,000000).
- *Punto débil.* $B$ representa lo observable. Si las imágenes no fijan la forma visible, el radio crece: 6.1 con $K$ condensada es una cota inferior del error real.
- *Certificados.* 400 ternas aleatorias con presupuestos aleatorios: 0 violaciones de las cuatro desigualdades.
- *Trivialidad.* La proposición 6.3 es elemental. Se presenta como herramienta, no como aportación principal.

### 7.1. Armónicos esféricos

| L | Exponente, apertura 2D | Teórico | Exponente, círculo máximo | Teórico |
|---|---|---|---|---|
| 0 | 0,98 | 1 | 1,02 | 1 |
| 1 | 1,99 | 2 | 2,99 | 3 |
| 2 | 3,00 | 3 | 4,87 | 5 |
| 3 | 4,01 | 4 | 7,41 | 7 |

- *Cota (7.1).* Cociente residuo/cota en aperturas amplias entre 1,002 y 1,305: nunca inferior a 1 y poco conservadora.
- *Redondeo.* El exponente medido para $L=3$ en el círculo máximo está afectado por la precisión doble.

## 3. Lo que esta teoría no demuestra

1. Que un sistema concreto (LightDepth, LightNeuS, NR-SLAM, EndoGSLAM) falle en datos clínicos.
2. Que la ambigüedad persista con interreflexiones. En una cavidad la luz indirecta depende de la forma global y podría romperla o deformarla.
3. Que la constelación óptima sea fabricable en un colonoscopio comercial.
4. Unicidad de la reconstrucción con LED no coplanares fuera del régimen $\delta\ll d$.
