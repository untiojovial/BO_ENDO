# Informe del árbitro hostil

Objeciones formuladas contra el propio manuscrito en su versión previa, con lo que se hizo en cada caso. «Corregido» significa que cambió el texto, el código o las figuras; «límite» significa que la objeción es válida y no se puede resolver en este trabajo.

## Prioridad

**1. «¿No habían demostrado ya Prados–Faugeras y Breuß et al. (2012) las ambigüedades?»**
En parte, sí. Breuß et al. tienen la ecuación, una familia uniparamétrica con simetría circular, la cota $d^2\le Q$ y la observación de que los esquemas numéricos devuelven un miembro concreto. Dejan abierta la existencia de soluciones sin simetría. Prados y Faugeras reconocen que la ecuación sola tiene muchas soluciones y obtienen unicidad con la profundidad del borde o con una restricción de estado, que elige la mayor. Prueban que esa es la superficie real si la profundidad crece hacia el borde, condición que un tubo visto por dentro incumple.
*Corregido.* La tabla 1 separa qué es suyo y qué se añade. El lema 4.1 se atribuye como extensión de su familia, la cota $2v\le Q$ se cita con su número de ecuación y la elección de la solución mayor, parte (a) del teorema 4.5, se atribuye a Prados y Faugeras. Este último punto se corrigió después de leer su texto completo: antes se les atribuía menos de lo que hicieron.

**2. «Una ecuación de primer orden tiene una solución por cada dato de Cauchy. La dimensión infinita es trivial.»**
Es la objeción más seria y la versión previa no la contestaba. Localmente es cierto.
*Corregido.* La sección 3 lo reconoce y delimita la aportación: superficies suaves en todo un anillo del campo de visión y cerradas alrededor del lumen, forma explícita y extremos calculables.

**3. «Con dos LED hace falta un dato de contorno, y con tres basta un punto semilla. Ya está en Mecca et al.»**
Cierto. Su teorema 7.1 implica que tres fuentes coplanares no alineadas dejan a lo sumo un parámetro libre, y la versión previa presentaba la clasificación entera como propia. *Corregido* tras leer el original, en la introducción, la tabla 1 y la sección 6. Se mantiene como aportación que el parámetro existe a primer orden, su forma, su desaparición con fuentes no coplanares y el diseño.

**4. «Falta Okatani y Deguchi (1997).»** Cierto. *Corregido*: citado como origen del modelo en endoscopia (A-10 en `docs/PRIORITY_AUDIT.md`).

## Relevancia

**5. «Hay especulares, interreflexiones y *priors* aprendidos. ¿Qué importa una ambigüedad lambertiana exacta?»**
*Corregido* con cuatro respuestas en la sección 9: un lóbulo colocalizado no la elimina (teorema 3.4); los términos no modelados tratados como ruido amplían la familia; un *prior* decide, y el teorema 4.5 dice en qué sentido; y la banda es estrecha lejos de la cámara. La versión previa aplicaba aquí un teorema que solo trata de escala; se ha retirado.

**6. «Vuestro propio experimento muestra que un solo LED calibrado mide bien los pólipos.»**
Cierto, y contradice la alarma clínica de partida. *Corregido*: se dice en la sección 8.1 y en la discusión. El riesgo está en ganancia y albedo desconocidos, incidencia rasante y borde del campo.

**7. «Un sistema SLAM tiene paralaje. Los fantasmas son de una sola imagen.»**
Cierto; la versión previa no lo decía. *Corregido*: párrafo «One image, several images» en la sección 2.

**8. «¿Es factible modular 2–3 LED a 30–60 fps?»**
*Corregido*: existen prototipos sincronizados con el sensor. A 10 mm/s y 60 fps la cámara avanza un 6 % de un desplazamiento de 3 mm entre fotogramas, que es error si se ignora y línea de base si se estima. El movimiento del tejido no tiene ese remedio. La alternativa por color cambia la latencia por una hipótesis de cromaticidad. No se analizan sombras del relieve, sellado ni limpieza: **límite**.

## Teoría

**9. «“Óptimo” sin decir para qué.»** *Corregido* en resumen, introducción y teorema: minimiza la media azimutal de la varianza de profundidad, a orden dominante, entre las constelaciones que caben en un cilindro dado.

**10. «La cota superior falla en cuanto hay un pliegue.»** Cierto: en geometría escaneada se cumple en el 94,2 % de los puntos y no en todos. *Corregido* antes de congelar el protocolo: corolario 4.7(c) e hipótesis H1.3 y H1.4.

**11. «La información de Fisher supone forma y poses conocidas.»** Es una cota optimista. *Corregido*: se dice en el teorema, en la sección 5 y en los límites.

**12. «Decís “verificado en Lean”. ¿Todo?»** No. *Corregido*: la tabla 3 indica la cobertura de cada enunciado y el apéndice B enumera lo que solo tiene prueba en papel.

## Experimentos

**13. «No hay ni una imagen real.»** Cierto. **Límite**, y el más importante. La fotometría se simula con el mismo modelo que se estudia. Figura en el resumen, en «Data» y como primer punto de los límites.

**14. «¿Ajustasteis las hipótesis a los resultados?»** Protocolo, umbrales y código se fijaron por SHA-256 en un *commit* anterior a la campaña. Los umbrales no eran ciegos: se habían visto dos vídeos de desarrollo, y se declara. H2.3 falla y se publica como predicción errónea, con un diagnóstico marcado como posterior. H2.4 se cumple justo en el umbral, y se dice.

**15. «Las medianas ocultan fallos.»** Cierto. En 3 de 30 escenas un borde del pólipo cae fuera de la ventana y el error llega a 89 veces el diámetro, incluso con el diseño recomendado. *Corregido*: se comunica sin excluir casos.

**16. «Cinco vídeos y dos colones de silicona no son una población.»** Cierto. **Límite** declarado. No se hacen inferencias poblacionales.

**17. «El banco de PSNR no es 3DGS.»** Cierto: geometría congelada y color óptimo por mínimos cuadrados. Aísla la pregunta, pero no describe un sistema completo. Declarado. La explicación de por qué la luz móvil oculta geometría se presenta como probable, no como demostrada.

**18. «548 ensayos sin falsas alarmas, ¿cuántos son triviales?»** Pertinente. *Corregido*: 452 tienen movimiento real del tejido. También se declara la tolerancia usada para contar afirmaciones falsas.

## Dictamen simulado

**Revisión mayor.** La teoría es correcta hasta donde se ha podido comprobar y la atribución es ahora defendible. Un árbitro de IJCV, T-PAMI o T-RO pedirá con toda probabilidad un experimento con imágenes reales y fuente calibrada; para SIIMS o *Inverse Problems* el contenido actual es más adecuado.

## Puerta de la fase 5

**Cerrada, con dos límites que no se pueden corregir aquí.** Toda objeción corregible se ha llevado al texto, al código o a la teoría. Quedan abiertas la ausencia de imágenes reales (13) y el tamaño de la muestra (16), junto con la ingeniería del cabezal no estudiada (8). Hay fuentes de prioridad leídas solo por resumen; la lista está en `SUBMISSION_CHECKLIST.md`. Las dos que se leyeron enteras al final obligaron a rebajar una atribución cada una, así que conviene leer las demás antes de enviar.
