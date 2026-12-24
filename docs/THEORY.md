# Teoría

**Fase 2.** Definiciones, enunciados y demostraciones completas. Etiquetas: `[DEM]` demostrado aquí, `[CONOCIDO]` atribuido a la literatura, `[NUM]` comprobado numéricamente, `[LEAN]` formalizado (véase `LEAN_STATUS.md`), `[ARB]` certificado con aritmética de bolas. La auditoría línea a línea está en [`ADVERSARIAL_MATH_AUDIT.md`](ADVERSARIAL_MATH_AUDIT.md).

Correspondencia con la especificación: T1 ↔ 1B, T2 ↔ 1B.3 y 1C, T3 ↔ 2A y 2B, T4 ↔ 4A y 4B, T5 ↔ 3A, P6 ↔ 3B, P7 ↔ 3C.

---

## 0. Modelo e hipótesis

La cámara está en el origen. Una dirección de vista es $u\in\Omega\subset S^2$, con $\Omega$ un dominio conexo de frontera Lipschitz. La superficie visible es el grafo radial $X(u)=d(u)\,u$, con $d>0$ localmente Lipschitz. En los puntos de diferenciabilidad, $n$ es la normal unitaria orientada hacia la cámara y $\alpha$ el ángulo de incidencia: $c:=\cos\alpha=n\cdot(-u)>0$.

**(H1)** Reflectancia lambertiana de albedo $\rho$. **(H2)** Fuente puntual isótropa con caída $1/r^2$. **(H3)** Sin interreflexiones ni luz ambiente. **(H4)** Respuesta de la cámara y viñeteo $V(u)$ conocidos y descontados.

Una fuente de potencia $P$ situada en $x\in\mathbb R^3$ produce la señal
$$I(u)=\frac{P\,g\,\rho}{\pi}\;\frac{\max\{0,\,n\cdot(x-X)\}}{|x-X|^3}.\tag{0.1}$$
El producto $A:=Pg\rho/\pi$ agrupa potencia, ganancia y albedo. Con fuente colocalizada ($x=0$), $I=A\,c/d^2$ y todo punto visible está iluminado: el grafo radial no produce sombras arrojadas ni propias.

**Observación 0.1.** $I$ en un punto de la superficie depende de la posición de la fuente, no de la posición de la cámara. Se usa en 4.7.

---

## 1. Reducción esférica

**Notación.** $v:=d^2/2$, $w:=\log d$, $Q:=A/I$. $\nabla$ es el gradiente en $S^2$. En coordenadas $(\theta,\varphi)$ alrededor del eje óptico, $|\nabla v|^2=v_\theta^2+v_\varphi^2/\sin^2\theta$.

**Lema 1.1.** `[CONOCIDO: Prados–Faugeras 2005; Breuß et al. 2012, ec. (3.6)]` `[LEAN]` En todo punto de diferenciabilidad,
$$c=\bigl(1+|\nabla w|^2\bigr)^{-1/2},\qquad |\nabla v|^2+4v^2=Q^2 .\tag{1.1}$$

*Demostración.* Para $e\in T_uS^2$, $\partial_eX=(\partial_e d)u+d\,e$. El vector $N=d\,u-\nabla d$ cumple $N\cdot\partial_eX=d\,\partial_ed-d\,\partial_ed=0$. Luego $n=-N/|N|$, $|N|^2=d^2+|\nabla d|^2$ y $c=n\cdot(-u)=d/|N|$. Entonces $Q=d^2/c$ y $Q^2=d^4(1+|\nabla d|^2/d^2)=d^4+d^2|\nabla d|^2=4v^2+|\nabla v|^2$. ∎

**Lema 1.2 (lectura homogénea).** `[DEM]` Sea $G(x)=2v(x/|x|)/|x|^2$, extensión $(-2)$-homogénea. La superficie es $\{G=1\}$ y $|\nabla G(u)|=2Q(u)$ para $u\in\Omega$.

*Demostración.* $G(ru)=2v(u)/r^2=1$ equivale a $r=d(u)$. En $|x|=1$ la derivada radial es $-4v$ y la parte tangencial es $2\nabla v$; por tanto $|\nabla G|^2=16v^2+4|\nabla v|^2=4Q^2$. ∎

**Lema 1.3 (incidencia frontal).** `[DEM]` Siempre $2v\le Q$, con igualdad si y solo si $\alpha=0$. Si $v,Q\in C^1$ y $2v=Q$ en un punto interior, allí $\nabla Q=0$.

*Demostración.* $2v/Q=c\le1$. En el punto de contacto (1.1) da $\nabla v=0$. Como $2v-Q\le0$ alcanza allí un máximo interior, $2\nabla v=\nabla Q$. ∎

---

## 2. Teorema 1: pares fantasma

**Teorema 2.1 (polarización).** `[DEM]` `[LEAN]` Sean $a,b$ funciones de clase $C^1$ con $a>|b|$. Las superficies $v_\pm=a\pm b$ tienen la misma imagen, con el mismo $A$, si y solo si
$$\langle\nabla a,\nabla b\rangle+4ab=0,\tag{2.1}$$
lo que equivale a $\nabla G_a\cdot\nabla G_b=0$ para las extensiones $(-2)$-homogéneas.

*Demostración.* $Q_+^2-Q_-^2=4\langle\nabla a,\nabla b\rangle+16ab$. Con el cálculo del lema 1.2, $\nabla G_a\cdot\nabla G_b=16ab+4\langle\nabla a,\nabla b\rangle$. ∎

**Teorema 2.2 (forma cerrada).** `[DEM]` `[LEAN]` Sea $0<\theta_{\min}<\theta_{\max}<\pi/2$, $R>0$ y $g\in C^1(S^1)$ con $\|g\|_\infty<R^2\cot^2\theta_{\max}$. Las dos superficies
$$\frac{R^2}{x^2+y^2}\pm\frac{g(\varphi)}{z^2}=1\qquad(\theta_{\min}\le\theta\le\theta_{\max})\tag{2.2}$$
son grafos radiales positivos y producen la misma imagen con el mismo $A$ constante. Su $Q$ común es
$$Q^2=\frac{R^4}{\sin^6\theta}+\frac{g^2}{\cos^6\theta}+\frac{g'^2}{4\sin^2\theta\cos^4\theta}.\tag{2.3}$$
La aplicación $g\mapsto(v_+,v_-)$ es inyectiva; el conjunto de pares contiene una bola de un espacio de Banach de dimensión infinita.

*Demostración.* $G_a=R^2/(x^2+y^2)$ y $G_b=g(\varphi)/z^2$ son $(-2)$-homogéneas. $\nabla G_a$ es paralelo a $e_\varrho$. $\nabla G_b=\frac{g'}{\varrho z^2}e_\varphi-\frac{2g}{z^3}e_z$ no tiene componente en $e_\varrho$. El producto escalar es nulo y se aplica 2.1. En $S^2$: $2a=R^2/\sin^2\theta$ y $2b=g/\cos^2\theta$; $a>|b|$ equivale a $|g|<R^2\cot^2\theta$, que se cumple en todo el anillo. Con $4a^2+a_\theta^2=\frac{R^4}{\sin^4\theta}+\frac{R^4\cos^2\theta}{\sin^6\theta}=\frac{R^4}{\sin^6\theta}$, el cálculo análogo $4b^2+b_\theta^2=g^2/\cos^6\theta$ y $b_\varphi^2/\sin^2\theta=g'^2/(4\sin^2\theta\cos^4\theta)$ se obtiene (2.3). La inyectividad es inmediata porque $g=(v_+-v_-)\cos^2\theta$. ∎

**Corolario 2.3 (caso axisimétrico).** `[DEM]` Si $g\equiv C$, las superficies son de revolución, $\varrho(z)=R\,(1\mp C/z^2)^{-1/2}$: un lumen que se ensancha y otro que se estrecha hacia la cámara.

**Proposición 2.4 (media arbitraria).** `[DEM]` Sea $a\in C^2(\Omega)$, $a>0$, sin puntos críticos, y $\Gamma\subset\Omega$ una curva $C^1$ que cada órbita de $\nabla a$ corta exactamente una vez y transversalmente. Para cada $b_0\in C^1(\Gamma)$ existe una única solución $b\in C^1(\Omega)$ de (2.1) con $b|_\Gamma=b_0$. Si $\sup_\Omega|b|/a<1$, el par $a\pm b$ es fantasma.

*Demostración.* (2.1) es lineal de primer orden: a lo largo de $\dot\gamma=\nabla a(\gamma)$, $\frac{d}{dt}b(\gamma)=-4a\,b$, de donde $b=b_0\exp(-4\int a\,dt)$. El flujo de un campo $C^1$ es $C^1$ y la transversalidad hace de $(t,\Gamma)$ un sistema de coordenadas $C^1$. ∎

El espacio de datos $b_0$ es de dimensión infinita: **la ambigüedad no es particular del cilindro**.

**Teorema 2.5 (imagen prescrita y BRDF general).** `[DEM]` Sea $I=A\,f(c)/d^2$ con $f\in C^2((0,1))$, $f'>0$. Sea $\bar v\in C^3$ una superficie axisimétrica con $\bar v_\theta<0$ en un anillo cerrado $\mathcal A=[\theta_{\min},\theta_{\max}]\times S^1$ y $\bar I$ su imagen. Existe $\varepsilon>0$ tal que para todo $h\in C^2(S^1)$ con $\|h\|_{C^2}<\varepsilon$ hay una única solución $C^2$ en $\mathcal A$ con $v_\theta<0$, imagen $\bar I$ y $v(\theta_{\max},\cdot)=\bar v(\theta_{\max})+h$.

*Demostración.* $\bar v\in C^3$ da $\bar I\in C^2$, de modo que el hamiltoniano que sigue es $C^2$ y su flujo característico es $C^1$. Como $f$ es estrictamente creciente, $\bar I$ fija $c=f^{-1}(2v\bar I/A)$ en función de $v$. Junto con $c=2v/\sqrt{4v^2+|\nabla v|^2}$ se obtiene $|\nabla v|=\Psi(\theta,v):=2v\tan\arccos f^{-1}(2v\bar I/A)$, de clase $C^2$ y positiva cerca de la gráfica de $\bar v$ (allí $|\bar v_\theta|>0$ equivale a $c<1$). Sea $H=|p|^2-\Psi^2$. En $\theta=\theta_{\max}$ el dato fija $p_\varphi=h'$ y $p_\theta=-(\Psi^2-h'^2/\sin^2\theta_{\max})^{1/2}$; el borde no es característico porque $\partial H/\partial p_\theta=2p_\theta\ne0$. Las características satisfacen $\dot\theta=2p_\theta$. Para $h=0$ son los meridianos, recorridos con $\dot\theta<0$ y en tiempo finito por compacidad. Los datos iniciales $(h,h')$ dependen de forma $C^1$ de $\varphi$; por dependencia continua respecto a los datos, para $\varepsilon$ pequeño $\dot\theta$ sigue siendo negativo, las curvas pueden parametrizarse por $\theta$ y las aplicaciones $\varphi_0\mapsto\varphi(\theta;\varphi_0)$ están $C^1$-próximas a la identidad de $S^1$, uniformemente en $\theta$. Son por tanto difeomorfismos: no hay cáusticas en $\mathcal A$. El método de las características da una solución única, $C^2$. ∎

**Observación 2.6.** Para $f(c)=c$ se recupera el caso lambertiano; con $f$ un modelo lambertiano más un lóbulo especular colocalizado creciente en $c$, la conclusión se mantiene. **La ambigüedad infinito-dimensional no depende de la hipótesis lambertiana**; sí dependen de ella la forma cerrada (2.2) y las constantes de la sección 3. El viñeteo $V(u)$ multiplica por igual todas las imágenes de una familia y no la altera.

**Lema 2.7 (escala global).** `[CONOCIDO]` `[LEAN]` $(d,A)\mapsto(\lambda d,\lambda^2A)$ conserva la imagen.

---

## 3. Teorema 2: banda exacta y selección

En esta sección $Q$ es **axisimétrica**, $Q\in C^1([\theta_{\min},\theta_{\max}])$, $Q>0$, $Q'<0$, salvo en 3.5, donde es arbitraria. El cilindro de radio $R$ corresponde a $Q=R^2/\sin^3\theta$, $v_{\rm cil}=R^2/(2\sin^2\theta)$.

**Lema 3.1 (familia axisimétrica).** `[DEM]` Para $\beta\in[0,\pi/2]$ el problema $v'=-\sqrt{Q^2-4v^2}$, $2v(\theta_{\max})=Q(\theta_{\max})\sin\beta$ tiene una única solución $v_\beta\in C^1([\theta_{\min},\theta_{\max}])$. Cumple $0<2v_\beta<Q$ para $\theta<\theta_{\max}$, es continua y estrictamente creciente en $\beta$.

*Demostración.* Sea $s=\theta_{\max}-\theta$ y $\dot v=\sqrt{Q^2-4v^2}=:\mathcal G(s,v)$, continua en $\{0\le2v\le Q\}$. *Existencia.* Teorema de Peano con $\mathcal G$ prolongada por $0$ cuando $2v>Q$. *Permanencia.* $\dot v\ge0$, luego $v\ge0$, y $\dot v>0$ en $v=0$ da $v>0$ para $s>0$. Si $2v(s_1)=Q(s_1)$ con $s_1>0$ y $2v\le Q$ antes, entonces $\frac{d}{ds}(2v-Q)(s_1)=0-\dot Q(s_1)<0$, porque $\dot Q=-Q'>0$; eso exigiría $2v-Q>0$ justo antes de $s_1$, contradicción. *Unicidad y monotonía.* $\mathcal G$ es decreciente en $v\ge0$: si $v_1-v_2$ se anula en $s_0$ y es positiva después, su derivada es $\le0$, contradicción. Luego la solución es única hacia dentro y $|v_1-v_2|$ no crece con $s$, lo que da continuidad en $\beta$. Si $v_\beta(s_1)=v_{\beta'}(s_1)$ con $s_1>0$, ambas están en la zona $0<2v<Q$, donde $\mathcal G$ es localmente Lipschitz; coinciden también hacia atrás en $(0,s_1]$ y, por continuidad, en $s=0$, luego $\beta=\beta'$. ∎

Escríbase $v_{\rm low}=v_0$ y $v_{\rm up}=v_{\pi/2}$.

**Teorema 3.2 (banda exacta).** `[DEM]` `[LEAN: (a)]`
(a) Si $v\ge0$ es Lipschitz y $|\nabla v|^2+4v^2\le Q^2$ en casi todo punto del anillo, entonces $v\le v_{\rm up}$.
(b) Si $v>0$ es solución $C^1$ y $\partial_\theta v\le0$ en $\theta=\theta_{\min}$, entonces $v\ge v_{\rm low}$.
(c) Para cada $\theta<\theta_{\max}$, todo valor de $(v_{\rm low}(\theta),v_{\rm up}(\theta)]$ se alcanza por una superficie $C^1$ con la misma imagen y el mismo $A$.

*Demostración.* (a) Por Fubini, para casi todo $\varphi$ la restricción al meridiano es Lipschitz y satisface $|\partial_\theta v|\le\sqrt{Q^2-4v^2}$ c.t.p.; por continuidad $2v\le Q$ en todas partes. En la variable $s$: $\dot v\le\mathcal G(s,v)$, $\dot v_{\rm up}=\mathcal G(s,v_{\rm up})$ y $v(0)\le Q/2=v_{\rm up}(0)$. Si $v>v_{\rm up}$ en $(s_0,s_1]$ con igualdad en $s_0$, la monotonía de $\mathcal G$ da $\frac{d}{ds}(v-v_{\rm up})\le0$ allí, contradicción. Por continuidad en $\varphi$ la cota vale en todo meridiano.

(b) Sea $m=\min(v-v_{\rm low})$ y supóngase $m<0$, alcanzado en $(\theta_*,\varphi_*)$. *Interior:* los gradientes coinciden, y (1.1) da $v=v_{\rm low}$ por ser ambas no negativas; contradicción. *Borde exterior:* $v_{\rm low}=0<v$. *Borde interior:* el mínimo respecto a $\varphi$ da $\partial_\varphi v=0$ y el mínimo respecto a $\theta\ge\theta_{\min}$ da $\partial_\theta v\ge v_{\rm low}'$. Con $\partial_\theta v\le0$ se tiene $|\partial_\theta v|\le|v_{\rm low}'|$, y $Q^2=|\partial_\theta v|^2+4v^2<v_{\rm low}'^2+4v_{\rm low}^2=Q^2$, contradicción.

(c) $\beta\mapsto v_\beta(\theta)$ es continua, con valores extremos $v_{\rm low}(\theta)$ y $v_{\rm up}(\theta)$; se aplica el teorema del valor intermedio. ∎

**Observación 3.3.** La hipótesis de (b) fija la topología tubular: la profundidad crece hacia el fondo del lumen. Por el lema 1.3, $|\nabla v|>0$ en el interior, de modo que una solución axisimétrica $C^1$ es monótona; la rama creciente corresponde a una pared cóncava frente a la cámara, que es otra ambigüedad, discreta y conocida (cóncavo/convexo). La parte (a) admite aristas y pliegues, pero no saltos de profundidad: las haustras con oclusión quedan fuera.

**Teorema 3.4 (cotas explícitas para la imagen de un cilindro).** `[DEM]` `[ARB]` Sea $Q=R^2/\sin^3\theta$ y $r(\theta)=d(\theta,\varphi)/d_{\rm cil}(\theta)$ para cualquier superficie que cumpla 3.2(a), y 3.2(b) en la cota inferior. Entonces
$$1-\left(\frac{\tan(\theta/2)}{\tan(\theta_{\max}/2)}\right)^{2}\;\le\;r(\theta)^2\;\le\;1+\tan^2\theta\,\cot^2\theta_{\max}\left(\frac1{\sin\theta_{\max}}-1\right).\tag{3.1}$$
En particular la anchura relativa de la banda es $O(\tan^2\theta)=O((R/z)^2)$ en el fondo del lumen.

*Demostración.* Basta probarlo para $v_{\rm up}$ y $v_{\rm low}$. Sea $v$ una de ellas, $\Delta=v-v_{\rm cil}$. Restando las dos ecuaciones, $v'^2-v_{\rm cil}'^2=-4(v^2-v_{\rm cil}^2)$, es decir
$$\Delta'=\kappa\,\Delta,\qquad \kappa=\frac{4(v+v_{\rm cil})}{|v'|+|v_{\rm cil}'|}>0.\tag{3.2}$$
*Superior.* $\Delta(\theta_{\max})=\frac{R^2}{2}(\sin^{-3}\theta_{\max}-\sin^{-2}\theta_{\max})\ge0$, luego $\Delta\ge0$ y $|v'|\le|v_{\rm cil}'|$. Entonces $\kappa\ge4v_{\rm cil}/|v_{\rm cil}'|=2\tan\theta$ y $\Delta(\theta)\le\Delta(\theta_{\max})\cos^2\theta_{\max}/\cos^2\theta$. Al dividir por $v_{\rm cil}(\theta)$ resulta la cota superior.
*Inferior.* $\Delta(\theta_{\max})=-v_{\rm cil}(\theta_{\max})$. Con $v\ge0$ y $|v'|\le Q$: $\kappa\ge4v_{\rm cil}/(Q+|v_{\rm cil}'|)=2\sin\theta/(1+\cos\theta)=2\tan(\theta/2)$. Como $\int2\tan(t/2)\,dt=-4\log\cos(t/2)$, $|\Delta(\theta)|\le v_{\rm cil}(\theta_{\max})\bigl(\cos(\theta_{\max}/2)/\cos(\theta/2)\bigr)^4$. Dividiendo por $v_{\rm cil}(\theta)$ y usando $\sin^2t/\cos^4(t/2)=4\tan^2(t/2)$ se obtiene la cota inferior. ∎

**Proposición 3.5 (aumento máximo puntual).** `[DEM]` `[LEAN]` Para cualquier imagen, sin simetría, si $d$ y $d'$ son compatibles con el mismo $A$ y $\alpha$ es la incidencia de $d$ en $u$, entonces $d'(u)/d(u)\le(\cos\alpha)^{-1/2}$. Para la BRDF de 2.5, $d'/d\le\sqrt{f(1)/f(\cos\alpha)}$.

*Demostración.* $d'^2\le Q=d^2/\cos\alpha$ por el lema 1.3. En el caso general $d'^2=Af(c')/I\le Af(1)/I=d^2f(1)/f(\cos\alpha)$. ∎

*Consecuencia clínica.* El diámetro de una lesión de extensión angular dada escala con su profundidad. Pasar de 4 a 10 mm a radiometría conocida exige $\cos\alpha\le(4/10)^2$. Si $A$ es desconocido, el lema 2.7 permite cualquier factor: son dos ambigüedades de naturaleza distinta.

**Teorema 3.6 (solución maximal y selección por suavidad).** `[DEM]` `[LEAN: (b), versión discreta]` Sea $Q\in C(\bar\Omega)$ arbitraria y $\mathcal Z$ el conjunto, supuesto no vacío, de superficies Lipschitz positivas que satisfacen (1.1) c.t.p.
(a) $v_{\max}(u):=\sup\{v(u)\}$ sobre las subsoluciones Lipschitz no negativas pertenece a $\mathcal Z$ y es solución de viscosidad en $\Omega$.
(b) Para todo peso $\omega>0$ medible, acotado, que dependa solo de la imagen, y toda $\Phi$ estrictamente creciente y continua con $J(v_{\max})<\infty$, los funcionales
$$J(d)=\int_\Omega\omega\,\Phi(|\nabla d|)\,du,\qquad \tilde J(d)=\int_\Omega\omega\,\Phi(|\nabla\log d|)\,du$$
alcanzan sobre $\mathcal Z$ su mínimo **únicamente** en $v_{\max}$.
(c) Si $Q$ es axisimétrica con $Q'<0$, $v_{\max}=v_{\rm up}$.

*Demostración.* (a) Las subsoluciones cumplen $2v\le Q$ y $|\nabla v|\le Q$: son equiacotadas y equi-Lipschitz, y $v_{\max}$ es Lipschitz. Para hamiltonianos convexos en $p$, subsolución c.t.p. Lipschitz equivale a subsolución de viscosidad, propiedad que se conserva al tomar supremos. Si $v_{\max}$ no fuese supersolución en $u_0\in\Omega$, existiría $\phi\in C^1$ que la toca por debajo en $u_0$ con $|\nabla\phi|^2+4\phi^2<Q^2$ en un entorno; $\max(v_{\max},\phi+\epsilon-\epsilon'|u-u_0|^2)$, con $\epsilon,\epsilon'$ pequeños y adecuados, sería una subsolución estrictamente mayor en $u_0$, contradicción (método de Perron). Una solución de viscosidad Lipschitz satisface la ecuación c.t.p. Es positiva porque domina a un elemento de $\mathcal Z$.
(b) En $\mathcal Z$, c.t.p.,
$$|\nabla d|^2=\frac{Q^2-4v^2}{2v},\qquad|\nabla\log d|^2=\frac{Q^2-4v^2}{4v^2},$$
ambas estrictamente decrecientes en $v\in(0,Q/2]$. Como $v\le v_{\max}$, los integrandos de $d$ dominan puntualmente a los de $d_{\max}$. La igualdad de integrales fuerza $|\nabla d|=|\nabla d_{\max}|$ c.t.p., luego $v=v_{\max}$ c.t.p. y, por continuidad, en todo $\Omega$.
(c) $v_{\rm up}$ es subsolución, y 3.2(a) da $v_{\max}\le v_{\rm up}$. ∎

**Corolario 3.7 (sesgo).** `[DEM]` Entre todas las superficies que explican la imagen sin error, cualquier término de suavidad isótropo de primer orden selecciona la **más lejana**: el sesgo de profundidad es no negativo en todo punto. Para un cilindro, en el borde del campo $d_{\max}/d_{\rm cil}=(\sin\theta_{\max})^{-1/2}$. El término anisótropo de LightDepth, $|\partial_xd|e^{-|\partial_xI|}+|\partial_yd|e^{-|\partial_yI|}$, selecciona lo mismo **dentro de la clase axisimétrica**, porque allí $|\partial_xd|=|d'|\,|\partial_x\theta|$.

Elegir la solución mayor es `[CONOCIDO]`: es la restricción de estado de Prados y Faugeras (CVPR 2005, §4.2; informe RR-5297, teorema 2), leídos en su texto completo. Prueban que devuelve la superficie real si la profundidad **crece** hacia el borde de la imagen (condición (19) del informe). En un tubo visto por dentro la profundidad decrece hacia el borde, la condición falla y la superficie elegida no es la real. Lo propio es (b): la regularización elige esa misma solución.

**Proposición 3.8 (peso evanescente y albedo libre).** `[DEM]` `[LEAN: (3.3)]` Sea $\mathcal K$ un conjunto compacto de candidatos, $D\ge0$ continua con $\{D=0\}\neq\emptyset$ y $J$ semicontinua inferior y finita en algún punto de $\{D=0\}$. Todo punto de acumulación, cuando $\lambda\to0^+$, de minimizadores de $D+\lambda J$ minimiza $J$ sobre $\{D=0\}$. Si el albedo es libre, toda profundidad $C^1$ es de pérdida nula, con
$$\rho_d=\frac{\pi I}{Pg}\,d^2\sqrt{1+|\nabla\log d|^2},\tag{3.3}$$
y con $J=\lambda_dJ_d(d)+\lambda_\rho J_\rho(\rho_d)$ el límite depende solo del cociente $\lambda_\rho/\lambda_d$.

*Demostración.* Sea $x_\lambda$ minimizador y $z$ con $D(z)=0$, $J(z)<\infty$. $D(x_\lambda)+\lambda J(x_\lambda)\le\lambda J(z)$; $J$ está acotada inferiormente en $\mathcal K$, luego $D(x_\lambda)\to0$ y $J(x_\lambda)\le J(z)$. Se pasa al límite. (3.3) es (1.1) despejada en $A$. Dividir $J$ por $\lambda_d$ no altera los minimizadores. ∎

**Corolario 3.9 (banda deducida de una imagen cualquiera).** `[DEM]` `[NUM]` Sea $Q\in C(\bar\Omega)$ sin simetría.
(a) Para cada $\varphi$ sea $V_\varphi$ la solución, desde el borde hacia dentro, de $\dot V=\sqrt{(Q(\cdot,\varphi)^2-4V^2)_+}$, $V=Q/2$ en $\theta_{\max}$, truncada a $V\le Q/2$. Si $v\ge0$ cumple $|\partial_\theta v|^2+4v^2\le Q^2$ en casi todo punto y a lo largo del meridiano, recorrido hacia dentro, es Lipschitz salvo saltos **decrecientes**, entonces $v\le V_\varphi$.
(b) Sea $q(\theta)=\min_{\theta'\le\theta}\min_\varphi Q(\theta',\varphi)$ y $v_q$ la solución de $v_q'=-\sqrt{q^2-4v_q^2}$, $v_q(\theta_{\max})=0$. Si $v>0$ es solución $C^1$ con $\partial_\theta v\le0$ en $\theta_{\min}$, entonces $v\ge v_q$.
(c) Donde hay un pliegue que oculta la pared, $v$ salta **hacia arriba** al avanzar hacia dentro y (a) deja de valer más allá del salto. Sigue valiendo $2v\le Q$.

*Demostración.* (a) Donde $V_\varphi=Q/2$ la cota es $2v\le Q$. Donde $V_\varphi<Q/2$ se repite el argumento de 3.2(a), ya que $\sqrt{(Q^2-4y^2)_+}$ decrece en $y$; un salto decreciente de $v$ no puede hacer positiva la diferencia $v-V_\varphi$. (b) $q$ es continua, no decreciente hacia dentro y $q\le Q$; como en 3.1, $2v_q<q$ para $\theta<\theta_{\max}$ y $v_q\in C^1$. En un mínimo negativo interior de $v-v_q$ los gradientes coinciden y $Q^2=v_q'^2+4v^2<v_q'^2+4v_q^2=q^2\le Q^2$, contradicción; los bordes, como en 3.2(b). (c) Para el salto creciente basta tomar dos cilindros de radios distintos separados por un anillo que oculta el escalón. ∎

---

## 4. Teorema 3: escala métrica

Una **emisión** es una medida finita de fuentes en el referencial de la cámara, con pesos $w_k$, $\sum w_k=1$, y posiciones $\delta\ell_k$. $m_1=\sum w_k\ell_k$ es el dipolo y $M=\sum w_k\ell_k\ell_k^\top$ el segundo momento. $T=\{(R_t,c_t)\}_{t\le J}$ son poses rígidas arbitrarias.

**Lema 4.1 (gauge de escala).** `[CONOCIDO: EndoMetric 2025]` `[LEAN]` Con $\delta=0$, la transformación $X\mapsto\lambda X$, $c_t\mapsto\lambda c_t$, $\rho\mapsto\lambda^2\rho$ conserva todas las imágenes para cualquier conjunto finito de poses. En general las imágenes solo dependen de las cantidades adimensionales $\delta/d$.

*Demostración.* En (0.1), $n\cdot(x-X)/|x-X|^3$ es homogénea de grado $-2$ en $(x,X)$, y las direcciones de vista son invariantes. Si $\delta\ne0$, escalar también $\delta$ conserva las imágenes. ∎

**Teorema 4.2 (multipolos).** `[DEM]` Sea $e=x/d$ con $|e|<1$, $\mu=u\cdot e/|e|$. La señal de una fuente en $x$ es $A\,F(e)/d^2$ con
$$F(e)=\frac{c+n\cdot e}{|u-e|^3}=\sum_{k\ge0}|e|^k\Bigl[c\,C_k^{3/2}(\mu)+\tfrac{n\cdot e}{|e|}C_{k-1}^{3/2}(\mu)\Bigr].\tag{4.1}$$
Para una emisión, la sensibilidad $S=\partial\log I/\partial\log\lambda$, módulo la constante absorbida por el albedo, es
$$S=-\frac{\delta}{d}\Bigl(3u+\frac nc\Bigr)\cdot m_1+O\bigl((\delta/d)^2\bigr)\quad\text{si }m_1\ne0,$$
$$S=-\frac{\delta^2}{d^2}\Bigl(15\,u^\top Mu-3\operatorname{tr}M+\tfrac6c\,n^\top Mu\Bigr)+O\bigl((\delta/d)^3\bigr)\quad\text{si }m_1=0.\tag{4.2}$$

*Demostración.* $x-X=d(e-u)$ da $n\cdot(x-X)=d(c+n\cdot e)$ y el prefactor $d^{-2}$. La serie es la función generatriz de los polinomios de Gegenbauer, absolutamente convergente en $|e|<1$. Los primeros términos, con $C_1^{3/2}=3\mu$ y $C_2^{3/2}=\frac32(5\mu^2-1)$, son $F_1=3c\,u\cdot e+n\cdot e$ y $F_2=\frac c2(15(u\cdot e)^2-3|e|^2)+3(n\cdot e)(u\cdot e)$. Al escalar la escena por $\lambda$, $e=\delta\ell/(\lambda d)$ y $F_k$ recibe $\lambda^{-k}$: $\partial_{\log\lambda}\log\sum_kw_kF=-\sum_kkF_k/\sum_kF_k$. Se promedia sobre la emisión y se retiene el primer orden no nulo. ∎

**Observación 4.3.** El enunciado vale para fuentes extensas con cualquier distribución. Una pareja simétrica, un anillo regular o un difusor centrado, encendidos a la vez, tienen $m_1=0$: pierden un orden en $\delta/d$. La geometría tubular no interviene; un LED descentrado conserva el orden 1 en vista axial.

**Teorema 4.4 (información con nuisance).** `[DEM]` `[LEAN]` `[ARB]` Observaciones $y_{ti}=\log I_{ti}+\sigma\xi_{ti}$, $\xi$ gaussiano estándar independiente, con todos los puntos visibles en todos los fotogramas, forma y poses conocidas salvo la escala común, log-ganancias $b_t$ libres y log-albedos $a_i$ libres. La información de Fisher de $\log\lambda$ es
$$\mathcal I=\sigma^{-2}\|\Pi S\|_F^2,\qquad(\Pi S)_{ti}=S_{ti}-\bar S_{t\cdot}-\bar S_{\cdot i}+\bar S_{\cdot\cdot}.\tag{4.3}$$
En consecuencia: (a) $\mathcal I=0$ con un único fotograma, o con un solo punto, o si $\delta=0$; (b) $\mathcal I=\Theta(\delta^2)$ si $m_1\neq0$ y $\mathcal I=\Theta(\delta^4)$ si $m_1=0$, cuando $\Pi$ no anula el término principal de (4.2); la cota de Cramér–Rao de $\log\lambda$ es entonces de orden $\sigma d/\delta$ y $\sigma(d/\delta)^2$ respectivamente.

Cada fila $t$ es un fotograma con su propia pose, emisión y ganancia. Varias emisiones distintas desde la misma pose son varias filas y pueden dar $\mathcal I>0$.

*Demostración.* Modelo gaussiano con media $\mu(\log\lambda,a,b)$; la información perfilada es el complemento de Schur, igual al cuadrado de la distancia de $\partial_{\log\lambda}\mu=S$ al espacio de nuisance $\mathcal N=\{a_i+b_t\}$. $\Pi$ es la proyección ortogonal sobre $\mathcal N^\perp$. (a) Con una fila, una columna o $S$ constante, $S\in\mathcal N$. (b) $\Pi$ es lineal y (4.2) da el orden. ∎

Desconocer la forma, las poses o las normales añade nuisance y solo puede reducir $\mathcal I$: (4.3) es una cota superior de la información en cualquier sistema SLAM.

**Proposición 4.5 (normales libres).** `[DEM]` Si además la normal de cada punto es libre y hay $J\le3$ fotogramas cuyos vectores de luz $L_{ti}(\lambda)=\sum_kw_k\frac{x_{tk}-X_i}{|x_{tk}-X_i|^3}$, $t\le J$, son linealmente independientes para cada $i$, la escala no es observable localmente: hay curvas exactas de escenas con imágenes idénticas.

*Demostración.* $I_{ti}=A_t\,L_{ti}(\lambda)\cdot b_i$ con $b_i=\rho_in_i$ libre en $\mathbb R^3$. La matriz $L_i(\lambda)$, de filas $L_{ti}(\lambda)$, tiene rango $J$ para $\lambda$ próximo a 1 y admite inversa por la derecha $L_i(\lambda)^+$ continua en $\lambda$. El vector $b_i(\lambda):=b_i+L_i(\lambda)^+\bigl(L_i(1)-L_i(\lambda)\bigr)b_i$ cumple $L_i(\lambda)b_i(\lambda)=L_i(1)b_i$ y $b_i(1)=b_i$; por continuidad conserva los signos de iluminación. ∎ Con centros alineados y fuente casi colocalizada los $L_{ti}$ son coplanares con el punto y la hipótesis falla; ese caso conserva información.

**Teorema 4.6 (error minimax con ruido acotado).** `[DEM]` `[LEAN: (c)]` Ruido $\|\eta\|_\infty\le\varepsilon$, sin distribución. Sea $f(t)$ el vector de log-intensidades en $t=\log\lambda$, $t$ en un intervalo compacto $\mathcal T$, y $\mathcal C$ el conjunto convexo simétrico de nuisance admisible en diferencia.
(a) El menor error de peor caso de cualquier estimador es $\tfrac12\sup\{|t-t'|:\ f(t)-f(t')\in\mathcal C+[-2\varepsilon,2\varepsilon]^N\}$.
(b) Con nuisance lineal $\mathcal N$ y $t$ identificable en $\mathcal T$, ese error es $\varepsilon/\min_{\mathcal T}\operatorname{dist}_\infty(S,\mathcal N)\,(1+o(1))$ cuando $\varepsilon\to0$.
(c) **Un fotograma, ganancia libre, log-albedo $\eta$-Lipschitz** respecto a una métrica $D_{ij}$ sobre los puntos, modelo linealizado: el error minimax es exactamente
$$E_{\min}=\min_{i\ne j}\frac{2\varepsilon+\eta D_{ij}}{|S_i-S_j|}.\tag{4.4}$$

*Demostración.* (a) Dos escenas $(t,\cdot),(t',\cdot)$ cuyas imágenes disten a lo sumo $2\varepsilon$ son ambas compatibles con el promedio de sus imágenes: ningún estimador puede errar menos de $|t-t'|/2$ en ambas. Recíprocamente, el punto medio del intervalo mínimo que contiene los $t$ compatibles con el dato tiene error a lo sumo la mitad del diámetro. (b) Por identificabilidad y compacidad, los pares admisibles cumplen $|t-t'|\to0$; $f(t)-f(t')=(t-t')S(t)+O(|t-t'|^2)$ y se toma distancia a $\mathcal N$. (c) La diferencia de dos funciones $\eta$-Lipschitz es $2\eta$-Lipschitz, y toda función $2\eta$-Lipschitz $a$ es $a/2-(-a/2)$. Se busca el mayor $\tau=|t-t'|$ tal que $h=\tau S$ diste a lo sumo $2\varepsilon$ de una función $2\eta$-Lipschitz (las constantes de ganancia son Lipschitz). Eso equivale a $|h_i-h_j|\le2\eta D_{ij}+4\varepsilon$ para todo par: la necesidad es la desigualdad triangular; para la suficiencia, $\underline a_i=\min_j(h_j+2\eta D_{ij})$ es $2\eta$-Lipschitz y $h_i-4\varepsilon\le\underline a_i\le h_i$, luego $\underline a+2\varepsilon$ sirve. Se despeja $\tau$ y se divide por 2. ∎

Con (4.2), $E_{\min}$ escala como $(d/\delta)$ o $(d/\delta)^2$. Con $\varepsilon=0$, $E_{\min}=\eta/\operatorname{Lip}(S)$: sin control del albedo, una sola vista no da escala por muchos puntos que se usen.

**Observación 4.7 (el movimiento como línea de base).** `[DEM]` Por 0.1, mover una fuente colocalizada con la cámara un vector $b$ entre dos fotogramas equivale, en cada punto de la superficie, a encender una fuente en $b$. En iluminación alternada la constelación efectiva es $\delta\ell_j+b_j$. El movimiento conocido no es un error, sino una línea de base adicional; el desconocido, acotado por $\beta$, perturba el dato de primer orden en una fracción a lo sumo $\beta/\delta$. La exigencia real es registrar los fotogramas entre sí.

---

## 5. Teorema 4: razones entre LED

$K$ fuentes en $\delta\ell_j$, encendidas por separado, misma ganancia, albedo libre por píxel. $s:=1/d$ y $S(x)=s(x/|x|)/|x|^2$ es su extensión $(-2)$-homogénea. $\Omega$ conexo y $\mathcal C_\Omega$ el cono abierto sobre $\Omega$.

**Teorema 5.1 (linealización exacta).** `[DEM]` Con $e=\delta\ell/d$, $r=|e|<c$,
$$\log\frac{F(e)}{F(0)}=\delta\,\ell\cdot q(u)+\mathrm{Rem},\qquad q=2su-\nabla s=-\nabla S(u),\tag{5.1}$$
$$|\mathrm{Rem}|\le\frac{3r^2}{2(1-r)}+\frac{(r/c)^2}{2(1-r/c)}.\tag{5.2}$$
El término cuadrático es $-\frac12(\nu\cdot x)^2+3s^2(u\cdot x)^2-\frac32s^2|x|^2$, con $x=\delta\ell$, $\nu=n/(cd)$.

*Demostración.* $\log F(e)-\log c=\log(1+n\cdot e/c)-\frac32\log(1-2\mu r+r^2)$ y $-\frac32\log(1-2\mu r+r^2)=3\sum_{k\ge1}T_k(\mu)r^k/k$, con $T_k$ los polinomios de Chebyshev, $|T_k|\le1$. El término lineal es $e\cdot(3u+n/c)$. Del lema 1.1, $n/c=-u+\nabla\log d$, y $\frac1d(2u+\nabla\log d)=2su-\nabla s$. El lema 1.2 aplicado a $s$ da $\nabla S(u)=-2su+\nabla s$. Las colas se acotan por series geométricas. El cuadrático es $-\frac12(n\cdot e/c)^2+\frac32r^2(2\mu^2-1)$. ∎

Las razones de primer orden son derivadas direccionales de $S$: $\log(I_i/I_j)\approx-\delta(\ell_i-\ell_j)\cdot\nabla S$. **El problema es lineal en $S$ y el albedo desaparece** (`[CONOCIDO]` en su versión no lineal: Mecca et al. 2014, Quéau et al. 2018).

**Teorema 5.2 (clasificación de la ambigüedad).** `[DEM]` `[LEAN: (a) y (b)]` Sea $W=\operatorname{span}\{\ell_i-\ell_j\}$. Dos profundidades inversas $s$, $s+C$ de clase $C^1$ dan las mismas razones de primer orden si y solo si la extensión $(-2)$-homogénea de $C$ tiene gradiente ortogonal a $W$ en $\mathcal C_\Omega$. Entonces:
(a) $\dim W=3$ (fuentes no coplanares, $K\ge4$): $C=0$; además $s=\frac12u\cdot q$ punto a punto.
(b) $\dim W=2$ con normal unitaria $m$ (fuentes coplanares no alineadas, $K\ge3$): $C(x)=C_0/(m\cdot x)^2$, un parámetro; $C_0=0$ si $\Omega$ corta al plano $m\cdot x=0$. Si los LED están en un plano $z=$ cte., $\frac1d\mapsto\frac1d+\frac{C_0}{\cos^2\theta}$.
(c) $\dim W=1$ (en particular $K=2$): espacio de dimensión infinita. Si $\bar\Omega$ no contiene la dirección de $W$, incluye $C=\gamma(\psi)/|x_\perp|^2$ con $\gamma\in C^1$ arbitraria, siendo $x_\perp$ la proyección ortogonal a $W$ y $\psi$ su ángulo.

*Demostración.* El criterio es (5.1) más la homogeneidad de $\nabla C$. (a) $\nabla C=0$ y Euler, $x\cdot\nabla C=-2C$, dan $C=0$; $u\cdot q=2s$. (b) $\nabla C=\kappa m$; Euler: $\kappa\,(m\cdot x)=-2C$. Entonces $\nabla\bigl[(m\cdot x)^2C\bigr]=(m\cdot x)\,m\,[2C+\kappa\,(m\cdot x)]=0$ y $(m\cdot x)^2C$ es constante en $\mathcal C_\Omega$, conexo. Si $m\cdot x$ se anula en algún punto, la constante es 0 y $C=0$ en el denso $\{m\cdot x\ne0\}$. (c) $\gamma(\psi)/|x_\perp|^2$ es $(-2)$-homogénea y constante a lo largo de $W$. ∎

*Atribución.* Que en (b) no hay **más** de un parámetro libre se deduce de Mecca et al. (2014), teorema 7.1: con tres fuentes no alineadas en el plano óptico basta una profundidad semilla `[CONOCIDO]`. Que con dos fuentes hace falta dato de borde también es suyo. Lo propio es que el parámetro existe a primer orden, su forma, el caso (a) y la familia explícita de (c).

**Proposición 5.3 (ganancias entre LED desconocidas).** `[DEM]` Sean $\beta_j$ log-ganancias relativas constantes y desconocidas. Con $\dim W\ge2$ y $s\in C^2$, son identificables a primer orden. Con $\dim W=1$ no lo son.

*Demostración.* Si $\ell\cdot\nabla C(u)=\beta(\ell)$ para $\ell\in W$ y $u\in\Omega$, entonces $\nabla C=|x|^{-3}(\boldsymbol\beta+\kappa m)$ en el cono, con $\boldsymbol\beta\in W$ y $\kappa$ 0-homogénea (caso de dimensión 2; el de dimensión 3 se reduce a él restringiendo $W$ a sus planos). Rotacional nulo: $-3|x|^{-5}x\times\boldsymbol\beta+\nabla(|x|^{-3}\kappa)\times m=0$. Multiplicando escalarmente por $m$, $m\cdot(x\times\boldsymbol\beta)=0$ en un abierto, luego $\boldsymbol\beta\parallel m$ y, como $\boldsymbol\beta\in W\perp m$, $\boldsymbol\beta=0$. Con $\dim W=1$, $W=\operatorname{span}m$, $C=\beta\,\frac{m\cdot x}{|x_\perp|^2|x|}$ es $(-2)$-homogénea y $m\cdot\nabla C=\beta|x|^{-3}$. ∎

**Proposición 5.4 (el orden 2 rompe la ambigüedad coplanar solo débilmente).** `[DEM]` Con LED coplanares, ruido $\sigma$ y superficie arbitraria, escríbase $s=\tilde s+C_0/(m\cdot u)^2$ con $\tilde s$ en un complemento de la recta de ambigüedad. La información de Fisher sobre $C_0$ en cualquier conjunto finito de píxeles es $O(\delta^4)$. Con $\dim W=3$, la información sobre $s(u)$ en cada píxel es $\Theta(\delta^2)$.

*Demostración.* La información perfilada no supera la norma al cuadrado de la derivada en ninguna dirección con $\dot C_0=1$. En la dirección $\dot s=1/(m\cdot u)^2$ el término lineal de (5.1) solo aporta una constante común a los $K$ LED, absorbida por el albedo, porque $\ell_j\cdot m$ no depende de $j$. $\mathrm{Rem}$ es analítico en $(e,s,\nabla s)$ y su desarrollo en $e$ empieza en grado 2; sus derivadas respecto a $(s,\nabla s)$ también, luego son $O(\delta^2)$. La segunda parte es (a) de 5.2, cuantificada en 5.7. ∎

**Teorema 5.5 (información píxel a píxel y ángulo ciego).** `[DEM]` `[ARB]` `[NUM]` LED en anillo regular de radio $\delta$ en el plano $z=0$, exposición total fija repartida por igual, albedo y plano tangente libres en cada píxel. Se identifican los vectores del plano con $\mathbb C$ y $(\cdot)_W$ es la proyección. Sea
$$\Xi=\tfrac32\,u_W\,(u+\nabla\log d)_W\in\mathbb C .\tag{5.3}$$
A orden dominante, la información sobre $\log d$ es: $0$ exactamente si $K=3$; $\sigma^{-2}(\delta/d)^4\operatorname{Re}(\bar\Xi e^{2i\varphi_0})^2$ si $K=4$, con $\varphi_0$ la fase del anillo; $\frac12\sigma^{-2}(\delta/d)^4|\Xi|^2$ si $K\ge5$, sin dependencia de la fase. Para un cilindro, $|\Xi|=\frac32|\cos2\theta|$: **el píxel a $45^\circ$, donde $z=R$, no aporta información de profundidad**.

*Demostración.* Para $\ell=e^{i\varphi}$ el logaritmo es $a_0+\operatorname{Re}(\bar q_We^{i\varphi})\delta+\operatorname{Re}(\bar ae^{2i\varphi})\delta^2+O(\delta^3)$; el armónico 0 se absorbe en el albedo. Con $(\bar x\cdot)$, $(x\cdot e^{i\varphi})^2=\frac12|x|^2+\frac12\operatorname{Re}(\bar x^2e^{2i\varphi})$, así que $a=-\frac14\nu_W^2+\frac32s^2u_W^2$. Las dos componentes libres del plano tangente se eliminan ajustando el armónico 1, es decir, manteniendo $q_W=3su_W+\nu_W$. Entonces $\frac{da}{ds}=\frac32u_W\nu_W+3su_W^2=\frac32u_W(\nu_W+2su_W)$ y, como $\nu=s(-u+\nabla\log d)$, $s\frac{da}{ds}=s^2\,\Xi$. En un anillo regular de $K\ge5$ los armónicos $0,\pm1,\pm2$ son ortogonales y la media de $\operatorname{Re}(\cdot)^2$ es $\frac12|\cdot|^2$. Con $K=4$, $e^{2i\varphi_j}=\pm e^{2i\varphi_0}$ y sobrevive la parte real indicada, ortogonal a los armónicos 0 y 1. Con $K=3$ hay tres datos para cuatro incógnitas; el jacobiano respecto a albedo y plano tangente tiene rango 3 para $\delta$ pequeño, así que la información es nula, no solo a orden dominante. En el cilindro $\nabla\log d=-\cot\theta\,e_\theta$, $u_W=\sin\theta$, $(e_\theta)_W=\cos\theta$ y $u_W(u+\nabla\log d)_W=\sin^2\theta-\cos^2\theta$. ∎

**Teorema 5.6 (diseño coplanar).** `[DEM]` `[LEAN: cota]` LED en el disco unidad de un plano, pesos de exposición $w_j>0$, $\sum w_j=1$. La información por píxel sobre $q_W$ es $\sigma^{-2}\delta^2M_c$, $M_c=\sum_jw_j(\ell_j-\bar\ell)(\ell_j-\bar\ell)^\top$. Entonces $\lambda_{\min}(M_c)\le\frac12$, $\det M_c\le\frac14$, $\operatorname{tr}M_c^{-1}\ge4$, y las tres igualdades equivalen a
$$|\ell_j|=1,\qquad\sum_jw_j\ell_j=0,\qquad\sum_jw_je^{2i\varphi_j}=0.\tag{5.4}$$
$K=2$ da $\lambda_{\min}=0$. $K=3$: única solución, triángulo equilátero con pesos iguales. Con pesos iguales: $K=4$ solo el cuadrado, $K=5$ solo el pentágono regular, $K=6$ cualquier par de triángulos equiláteros. El valor óptimo no depende de $K\ge3$.

*Demostración.* $\operatorname{tr}M_c=\sum w_j|\ell_j|^2-|\bar\ell|^2\le1$; para $M_c\succeq0$ de orden 2, $\lambda_{\min}\le\frac12\operatorname{tr}$, $\det\le\frac14\operatorname{tr}^2$, $\operatorname{tr}M_c^{-1}\ge4/\operatorname{tr}M_c$, con igualdad si y solo si $M_c$ es múltiplo de la identidad. $M_c=\frac12I$ equivale a (5.4). $K=2$: rango 1. $K=3$, pesos cualesquiera: las filas $\sqrt{w_j}(1,\sqrt2\cos\varphi_j,\sqrt2\sin\varphi_j)$ forman una matriz cuadrada con columnas ortonormales por (5.4); es ortogonal y sus filas son unitarias, $3w_j=1$. Pesos iguales: con $z_j=e^{i\varphi_j}$, (5.4) dice que las sumas de potencias $p_1=p_2=0$, luego $e_1=e_2=0$. En la circunferencia $e_{K-k}=e_K\bar e_k$. $K=3$: $z^3=e_3$. $K=4$: $e_3=0$, $z^4=-e_4$. $K=5$: $e_4=e_3=0$, $z^5=e_5$. $K=6$: $e_5=e_4=0$ y queda $z^6-e_3z^3+e_6$, unión de dos triángulos equiláteros. ∎

**Teorema 5.7 (diseño escalonado).** `[DEM]` `[ARB]` Con LED no coplanares, píxel con albedo y plano tangente libres,
$$\operatorname{std}(\log d)=\frac{\sigma d}{2\delta}\sqrt{u^\top M_c^{-1}u}\,(1+O(\delta/d)).\tag{5.5}$$
Si $|(\ell_j)_W|\le1$ y $|\ell_{j,z}|\le h$, el promedio azimutal de $u^\top M_c^{-1}u$ a colatitud $\theta$ cumple
$$\langle u^\top M_c^{-1}u\rangle_\varphi\ \ge\ 2\sin^2\theta+\frac{\cos^2\theta}{h^2},\tag{5.6}$$
con igualdad simultánea para todo $\theta$ si y solo si $M_c=\operatorname{diag}(\frac12,\frac12,h^2)$. Cuatro LED bastan y son necesarios: un cuadrado con alturas alternas $+h,-h,+h,-h$ alcanza la igualdad.

*Demostración.* $q$ se observa con covarianza $\sigma^2\delta^{-2}M_c^{-1}$ y $s=\frac12u\cdot q$. $M_c$ tiene bloques $M_{WW}$, $m$, $M_{zz}$. Por complementos de Schur $(M_c^{-1})_{WW}\succeq M_{WW}^{-1}$ y $(M_c^{-1})_{zz}\ge M_{zz}^{-1}$, con igualdad si y solo si $m=0$. El promedio azimutal es $\frac12\sin^2\theta\operatorname{tr}(M_c^{-1})_{WW}+\cos^2\theta(M_c^{-1})_{zz}$; $\operatorname{tr}M_{WW}^{-1}\ge4$ por 5.6 y $M_{zz}\le h^2$ por ser la varianza de una variable en $[-h,h]$. Con $K\le3$, $\operatorname{rango}M_c\le2$. En el cuadrado alternado, $\sum_j(-1)^je^{ij\pi/2}=1-i-1+i=0$, luego $m=0$; $\bar\ell_z=0$ y $M_{zz}=h^2$. ∎

**Observación 5.8 (multiplexación espectral).** `[DEM]` Si cada LED usa un canal de color distinto, la latencia es nula, pero el albedo pasa a ser $\rho_j(u)$: $K-1$ incógnitas nuevas por píxel, tantas como razones. La información píxel a píxel es nula sin una hipótesis adicional sobre la cromaticidad. La alternancia temporal y la multiplexación espectral intercambian registro por hipótesis de color.

---

## 6. Teorema 5 y certificados

**Marco.** Tejido elástico lineal discretizado, desplazamiento $x\in\mathbb R^N$, energía $E(x)=\frac12x^\top Hx$, $H\succeq0$, respecto a una configuración de referencia. $y=Bx$ es lo que las imágenes determinan, como mucho la forma de la zona visible relativa a la cámara. $\xi=Cx\in\mathbb R^p$ es el desplazamiento rígido de la zona visible respecto a la anatomía; la pose de la cámara respecto a la zona visible es observable, así que el error de pose absoluta es el error en $\xi$. Se mide con $\|\xi\|_N^2=\xi^\top N\xi$, $N\succ0$. Presupuesto: $E\le\Lambda$.

**Teorema 6.1.** `[DEM]` Sea $Z$ una base de $\ker B$.
(a) **Sin anclaje** `[CONOCIDO]`: si existe $z\in\ker B\cap\ker H$ con $Cz\ne0$, el error de peor caso es infinito para todo $\Lambda\ge0$. Los movimientos rígidos globales son de ese tipo.
(b) **Con anclaje**, $Z^\top HZ\succ0$: para cada dato compatible $y$ el conjunto factible de $\xi$ es el elipsoide centrado en la solución de mínima energía $\xi_*(y)$,
$$\{\xi:\ \tfrac12(\xi-\xi_*)^\top P^{+}(\xi-\xi_*)\le\Lambda-E_{\min}(y),\ \xi-\xi_*\in\operatorname{im}P\},\qquad P=CZ(Z^\top HZ)^{-1}Z^\top C^\top.$$
El error minimax es $\sqrt{2\Lambda\,\lambda_{\max}(N^{1/2}PN^{1/2})}$ y **el estimador de mínima energía lo alcanza**. Si las imágenes solo fijan la forma visible y ésta es rígida, $P=K^{-1}$ con $K$ la rigidez condensada en la zona visible.

*Demostración.* (a) $x+\tau z$ tiene el mismo dato y la misma energía. (b) Los $x$ compatibles son $x_*+Z\zeta$, con $x_*$ el de mínima energía, para el que $Z^\top Hx_*=0$; $E(x_*+Z\zeta)=E_{\min}+\frac12\zeta^\top Z^\top HZ\zeta$. La imagen por $C$ del elipsoide en $\zeta$ es el elipsoide indicado. Es simétrico respecto a $\xi_*$, de modo que su semidiámetro es el error del estimador central y ninguna otra elección lo mejora para ese $y$. Se maximiza en $y=0$, donde $E_{\min}=0$. Para la última afirmación, minimizar $E$ con $\xi$ fijo da $\frac12\xi^\top K\xi$, luego el conjunto es $\{\frac12\xi^\top K\xi\le\Lambda\}$. ∎

**Corolario 6.2 (límites de viga).** `[DEM]` Tubo de radio $R$, espesor $h\ll R$, módulos $Y$, $G$, anclado a distancia $\ell$: error axial $\sqrt{\Lambda\ell/(\pi RhY)}$ y de giro axial $\sqrt{\Lambda\ell/(\pi R^3hG)}$.

*Demostración.* Rigideces $2\pi RhY/\ell$ y $2\pi R^3hG/\ell$. ∎

**Proposición 6.3 (certificados con presupuesto).** `[DEM]` `[LEAN]` Sea $(\mathcal X,\mathsf d)$ un espacio pseudométrico y $\{G_r\}_{r\ge0}$ familias de biyecciones con $G_r\circ G_s\subset G_{r+s}$, $G_r^{-1}=G_r$, $\mathrm{id}\in G_r$ y $\mathsf d(gx,gy)\le\kappa(r)\mathsf d(x,y)$ para $g\in G_r$. Sea $\mathsf d_r(x,y)=\inf_{g\in G_r}\mathsf d(x,gy)$ y $\varrho(r)=\sup\{\mathsf d(gy,y):g\in G_r,\,y\}$. Entonces
$$\mathsf d_{r+s}(x,z)\le\mathsf d_r(x,y)+\kappa(r)\,\mathsf d_s(y,z),\qquad\mathsf d_r(y,x)\le\kappa(r)\,\mathsf d_r(x,y),$$
y, si una estimación hacia delante $f$ y otra hacia atrás $b$ cumplen $\mathsf d_{r+s}(f,b)\ge2\delta$, entonces para cualquier verdad $z$
$$\mathsf d_r(f,z)\ge\delta\quad\text{o}\quad\kappa(r)\kappa(s)\,\mathsf d_s(b,z)\ge\delta.$$
Además $\mathsf d(x,y)-\varrho(r)\le\mathsf d_r(x,y)\le\mathsf d(x,y)$.

*Demostración.* Para $g\in G_r$, $k\in G_s$: $\mathsf d(x,gkz)\le\mathsf d(x,gy)+\mathsf d(gy,gkz)\le\mathsf d(x,gy)+\kappa(r)\mathsf d(y,kz)$; ínfimo. $\mathsf d(y,g^{-1}x)=\mathsf d(g^{-1}gy,g^{-1}x)\le\kappa(r)\mathsf d(gy,x)$. El certificado resulta de ambas: $2\delta\le\mathsf d_r(f,z)+\kappa(r)\mathsf d_s(z,b)$. La última es la desigualdad triangular. ∎

**Observación 6.4.** Las deformaciones con energía a lo sumo $\Lambda$ no forman un grupo, así que **no hay cociente**: el presupuesto crece al componer. Con desplazamientos linealizados y $\|x\|_H=\sqrt{2E(x)}$, $G_r=\{x\mapsto x+w:\|w\|_H\le r\}$ cumple las hipótesis con $\kappa\equiv1$, y los presupuestos de energía se componen como $(\sqrt{\Lambda_1}+\sqrt{\Lambda_2})^2$. El movimiento rígido se incorpora por la izquierda si la norma es indiferente al referencial. El certificado es unilateral: un ciclo consistente no prueba exactitud.

---

## 7. Compensación por armónicos esféricos

Un punto de textura $T:\mathbb R^2\to\mathbb R$ sobre un plano, representado por una primitiva desplazada $\Delta$ en profundidad, se ve desde la dirección $u$, a colatitud $\theta$ y azimut $\psi$ respecto a la normal, con el color $f(u)=T(x+\Delta\tan\theta\,(\cos\psi,\sin\psi))$. $V_L$ son los armónicos esféricos de grado $\le L$; $\mathcal B_\alpha$ el casquete $\theta\le\alpha$ con norma $L^2$ normalizada. $\mathcal E_L(f)=\inf_{h\in V_L}\|f-h\|_{\mathcal B_\alpha}$.

**Proposición 7.1.** `[DEM]` `[ARB]` `[NUM]`
(a) **Cota inferior exacta.** Para $T(x)=\cos(k\cdot x)$, promediando sobre la fase de la textura,
$$\langle\mathcal E_L^2\rangle\ \ge\ \Bigl\langle\sum_{n>L}J_n(|k|\Delta\tan\theta)^2\Bigr\rangle_{\mathcal B_\alpha}.\tag{7.1}$$
(b) **Apertura bidimensional.** Para $T\in C^\infty$, $\mathcal E_L=\alpha^{L+1}\Delta^{L+1}\,\mathfrak c_L+O(\alpha^{L+2})$, donde $\mathfrak c_L$ es la norma de la parte armónica de la forma $\frac1{(L+1)!}(\xi\cdot\nabla)^{L+1}T(x)$ en el disco unidad.
(c) **Vistas en un círculo máximo.** La restricción de $V_L$ son los polinomios trigonométricos de grado $\le L$ y $\mathcal E_L=O(\alpha^{2L+1})$.

*Demostración.* El peso del casquete es invariante por rotación: los modos azimutales son ortogonales y $V_L$ solo contiene modos $|n|\le L$. (a) Jacobi–Anger: $\cos(\phi+z\cos\psi)=\operatorname{Re}e^{i\phi}\sum_ni^nJ_n(z)e^{in\psi}$; el promedio en $\phi$ de la energía de los modos $\pm n$ es $J_n(z)^2$, y los de $n>L$ son inalcanzables. (b) En el modo $n$, $V_L$ contiene $\sin^n\theta\,\mathcal P_{L-n}(\cos\theta)$. La componente de $f$ es $\theta^n$ por una función suave y par de $\theta$, aproximable con error $O(\theta^{n+2(L-n+1)})=O(\alpha^{2L+2-n})$, que es $O(\alpha^{L+2})$ para $n\le L$. Los modos $n\ge L+1$ son $O(\theta^{L+1})$; a ese orden solo contribuye $n=L+1$, cuyo coeficiente es la parte armónica de la forma de Taylor de grado $L+1$ en $\tan\theta=\theta+O(\theta^3)$. (c) $\{\cos m\omega,\sin m\omega\}_{m\le L}$ interpola los $2L+1$ primeros coeficientes de Taylor. ∎

**Consecuencia.** La serie $\sum_{n>L}J_n(z)^2$ es despreciable para $z\ll L$ y no lo es para $z\gtrsim L$: la geometría es compensable mientras $|k|\Delta\tan\alpha\ll L$. Esto cuantifica, para desplazamientos pequeños y grado fijo, la ventana de identificabilidad de Wang y Miller (2026).

---

## 8. Alcance

- (H1) y (H3) son idealizaciones. 2.5 y 3.5 cubren BRDF colocalizadas crecientes; no se cubren interreflexiones, dispersión subsuperficial ni superficies mojadas con reflejos fuera de incidencia normal.
- 3.2 y 3.6 admiten aristas, no oclusiones.
- 4.4 supone forma y poses conocidas: es una cota optimista de la precisión alcanzable.
- 5.1 a 5.7 son resultados a orden dominante en $\delta/d$, con resto explícito (5.2).
- 6.1 es elasticidad lineal. No describe pliegues, contacto ni grandes deformaciones.
- 7.1 trata una primitiva y una textura plana; no modela la optimización de 3DGS.
