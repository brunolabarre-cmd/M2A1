# 📘 Unidad 6 · Series multivariadas estacionarias: VAR, IRF, FEVD y SVAR
*Resumen completo con énfasis en (i) qué es cada matriz, (ii) cuentas a mano y (iii) qué mide cada test. Fuentes: slides de la unidad (118) y Enders, cap. 5.*

---

## 🧭 0. Mapa rápido y notación

**Hilo de la unidad:** el AR(p) univariado, pero con vectores y matrices.

| Univariado | Multivariado |
|---|---|
| serie $`y_t`$ (escalar) | vector $`\mathbf y_t`$ ($`K\times1`$) |
| coeficiente $`\phi`$ | matriz $`\mathbf A_j`$ ($`K\times K`$) |
| varianza $`\sigma^2`$ | matriz de covarianzas $`\boldsymbol\Sigma`$ ($`K\times K`$) |
| $`\phi(L)`$ | polinomio matricial $`\mathbf A(L)=\mathbf I-\mathbf A_1L-\dots-\mathbf A_pL^p`$ |
| raíz de $`1-\phi z`$ | raíces de $`\det \mathbf A(z)`$ / autovalores de la companion |

> ⚠️ **Única novedad algebraica real:** las matrices **no conmutan** ($`\mathbf A_1\mathbf A_2\neq\mathbf A_2\mathbf A_1`$). Hay que respetar el orden de los productos.

### Equivalencia de notación slides ↔ Enders (fuente típica de confusión)

| Concepto | Slides | Enders (cap. 5) |
|---|---|---|
| Modelo estructural (primitivo) | $`\mathbf B_0\mathbf y_t=\mathbf c^*+\mathbf B_1\mathbf y_{t-1}+\dots+\mathbf w_t`$ | $`\mathbf B\mathbf x_t=\boldsymbol\Gamma_0+\boldsymbol\Gamma_1\mathbf x_{t-1}+\boldsymbol\varepsilon_t`$ |
| Forma reducida | $`\mathbf y_t=\mathbf c+\mathbf A_1\mathbf y_{t-1}+\dots+\boldsymbol\varepsilon_t`$ | $`\mathbf x_t=\mathbf A_0+\mathbf A_1\mathbf x_{t-1}+\mathbf e_t`$ |
| Residuo reducido | $`\boldsymbol\varepsilon_t`$ | $`\mathbf e_t`$ |
| Shock estructural | $`\mathbf w_t`$ (varianza 1) | $`\boldsymbol\varepsilon_t`$ (varianza $`\sigma_i^2`$) |
| Matriz que mezcla shocks | $`\mathbf B=\mathbf B_0^{-1}`$ (con $`\boldsymbol\varepsilon=\mathbf B\mathbf w`$) | $`\mathbf C=\mathbf B^{-1}`$ (con $`\mathbf e=\mathbf C\boldsymbol\varepsilon`$) |
| Multiplicadores | $`\boldsymbol\Psi_j`$, $`\boldsymbol\Theta_h`$ | $`\phi_{ik}(j)`$ (coeficientes de la IRF) |

> Ojo con la letra **C**: en las slides de Blanchard–Quah $`\mathbf C=\boldsymbol\Psi(1)\mathbf B`$ es la **matriz de efectos de largo plazo**. En Enders $`\mathbf C`$ es la inversa de la matriz primitiva. No son la misma matriz.

---

## 🧩 1. Qué es un VAR

```math
\mathbf y_t=\mathbf c+\mathbf A_1\mathbf y_{t-1}+\dots+\mathbf A_p\mathbf y_{t-p}+\boldsymbol\varepsilon_t,\qquad E(\boldsymbol\varepsilon_t)=\mathbf 0,\; E(\boldsymbol\varepsilon_t\boldsymbol\varepsilon_t')=\boldsymbol\Sigma,\; E(\boldsymbol\varepsilon_t\boldsymbol\varepsilon_s')=\mathbf 0\;(t\ne s)
```

- **Todas** las variables son endógenas (Sims, 1980): cada una depende de los rezagos de **todas**, incluida ella misma.
- **No hay variables contemporáneas** del lado derecho. Toda la simultaneidad queda escondida dentro de $`\boldsymbol\Sigma`$ (correlación entre residuos).
- Tres usos: **pronosticar** todo el sistema, **contrastar** (Granger) y **medir efectos de shocks** (IRF/FEVD).
- Se estima con **MCO ecuación por ecuación** (eficiente porque todas las ecuaciones tienen los mismos regresores; SUR no agrega nada).

**Ejemplo K=2, p=1** (inflación $`\pi`$, tasa $`i`$):

```math
\begin{aligned}\pi_t&=c_1+0{,}6\,\pi_{t-1}-0{,}1\,i_{t-1}+\varepsilon_{1t}\\ i_t&=c_2+0{,}3\,\pi_{t-1}+0{,}7\,i_{t-1}+\varepsilon_{2t}\end{aligned}
```

Lectura de cada entrada de $`\mathbf A_1`$: $`a_{11}`$ = persistencia propia de $`y_1`$; $`a_{12}`$ = efecto del pasado de $`y_2`$ sobre $`y_1`$; $`a_{21}`$ = efecto del pasado de $`y_1`$ sobre $`y_2`$; $`a_{22}`$ = persistencia propia de $`y_2`$.
**Regla:** la fila $`i`$ de $`\mathbf A_j`$ es la ecuación de la variable $`i`$; la columna $`k`$ es "cuánto influye el pasado de la variable $`k`$".

---

# 🧱 2. LAS MATRICES: qué es cada una (sección clave)

## 2.1 Tabla maestra

| Matriz | Tamaño | Qué es en una frase | De dónde sale | Se usa para |
|---|---|---|---|---|
| $`\mathbf y_t`$ | $`K\times1`$ | Las $`K`$ variables de hoy, apiladas | Datos | Todo |
| $`\boldsymbol\mu`$ | $`K\times1`$ | Media de largo plazo (a donde converge el pronóstico) | $`(\mathbf I-\mathbf A_1-\dots-\mathbf A_p)^{-1}\mathbf c`$ | Pronóstico, desvíos |
| $`\mathbf c`$ | $`K\times1`$ | Constantes de las ecuaciones | MCO | Media |
| $`\mathbf A_j`$ | $`K\times K`$ | **Dinámica**: cómo el pasado (rezago $`j`$) afecta al presente | MCO | Estabilidad, $`\Psi_j`$, IRF |
| $`\boldsymbol\varepsilon_t`$ | $`K\times1`$ | **Residuo reducido**: lo que el VAR no pudo anticipar | $`\mathbf y_t-\hat{\mathbf y}_t`$ | Estimar $`\boldsymbol\Sigma`$, recuperar shocks |
| $`\boldsymbol\Sigma`$ | $`K\times K`$ | **Covarianza de los residuos**: varianzas en la diagonal, co-movimiento contemporáneo fuera | $`\frac1{T-Kp-1}\sum\hat\varepsilon\hat\varepsilon'`$ | Identificación (es el *dato* del que se parte) |
| $`\mathbf x_t`$ | $`(Kp+1)\times1`$ | Vector de regresores común a todas las ecuaciones | $`(1,\mathbf y_{t-1}',\dots,\mathbf y_{t-p}')'`$ | Estimación MCO |
| $`\boldsymbol\pi_i`$ | $`(Kp+1)\times1`$ | Coeficientes de la ecuación $`i`$ | MCO | Fila $`i`$ de las $`\mathbf A_j`$ + $`c_i`$ |
| $`\mathbf F`$ | $`Kp\times Kp`$ | **Companion**: reescribe el VAR($`p`$) como VAR(1) | Apilar $`\mathbf A_1..\mathbf A_p`$ e identidades | Autovalores (estabilidad) |
| $`\boldsymbol\Psi_j`$ | $`K\times K`$ | Multiplicador dinámico: efecto de un residuo de hace $`j`$ períodos | $`\sum\mathbf A_i\boldsymbol\Psi_{j-i}`$ | IRF *sin identificar* |
| $`\boldsymbol\Psi(1)`$ | $`K\times K`$ | Suma de **todos** los $`\Psi_j`$ (efecto acumulado para siempre) | $`(\mathbf I-\mathbf A_1-\dots-\mathbf A_p)^{-1}`$ | Blanchard–Quah |
| $`\boldsymbol\Gamma(h)`$ | $`K\times K`$ | Autocovarianza cruzada a rezago $`h`$ | $`\mathbf A_1^h\boldsymbol\Gamma(0)`$ | Anticipa Granger |
| $`\mathbf B_0`$ | $`K\times K`$ | **Simultaneidad estructural**: cómo se afectan las variables *en el mismo período* | **No observable** | Teoría |
| $`\mathbf B`$ | $`K\times K`$ | **Mezcla**: cómo los shocks estructurales forman los residuos ($`\varepsilon=\mathbf B w`$); $`\mathbf B=\mathbf B_0^{-1}`$ | **Se elige** (identificación) | Todo lo estructural |
| $`\mathbf P`$ | $`K\times K`$ | $`\mathbf B`$ de Cholesky (triangular inferior) | Cascada de $`\boldsymbol\Sigma`$ | Esquema 1 |
| $`\mathbf Q(\theta)`$ | $`2\times2`$ | Rotación que genera *otras* $`\mathbf B`$ válidas | $`\begin{pmatrix}\cos\theta&-\sin\theta\\\sin\theta&\cos\theta\end{pmatrix}`$ | Signos |
| $`\boldsymbol\Theta_h`$ | $`K\times K`$ | **IRF estructural**: respuesta $`h`$ períodos después a cada shock | $`\mathbf A_1^h\mathbf B`$ | Lectura económica |
| $`\boldsymbol\Omega`$ | $`K\times K`$ | Covarianza de **largo plazo** de los residuos | $`\boldsymbol\Psi(1)\boldsymbol\Sigma\boldsymbol\Psi(1)'`$ | Blanchard–Quah |
| $`\mathbf C`$ (BQ) | $`K\times K`$ | Efectos de **largo plazo** de los shocks estructurales | $`\boldsymbol\Psi(1)\mathbf B`$; $`\mathbf C\mathbf C'=\boldsymbol\Omega`$ | Blanchard–Quah |

## 2.2 Las que más cuestan, una por una

### 🔹 $`\mathbf A_1`$: la dinámica
Es el "motor" del sistema. Cada **fila** es una regresión; cada **columna** es el canal por el que una variable pasada afecta a todas.
Caso PIB–desempleo, $`\mathbf y=(g,u)'`$:

```math
\mathbf A_1=\begin{pmatrix}0{,}31&0{,}04\\-0{,}21&0{,}97\end{pmatrix}
```

- Fila 1: $`g_t=0{,}31\,g_{t-1}+0{,}04\,u_{t-1}+\dots`$ → el desempleo pasado casi no predice el crecimiento ($`t=1{,}2`$, no significativo).
- Fila 2: $`u_t=-0{,}21\,g_{t-1}+0{,}97\,u_{t-1}+\dots`$ → **Okun con rezago** ($`t=-9{,}7`$) y desempleo muy persistente.

### 🔹 $`\boldsymbol\Sigma`$: la covarianza de los residuos (el "dato" de la identificación)

```math
\boldsymbol\Sigma=\begin{pmatrix}0{,}594&-0{,}123\\-0{,}123&0{,}076\end{pmatrix}
```

- **Diagonal** = varianza de cada residuo: $`\sigma_g=\sqrt{0{,}594}=0{,}771`$, $`\sigma_u=\sqrt{0{,}076}=0{,}276`$.
- **Fuera de la diagonal** = covarianza contemporánea. Correlación: $`\rho=\dfrac{-0{,}123}{0{,}771\cdot0{,}276}=-0{,}58`$.
- Es simétrica → solo $`K(K+1)/2=3`$ números distintos (acá 0,594; −0,123; 0,076).
- **Por qué importa:** si $`\boldsymbol\Sigma`$ no es diagonal, los residuos "se mueven juntos" y **no se pueden interpretar de a uno**. Todo el Bloque 3 nace de acá.

### 🔹 $`\mathbf B_0`$ y $`\mathbf B`$: la pareja que confunde

| | $`\mathbf B_0`$ | $`\mathbf B=\mathbf B_0^{-1}`$ |
|---|---|---|
| Mira... | las **variables** de hoy | los **shocks** de hoy |
| Ecuación | $`\mathbf B_0\mathbf y_t=\dots+\mathbf w_t`$ | $`\boldsymbol\varepsilon_t=\mathbf B\mathbf w_t`$ |
| Fuera de la diagonal | simultaneidad entre variables | cuánto de cada shock entra en cada residuo |
| ¿Se observa? | No | No (se elige) |

Relación completa:

```math
\mathbf y_t=\mathbf c+\mathbf A_1\mathbf y_{t-1}+\boldsymbol\varepsilon_t,\quad \mathbf A_i=\mathbf B_0^{-1}\mathbf B_i,\quad \boldsymbol\varepsilon_t=\mathbf B_0^{-1}\mathbf w_t=\mathbf B\mathbf w_t,\quad \boldsymbol\Sigma=\mathbf B\mathbf B'
```

**Cómo leer $`\mathbf B`$:** la **columna $`k`$** es el efecto *inmediato* (h=0) del shock estructural $`k`$ de +1 desvío sobre cada variable (filas). La **fila $`i`$** muestra de qué shocks está hecho el residuo de la variable $`i`$.

> 🧠 **Variables ≠ shocks.** $`w_1,w_2`$ no son "el shock de la variable 1/2". Solo en Cholesky los shocks se asocian a una ecuación. En BQ y signos, "demanda" y "oferta" son *nombres* que el esquema le pone a cada shock según el patrón que dejan en $`g`$ y $`u`$. **Un shock se reconoce por el patrón de sus efectos, no porque se lo observe.**

### 🔹 $`\mathbf P`$: la $`\mathbf B`$ de Cholesky
Triangular inferior con $`\boldsymbol\Sigma=\mathbf P\mathbf P'`$. Para $`K=2`$ hay **atajo con la correlación**:

```math
\mathbf P=\begin{pmatrix}\sigma_1&0\\\rho\,\sigma_2&\sigma_2\sqrt{1-\rho^2}\end{pmatrix}
```

| Entrada | Qué es |
|---|---|
| $`p_{11}=\sigma_1`$ | desvío del residuo de la variable que va **primero** |
| $`p_{12}=0`$ | **el supuesto**: el shock 2 no mueve a $`y_1`$ hoy |
| $`p_{21}=\rho\sigma_2`$ | pendiente de regresar $`\varepsilon_2`$ sobre $`\varepsilon_1`$ × $`p_{11}`$: cuánto del shock 1 "se contagia" a $`y_2`$ hoy |
| $`p_{22}=\sigma_2\sqrt{1-\rho^2}`$ | desvío de lo que $`\varepsilon_2`$ tiene de **propio** (residuo de esa regresión) |

Chequeo con los números: $`p_{21}=-0{,}58\cdot0{,}276=-0{,}160`$ ✓; $`p_{22}=0{,}276\sqrt{1-0{,}336}=0{,}225`$ ✓.

### 🔹 $`\mathbf Q(\theta)`$: la rotación
Si $`\mathbf B`$ cumple $`\mathbf B\mathbf B'=\boldsymbol\Sigma`$, entonces $`\mathbf B\mathbf Q`$ también, para cualquier $`\mathbf Q`$ ortogonal ($`\mathbf Q\mathbf Q'=\mathbf I`$):

```math
(\mathbf B\mathbf Q)(\mathbf B\mathbf Q)'=\mathbf B\mathbf Q\mathbf Q'\mathbf B'=\mathbf B\mathbf B'=\boldsymbol\Sigma
```

Con $`K=2`$ toda ortogonal (det=+1) es una rotación de ángulo $`\theta`$. Entonces **toda la familia de identificaciones** es $`\mathbf B(\theta)=\mathbf P\,\mathbf Q(\theta)`$:

```math
\text{col. 1}=\begin{pmatrix}p_{11}\cos\theta\\ p_{21}\cos\theta+p_{22}\sin\theta\end{pmatrix},\qquad \text{col. 2}=\begin{pmatrix}-p_{11}\sin\theta\\ -p_{21}\sin\theta+p_{22}\cos\theta\end{pmatrix}
```

Los tres esquemas son tres **criterios para elegir $`\theta`$**: un cero hoy (Cholesky, $`\theta=0`$), un cero en el infinito (BQ, $`\theta\approx-61{,}8^\circ`$) o todos los $`\theta`$ con los signos correctos (signos, arco).

> **Analogía geométrica:** los shocks estructurales forman una nube circular; $`\mathbf B`$ la estira hasta la elipse observada ($`\boldsymbol\Sigma`$). Rotar el círculo no cambia la elipse. Los datos fijan la elipse, no *cuál par de direcciones perpendiculares* se llama "demanda" y "oferta".

### 🔹 $`\boldsymbol\Theta_h`$: la IRF estructural
```math
\boldsymbol\Theta_h=\boldsymbol\Psi_h\mathbf B=\mathbf A_1^h\mathbf B\quad(\text{VAR(1)}),\qquad \boldsymbol\Theta_0=\mathbf B,\quad \boldsymbol\Theta_h=\mathbf A_1\boldsymbol\Theta_{h-1}
```

- **Entrada $`(i,k)`$** = respuesta de la variable $`i`$, $`h`$ períodos después, a un shock de +1 desvío estándar en el shock $`k`$.
- Filas = variables; columnas = shocks. **Siempre.**
- $`\boldsymbol\Psi_h`$ propaga (dinámica); $`\mathbf B`$ "limpia" (quién es cada shock).

### 🔹 $`\boldsymbol\Psi(1)`$, $`\boldsymbol\Omega`$ y $`\mathbf C`$ (largo plazo)
- $`\boldsymbol\Psi(1)=\sum_h\mathbf A_1^h=(\mathbf I-\mathbf A_1)^{-1}`$ (serie geométrica de matrices; converge si el VAR es estable). **Su fila 1 = efecto acumulado sobre el nivel del PIB** (porque $`g`$ es la variación del log del PIB).
- $`\boldsymbol\Omega=\boldsymbol\Psi(1)\boldsymbol\Sigma\boldsymbol\Psi(1)'`$: es la **misma regla** $`\text{Var}(\mathbf M\boldsymbol\varepsilon)=\mathbf M\boldsymbol\Sigma\mathbf M'`$ con $`\mathbf M=\boldsymbol\Psi(1)`$. Es la covarianza del *efecto de largo plazo* de los residuos.
- $`\mathbf C=\boldsymbol\Psi(1)\mathbf B`$: efecto de largo plazo de cada shock estructural. Como $`\mathbf B\mathbf B'=\boldsymbol\Sigma`$, resulta $`\mathbf C\mathbf C'=\boldsymbol\Omega`$.
- **Paralelo exacto:** $`\boldsymbol\Sigma=\mathbf B\mathbf B'`$ (impacto) ↔ $`\boldsymbol\Omega=\mathbf C\mathbf C'`$ (largo plazo).

### 🔹 $`\mathbf F`$: la companion
Para $`K=2`$, $`p=2`$ (matriz $`4\times4`$):

```math
\begin{pmatrix}\mathbf y_t\\\mathbf y_{t-1}\end{pmatrix}=\begin{pmatrix}\mathbf c\\\mathbf 0\end{pmatrix}+\underbrace{\begin{pmatrix}\mathbf A_1&\mathbf A_2\\\mathbf I&\mathbf 0\end{pmatrix}}_{\mathbf F}\begin{pmatrix}\mathbf y_{t-1}\\\mathbf y_{t-2}\end{pmatrix}+\begin{pmatrix}\boldsymbol\varepsilon_t\\\mathbf 0\end{pmatrix}
```

La primera fila reproduce el VAR($`p`$); las demás son identidades ($`\mathbf y_{t-1}=\mathbf y_{t-1}`$) que solo arrastran rezagos. Es **la matriz que usa el software** para estabilidad (`is_stable`, `roots`). Para $`p=1`$, $`\mathbf F=\mathbf A_1`$.

## 2.3 Cómo se encadenan (flujo de todo el análisis)

```
DATOS  ──MCO──►  Â_j, ĉ, residuos ε̂  ──►  Σ̂
                    │                        │
                    │ (dinámica)             │ (el único dato del que sale B)
                    ▼                        ▼
         F → autovalores (estable?)    + SUPUESTO ──► B  (Cholesky / BQ / signos)
         Ψ_j, Ψ(1), μ, Γ(h)                              │
                    │                                    ▼
                    └──────────────►  Θ_h = A₁^h B  (IRF)  ·  FEVD  ·  w_t = B⁻¹ ε_t
```

> **Lo estimable es idéntico en los tres esquemas** ($`\mathbf A_1`$ y $`\boldsymbol\Sigma`$). **Lo único que cambia es $`\mathbf B`$**, y por eso cambian IRF, FEVD, shocks recuperados e historia.

---

# ✍️ 3. Estabilidad a mano

**VAR estable ⇔ todos los autovalores de $`\mathbf F`$ tienen módulo < 1** ⇔ raíces de $`\det(\mathbf I-\mathbf A_1z-\dots)=0`$ fuera del círculo unitario (son recíprocas: $`z_i=1/\lambda_i`$).

### Receta 2×2 (traza y determinante)
```math
\lambda=\frac{\operatorname{tr}\pm\sqrt{\operatorname{tr}^2-4\det}}{2},\qquad \text{si son complejos: }\lvert\lambda\rvert=\sqrt{\det}
```

**Condiciones de estabilidad 2×2 (atajo):** $`1-\operatorname{tr}+\det>0`$, $`\;1+\operatorname{tr}+\det>0`$, $`\;\lvert\det\rvert<1`$.

| Ejemplo | tr | det | Discriminante | Autovalores | Veredicto |
|---|---|---|---|---|---|
| Inflación–tasa $`\begin{pmatrix}0{,}6&-0{,}1\\0{,}3&0{,}7\end{pmatrix}`$ | 1,30 | $`0{,}42+0{,}03=0{,}45`$ | $`1{,}69-1{,}80=-0{,}11<0`$ | $`0{,}65\pm0{,}17i`$, $`\lvert\lambda\rvert=\sqrt{0{,}45}=0{,}67`$ | Estable, **respuesta cíclica** (oscila y decae) |
| PIB–desempleo $`\begin{pmatrix}0{,}31&0{,}04\\-0{,}21&0{,}97\end{pmatrix}`$ | 1,28 | $`0{,}3007+0{,}0084=0{,}3091`$ | $`1{,}638-1{,}236=0{,}402`$ | $`\frac{1{,}28\pm0{,}634}{2}=0{,}957;\;0{,}323`$ | Estable, pero **raíz casi unitaria** (0,957) |

**Lectura:** complejos → oscilación; reales → decaimiento monótono. El autovalor dominante manda la velocidad: $`\Psi_h`$ decae como $`0{,}957^h`$ (lentísimo) en el caso PIB–desempleo.
**Si un autovalor ≈ 1:** posible raíz unitaria → Unidad 7 (cointegración/VECM). Con $`\lvert\lambda\rvert=1{,}02`$ el sistema es explosivo.

### Media de largo plazo (inversa 2×2 a mano)
```math
\boldsymbol\mu=(\mathbf I-\mathbf A_1)^{-1}\mathbf c,\qquad \begin{pmatrix}a&b\\c&d\end{pmatrix}^{-1}=\frac1{ad-bc}\begin{pmatrix}d&-b\\-c&a\end{pmatrix}
```

Inflación–tasa con $`\mathbf c=(2{,}2;\,0{,}6)'`$: $`\mathbf I-\mathbf A_1=\begin{pmatrix}0{,}4&0{,}1\\-0{,}3&0{,}3\end{pmatrix}`$, $`\det=0{,}12+0{,}03=0{,}15`$.
```math
\boldsymbol\mu=\frac1{0{,}15}\begin{pmatrix}0{,}3&-0{,}1\\0{,}3&0{,}4\end{pmatrix}\begin{pmatrix}2{,}2\\0{,}6\end{pmatrix}=\frac1{0{,}15}\begin{pmatrix}0{,}60\\0{,}90\end{pmatrix}=\begin{pmatrix}4\\6\end{pmatrix}
```
→ inflación 4 %, tasa 6 %. La inversa existe porque $`\det(\mathbf I-\mathbf A_1)\neq0`$ ⇔ no hay raíz unitaria.

---

# ✍️ 4. Multiplicadores $`\boldsymbol\Psi_j`$, representación VMA y autocovarianzas

**VMA(∞) (Wold vectorial):** $`\tilde{\mathbf y}_t=\sum_{j\ge0}\boldsymbol\Psi_j\boldsymbol\varepsilon_{t-j}`$, con $`\boldsymbol\Psi_0=\mathbf I`$, y $`\tilde{\mathbf y}=\mathbf y-\boldsymbol\mu`$.

**Recursión:** $`\boldsymbol\Psi_j=\sum_{i=1}^{\min(j,p)}\mathbf A_i\boldsymbol\Psi_{j-i}`$. Para VAR(1): $`\boldsymbol\Psi_j=\mathbf A_1^j`$. Para VAR(2): $`\boldsymbol\Psi_1=\mathbf A_1`$, $`\boldsymbol\Psi_2=\mathbf A_1^2+\mathbf A_2`$.

> $`(\boldsymbol\Psi_j)_{ik}`$ = cuánto cambia la variable $`i`$ hoy por una unidad de residuo en la variable $`k`$ hace $`j`$ períodos. **Ojo:** son respuestas a *residuos* (mezclados), no a shocks estructurales. Eso se arregla multiplicando por $`\mathbf B`$.

### Propagar un shock (cada respuesta = $`\mathbf A_1`$ × la anterior)
Shock de +1 en inflación: $`\mathbf r_0=(1,0)'`$.
```math
\mathbf r_1=\mathbf A_1\mathbf r_0=\begin{pmatrix}0{,}6\\0{,}3\end{pmatrix},\;\; \mathbf r_2=\begin{pmatrix}0{,}6(0{,}6)-0{,}1(0{,}3)\\0{,}3(0{,}6)+0{,}7(0{,}3)\end{pmatrix}=\begin{pmatrix}0{,}33\\0{,}39\end{pmatrix},\;\;\mathbf r_3=\begin{pmatrix}0{,}16\\0{,}37\end{pmatrix},\;\mathbf r_4=\begin{pmatrix}0{,}06\\0{,}31\end{pmatrix}
```
La tasa no salta en $`h=0`$, pega pico en $`h=2`$–3 y se disipa: la política reacciona **con rezago**.

> **Producto matriz×vector (recordatorio):** cada componente del resultado = **fila** de la matriz × **vector** (suma de productos).

### Autocovarianzas (Yule–Walker matricial, VAR(1))
```math
\boldsymbol\Gamma(0)=\mathbf A_1\boldsymbol\Gamma(0)\mathbf A_1'+\boldsymbol\Sigma,\qquad \boldsymbol\Gamma(h)=\mathbf A_1\boldsymbol\Gamma(h-1)=\mathbf A_1^h\boldsymbol\Gamma(0)
```
- $`\boldsymbol\Gamma(0)`$ se despeja con $`\operatorname{vec}\boldsymbol\Gamma(0)=(\mathbf I-\mathbf A_1\otimes\mathbf A_1)^{-1}\operatorname{vec}\boldsymbol\Sigma`$ (lo calcula el software).
- **Asimetría:** $`\boldsymbol\Gamma(h)=\boldsymbol\Gamma(-h)'`$ pero $`\boldsymbol\Gamma(h)\ne\boldsymbol\Gamma(-h)`$. Que $`y_1`$ anticipe a $`y_2`$ ≠ que $`y_2`$ anticipe a $`y_1`$: es exactamente lo que mide Granger.
- Ejemplo (inflación–tasa, $`\boldsymbol\Sigma=\mathbf I`$): $`\boldsymbol\Gamma(0)\approx\begin{pmatrix}1{,}56&0{,}19\\0{,}19&2{,}39\end{pmatrix}`$ → $`\boldsymbol\Gamma(1)=\mathbf A_1\boldsymbol\Gamma(0)\approx\begin{pmatrix}0{,}92&-0{,}13\\0{,}60&1{,}73\end{pmatrix}`$. **No simétrica** ($`-0{,}13\ne0{,}60`$).

---

# 📐 5. Estimación

### 5.1 MCO ecuación por ecuación
Cada ecuación: $`y_{it}=\boldsymbol\pi_i'\mathbf x_t+\varepsilon_{it}`$ con $`\mathbf x_t=(1,\mathbf y_{t-1}',\dots,\mathbf y_{t-p}')'`$.

```math
\hat{\boldsymbol\pi}_i=\Big(\sum_t\mathbf x_t\mathbf x_t'\Big)^{-1}\sum_t\mathbf x_t\,y_{it}
```

- $`\sum\mathbf x\mathbf x'`$ es **común** a todas las ecuaciones: se invierte una sola vez.
- Propiedades (VAR estable, muestra grande): $`\hat{\boldsymbol\pi}`$ consistente y asintóticamente normal; t y F válidos **asintóticamente**.
- **Cantidad de parámetros:** $`K`$ ecuaciones × $`(Kp+1)`$ = $`K(Kp+1)`$. Ej: $`K=2,p=1`$ → 6; $`K=4,p=4`$ → **68** ("maldición de la dimensionalidad": cada rezago extra cuesta $`K^2`$ parámetros).

### 5.2 Residuos y $`\hat{\boldsymbol\Sigma}`$
```math
\hat{\boldsymbol\varepsilon}_t=\mathbf y_t-\hat{\mathbf c}-\hat{\mathbf A}_1\mathbf y_{t-1}-\dots,\qquad \hat{\boldsymbol\Sigma}=\frac1{T-Kp-1}\sum_t\hat{\boldsymbol\varepsilon}_t\hat{\boldsymbol\varepsilon}_t'
```
(Enders divide por $`T`$; solo cambia el divisor, la idea es la misma.)

### 5.3 Residuo de un trimestre a mano (2008T4)
$`\boldsymbol\varepsilon_t=(\mathbf y_t-\boldsymbol\mu)-\mathbf A_1(\mathbf y_{t-1}-\boldsymbol\mu)`$. Datos: $`\boldsymbol\mu=(0{,}754;\,5{,}966)'`$, $`\mathbf y_{2008T3}=(-0{,}527;\,6{,}000)'`$, $`\mathbf y_{2008T4}=(-2{,}213;\,6{,}867)'`$.

```math
\mathbf y_{T3}-\boldsymbol\mu=\begin{pmatrix}-1{,}281\\0{,}034\end{pmatrix},\quad \mathbf A_1(\cdot)=\begin{pmatrix}0{,}31(-1{,}281)+0{,}04(0{,}034)\\-0{,}21(-1{,}281)+0{,}97(0{,}034)\end{pmatrix}=\begin{pmatrix}-0{,}396\\0{,}302\end{pmatrix}
```
Predicción $`=\boldsymbol\mu+(-0{,}396;0{,}302)=(0{,}358;\;6{,}268)`$. Residuo $`=(-2{,}213-0{,}358;\;6{,}867-6{,}268)=(-2{,}571;\;0{,}599)`$.
→ El PIB cayó 2,57 p.p. más de lo anticipado; el desempleo subió 0,60 p.p. más.

---

# 🔢 6. Selección del número de rezagos

**Dilema:** $`p`$ chico → residuos autocorrelacionados, shocks contaminados, inferencia inválida. $`p`$ grande → pierde grados de libertad, estimaciones ruidosas, IRF con bandas enormes.

### 6.1 Criterios de información (versión slides)
```math
\text{Criterio}(p)=\ln|\hat{\boldsymbol\Sigma}(p)|+c_T\,K^2p
```

| Criterio | $`c_T`$ | Comportamiento |
|---|---|---|
| **AIC** | $`2/T`$ | El más laxo, tiende a elegir **más** rezagos; no consistente |
| **HQ** | $`2\ln\ln T/T`$ | Intermedio; consistente |
| **BIC (SBC)** | $`\ln T/T`$ | El más duro, **parsimonioso**; consistente |

Se elige el $`p`$ que **minimiza** el criterio. *Enders usa la versión sin dividir por $`T`$:* $`AIC=T\ln\vert \hat\Sigma\vert +2N`$, $`SBC=T\ln\vert \hat\Sigma\vert +N\ln T`$, con $`N=n^2p+n`$ (todos los parámetros del sistema). Mismo ranking, distinta escala.
> Se comparan modelos **sobre la misma muestra** (mismo $`T`$ usable). Los criterios **no son tests**: miden ajuste con penalización, no dan p-valor.

**Ejemplo de juguete (números inventados para practicar):** $`K=2`$, $`T=100`$, $`\ln\vert \hat\Sigma(1)\vert =0{,}10`$, $`\ln\vert \hat\Sigma(2)\vert =0{,}00`$.
- AIC(1) $`=0{,}10+0{,}02\cdot4=0{,}18`$; AIC(2) $`=0{,}00+0{,}02\cdot8=0{,}16`$ → **AIC elige $`p=2`$**.
- BIC(1) $`=0{,}10+0{,}0461\cdot4=0{,}284`$; BIC(2) $`=0{,}00+0{,}0461\cdot8=0{,}368`$ → **BIC elige $`p=1`$**.

Cuando discrepan: BIC prioriza parsimonia (mejor para pronóstico); AIC prioriza captar dinámica. **Ante la duda, elegir el $`p`$ que deja los residuos limpios.** (En el caso PIB–desempleo: BIC → 2, AIC → 4; se trabaja con $`p=1`$ por simplicidad.)

### 6.2 Test de razón de verosimilitud (LR) entre modelos anidados (Enders)
Compara un VAR restringido (menos rezagos) contra uno irrestricto, **todas las ecuaciones a la vez**:

```math
\text{LR}=(T-c)\,\big(\ln|\hat{\boldsymbol\Sigma}_R|-\ln|\hat{\boldsymbol\Sigma}_U|\big)\;\sim\;\chi^2(\#\text{restricciones del sistema})
```

- **$`H_0`$:** las restricciones valen (p. ej. "alcanzan 8 rezagos y no 12").
- $`c`$ = parámetros por ecuación del modelo irrestricto (ej.: 12 rezagos y constante → $`c=1+12n`$). El $`T-c`$ es la **corrección de Sims** para muestras chicas.
- Si $`\ln\vert \Sigma_R\vert \approx\ln\vert \Sigma_U\vert `$, la restricción no pesa → LR chico → **no se rechaza**.
- **Por qué no F ecuación por ecuación:** la restricción es *entre ecuaciones* (cross-equation), el test correcto es de sistema.
- **Gl:** pasar de 12 a 8 rezagos saca 4 rezagos × $`n`$ variables por ecuación = $`4n`$ restricciones por ecuación → **$`4n^2`$** en el sistema. Con $`n=2`$: 16 gl, $`\chi^2_{0{,}05}(16)=26{,}3`$.
- **Juguete:** $`n=2`$, $`T=100`$, $`c=25`$, $`\ln\vert \Sigma_R\vert -\ln\vert \Sigma_U\vert =0{,}20`$ → LR $`=75\cdot0{,}20=15<26{,}3`$ → **no rechazo** (8 rezagos bastan).
- ⚠️ Pelar el modelo de a pasos (12→8→4) puede no rechazar nunca, pero 4 vs 12 sí. Si hay duda, **usar el rezago más largo**.
- Limitaciones: es asintótico y solo sirve para modelos **anidados** (AIC/BIC no tienen esa restricción).

---

# 🧪 7. Diagnóstico y tests: **qué mide cada uno**

## 7.1 Tabla resumen

| Test / herramienta | $`H_0`$ | Qué mide | Si se rechaza | Estadístico / distribución |
|---|---|---|---|---|
| **Portmanteau / LM (Breusch–Godfrey) multivariado** | No hay autocorrelación en $`\hat{\boldsymbol\varepsilon}_t`$ hasta el rezago $`m`$ | Si el VAR dejó **estructura sin explicar** en los residuos | Faltan rezagos → **subir $`p`$** | $`\chi^2`$ (Portmanteau); LM asintótico |
| **Ljung–Box (Enders, por ecuación)** | Residuos sin autocorrelación (ruido blanco) | Lo mismo, serie por serie | Mala especificación | $`Q=T(T+2)\sum r_k^2/(T-k)\sim\chi^2`$ |
| **Estabilidad** (no es test) | — | Módulo del mayor autovalor de $`\mathbf F`$ | Si ≥ 1: IRF/FEVD no están bien definidas | Gráfico de raíces |
| **t sobre un coeficiente** | $`a_{ij}=0`$ | Si un canal individual es significativo | — | $`t`$ (normal en muestras grandes) |
| **Granger (F o $`\chi^2`$)** | Los coeficientes de **todos los rezagos** de $`y_2`$ en la ecuación de $`y_1`$ son cero | Si el **pasado** de $`y_2`$ ayuda a **predecir** $`y_1`$ más allá del propio pasado de $`y_1`$ | $`y_2`$ "causa a la Granger" a $`y_1`$ (precedencia predictiva) | F (restricciones lineales conjuntas) |
| **Block-exogeneity (block-causality)** | Todos los rezagos de una variable (o bloque) son cero en **varias** ecuaciones | Si esa variable aporta algo al sistema | Hay que incluirla | **LR** de sistema, gl = n° de restricciones (Enders: $`2p`$ en su ejemplo de 3 variables) |
| **LR de rezagos** (§6.2) | Alcanza un VAR más chico | Si las restricciones de rezagos pesan | Modelo restringido inadecuado | $`\chi^2`$ |
| **LR de sobreidentificación (Enders)** | Las $`R`$ restricciones **extra** (más de $`K(K-1)/2`$) valen | Si la teoría impuesta es compatible con los datos | Las restricciones teóricas se rechazan | $`\chi^2(R)`$ sobre $`\ln\lvert\Sigma_R\rvert-\ln\lvert\Sigma\rvert`$ |
| **Correlación cruzada** (slide Merval) | — | Si el vínculo es **contemporáneo** o **rezagado** | — | corr$`(x_{t-k},y_t)`$ por rezago $`k`$ |
| **Bootstrap de IRF** | — | Incertidumbre de estimación de las IRF | Banda que incluye 0 en todo $`h`$ = indistinguible de "sin efecto" | Remuestreo de residuos |

> **Cosas que NO son tests en este curso:** AIC/BIC/HQ, la estabilidad, IRF, FEVD. Los tres primeros eligen o diagnostican; IRF y FEVD son descripciones del modelo estimado.

## 7.2 Causalidad de Granger en detalle

**Definición (Granger, 1969):** $`y_2`$ causa a $`y_1`$ si su pasado ayuda a predecir $`y_1`$ por encima de lo que ya logra el pasado de $`y_1`$. En el VAR, $`y_2\not\to_G y_1`$ ⇔ $`a_{12}^{(1)}=\dots=a_{12}^{(p)}=0`$.

**F de restricciones:**
```math
F=\frac{(RSS_R-RSS_U)/q}{RSS_U/(T-k)}
```
$`q`$ = restricciones (con $`K=2`$: $`p`$), $`k`$ = parámetros de la ecuación irrestricta ($`Kp+1`$). *F grande → rechazo.* En una ecuación de un VAR, el contraste es sobre un **bloque**, no sobre coeficientes sueltos.

**Cuatro resultados con dos variables:** (i) $`y_2\to y_1`$ solo; (ii) $`y_1\to y_2`$ solo; (iii) **bidireccional** (retroalimentación; justifica usar un VAR); (iv) ninguno.

**Resultados reales de las slides (2010–2019):**

| Sistema | Dirección | Resultado | Lectura |
|---|---|---|---|
| S&P → Merval | | p ≈ 0,11 | No rechaza |
| Merval → S&P | | p ≈ 0,63 | No rechaza |
| (corr. cruzada S&P–Merval) | $`k=0`$ | **0,43**; $`k=\pm1`$ ≈ 0,02 | Vínculo **contemporáneo**: vive en $`\boldsymbol\Sigma`$, no en $`\mathbf A_j`$ |
| Retorno S&P → VIX | | F = 4,70, p = 0,0003 | **Rechaza**: el retorno anticipa volatilidad (apalancamiento) |
| VIX → Retorno S&P | | F = 1,25, p = 0,28 | No rechaza: la volatilidad no predice la dirección (eficiencia) |

### ⚠️ Qué NO es Granger
- **Predicción, no causalidad estructural:** anticipar ≠ producir.
- **Trampa de la anticipación:** los hogares suben el consumo hoy porque *esperan* más ingreso mañana → "el consumo causa a la Granger al ingreso" sin causarlo.
- **Tercera variable omitida:** un recorte de tasa mueve rápido las acciones y lento la inversión → "acciones causan inversión" es espurio. Si se incluye la tasa, la causalidad se debilita: **depende del conjunto de información**.
- **Granger ≠ exogeneidad (Enders):** Granger mira si valores **pasados** de $`y`$ ayudan a predecir $`z`$. Exogeneidad exige que $`z`$ no sea afectada por el valor **contemporáneo** de $`y`$. Puede darse que $`y`$ no cause a $`z`$ a la Granger y que $`z`$ **no sea exógena** (si hay efecto contemporáneo en el sistema).
- Con series I(1), t y F pueden no tener la distribución estándar (reglas de Sims–Stock–Watson: el t vale si el coeficiente es de una variable estacionaria de media cero). Por eso se recomienda trabajar con series estacionarias o cointegradas.

---

# 🎯 8. El problema de identificación

**Modelo estructural vs. reducido:**
```math
\underbrace{\mathbf B_0\mathbf y_t=\mathbf c^*+\mathbf B_1\mathbf y_{t-1}+\dots+\mathbf w_t}_{\text{estructural, no se estima directo}}\;\xrightarrow{\ \times\mathbf B_0^{-1}\ }\;\underbrace{\mathbf y_t=\mathbf c+\mathbf A_1\mathbf y_{t-1}+\dots+\boldsymbol\varepsilon_t}_{\text{reducido, lo que estimamos}}
```

**Por qué no se estima directo:** las variables contemporáneas están correlacionadas con los shocks.

**Por qué el residuo es una "mezcla":** $`\varepsilon=\mathbf B\mathbf w`$. Ejemplo oferta/demanda: el residuo de precio y el de cantidad contienen **ambos** shocks, por eso están correlacionados.

**Ejemplo numérico mínimo:** si $`\mathbf B=\begin{pmatrix}1&0{,}5\\0&1\end{pmatrix}`$, entonces $`\varepsilon_1=w_1+0{,}5w_2`$, $`\varepsilon_2=w_2`$. Aunque $`w_1\perp w_2`$, los $`\varepsilon`$ quedan correlacionados: $`\boldsymbol\Sigma=\mathbf B\mathbf B'=\begin{pmatrix}1{,}25&0{,}5\\0{,}5&1\end{pmatrix}`$ (no diagonal).

**Contar ecuaciones:** $`\boldsymbol\Sigma`$ simétrica aporta $`K(K+1)/2`$ números; $`\mathbf B`$ tiene $`K^2`$ incógnitas. **Faltan $`K(K-1)/2`$ restricciones** ($`K=2`$: 1; $`K=3`$: 3; $`K=4`$: 6). *(Enders cuenta igual: $`n^2-n`$ incógnitas en $`\mathbf B`$ con diagonal unitaria + $`n`$ varianzas, contra $`(n^2+n)/2`$ datos → faltan $`(n^2-n)/2`$.)*

**Por qué sin supuesto hay infinitas soluciones:** si $`\mathbf B`$ sirve, $`\mathbf B\mathbf Q`$ también (§2.2). Ejemplo con $`\boldsymbol\Sigma=\begin{pmatrix}1&0{,}8\\0{,}8&1\end{pmatrix}`$:

```math
\mathbf B_1=\begin{pmatrix}1&0\\0{,}8&0{,}6\end{pmatrix},\;\;\mathbf B_2=\begin{pmatrix}0{,}6&0{,}8\\0&1\end{pmatrix}\;\Rightarrow\;\mathbf B_1\mathbf B_1'=\mathbf B_2\mathbf B_2'=\boldsymbol\Sigma
```

Respuesta contemporánea de $`y_1`$ al shock 2: **0** con $`\mathbf B_1`$, **0,8** con $`\mathbf B_2`$. Misma $`\boldsymbol\Sigma`$, conclusión opuesta.

> No es un defecto: es la honestidad del método. **Distintos supuestos = distintas IRF.** Los datos fijan $`\boldsymbol\Sigma`$; el investigador pone el resto.

| Esquema | Qué se impone | Identificación |
|---|---|---|
| **Cholesky** | un cero en el **impacto** | puntual (una $`\mathbf B`$) |
| **Blanchard–Quah** | un cero en el **largo plazo** acumulado | puntual (una $`\mathbf B`$) |
| **Signos (Uhlig)** | **direcciones** de las IRF | parcial: **un conjunto** de $`\mathbf B`$ (banda) |
| *(Enders)* Bernanke–Sims | restricciones teóricas arbitrarias en $`\mathbf B`$ | exacta o **sobreidentificada** (con test $`\chi^2`$) |

---

# ✍️ 9. Esquema 1 · Cholesky a mano (caso PIB–desempleo, orden $`(g,u)`$)

**Supuesto:** dentro del trimestre, el producto no reacciona a un shock específico del desempleo (decisiones de producción predeterminadas); el desempleo sí reacciona al producto (Okun). Orden = "quién va primero" = "más exógeno en el corto plazo". **Es un supuesto, no un resultado.**

### Paso 1: cascada (3 ecuaciones, 3 incógnitas)
```math
\mathbf B=\begin{pmatrix}b_{11}&0\\b_{21}&b_{22}\end{pmatrix},\;\;\mathbf B\mathbf B'=\begin{pmatrix}b_{11}^2&b_{11}b_{21}\\b_{11}b_{21}&b_{21}^2+b_{22}^2\end{pmatrix}=\boldsymbol\Sigma
```

```math
b_{11}=\sqrt{\Sigma_{11}}=\sqrt{0{,}594}=0{,}7707,\quad b_{21}=\frac{\Sigma_{21}}{b_{11}}=\frac{-0{,}123}{0{,}7707}=-0{,}1596,\quad b_{22}=\sqrt{\Sigma_{22}-b_{21}^2}=\sqrt{0{,}076-0{,}0255}=0{,}2248
```

```math
\mathbf P=\begin{pmatrix}0{,}7707&0\\-0{,}1596&0{,}2248\end{pmatrix}
```

**Lectura estadística (es una cadena de regresiones):** pendiente de $`\varepsilon_u`$ sobre $`\varepsilon_g`$ $`=\frac{-0{,}123}{0{,}594}=-0{,}2071`$; varianza del residuo $`=0{,}076-(-0{,}2071)^2(0{,}594)=0{,}0505`$ → $`\sqrt{0{,}0505}=0{,}2248`$; y $`b_{21}=-0{,}2071\times0{,}7707=-0{,}1596`$.
**El que va primero conserva toda su varianza; al segundo se le quita lo que comparte con el primero.**

### Paso 2: verificar y leer columnas
```math
\mathbf P\mathbf P'=\begin{pmatrix}0{,}7707^2&0{,}7707(-0{,}1596)\\\cdot&(-0{,}1596)^2+0{,}2248^2\end{pmatrix}=\begin{pmatrix}0{,}594&-0{,}123\\-0{,}123&0{,}076\end{pmatrix}\checkmark
```

| Efecto inmediato (+1 desvío) | Shock 1 (de producto) | Shock 2 (de desempleo) |
|---|---|---|
| en $`g`$ | 0,771 | **0** (impuesto) |
| en $`u`$ | −0,160 | 0,225 |

El shock 1 sube $`g`$ y baja $`u`$ hoy: se comporta como "tipo demanda" (Okun). El shock 2 mueve el desempleo sin tocar el producto hoy.

### Paso 3: recuperar shocks de 2008T4 (sustitución hacia adelante)
$`\boldsymbol\varepsilon=\mathbf P\mathbf w\Rightarrow\mathbf w=\mathbf P^{-1}\boldsymbol\varepsilon`$. Con $`\boldsymbol\varepsilon=(-2{,}571;\,0{,}599)'`$:
```math
w_1=\frac{\varepsilon_g}{b_{11}}=\frac{-2{,}571}{0{,}7707}=-3{,}336,\qquad w_2=\frac{\varepsilon_u-b_{21}w_1}{b_{22}}=\frac{0{,}599-(-0{,}1596)(-3{,}336)}{0{,}2248}=0{,}295
```
**Control:** $`\boldsymbol\varepsilon=\mathbf P\mathbf w`$: $`0{,}7707(-3{,}336)=-2{,}571`$ ✓ y $`(-0{,}1596)(-3{,}336)+0{,}2248(0{,}295)=0{,}599`$ ✓.
→ Un shock de producto de **−3,3 desvíos** y uno de desempleo casi nulo.

### Orden inverso $`(u,g)`$: misma $`\boldsymbol\Sigma`$, otra $`\mathbf B`$
Se reordena $`\boldsymbol\Sigma`$ como $`\begin{pmatrix}0{,}076&-0{,}123\\-0{,}123&0{,}594\end{pmatrix}`$ y se repite la cascada: $`b_{11}=\sqrt{0{,}076}=0{,}2757`$, $`b_{21}=\frac{-0{,}123}{0{,}2757}=-0{,}4462`$, $`b_{22}=\sqrt{0{,}594-0{,}1991}=0{,}6284`$.

| | orden $`(g,u)`$ | | orden $`(u,g)`$ | |
|---|---|---|---|---|
| | producto | desempleo | producto | desempleo |
| efecto en $`g`$ | 0,771 | 0,000 | 0,628 | **−0,446** |
| efecto en $`u`$ | −0,160 | 0,225 | **0,000** | 0,276 |

**El cero se mueve de lugar.** En 2008T4: con $`(g,u)`$ los shocks son (−3,3; 0,3); con $`(u,g)`$, (−2,5; +2,2). Misma $`\boldsymbol\Sigma`$, mismo trimestre, otra lectura. *Cuando la correlación entre residuos es baja, el orden casi no importa; cuando es alta (acá −0,58), puede cambiar la conclusión.* Buena práctica: justificar el orden y mostrar robustez a órdenes alternativos.

**Con 3 variables** (Enders y slides): Cholesky son 3 regresiones encadenadas; $`\mathbf B`$ triangular inferior fuerza $`(n^2-n)/2`$ ceros → sistema exactamente identificado. Con $`n`$ variables hay $`n!`$ órdenes posibles.

---

# ✍️ 10. IRF a mano

```math
\boldsymbol\Theta_0=\mathbf B,\qquad \boldsymbol\Theta_h=\mathbf A_1\boldsymbol\Theta_{h-1}
```

**Cholesky $`(g,u)`$:**
```math
\boldsymbol\Theta_1=\begin{pmatrix}0{,}31&0{,}04\\-0{,}21&0{,}97\end{pmatrix}\begin{pmatrix}0{,}7707&0\\-0{,}1596&0{,}2248\end{pmatrix}=\begin{pmatrix}0{,}233&0{,}009\\-0{,}317&0{,}218\end{pmatrix}
```

**Una entrada paso a paso:** respuesta del desempleo al shock de producto en $`h=1`$ (entrada $`(2,1)`$) = fila 2 de $`\mathbf A_1`$ × columna 1 de $`\boldsymbol\Theta_0`$:
```math
(-0{,}21)(0{,}7707)+(0{,}97)(-0{,}1596)=-0{,}162-0{,}155=-0{,}317
```
El desempleo cae 0,16 hoy y **más** el trimestre siguiente (−0,32): Okun tarda en llegar y la persistencia lo sostiene.

| $`h`$ | prod → $`g`$ | prod → $`u`$ | desemp → $`g`$ | desemp → $`u`$ |
|---|---|---|---|---|
| 0 | 0,771 | −0,160 | 0,000 | 0,225 |
| 1 | 0,233 | −0,317 | 0,009 | 0,218 |
| 2 | 0,059 | −0,356 | 0,012 | 0,210 |
| 4 | −0,013 | −0,348 | 0,012 | 0,192 |
| 12 | −0,015 | −0,247 | 0,008 | 0,135 |
| 20 | −0,011 | −0,174 | 0,006 | 0,095 |

(3 decimales: el software usa precisión completa y la tercera cifra puede diferir en una unidad.)

**Cómo leer una grilla de IRF:** diagonal = persistencia propia; fuera de la diagonal = transmisión entre variables; en un VAR estable todo vuelve a 0.
**Nivel del PIB:** como $`g`$ es la variación del log del PIB, el nivel es la **suma acumulada** de las respuestas de $`g`$: $`\sum_{j=0}^h\boldsymbol\Theta_j[1,k]`$. Su límite es el **efecto permanente**. Con Cholesky, el shock de desempleo deja un efecto permanente de 0,31 sobre el PIB (difícil de defender): eso motiva Blanchard–Quah.
**Bandas (bootstrap):** si la banda incluye 0 en todos los horizontes, la respuesta no es distinguible de "sin efecto". No sobreinterpretar picos dentro de la banda.

> **Cómo se hacen las bandas (Enders):** (1) estimar y guardar residuos; (2) remuestrear residuos **con reemplazo, de a pares** $`(\varepsilon_{1t},\varepsilon_{2t})`$ para mantener la correlación; (3) simular una serie, **reestimar** y calcular las IRF; (4) repetir miles de veces y quedarse con percentiles (ej. 2,5 % y 97,5 %). No exige normalidad.

---

# ✍️ 11. FEVD a mano

**Qué responde:** del error al pronosticar $`y_i`$ a horizonte $`h`$, ¿qué fracción viene de cada shock estructural?
**Por qué suma 100 %:** el error de pronóstico es suma de shocks futuros; los $`w`$ son **ortogonales y de varianza 1**, así que los cruzados $`\text{Cov}(w_i,w_k)`$ desaparecen y la varianza es suma de cuadrados no negativos.

### Receta (3 pasos)
1. Error de pronóstico de $`y_i`$ = combinación de shocks; los coeficientes son la **fila $`i`$** de $`\boldsymbol\Theta_0,\dots,\boldsymbol\Theta_h`$.
2. Aporte de cada shock = **suma de sus coeficientes al cuadrado** a lo largo de los horizontes $`0..h`$.
3. Porcentaje = aporte / total.

**$`h=0`$, desempleo, Cholesky $`(g,u)`$:** fila 2 de $`\boldsymbol\Theta_0`$ = $`(-0{,}1596;\;0{,}2248)`$:
```math
0{,}1596^2=0{,}0255\;(\text{producto}),\;\;0{,}2248^2=0{,}0505\;(\text{desempleo}),\;\;\text{total}=0{,}0760=\Sigma_{22}\checkmark
```
→ **33,5 % producto**, 66,5 % desempleo. *(Control: el total siempre debe dar $`\Sigma_{ii}`$ en $`h=0`$.)*

**$`h=1`$:** suma también la fila 2 de $`\boldsymbol\Theta_1=(-0{,}317;\;0{,}218)`$:
```math
\text{producto}=0{,}0255+0{,}1005=0{,}1260,\;\;\text{desempleo}=0{,}0505+0{,}0475=0{,}0981,\;\;\text{total}=0{,}2241\;\Rightarrow\;56{,}2\%\,/\,43{,}8\%
```

| $`h`$ | FEVD de $`g`$ (prod / desemp) | FEVD de $`u`$ (prod / desemp) |
|---|---|---|
| 0 | 100 / 0 | 33,5 / 66,5 |
| 1 | 100 / 0 | 56,2 / 43,8 |
| 4 | 99,9 / 0,1 | 69,6 / 30,4 |
| 20 | 99,7 / 0,3 | 74,3 / 25,7 |

**Lectura honesta:** $`g`$ se explica ≈100 % por el shock de producto **por construcción** (va primero y el orden le asigna toda su varianza), no porque los datos lo digan. Lo informativo es $`u`$: a largo plazo el 74 % de su varianza se atribuye al shock de producto.

**Interpretaciones (Enders):** si los shocks de $`z`$ no explican nada de la varianza de $`y`$ a ningún horizonte, **$`y`$ es exógena**; si explican todo, $`y`$ es totalmente endógena. Lo típico: una variable explica casi toda su varianza a corto plazo y menos a largo. La FEVD también depende del orden de Cholesky (se hacen con distintos órdenes cuando la correlación de residuos es alta).

---

# ✍️ 12. Esquema 2 · Blanchard–Quah a mano

**Supuesto:** el shock de **demanda** no deja efecto **permanente** sobre el **nivel** del PIB (neutralidad de largo plazo); solo el de **oferta** lo hace. Shock 1 = demanda, shock 2 = oferta (aquí los shocks se **definen por su efecto**, no se asocian a las ecuaciones).
**Ecuación que faltaba:** $`\sum_{h=0}^\infty(\text{respuesta de }g\text{ al shock de demanda})=0`$. Requisito (Enders): al menos una variable debe ser I(1) y ambas deben entrar en forma estacionaria (el PIB en diferencias). Cholesky pone el cero **hoy**; BQ lo pone en el **infinito** (el shock de demanda sí puede mover $`g`$ hoy).

### Paso 0: $`\boldsymbol\Psi(1)=(\mathbf I-\mathbf A_1)^{-1}`$
```math
\mathbf I-\mathbf A_1=\begin{pmatrix}0{,}69&-0{,}04\\0{,}21&0{,}03\end{pmatrix},\;\det=(0{,}69)(0{,}03)-(-0{,}04)(0{,}21)=0{,}0291
```
```math
\boldsymbol\Psi(1)=\frac1{0{,}0291}\begin{pmatrix}0{,}03&0{,}04\\-0{,}21&0{,}69\end{pmatrix}=\begin{pmatrix}1{,}0309&1{,}3746\\-7{,}2165&23{,}7113\end{pmatrix}
```
Solo importa la **fila 1** $`\mathbf r=(1{,}0309;\,1{,}3746)`$ (acumula $`g`$ = nivel del PIB). La entrada $`(2,2)=23{,}7`$ es enorme porque $`a_{22}\approx1`$ (desempleo casi con raíz unitaria).

### Paso 1a: covarianza de largo plazo
```math
\Omega_{11}=\mathbf r\boldsymbol\Sigma\mathbf r'=(1{,}0309)^2(0{,}594)+2(1{,}0309)(1{,}3746)(-0{,}123)+(1{,}3746)^2(0{,}076)=0{,}4263
```
```math
\boldsymbol\Omega=\boldsymbol\Psi(1)\boldsymbol\Sigma\boldsymbol\Psi(1)'=\begin{pmatrix}0{,}4263&-3{,}7284\\-3{,}7284&115{,}7571\end{pmatrix}
```

### Paso 1b: resolver $`\mathbf C\mathbf C'=\boldsymbol\Omega`$ con el cero en $`(1,1)`$
```math
\mathbf C=\begin{pmatrix}0&c_{12}\\c_{21}&c_{22}\end{pmatrix},\;\;\mathbf C\mathbf C'=\begin{pmatrix}c_{12}^2&c_{12}c_{22}\\c_{12}c_{22}&c_{21}^2+c_{22}^2\end{pmatrix}
```
```math
c_{12}=\sqrt{0{,}4263}=0{,}6529,\quad c_{22}=\frac{-3{,}7284}{0{,}6529}=-5{,}7104,\quad c_{21}=\pm\sqrt{115{,}7571-32{,}6087}=\pm9{,}1186
```
$`c_{12}=0{,}653`$ es el **efecto permanente del shock de oferta sobre el nivel del PIB**. El signo de $`c_{21}`$ es una **convención** (se elige "shock de demanda positivo = $`g`$ sube").

### Paso 1c: despejar $`\mathbf B`$ (sin invertir nada)
Como $`\mathbf C=\boldsymbol\Psi(1)\mathbf B`$ y $`\boldsymbol\Psi(1)^{-1}=\mathbf I-\mathbf A_1`$:
```math
\mathbf B=(\mathbf I-\mathbf A_1)\mathbf C=\begin{pmatrix}0{,}69&-0{,}04\\0{,}21&0{,}03\end{pmatrix}\begin{pmatrix}0&0{,}6529\\-9{,}1186&-5{,}7104\end{pmatrix}=\begin{pmatrix}0{,}365&0{,}679\\-0{,}274&-0{,}034\end{pmatrix}
```
Lectura: demanda de +1 desvío → $`g`$ +0,36, $`u`$ −0,27 (Okun). Oferta → $`g`$ +0,68, $`u`$ casi no se mueve hoy (−0,03). **Estos signos no se pidieron: salen del supuesto y de los datos.**

### Paso 2: verificar
(i) $`\mathbf B\mathbf B'=\begin{pmatrix}0{,}594&-0{,}123\\-0{,}123&0{,}076\end{pmatrix}`$ ✓.
(ii) Efecto de largo plazo $`=\mathbf r\mathbf B`$: demanda $`1{,}0309(0{,}365)+1{,}3746(-0{,}274)\approx0`$ ✓; oferta $`1{,}0309(0{,}679)+1{,}3746(-0{,}034)=0{,}653`$ ✓.
> Un shock de oferta de +1 desvío eleva el nivel del PIB 0,65 % **para siempre**; uno de demanda no deja huella de largo plazo. La verificación es **aritmética**: el supuesto se impuso, no se contrastó con los datos.

### Paso 3: shocks de 2008T4
$`\mathbf B^{-1}=\frac1{\det\mathbf B}\begin{pmatrix}b_{22}&-b_{12}\\-b_{21}&b_{11}\end{pmatrix}`$, $`\det\mathbf B=(0{,}365)(-0{,}034)-(0{,}679)(-0{,}274)=0{,}1736`$:
```math
\mathbf B^{-1}=\begin{pmatrix}-0{,}196&-3{,}910\\1{,}578&2{,}102\end{pmatrix},\quad\mathbf w=\mathbf B^{-1}\begin{pmatrix}-2{,}571\\0{,}599\end{pmatrix}=\begin{pmatrix}-1{,}84\\-2{,}80\end{pmatrix}
```
→ shock de **demanda −1,8** y de **oferta −2,8** (con Cholesky era un shock de producto de −3,3). BQ lee como oferta toda caída del producto que el VAR proyecta como persistente: consecuencia directa de haber impuesto que la demanda es transitoria.

### Paso 4: IRF y Paso 5: FEVD
$`\boldsymbol\Theta_1=\mathbf A_1\mathbf B=\begin{pmatrix}0{,}102&0{,}209\\-0{,}342&-0{,}176\end{pmatrix}`$. Entrada: $`(-0{,}21)(0{,}365)+0{,}97(-0{,}274)=-0{,}342`$.
Nivel del PIB ante demanda: sube hasta ≈0,48 y vuelve hacia 0 (lento: a 10 años queda 0,09). Ante oferta: meseta en 0,65.
**FEVD $`h=0`$ de $`g`$:** $`0{,}365^2=0{,}133`$ (demanda), $`0{,}679^2=0{,}461`$ (oferta), total 0,594 → **22,4 % / 77,6 %**.

| $`h`$ | FEVD de $`g`$ (dem / of) | FEVD de $`u`$ (dem / of) |
|---|---|---|
| 0 | 22,4 / 77,6 | 98,5 / 1,5 |
| 4 | 22,1 / 77,9 | 76,0 / 24,0 |
| 40 | 22,6 / 77,4 | 72,1 / 27,9 |

### ⚠️ Lectura crítica (Faust–Leeper, 1997)
Todo descansa en $`\boldsymbol\Psi(1)=(\mathbf I-\mathbf A_1)^{-1}`$, **muy sensible** cuando una raíz está cerca de 1 (acá $`a_{22}=0{,}97`$).

| Variante | Impacto de demanda en $`g`$ | % de var. de $`g`$ (demanda) |
|---|---|---|
| Este caso | 0,36 | 23 % |
| Sin redondear | 0,40 | 27 % |
| $`a_{22}=0{,}95`$ | 0,21 | **7 %** |
| $`a_{22}=0{,}99`$ | 0,76 | **98 %** |
| $`a_{12}=0`$ | 0,00 | 0 % |
| Bootstrap 90 % | [0,08; 0,73] | [1 %; 93 %] |

> Cambios mínimos de un coeficiente llevan la participación de la demanda de 7 % a 98 %. No es un error de cálculo: es una **advertencia**. Reportar siempre intervalos y contrastar con otros supuestos.

**Defensa del supuesto** (para el examen): un neokeynesiano lo puede aceptar porque la demanda importa por rigideces nominales **transitorias**; en el largo plazo el producto lo determina la oferta. La crítica de fondo es la **histéresis** (una recesión profunda puede dejar daño permanente, y entonces el cero está mal).

---

# ✍️ 13. Esquema 3 · Restricciones de signo a mano (Uhlig)

**Supuesto:** solo direcciones, en $`h=0`$ y $`h=1`$:

| | $`g`$ | $`u`$ | Justificación |
|---|---|---|---|
| Shock 1 (demanda) | ≥ 0 | ≤ 0 | Okun: se mueven en sentidos opuestos |
| Shock 2 (oferta) | ≥ 0 | ≥ 0 | La mejora tecnológica sube el producto sin bajar el desempleo al inicio (Galí, 1999) |

**Convención:** cada columna se normaliza para que el shock **suba $`g`$ hoy** (multiplicar una columna por −1 es el mismo shock leído al revés).

### Algoritmo (5 pasos por cada ángulo $`\theta`$)
1. $`\mathbf B(\theta)=\mathbf P\mathbf Q(\theta)`$ (cada $`\theta`$ es una factorización válida de $`\boldsymbol\Sigma`$).
2. Normalizar signos de columnas (que $`g`$ suba hoy).
3. Calcular $`\boldsymbol\Theta_0=\mathbf B`$ y $`\boldsymbol\Theta_1=\mathbf A_1\mathbf B`$.
4. Verificar signos en $`h=0`$ y $`h=1`$.
5. **Conservar** el $`\theta`$ si todos se cumplen; **descartarlo** si falla alguno.

Se recorre $`\theta\in[-90^\circ,90^\circ)`$ de a 0,1° (1800 ángulos). Basta ese rango porque rotar 180° da $`-\mathbf Q`$, que solo invierte signos.

### Ejemplo a mano: $`\theta=-30^\circ`$ ($`\cos=0{,}866`$, $`\sin=-0{,}5`$)
```math
\text{col.1}=\begin{pmatrix}0{,}7707(0{,}866)\\-0{,}1596(0{,}866)+0{,}2248(-0{,}5)\end{pmatrix}=\begin{pmatrix}0{,}667\\-0{,}251\end{pmatrix},\quad\text{col.2}=\begin{pmatrix}-0{,}7707(-0{,}5)\\-(-0{,}1596)(-0{,}5)+0{,}2248(0{,}866)\end{pmatrix}=\begin{pmatrix}0{,}385\\0{,}115\end{pmatrix}
```
Demanda: $`g=0{,}67\ge0`$, $`u=-0{,}25\le0`$ ✓. Oferta: $`g=0{,}39\ge0`$, $`u=0{,}11\ge0`$ ✓ (y en $`h=1`$ también) → **se conserva**.

| $`\theta`$ | Demanda $`h=0`$ $`(g;u)`$ | Oferta $`h=0`$ | ¿Cumple todo? |
|---|---|---|---|
| −60° | (0,39; −0,27) | (0,67; **−0,03**) | no |
| −40° | (0,59; −0,27) | (0,50; 0,07), pero en $`h=1`$: $`u=-0{,}04`$ | no (por muy poco) |
| −30° | (0,67; −0,25) | (0,39; 0,11) | **sí** |
| −15° | (0,74; −0,21) | (0,20; 0,18) | **sí** |
| 0° | (0,77; −0,16) | (0,00; 0,22) | **sí** (es Cholesky) |
| 30° | (0,67; −0,03) | (0,39; **−0,27**) | no |
| 60° | (0,39; **+0,11**) | (0,67; −0,25) | no |

**Conjunto admisible:** $`\theta\in[-34{,}5^\circ,\,0{,}0^\circ]`$ (un arco de 34,5° sobre 180°). No hay *una* $`\mathbf B`$ sino todas las del arco.

| | $`\theta=-34{,}5^\circ`$ | $`\theta=-17{,}2^\circ`$ (mediana) | $`\theta=0^\circ`$ (Cholesky) |
|---|---|---|---|
| $`\mathbf B`$ | $`\begin{pmatrix}0{,}635&0{,}437\\-0{,}259&0{,}095\end{pmatrix}`$ | $`\begin{pmatrix}0{,}736&0{,}229\\-0{,}219&0{,}167\end{pmatrix}`$ | $`\begin{pmatrix}0{,}771&0{,}000\\-0{,}160&0{,}225\end{pmatrix}`$ |

**Robusto:** la demanda mueve $`g`$ entre 0,64 y 0,77 y baja $`u`$ entre 0,16 y 0,26. **No robusto:** el shock de oferta ($`u`$ incluye el cero, el nivel del PIB varía entre 0 y 0,6).
**FEVD (participación de la demanda):** $`g`$: 68–100 % (mediana 91); $`u`$: 34–88 % en $`h=0`$, 74–99 % en $`h=20`$.
**Sensibilidad:** exigir signos hasta $`h=2`$ acorta el arco a [−30,4°; 0°]; hasta $`h=3`$, [−19,2°; 0°]; hasta $`h=4`$ **queda vacío**.
**Ojo con la banda:** la **mediana no es un modelo**, mezcla respuestas de $`\mathbf B`$ distintas; y la banda ignora la incertidumbre de estimar $`\mathbf A_1`$ y $`\boldsymbol\Sigma`$ (en la práctica se sortean también ellos, y la banda es más ancha).

---

# 🔍 14. Comparación de los tres esquemas (mismo VAR, misma $`\boldsymbol\Sigma`$)

| Esquema | $`\mathbf B`$ (filas $`g,u`$) | Columnas | Qué impone |
|---|---|---|---|
| Cholesky $`(g,u)`$ | $`\begin{pmatrix}0{,}771&0\\-0{,}160&0{,}225\end{pmatrix}`$ | producto, desempleo | cero en el impacto (arriba a la derecha) |
| Cholesky $`(u,g)`$ | $`\begin{pmatrix}0{,}628&-0{,}446\\0&0{,}276\end{pmatrix}`$ | producto, desempleo | cero en el impacto (abajo a la izquierda) |
| Blanchard–Quah | $`\begin{pmatrix}0{,}365&0{,}679\\-0{,}274&-0{,}034\end{pmatrix}`$ | demanda, oferta | demanda sin efecto permanente en el PIB |
| Signos (mediana) | $`\begin{pmatrix}0{,}736&0{,}229\\-0{,}219&0{,}167\end{pmatrix}`$ | demanda, oferta | signos en $`h=0,1`$ |

> **Todas satisfacen $`\mathbf B\mathbf B'=\boldsymbol\Sigma`$: los datos no pueden elegir.** Ejemplo: la respuesta contemporánea de $`u`$ a un shock que sube el producto vale −0,16 (Cholesky), −0,27 (BQ) o entre −0,16 y −0,26 (signos).

| | Cholesky | Blanchard–Quah | Signos |
|---|---|---|---|
| Supuesto | cero en el impacto (orden) | cero en el largo plazo | direcciones en $`h=0,1`$ |
| Útil cuando | hay un orden temporal creíble (finanzas, política) | hay teoría de largo plazo (oferta/demanda) | solo hay teoría cualitativa |
| Resultado | una $`\mathbf B`$ | una $`\mathbf B`$ | un arco de $`\mathbf B`$ |
| Riesgo | el orden decide | depende de $`\boldsymbol\Psi(1)`$ (frágil con raíz casi unitaria) | ancho de la banda; sensible a signos |

**Shocks de 2008T4 (en desvíos):**

| | shock 1 (dem./prod.) | shock 2 (of./desemp.) |
|---|---|---|
| Cholesky $`(g,u)`$ | −3,3 | 0,3 |
| Cholesky $`(u,g)`$ | −2,5 | 2,2 |
| Blanchard–Quah | −1,8 | −2,8 |
| Signos (mediano) | −3,3 | −0,7 |

**Atribución del crecimiento al shock "tipo demanda":** Cholesky y signos 68–100 %; BQ solo **22 %**.

### ✅ Robusto vs ❌ frágil
- ✅ Ante un shock "tipo demanda", el desempleo **cae con rezago, toca fondo a los 2–4 trimestres y revierte lento** (Okun). Que 2008T4 fue un shock **enorme**.
- ❌ El efecto permanente sobre el PIB, el reparto oferta/demanda de una crisis y el reparto de la varianza.
- **Buena práctica:** reportar esquemas alternativos, mostrar banda/intervalo y decir explícitamente qué se está suponiendo.

**Descomposición histórica:** $`\mathbf y_t-\boldsymbol\mu=\sum_{j\ge0}\boldsymbol\Theta_j\mathbf w_{t-j}`$. Con los shocks recuperados de toda la muestra ($`\mathbf w_t=\mathbf B^{-1}\boldsymbol\varepsilon_t`$) se reparte cada dato entre shocks; la suma devuelve exactamente el dato. En 2010T1 el desempleo (3,87 sobre su media) se explica sobre todo por el shock "tipo demanda" en los tres esquemas; cuánto, depende del supuesto.

---

# 🔮 15. Pronóstico con VAR

```math
\hat{\mathbf y}_{t+1}=\hat{\mathbf c}+\hat{\mathbf A}_1\mathbf y_t+\dots+\hat{\mathbf A}_p\mathbf y_{t-p+1},\qquad \hat{\mathbf y}_{t+2}=\hat{\mathbf c}+\hat{\mathbf A}_1\hat{\mathbf y}_{t+1}+\dots
```

- Se **itera** hacia adelante con esperanza condicional (shocks futuros de media cero). El pronóstico es **coherente**: el de la inflación usa el de la tasa y viceversa.
- **Varianza del error a $`h`$ pasos:** $`\sum_{j=0}^{h-1}\boldsymbol\Psi_j\boldsymbol\Sigma\boldsymbol\Psi_j'`$. A mano: $`h=1`$ → $`\boldsymbol\Sigma`$; $`h=2`$ → $`\boldsymbol\Sigma+\mathbf A_1\boldsymbol\Sigma\mathbf A_1'`$. Crece con $`h`$ y, en un VAR estable, **converge a $`\boldsymbol\Gamma(0)`$**: las bandas se abren y se estabilizan; lejos, el modelo solo dice "la media de largo plazo $`\boldsymbol\mu`$".
- Un VAR irrestricto está sobreparametrizado y puede pronosticar mal; alternativas: **near-VAR con SUR** (si se sacan regresores solo de algunas ecuaciones) y **VAR bayesiano** (priors de Litterman).
- Prueba honesta de capacidad predictiva: comparar contra datos **fuera de muestra**.

---

# ⚠️ 16. Advertencias finales

- **No estacionariedad:** con raíz unitaria, un VAR en niveles puede dar relaciones espurias. Hay que diferenciar… **salvo cointegración** (Unidad 7: VECM = VAR en diferencias + término de corrección de error). *(Sims y coautores recomendaban no diferenciar porque se pierde información de comovimiento; la visión mayoritaria es que las variables deben imitar el proceso generador de datos, sobre todo si se estima un modelo estructural.)*
- **Identificación:** ninguna IRF "estructural" es más creíble que las restricciones que la generan.
- **Dimensionalidad:** pocos grados de libertad con muchas variables; sistema chico y bien motivado.
- **Interpretación de coeficientes:** $`\mathbf A_j`$ describe correlaciones dinámicas, **no** efectos causales limpios.
- **Incertidumbre:** todas las IRF/FEVD se estiman con error; mostrar bandas.

---

# 🧰 17. Chuleta final

### Receta "a mano" en orden
1. $`\operatorname{tr}`$ y $`\det`$ de $`\mathbf A_1`$ → autovalores → ¿estable?
2. $`\boldsymbol\mu=(\mathbf I-\mathbf A_1)^{-1}\mathbf c`$ (inversa 2×2).
3. $`\rho=\Sigma_{12}/\sqrt{\Sigma_{11}\Sigma_{22}}`$ → $`\mathbf P=\begin{pmatrix}\sigma_1&0\\\rho\sigma_2&\sigma_2\sqrt{1-\rho^2}\end{pmatrix}`$ → chequear $`\mathbf P\mathbf P'=\boldsymbol\Sigma`$.
4. $`\boldsymbol\Theta_0=\mathbf B`$; $`\boldsymbol\Theta_h=\mathbf A_1\boldsymbol\Theta_{h-1}`$ (fila × columna).
5. FEVD: cuadrados de la fila $`i`$ de $`\boldsymbol\Theta_0..\boldsymbol\Theta_h`$ / total. **Chequeo:** en $`h=0`$ el total es $`\Sigma_{ii}`$.
6. Shocks de un trimestre: $`\mathbf w=\mathbf B^{-1}\boldsymbol\varepsilon`$ (triangular → sustitución; $`2\times2`$ → fórmula de inversa). **Chequeo:** $`\mathbf B\mathbf w=\boldsymbol\varepsilon`$.
7. BQ: $`\boldsymbol\Psi(1)\to\boldsymbol\Omega\to\mathbf C`$ (cascada con cero en (1,1)) $`\to\mathbf B=(\mathbf I-\mathbf A_1)\mathbf C`$. **Chequeos:** $`\mathbf B\mathbf B'=\boldsymbol\Sigma`$ y fila 1 de $`\boldsymbol\Psi(1)\mathbf B`$ con 0 en la columna de demanda.
8. Signos: $`\mathbf P\mathbf Q(\theta)`$, normalizar, $`\boldsymbol\Theta_0,\boldsymbol\Theta_1`$, revisar signos.

### Errores típicos
- ❌ Confundir **variables** con **shocks** (filas vs columnas de $`\mathbf B`$ y $`\boldsymbol\Theta_h`$).
- ❌ Confundir $`\mathbf B_0`$ con $`\mathbf B=\mathbf B_0^{-1}`$.
- ❌ Creer que $`\boldsymbol\Psi_j`$ ya son IRF *estructurales*: son respuestas a **residuos**; falta multiplicar por $`\mathbf B`$.
- ❌ Decir que Cholesky "descubre" quién causa a quién: es un **supuesto** (el orden).
- ❌ Leer Granger como causalidad económica: es **precedencia predictiva**.
- ❌ Olvidar que **AIC/BIC no son tests** (no dan p-valor) y que el LR de rezagos es **de sistema**, no ecuación por ecuación.
- ❌ En BQ, creer que "demanda sin efecto permanente" es un resultado: es la **restricción** impuesta.
- ❌ Multiplicar matrices en el orden equivocado ($`\boldsymbol\Theta_h=\mathbf A_1\boldsymbol\Theta_{h-1}`$, **no** $`\boldsymbol\Theta_{h-1}\mathbf A_1`$).

### Preguntas de autoevaluación
1. ¿Por qué $`\boldsymbol\Sigma`$ tiene 3 números y $`\mathbf B`$ 4 en $`K=2`$? ¿Qué falta?
2. ¿Qué dice la columna 2 de $`\mathbf B`$? ¿Y la fila 1?
3. ¿Por qué $`(\mathbf B\mathbf Q)(\mathbf B\mathbf Q)'=\boldsymbol\Sigma`$?
4. ¿Qué diferencia hay entre el cero de Cholesky y el cero de BQ?
5. ¿Por qué el crecimiento se explica ≈100 % por el shock 1 en Cholesky? ¿Es un hallazgo?
6. ¿Qué mide Granger y qué no mide? ¿Cuándo es espurio?
7. ¿Cuándo AIC y BIC discrepan y cuál conviene?
8. ¿Por qué BQ es frágil con $`a_{22}\approx0{,}97`$?
9. ¿Por qué la mediana de la banda de signos "no es un modelo"?

### Verificación rápida en Python
```python
import numpy as np
A1 = np.array([[0.31, 0.04], [-0.21, 0.97]])
S  = np.array([[0.594, -0.123], [-0.123, 0.076]])

np.linalg.eigvals(A1)                      # estabilidad
P = np.linalg.cholesky(S)                  # Cholesky (g,u); P @ P.T == S
Theta1 = A1 @ P                            # IRF h=1

Psi1  = np.linalg.inv(np.eye(2) - A1)      # Psi(1)
Omega = Psi1 @ S @ Psi1.T                  # covarianza de largo plazo
C = np.linalg.cholesky(Omega)[:, ::-1]     # cero en (1,1)
B = (np.eye(2) - A1) @ C
if B[0, 0] < 0: B[:, 0] *= -1              # convención: demanda sube g
# B @ B.T == S ;  (Psi1 @ B)[0, 0] ≈ 0

eps = np.array([-2.571, 0.599])            # residuos 2008T4
np.linalg.inv(B) @ eps                     # shocks BQ ≈ (-1.84, -2.80)
```
