# Nota Técnica 01: Síntesis Analítica de Circuitos RLC de Segundo Orden

**Proyecto:** `TATTO-03` (`03_circuito_segundo_orden_rlc`)  
**Referencias base:** Alexander & Sadiku (2021), Nilsson & Riedel (2019), Ogata (2010), Dorf & Svoboda (2019), Desoer & Kuh (1969), Khalil (2002).

---

## 1. Ecuación Diferencial Canónica Agnóstica

Todo sistema lineal invariante en el tiempo (LTI) de segundo orden sin ceros finitos obedece la ecuación diferencial normalizada:
$$
\frac{d^2 x(t)}{dt^2} + 2\zeta\omega_n \frac{dx(t)}{dt} + \omega_n^2 x(t) = \omega_n^2 u(t),
$$
donde:
- $\omega_n > 0$ es la **frecuencia natural no amortiguada** ($\mathrm{rad/s}$),
- $\zeta \ge 0$ es el **factor de amortiguamiento** adimensional (damping ratio),
- $\alpha = \zeta\omega_n$ es la **frecuencia de Neper** o coeficiente de atenuación ($\mathrm{Np/s}$ o $\mathrm{s^{-1}}$),
- $Q = \frac{1}{2\zeta}$ es el **factor de calidad** (selectividad energética en resonancia),
- $u(t)$ es la entrada adimensionalizada (escalón unitario $\mathbf{1}(t)$ en régimen transitorio o $\cos(\omega t)$ en régimen senoidal) y $x(t)$ es la salida normalizada.

Bajo la transformación de tiempo adimensional $\tau = \omega_n t$, los operadores diferenciales escalan como $\frac{d}{dt} = \omega_n \frac{d}{d\tau}$ y $\frac{d^2}{dt^2} = \omega_n^2 \frac{d^2}{d\tau^2}$, eliminando explícitamente $\omega_n$ y revelando la **universalidad paramétrica**:
$$
\frac{d^2 x(\tau)}{d\tau^2} + 2\zeta \frac{dx(\tau)}{d\tau} + x(\tau) = u(\tau).
$$
En consecuencia, cualesquiera circuitos físicos RLC (serie o paralelo) con escalas de tiempo arbitrariamente distintas ($R, L, C, \omega_n$) que compartan el mismo $\zeta$ producen exactamente la misma trayectoria normalizada $x(\tau)$.

---

## 2. Dualidad Exacta RLC Serie vs. RLC Paralelo

### 2.1 Circuito RLC Serie (Excitación por tensión $v_s(t)$)
Por la Ley de Voltajes de Kirchhoff (LVK):
$$
L \frac{di(t)}{dt} + R\,i(t) + v_C(t) = v_s(t), \qquad i(t) = C \frac{dv_C(t)}{dt}.
$$
Sustituyendo $i(t)$ y dividiendo por $LC$:
$$
\ddot{v}_C + \frac{R}{L}\dot{v}_C + \frac{1}{LC}v_C = \frac{1}{LC}v_s(t).
$$
Por identificación directa: $\omega_n = \frac{1}{\sqrt{LC}}$, $\alpha_{\mathrm{s}} = \frac{R}{2L}$, $\zeta_{\mathrm{s}} = \frac{R}{2}\sqrt{\frac{C}{L}}$, $Q_{\mathrm{s}} = \frac{\omega_n L}{R} = \frac{1}{R}\sqrt{\frac{L}{C}}$.

### 2.2 Circuito RLC Paralelo (Excitación por corriente $i_s(t)$)
Por la Ley de Corrientes de Kirchhoff (LCK):
$$
C \frac{dv(t)}{dt} + \frac{v(t)}{R} + i_L(t) = i_s(t), \qquad v(t) = L \frac{di_L(t)}{dt}.
$$
Sustituyendo $v(t)$ y dividiendo por $LC$:
$$
\ddot{i}_L + \frac{1}{RC}\dot{i}_L + \frac{1}{LC}i_L = \frac{1}{LC}i_s(t).
$$
Por identificación directa: $\omega_n = \frac{1}{\sqrt{LC}}$, $\alpha_{\mathrm{p}} = \frac{1}{2RC}$, $\zeta_{\mathrm{p}} = \frac{1}{2R}\sqrt{\frac{L}{C}}$, $Q_{\mathrm{p}} = \omega_n R C = R\sqrt{\frac{C}{L}}$.

### 2.3 Tabla de Correspondencia Dual

| Magnitud | RLC Serie | RLC Paralelo |
| :--- | :--- | :--- |
| Ley topológica | LVK (malla única) | LCK (nodo único) |
| Fuente independiente | $v_s(t)$ | $i_s(t)$ |
| Variable canónica $x(t)$ | $v_C(t)$ (tensión en capacitor) | $i_L(t)$ (corriente en inductor) |
| Variable derivada $\dot{x}(t)$ | $i(t)/C$ | $v(t)/L$ |
| Parámetro disipativo | $R$ (resistencia) | $G = 1/R$ (conductancia) |
| Frecuencia de Neper $\alpha$ | $\alpha_{\mathrm{s}} = R/(2L)$ | $\alpha_{\mathrm{p}} = 1/(2RC)$ |
| Amortiguamiento $\zeta$ | $(R/2)\sqrt{C/L} = R/(2Z_0)$ | $(1/(2R))\sqrt{L/C} = Z_0/(2R)$ |
| Factor de calidad $Q$ | $(1/R)\sqrt{L/C} = Z_0/R$ | $R\sqrt{C/L} = R/Z_0$ |
| Impedancia característica | $Z_0 = \sqrt{L/C}$ | $Z_0 = \sqrt{L/C}$ ($Y_0 = \sqrt{C/L}$) |
| Frecuencia natural $\omega_n$ | $1/\sqrt{LC}$ | $1/\sqrt{LC}$ |

Nótese la distinción crucial en el paralelo: $i_L(t)/I_s$ reproduce exactamente la respuesta al escalón canónica $H(s) = \omega_n^2/(s^2 + 2\zeta\omega_n s + \omega_n^2)$, mientras que $v(t) = L\,di_L/dt$ corresponde a la respuesta pasabanda proporcional a $sH(s)$.

---

## 3. Polinomio Característico y Geometría en el Plano Complejo $s$

La ecuación característica es:
$$
\Delta(s) = s^2 + 2\zeta\omega_n s + \omega_n^2 = 0 \implies s_{1,2} = -\zeta\omega_n \pm \omega_n\sqrt{\zeta^2 - 1} = -\alpha \pm \sqrt{\alpha^2 - \omega_n^2}.
$$
Se cumplen las identidades de Vieta: $s_1 + s_2 = -2\zeta\omega_n$ y $s_1 s_2 = \omega_n^2$.

### Clasificación de los Cuatro Regímenes
1. **No amortiguado ($\zeta = 0$, $R=0$ serie / $R\to\infty$ paralelo):** $s_{1,2} = \pm j\omega_n$ sobre el eje imaginario. Oscilación armónica sostenida (estabilidad marginal).
2. **Subamortiguado ($0 < \zeta < 1$):** $s_{1,2} = -\sigma \pm j\omega_d$, con $\sigma = \zeta\omega_n$ y frecuencia natural amortiguada $\omega_d = \omega_n\sqrt{1-\zeta^2}$. Los polos describen una semicircunferencia de radio $|s_{1,2}| = \omega_n$ en el semiplano izquierdo con ángulo polar $\theta = \arccos(\zeta)$ medido desde el eje real negativo.
3. **Críticamente amortiguado ($\zeta = 1$):** raíz real doble $s_1 = s_2 = -\omega_n$ en el eje real negativo (punto de ruptura). Transición más rápida sin sobreimpulso.
4. **Sobreamortiguado ($\zeta > 1$):** dos raíces reales negativas distintas $s_{1,2} = -\zeta\omega_n \pm \omega_n\sqrt{\zeta^2 - 1}$; una rama se aproxima a $0^-$ (polo dominante lento $\approx -\omega_n/(2\zeta)$) y la otra tiende a $-\infty$ (polo rápido $\approx -2\zeta\omega_n$).

---

## 4. Respuestas al Escalón Unitario en Forma Cerrada ($x(0)=\dot{x}(0)=0$)

Para $u(t) = \mathbf{1}(t)$ ($t \ge 0$), con $\tau = \omega_n t$:

1. **No amortiguado ($\zeta = 0$):**
   $$x(\tau) = 1 - \cos(\tau).$$
2. **Subamortiguado ($0 < \zeta < 1$):**
   $$x(\tau) = 1 - e^{-\zeta\tau}\left(\cos\!\left(\sqrt{1-\zeta^2}\,\tau\right) + \frac{\zeta}{\sqrt{1-\zeta^2}}\sin\!\left(\sqrt{1-\zeta^2}\,\tau\right)\right) = 1 - \frac{e^{-\zeta\tau}}{\sqrt{1-\zeta^2}}\sin\!\left(\sqrt{1-\zeta^2}\,\tau + \phi\right),$$
   donde $\phi = \arccos(\zeta) = \arctan\!\left(\frac{\sqrt{1-\zeta^2}}{\zeta}\right)$.
3. **Críticamente amortiguado ($\zeta = 1$):**
   $$x(\tau) = 1 - e^{-\tau}(1 + \tau).$$
4. **Sobreamortiguado ($\zeta > 1$):**
   Definiendo $\beta = \sqrt{\zeta^2 - 1}$ y las magnitudes polares normalizadas $p_{1,2} = \zeta \mp \beta$:
   $$x(\tau) = 1 - \frac{p_2 e^{-p_1\tau} - p_1 e^{-p_2\tau}}{2\beta}.$$

### Métricas Temporales Exactas ($0 < \zeta < 1$)
- **Tiempo de pico ($t_p$):** anulando $\dot{x}(t) = \frac{\omega_n}{\sqrt{1-\zeta^2}}e^{-\zeta\omega_n t}\sin(\omega_d t) = 0$ para el primer máximo:
  $$\omega_n t_p = \frac{\pi}{\sqrt{1-\zeta^2}} \implies t_p = \frac{\pi}{\omega_d}.$$
- **Sobreimpulso porcentual ($M_p$):** evaluando $x(t_p) - 1$:
  $$M_p = e^{-\pi\zeta/\sqrt{1-\zeta^2}} \qquad \left(\%OS = 100\,M_p\right).$$
- **Tiempo de establecimiento ($t_s$):** acotado por la envolvente $e^{-\zeta\omega_n t}/\sqrt{1-\zeta^2}$ o la aproximación clásica de Ogata:
  - Criterio del $2\%$: $\omega_n t_{s,2\%} \approx \frac{4}{\zeta}$ (exacto mediante envolvente: $\approx \frac{-\ln(0.02\sqrt{1-\zeta^2})}{\zeta}$).
  - Criterio del $5\%$: $\omega_n t_{s,5\%} \approx \frac{3}{\zeta}$.
- **Tiempo de subida ($t_r$, $0\%\to 100\%$):** $\omega_n t_{r,0-100} = \frac{\pi - \arccos(\zeta)}{\sqrt{1-\zeta^2}}$.

---

## 5. Respuesta en Frecuencia, Resonancia y Ancho de Banda

Evaluando la función de transferencia canónica $H(s) = \frac{\omega_n^2}{s^2 + 2\zeta\omega_n s + \omega_n^2}$ en $s = j\omega$ con frecuencia normalizada $r = \omega/\omega_n$:
$$
H(jr) = \frac{1}{(1 - r^2) + j(2\zeta r)},
\qquad
|H(jr)| = \frac{1}{\sqrt{(1 - r^2)^2 + (2\zeta r)^2}},
\qquad
\angle H(jr) = -\operatorname{atan2}(2\zeta r,\, 1 - r^2).
$$

- **Frecuencia y pico de resonancia ($0 < \zeta < 1/\sqrt{2} \approx 0.7071$):**
  Minimizando $g(r^2) = (1 - r^2)^2 + 4\zeta^2 r^2$: $\frac{dg}{d(r^2)} = -2(1-r^2) + 4\zeta^2 = 0 \implies r_r = \frac{\omega_r}{\omega_n} = \sqrt{1 - 2\zeta^2}$.
  Sustituyendo $r_r$ en $|H(jr)|$:
  $$M_r = \max_{r\ge 0} |H(jr)| = \frac{1}{2\zeta\sqrt{1 - \zeta^2}}.$$
  Para $\zeta \ge 1/\sqrt{2}$, $|H(jr)|$ es estrictamente decreciente y $M_r = 1$ en $r = 0$.
  En $r = 1$ ($\omega = \omega_n$), $|H(j1)| = \frac{1}{2\zeta} = Q$ y $\angle H(j1) = -90^\circ$.
- **Ancho de banda de $-3\,\mathrm{dB}$ ($\omega_{\mathrm{BW}}$):** resolviendo $|H(jr)| = 1/\sqrt{2} \iff (1 - r^2)^2 + 4\zeta^2 r^2 = 2$:
  $$r_{\mathrm{BW}} = \frac{\omega_{\mathrm{BW}}}{\omega_n} = \sqrt{(1 - 2\zeta^2) + \sqrt{4\zeta^4 - 4\zeta^2 + 2}}.$$

---

## 6. Energía Almacenada, Disipación y Estabilidad de Lyapunov

Para la respuesta homogénea ($v_s = 0$ en serie, $i_s = 0$ en paralelo), tomando el vector de estado físico $\mathbf{z} = [v_C,\, i_L]^\top$ y la energía electromagnética total como función candidata de Lyapunov:
$$
V(\mathbf{z}) = \mathcal{E}_C + \mathcal{E}_L = \frac{1}{2}C v_C^2 + \frac{1}{2}L i_L^2 > 0 \quad \forall\,\mathbf{z}\neq\mathbf{0}.
$$
Su derivada temporal a lo largo de las trayectorias del sistema es:
- **Serie:** $\dot{V} = C v_C \dot{v}_C + L i_L \dot{i}_L = v_C i_L + i_L(-R i_L - v_C) = -R i_L^2 = -P_R \le 0$.
- **Paralelo:** $\dot{V} = v_C(-v_C/R - i_L) + i_L v_C = -v_C^2/R = -P_R \le 0$.

Como $\dot{V}$ es semidefinida negativa, si $R>0$ (serie) o $R<\infty$ (paralelo), el conjunto $S = \{\mathbf{z} : \dot{V}(\mathbf{z}) = 0\}$ implica $i_L \equiv 0 \Rightarrow \dot{i}_L \equiv 0 \Rightarrow v_C \equiv 0$ (serie) o $v_C \equiv 0 \Rightarrow \dot{v}_C \equiv 0 \Rightarrow i_L \equiv 0$ (paralelo). Por el **Principio de Invarianza de LaSalle**, el único conjunto invariante en $S$ es el origen $\{\mathbf{0}\}$, demostrando estabilidad asintótica global.

Con excitación forzada ($u(t)\neq 0$), el balance integral de energía verifica exactamente la Primera Ley:
$$
\mathcal{E}_L(t) + \mathcal{E}_C(t) + \int_0^t P_R(t')\,dt' = \mathcal{E}_{\mathrm{in}}(t) = \int_0^t P_{\mathrm{fuente}}(t')\,dt'.
$$
