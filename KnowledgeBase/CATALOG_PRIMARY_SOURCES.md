# Catálogo de Fuentes Primarias Verificadas — TATTO-03

**Proyecto:** `03_circuito_segundo_orden_rlc`  
**Estándar:** Tatto Multi-Agente 2026 / Agnosticismo Paramétrico  
**Alcance:** Circuitos RLC de segundo orden (serie y dual paralelo), ecuación diferencial canónica, lugar geométrico en el plano $s$, respuesta temporal y frecuencial, disipación energética de Lyapunov y estándares vectoriales CTAN/IEEE.

---

## 1. Teoría de Circuitos Eléctricos y Dinámica de Segundo Orden

| Clave Bib | Autor(es) y Obra | Edición / Año / ISBN | Secciones Clave Verificadas | Aporte Directo al Dossier |
| :--- | :--- | :--- | :--- | :--- |
| `alexander2021` | C. K. Alexander y M. N. O. Sadiku, *Fundamentals of Electric Circuits* | 7th ed., McGraw-Hill, 2021. ISBN: 978-1260226409 | Cap. 8 (Second-Order Circuits): §§8.2–8.6, 8.8 (dualidad) | Derivación de la EDO por LVK/LCK, frecuencia de neper $\alpha_{\mathrm{s}} = R/(2L)$ y $\alpha_{\mathrm{p}} = 1/(2RC)$, frecuencia resonante $\omega_0 = 1/\sqrt{LC}$, respuestas natural y al escalón para los tres regímenes, principio de dualidad. |
| `nilsson2019` | J. W. Nilsson y S. A. Riedel, *Electric Circuits* | 11th ed., Pearson, 2019. ISBN: 978-0134746968 | Cap. 8 (Natural and Step Responses of RLC Circuits): §§8.1–8.5 | Condiciones iniciales $i_L(0^+)$ y $v_C(0^+)$, solución homogénea y particular de las formas paralelo y serie, sensibilidad ante los coeficientes de amortiguamiento y conmutación secuencial. |
| `dorf2019` | R. C. Dorf y J. A. Svoboda, *Introduction to Electric Circuits* | 9th ed., Wiley, 2019. ISBN: 978-1118477502 | Cap. 9 (Complete Response of Circuits with Two Energy Storage Elements); Cap. 13 (Frequency Response) | Formulación en variables de estado $(i_L, v_C)$, factor de calidad $Q$, ancho de banda $\beta = \omega_0/Q = 2\alpha$ y selectividad resonante. |
| `desoer1969` | C. A. Desoer y E. S. Kuh, *Basic Circuit Theory* | McGraw-Hill, 1969. ISBN: 978-0070165755 | Cap. 4–5 (First- and Second-Order Linear Time-Invariant Circuits); Cap. 12 (Natural Frequencies and Passivity) | Pasividad estricta, conservación/disipación de energía almacenada $\mathcal{E}(t) = \frac{1}{2}Li_L^2 + \frac{1}{2}Cv_C^2$, unicidad de la solución y dualidad topológica planar. |

---

## 2. Teoría de Control Clásico y Respuesta Canónica de Segundo Orden

| Clave Bib | Autor(es) y Obra | Edición / Año / ISBN | Secciones Clave Verificadas | Aporte Directo al Dossier |
| :--- | :--- | :--- | :--- | :--- |
| `ogata2010` | K. Ogata, *Modern Control Engineering* | 5th ed., Pearson / Prentice Hall, 2010. ISBN: 978-0136156734 | Cap. 5 (Transient and Steady-State Response Analyses): §5.3; Cap. 7 (Frequency-Response Analysis): §7.2 | Forma canónica $\ddot{x}+2\zeta\omega_n\dot{x}+\omega_n^2 x = \omega_n^2 u(t)$, geometría polar ($\sigma=\zeta\omega_n$, $\omega_d=\omega_n\sqrt{1-\zeta^2}$, $\cos\beta=\zeta$), fórmulas exactas de $t_r$, $t_p$, $M_p$, $t_s$ (2% y 5%), pico resonante $M_r$ y frecuencia $\omega_r$. |
| `nise2019` | N. S. Nise, *Control Systems Engineering* | 8th ed., Wiley, 2019. ISBN: 978-1119474227 | Cap. 4 (Time Response): §§4.5–4.7; Cap. 10 (Frequency Response Techniques) | Relación entre ubicación de polos en el plano $s$ y envolvente exponencial $\pm e^{-\zeta\omega_n t}/\sqrt{1-\zeta^2}$; relación exacta entre $\zeta$, $M_p$ y ancho de banda de $-3\,\mathrm{dB}$. |
| `khalil2002` | H. K. Khalil, *Nonlinear Systems* | 3rd ed., Prentice Hall, 2002. ISBN: 978-0130673893 | Cap. 4 (Lyapunov Stability): §4.1–4.2 (Teorema de Lyapunov y Principio de Invarianza de LaSalle) | Demostración formal de estabilidad asintótica global mediante la función de energía $V(x) = \mathcal{E}_L + \mathcal{E}_C$ con $\dot{V} = -P_R \le 0$ y ausencia de trayectorias invariantes no triviales en $\{\dot{V}=0\}$. |

---

## 3. Estándares Gráficos, Simulación y Empaquetado Documental

| Clave Bib | Autor(es) y Obra | Referencia / Versión | Aporte Directo al Dossier |
| :--- | :--- | :--- | :--- |
| `ieee315` | IEEE / ANSI, *Graphic Symbols for Electrical and Electronics Diagrams* | IEEE Std 315-1975 (R1993) | Simbología normalizada americana para resistores, inductores, capacitores y fuentes independientes en esquemáticos serie y paralelo. |
| `circuitikz2025` | M. Redaelli, R. Gómez y colaboradores, *CircuiTikZ Manual* | CTAN `circuitikz`, v1.8.5 (2025) | Primitivas vectoriales exactas para bipolos RLC (`R`, `L`, `C`), fuentes (`sV`, `isource`) y referencias de tierra (`ground`) bajo LuaLaTeX. |
| `pgf2023` | T. Tantau et al., *The TikZ and PGF Packages Manual* | CTAN `pgf`, v3.1.10+ (2023) | Arquitectura de capas PGF (`chassis`, `background`, `main`, `foreground`), ruteo ortogonal Manhattan y geometría exacta del plano $s$. |
| `pgfplots2023` | C. Feuersänger, *PGFPlots Package Manual* | CTAN `pgfplots`, v1.18.1+ (2023) | Curvas vectoriales normalizadas de respuesta temporal al escalón y magnitud de Bode ($\omega/\omega_n$) dentro del diagrama maestro standalone. |
| `ngspice2024` | P. Nenzi y H. Vogt, *NGSPICE User's Manual* | v42+ (compatibilidad SPICE3f5) | Sintaxis portable `.param`, `.subckt`, `.tran`, `.ac dec` y directivas de barrido para el gemelo digital `rlc_second_order_parametric.cir`. |
| `iso32000` | ISO 32000-1, *Document management — Portable document format — Part 1: PDF 1.7* | CTAN `embedfile` | Incrustación física de netlist SPICE, scripts Python/MATLAB y archivos JSON de resultados dentro de `main.pdf`. |

---

## 4. Criterio de Verificación y Trazabilidad
- Todas las ecuaciones simbólicas del dossier se derivan desde primeros principios (LVK, LCK y relaciones constitutivas lineales) sin fijar valores numéricos arbitrarios en el modelo canónico.
- La validación numérica cruza de forma independiente tres circuitos físicos distintos (microsegundos RF, milisegundos audio y dual paralelo de potencia/control) en Python (`scipy.integrate.solve_ivp`, `DOP853`) y MATLAB R2026b núcleo (`ode45`).
- Nota sobre SPICE: el entorno local no incluye el binario `ngspice`; por tanto, el netlist `simulations/spice/rlc_second_order_parametric.cir` se entrega validado sintácticamente y embebido en `main.pdf` como gemelo digital portable SPICE3f5/NGSPICE, mientras Python y MATLAB ejecutan la validación numérica cruzada completa.
