# GOAL.md — Proyecto 03: Circuito de Segundo Orden y Ecuación Diferencial de Segundo Orden (RLC)

> **Estado:** Dossier técnico completo, validado cruzadamente y listo para auditoría independiente (`TATTO-03`, `RUN-20261218-b09bb0d7`).

## 1. Meta Principal
Formalización paramétricamente agnóstica de la ecuación diferencial canónica de segundo orden en circuitos RLC (serie y paralelo dual), análisis de amortiguamiento y raíces en el plano $s$, respuesta temporal/frecuencial, estabilidad energética de Lyapunov y correlación 1:1 con gemelos digitales reproducibles.

La entrega final es un dossier técnico autocontenido en LuaLaTeX (`main.pdf`) con diagrama maestro vectorial standalone en `figures/tikz/`, plantillas *fine-line* de antebrazo 1:1 (`0 G / 0 g`, `300 dpi`) y cinco gemelos digitales en `simulations/` embebidos bajo ISO 32000-1 (`embedfile`).

## 2. Criterios de Éxito (Estándar Tatto 2026)
- **Métrica 1 (Base de Conocimiento):** `KnowledgeBase/CATALOG_PRIMARY_SOURCES.md` y `KnowledgeBase/01_second_order_rlc_theory.md` verificados. **[COMPLETADO]**
- **Métrica 2 (Precisión Visual):** Figuras en `figures/tikz/` y `figures/renders/` compiladas sin errores, sin colisiones, capas PGF aisladas y `0 G / 0 g` puro en plantillas de antebrazo y 7 ecuaciones individuales. **[COMPLETADO]**
- **Métrica 3 (Agnosticismo Paramétrico):** Colapso exacto de 3 circuitos físicos dispares (RF serie, audio serie, potencia/control paralelo dual) a $\zeta = 0.25$ (`max|Δx| = 7.101e-11` en Python, `8.024e-11` en MATLAB). **[COMPLETADO]**
- **Métrica 4 (Validación Computacional):** Python (`DOP853`) y MATLAB R2026b núcleo (`ode45`) coinciden con `max_abs_diff = 1.446e-10`; netlist portable SPICE3f5/NGSPICE embebido. **[COMPLETADO]**
- **Métrica 5 (Compilación Modular):** `main.tex` compila limpiamente en LuaLaTeX con 0 errores, 0 citas `?`, 5 archivos embebidos ISO 32000-1 y 0 archivos temporales residuales. **[COMPLETADO]**

## 3. Restricciones Específicas
- Todas las reglas globales de [../GOAL.md](../GOAL.md) y [../AGENTS.md](../AGENTS.md) aplican de forma vinculante.
- Nota SPICE: el entorno anfitrión no dispone de `ngspice`; el netlist `.cir` se entrega y embebe como gemelo digital portable mientras Python y MATLAB ejecutan la validación numérica cruzada.
