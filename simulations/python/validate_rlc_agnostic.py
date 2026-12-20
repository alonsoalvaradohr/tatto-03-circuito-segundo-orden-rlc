"""
TATTO-03 — Parametric Agnosticism & Cross-Validation Engine (Python)
Verifies:
  1. Exact normalized collapse of 3 distinct physical RLC circuits sharing zeta = 0.25:
       - Circuit A: RF microsecond Series RLC   (R=50 Ohm, L=10 uH,  C=1 nF,  wn=1e7 rad/s)
       - Circuit B: Audio millisecond Series RLC (R=125 Ohm, L=250 mH, C=4 uF, wn=1e3 rad/s)
       - Circuit C: Power/Ctrl Parallel RLC dual (R=20 Ohm, L=1 mH,  C=10 uF, wn=1e4 rad/s)
  2. All damping regimes (zeta in {0.0, 0.25, 0.5, 1.0, 2.0}):
       closed-form vs scipy.integrate.solve_ivp (DOP853, rtol=1e-11, atol=1e-13).
  3. Time-domain metrics (Mp, wn*tp, wn*tr_10_90, wn*ts_2%, wn*ts_5%),
     frequency-domain metrics (Q, wr/wn, Mr, Mr_dB, w_BW/wn), and
     Lyapunov / First-Law energy balance E_L + E_C + E_R = E_in.
  4. Saves results_metrics.json and monochrome 4-panel validation_rlc_regimes.png.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp


PROJECT_ROOT = Path(__file__).resolve().parents[2]
OUT_JSON = Path(__file__).resolve().parent / "results_metrics.json"
OUT_FIG = PROJECT_ROOT / "figures" / "validation_rlc_regimes.png"


def closed_form_step(tau: np.ndarray, zeta: float) -> np.ndarray:
    """Exact normalized unit-step response x(tau) for zero initial conditions."""
    tau = np.asarray(tau, dtype=float)
    if zeta == 0.0:
        return 1.0 - np.cos(tau)
    if 0.0 < zeta < 1.0:
        wd = math.sqrt(1.0 - zeta * zeta)
        return 1.0 - np.exp(-zeta * tau) * (
            np.cos(wd * tau) + (zeta / wd) * np.sin(wd * tau)
        )
    if zeta == 1.0:
        return 1.0 - np.exp(-tau) * (1.0 + tau)
    beta = math.sqrt(zeta * zeta - 1.0)
    p1 = zeta - beta
    p2 = zeta + beta
    return 1.0 - (p2 * np.exp(-p1 * tau) - p1 * np.exp(-p2 * tau)) / (2.0 * beta)


def simulate_physical_rlc(circuit: dict, tau_eval: np.ndarray) -> dict:
    """Integrate the unnormalized physical RLC ODE with DOP853 (rtol=1e-11, atol=1e-13)."""
    R = circuit["R_ohm"]
    L = circuit["L_H"]
    C = circuit["C_F"]
    topo = circuit["topology"]
    wn = 1.0 / math.sqrt(L * C)
    t_eval = tau_eval / wn

    if topo == "series":
        alpha = R / (2.0 * L)
        zeta = alpha / wn
        E_ref = 0.5 * C  # (1/2) * C * Vs^2 with Vs = 1 V

        def rhs(_t: float, y: np.ndarray) -> list[float]:
            vC, iL, _eR, _eIn = y
            dvC = iL / C
            diL = (1.0 - R * iL - vC) / L
            deR = R * iL * iL
            deIn = 1.0 * iL
            return [dvC, diL, deR, deIn]

        sol = solve_ivp(
            rhs, (0.0, float(t_eval[-1])), [0.0, 0.0, 0.0, 0.0],
            method="DOP853", t_eval=t_eval, rtol=1e-11, atol=1e-13
        )
        x_norm = sol.y[0]  # vC(t) / Vs
        e_pot = 0.5 * C * sol.y[0] ** 2 / E_ref
        e_kin = 0.5 * L * sol.y[1] ** 2 / E_ref
        e_R = sol.y[2] / E_ref
        e_in = sol.y[3] / E_ref
    elif topo == "parallel":
        alpha = 1.0 / (2.0 * R * C)
        zeta = alpha / wn
        E_ref = 0.5 * L  # (1/2) * L * Is^2 with Is = 1 A

        def rhs(_t: float, y: np.ndarray) -> list[float]:
            iL, vC, _eR, _eIn = y
            diL = vC / L
            dvC = (1.0 - vC / R - iL) / C
            deR = (vC * vC) / R
            deIn = 1.0 * vC
            return [diL, dvC, deR, deIn]

        sol = solve_ivp(
            rhs, (0.0, float(t_eval[-1])), [0.0, 0.0, 0.0, 0.0],
            method="DOP853", t_eval=t_eval, rtol=1e-11, atol=1e-13
        )
        x_norm = sol.y[0]  # iL(t) / Is (exact dual of vC/Vs)
        e_pot = 0.5 * L * sol.y[0] ** 2 / E_ref
        e_kin = 0.5 * C * sol.y[1] ** 2 / E_ref
        e_R = sol.y[2] / E_ref
        e_in = sol.y[3] / E_ref
    else:
        raise ValueError(f"Unknown topology: {topo}")

    if not sol.success:
        raise RuntimeError(f"ODE failed for {circuit['id']}: {sol.message}")

    x_cf = closed_form_step(tau_eval, zeta)
    max_err_cf = float(np.max(np.abs(x_norm - x_cf)))
    energy_residual = float(np.max(np.abs((e_pot + e_kin + e_R) - e_in)))

    return {
        "id": circuit["id"],
        "label": circuit["label"],
        "topology": topo,
        "R_ohm": R,
        "L_H": L,
        "C_F": C,
        "wn_rad_s": wn,
        "fn_Hz": wn / (2.0 * math.pi),
        "Z0_ohm": math.sqrt(L / C),
        "alpha_Np_s": alpha,
        "zeta": zeta,
        "Q": 1.0 / (2.0 * zeta),
        "t_end_s": float(t_eval[-1]),
        "max_err_vs_closed_form": max_err_cf,
        "max_energy_balance_residual": energy_residual,
        "x_norm": [float(v) for v in x_norm],
        "e_pot_norm": [float(v) for v in e_pot],
        "e_kin_norm": [float(v) for v in e_kin],
        "e_R_norm": [float(v) for v in e_R],
        "e_in_norm": [float(v) for v in e_in],
    }


def simulate_canonical_regime(zeta: float, tau_eval: np.ndarray, tau_dense: np.ndarray) -> dict:
    """Integrate canonical ODE x'' + 2*zeta*x' + x = 1 and extract time & AC metrics."""
    def rhs(_t: float, y: np.ndarray) -> list[float]:
        x, dx, _eR, _eIn = y
        ddx = 1.0 - 2.0 * zeta * dx - x
        return [dx, ddx, 4.0 * zeta * dx * dx, 2.0 * dx]

    sol = solve_ivp(
        rhs, (0.0, float(tau_eval[-1])), [0.0, 0.0, 0.0, 0.0],
        method="DOP853", t_eval=tau_eval, rtol=1e-11, atol=1e-13
    )
    if not sol.success:
        raise RuntimeError(f"Canonical ODE failed for zeta={zeta}: {sol.message}")

    x_num = sol.y[0]
    x_cf = closed_form_step(tau_eval, zeta)
    max_err_cf = float(np.max(np.abs(x_num - x_cf)))
    energy_res = float(np.max(np.abs((sol.y[0] ** 2 + sol.y[1] ** 2 + sol.y[2]) - sol.y[3])))

    # High-resolution time metrics on tau_dense (first crossings for non-monotonic curves)
    xd = closed_form_step(tau_dense, zeta)
    hits_10 = np.nonzero(xd >= 0.10)[0]
    hits_90 = np.nonzero(xd >= 0.90)[0]
    tr_10_90 = float(tau_dense[hits_90[0]] - tau_dense[hits_10[0]]) if (len(hits_10) and len(hits_90)) else None

    def settling_time(band: float) -> float | None:
        if zeta == 0.0:
            return None
        outside = np.where(np.abs(xd - 1.0) > band)[0]
        if len(outside) == 0:
            return 0.0
        last = int(outside[-1])
        return float(tau_dense[last]) if last < len(tau_dense) - 1 else None

    # Exact closed-form peak & frequency metrics
    if zeta == 0.0:
        regime = "undamped"
        Mp_exact = 1.0
        tau_p_exact = math.pi
        win = tau_dense <= 1.5 * math.pi
        sub_idx = int(np.argmax(xd[win]))
        Mp_num = float(xd[sub_idx] - 1.0)
        tau_p_num = float(tau_dense[sub_idx])
        Q = None
        wr_norm = 1.0
        Mr_exact = None
        Mr_dB = None
        bw_norm = math.sqrt(1.0 + math.sqrt(2.0))
    elif 0.0 < zeta < 1.0:
        regime = "underdamped"
        wd = math.sqrt(1.0 - zeta * zeta)
        Mp_exact = math.exp(-math.pi * zeta / wd)
        tau_p_exact = math.pi / wd
        win = tau_dense <= 1.5 * tau_p_exact
        sub_idx = int(np.argmax(xd[win]))
        Mp_num = float(xd[sub_idx] - 1.0)
        tau_p_num = float(tau_dense[sub_idx])
        Q = 1.0 / (2.0 * zeta)
        if zeta < 1.0 / math.sqrt(2.0):
            wr_norm = math.sqrt(1.0 - 2.0 * zeta * zeta)
            Mr_exact = 1.0 / (2.0 * zeta * wd)
            Mr_dB = 20.0 * math.log10(Mr_exact)
        else:
            wr_norm = 0.0
            Mr_exact = 1.0
            Mr_dB = 0.0
        bw_norm = math.sqrt((1.0 - 2.0 * zeta * zeta) + math.sqrt(4.0 * zeta**4 - 4.0 * zeta**2 + 2.0))
    elif zeta == 1.0:
        regime = "critical"
        Mp_exact = 0.0
        tau_p_exact = None
        Mp_num = max(0.0, float(np.max(xd) - 1.0))
        tau_p_num = None
        Q = 0.5
        wr_norm = 0.0
        Mr_exact = 1.0
        Mr_dB = 0.0
        bw_norm = math.sqrt(-1.0 + math.sqrt(2.0))
    else:
        regime = "overdamped"
        Mp_exact = 0.0
        tau_p_exact = None
        Mp_num = max(0.0, float(np.max(xd) - 1.0))
        tau_p_num = None
        Q = 1.0 / (2.0 * zeta)
        wr_norm = 0.0
        Mr_exact = 1.0
        Mr_dB = 0.0
        bw_norm = math.sqrt((1.0 - 2.0 * zeta * zeta) + math.sqrt(4.0 * zeta**4 - 4.0 * zeta**2 + 2.0))

    return {
        "zeta": zeta,
        "regime": regime,
        "Q": Q,
        "max_err_num_vs_cf": max_err_cf,
        "max_energy_residual": energy_res,
        "Mp_exact": Mp_exact,
        "Mp_num": Mp_num,
        "tau_p_exact": tau_p_exact,
        "tau_p_num": tau_p_num,
        "tau_r_10_90": tr_10_90,
        "tau_s_2pct_num": settling_time(0.02),
        "tau_s_5pct_num": settling_time(0.05),
        "tau_s_2pct_approx": (4.0 / zeta) if (0.0 < zeta < 1.0) else None,
        "tau_s_5pct_approx": (3.0 / zeta) if (0.0 < zeta < 1.0) else None,
        "wr_norm": wr_norm,
        "Mr_exact": Mr_exact,
        "Mr_dB": Mr_dB,
        "bw_norm_3dB": bw_norm,
        "x_num": [float(v) for v in x_num],
    }


def make_validation_figure(data: dict, tau_grid: np.ndarray, r_grid: np.ndarray) -> None:
    """Create crisp monochrome 4-panel figure (300 dpi) for Chapter 4."""
    plt.rcParams.update({
        "font.family": "serif",
        "font.size": 8.5,
        "axes.linewidth": 0.85,
        "axes.edgecolor": "black",
        "xtick.color": "black",
        "ytick.color": "black",
        "text.color": "black",
        "figure.facecolor": "white",
        "axes.facecolor": "white",
    })

    fig, axes = plt.subplots(2, 2, figsize=(11.0, 7.6), dpi=300)
    fig.subplots_adjust(left=0.075, right=0.965, top=0.91, bottom=0.08, wspace=0.25, hspace=0.31)
    fig.suptitle(
        "TATTO-03: Validación Numérica Agnóstica de Circuitos RLC de Segundo Orden",
        fontsize=11.5, fontweight="bold", y=0.965
    )

    # Panel (a): Normalized step response + 3 physical circuits collapse
    ax = axes[0, 0]
    styles = {
        0.0:  (":" , 1.15, r"$\zeta=0$ (no amortiguado)"),
        0.25: ("-" , 1.65, r"$\zeta=0.25$ (curva analítica)"),
        0.5:  ("-.", 1.25, r"$\zeta=0.50$"),
        1.0:  ("--", 1.35, r"$\zeta=1.00$ (crítico)"),
        2.0:  ("-" , 1.05, r"$\zeta=2.00$ (sobreamortiguado)"),
    }
    for reg in data["regimes"]:
        z = reg["zeta"]
        ls, lw, lbl = styles[z]
        color = "#000000" if z in (0.25, 1.0) else "#4D4D4D"
        ax.plot(tau_grid, reg["x_num"], linestyle=ls, linewidth=lw, color=color, label=lbl)

    # Overlay sparse markers from the 3 physical circuits proving exact collapse
    mark_idx = np.arange(0, len(tau_grid), 20)
    markers = [("o", 4.6, "A: RF Serie (10 M rad/s)"),
               ("s", 3.6, "B: Audio Serie (1 k rad/s)"),
               ("^", 3.6, "C: Paralelo Dual (10 k rad/s)")]
    for circ, (mk, ms, mlbl) in zip(data["circuits"], markers):
        xn = np.array(circ["x_norm"])
        ax.plot(tau_grid[mark_idx], xn[mark_idx], linestyle="none",
                marker=mk, markersize=ms, markerfacecolor="none",
                markeredgecolor="black", markeredgewidth=0.9, label=mlbl)

    ax.axhline(1.0, color="#888888", linewidth=0.65, linestyle="--")
    ax.set_xlim(0, 16)
    ax.set_ylim(-0.05, 2.48)
    ax.set_xlabel(r"Tiempo normalizado $\tau = \omega_n t$ (rad)")
    ax.set_ylabel(r"Respuesta normalizada $x(\tau)$")
    ax.set_title(r"(a) Respuesta al escalón y colapso de 3 circuitos ($\zeta=0.25$)", fontweight="bold", fontsize=9.2)
    ax.grid(True, linestyle=":", linewidth=0.45, color="#BDBDBD")
    ax.legend(fontsize=5.9, loc="upper center", ncol=2, frameon=True, edgecolor="#888888", facecolor="white", columnspacing=1.0, handlelength=2.2)

    # Panel (b): Complex s-plane normalized pole locus
    ax = axes[0, 1]
    theta = np.linspace(math.pi / 2, 3 * math.pi / 2, 300)
    ax.plot(np.cos(theta), np.sin(theta), color="black", linewidth=1.15, label=r"$|s/\omega_n|=1$ ($0\leq\zeta\leq 1$)")
    ax.axhline(0, color="#777777", linewidth=0.7)
    ax.axvline(0, color="#777777", linewidth=0.7)
    ax.plot([-4.2, 0], [0, 0], color="#444444", linewidth=0.9, linestyle="--", label=r"Ramas reales ($\zeta>1$)")

    # Pole markers with clean non-overlapping leader callouts
    pole_specs = [
        (0.0, "o", (0.14, 1.00), "left"),
        (0.25, "x", (-0.52, 1.16), "center"),
        (0.5, "x", (-1.18, 0.96), "right"),
        (1.0, "s", (-1.28, 0.22), "right"),
        (2.0, "D", (-0.42, -0.34), "center"),
    ]
    for z, mk, (tx, ty), ha_mode in pole_specs:
        if z <= 1.0:
            s_re = -z
            s_im = math.sqrt(max(0.0, 1.0 - z * z))
            pts = [(s_re, s_im), (s_re, -s_im)] if s_im > 0 else [(s_re, 0.0)]
        else:
            b = math.sqrt(z * z - 1.0)
            pts = [(-z + b, 0.0), (-z - b, 0.0)]
        for idx, (rx, iy) in enumerate(pts):
            ax.plot(rx, iy, marker=mk, markersize=6.0, markeredgewidth=1.25,
                    color="black", markerfacecolor="white" if mk in ("o", "s", "D") else "black")
            if idx == 0:
                ax.annotate(rf"$\zeta={z:g}$", xy=(rx, iy), xytext=(tx, ty),
                            fontsize=6.9, ha=ha_mode, va="center",
                            arrowprops=dict(arrowstyle="-", lw=0.6, color="#444444", shrinkA=1, shrinkB=4))
            elif z == 2.0:
                ax.annotate(r"$\zeta=2$ (rápido)", xy=(rx, iy), xytext=(rx, 0.30),
                            fontsize=6.9, ha="center", va="bottom",
                            arrowprops=dict(arrowstyle="-", lw=0.6, color="#444444", shrinkA=1, shrinkB=4))

    # Ray for zeta = 0.25 with arc angle clearly placed in left quadrant
    ax.plot([0, -0.25], [0, math.sqrt(1 - 0.25**2)], color="black", linewidth=0.85, linestyle="-.")
    arc_a = np.linspace(math.acos(-0.25), math.pi, 60)
    ax.plot(0.42 * np.cos(arc_a), 0.42 * np.sin(arc_a), color="black", linewidth=0.75)
    ax.text(-0.56, 0.27, r"$\theta=\arccos\zeta$", fontsize=6.6, ha="right", va="center",
            bbox=dict(boxstyle="square,pad=0.1", facecolor="white", edgecolor="none", alpha=0.85))
    ax.set_xlim(-4.2, 0.58)
    ax.set_ylim(-1.32, 1.38)
    ax.set_xlabel(r"$\mathrm{Re}(s)/\omega_n$")
    ax.set_ylabel(r"$\mathrm{Im}(s)/\omega_n$")
    ax.set_title("(b) Lugar geométrico de polos en el plano $s$ normalizado", fontweight="bold", fontsize=9.2)
    ax.set_aspect("equal", adjustable="box")
    ax.grid(True, linestyle=":", linewidth=0.45, color="#BDBDBD")
    ax.legend(fontsize=6.8, loc="lower left", frameon=True, edgecolor="#888888", facecolor="white")

    # Panel (c): Normalized Bode magnitude (dB) with resonant peak Mr
    ax = axes[1, 0]
    for z, ls, lw, col in [
        (0.25, "-", 1.55, "#000000"),
        (0.5, "-.", 1.25, "#333333"),
        (1.0 / math.sqrt(2.0), ":", 1.25, "#555555"),
        (1.0, "--", 1.25, "#111111"),
        (2.0, "-", 1.0, "#666666"),
    ]:
        mag = 1.0 / np.sqrt((1.0 - r_grid**2) ** 2 + (2.0 * z * r_grid) ** 2)
        mag_db = 20.0 * np.log10(mag)
        lbl = r"$\zeta=1/\sqrt{2}$" if abs(z - 1.0 / math.sqrt(2.0)) < 1e-9 else rf"$\zeta={z:g}$"
        ax.semilogx(r_grid, mag_db, linestyle=ls, linewidth=lw, color=col, label=lbl)

    # Mark Mr for zeta = 0.25
    z0 = 0.25
    rr0 = math.sqrt(1.0 - 2.0 * z0 * z0)
    Mr0_db = 20.0 * math.log10(1.0 / (2.0 * z0 * math.sqrt(1.0 - z0 * z0)))
    ax.plot(rr0, Mr0_db, marker="o", markersize=5.0, color="black")
    ax.annotate(rf"$M_r={Mr0_db:.2f}\,\mathrm{{dB}}$", xy=(rr0, Mr0_db),
                xytext=(rr0 * 1.45, Mr0_db + 1.2), fontsize=7.0,
                arrowprops=dict(arrowstyle="->", lw=0.75, color="black"))
    ax.axhline(-3.0, color="#888888", linewidth=0.65, linestyle="--")
    ax.text(0.115, -5.8, r"$-3\,\mathrm{dB}$", fontsize=6.6, color="#555555")
    ax.set_xlim(0.1, 10.0)
    ax.set_ylim(-42, 12)
    ax.set_xlabel(r"Frecuencia normalizada $r = \omega/\omega_n$")
    ax.set_ylabel(r"Magnitud $|H(jr)|$ (dB)")
    ax.set_title("(c) Magnitud de Bode normalizada y pico resonante $M_r$", fontweight="bold", fontsize=9.2)
    ax.grid(True, which="both", linestyle=":", linewidth=0.45, color="#BDBDBD")
    ax.legend(fontsize=6.8, loc="lower left", frameon=True, edgecolor="#888888", facecolor="white")

    # Panel (d): Stored + dissipated energy balance (Circuit B, zeta = 0.25)
    ax = axes[1, 1]
    circ_b = data["circuits"][1]
    e_pot = np.array(circ_b["e_pot_norm"])
    e_kin = np.array(circ_b["e_kin_norm"])
    e_R = np.array(circ_b["e_R_norm"])
    e_in = np.array(circ_b["e_in_norm"])
    e_tot = e_pot + e_kin + e_R

    ax.plot(tau_grid, e_in, color="black", linewidth=1.65, linestyle="-", label=r"$\mathcal{E}_{\mathrm{in}}/\mathcal{E}_{\mathrm{ref}}$ (fuente)")
    ax.plot(tau_grid, e_tot, color="#444444", linewidth=1.1, linestyle="--", label=r"$\mathcal{E}_C+\mathcal{E}_L+\mathcal{E}_R$ (balance)")
    ax.plot(tau_grid, e_R, color="black", linewidth=1.2, linestyle="-.", label=r"$\mathcal{E}_R$ (disipada en $R$)")
    ax.plot(tau_grid, e_pot, color="#333333", linewidth=1.1, linestyle=":", label=r"$\mathcal{E}_C$ (capacitiva)")
    ax.plot(tau_grid, e_kin, color="#777777", linewidth=1.0, linestyle="-", label=r"$\mathcal{E}_L$ (inductiva)")
    ax.set_xlim(0, 16)
    ax.set_ylim(-0.05, 3.05)
    ax.set_xlabel(r"Tiempo normalizado $\tau = \omega_n t$ (rad)")
    ax.set_ylabel(r"Energía normalizada $\mathcal{E}/(\frac{1}{2}CV_s^2)$")
    ax.set_title(r"(d) Conservación y disipación energética (Circuito B, $\zeta=0.25$)", fontweight="bold", fontsize=9.2)
    ax.grid(True, linestyle=":", linewidth=0.45, color="#BDBDBD")
    ax.legend(fontsize=6.6, loc="upper left", frameon=True, edgecolor="#888888", facecolor="white")

    OUT_FIG.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT_FIG, dpi=300, facecolor="white")
    plt.close(fig)


def main() -> None:
    tau_grid = np.linspace(0.0, 20.0, 401)       # dt = 0.05 for JSON / MATLAB cross-check
    tau_dense = np.linspace(0.0, 30.0, 30001)    # dt = 0.001 for precise tr / ts
    r_grid = np.logspace(-1.0, 1.0, 401)

    physical_defs = [
        {
            "id": "A_RF_Series",
            "label": "RF Microsecond Series RLC",
            "topology": "series",
            "R_ohm": 50.0,
            "L_H": 10e-6,
            "C_F": 1e-9,
        },
        {
            "id": "B_Audio_Series",
            "label": "Audio Millisecond Series RLC",
            "topology": "series",
            "R_ohm": 125.0,
            "L_H": 250e-3,
            "C_F": 4e-6,
        },
        {
            "id": "C_Power_Parallel",
            "label": "Power/Control Dual Parallel RLC",
            "topology": "parallel",
            "R_ohm": 20.0,
            "L_H": 1e-3,
            "C_F": 10e-6,
        },
    ]

    circuits = [simulate_physical_rlc(c, tau_grid) for c in physical_defs]

    # Pairwise collapse error among the 3 distinct physical circuits
    collapse_pairs = {}
    max_collapse = 0.0
    for i in range(len(circuits)):
        for j in range(i + 1, len(circuits)):
            diff = float(np.max(np.abs(np.array(circuits[i]["x_norm"]) - np.array(circuits[j]["x_norm"]))))
            collapse_pairs[f"{circuits[i]['id']}_vs_{circuits[j]['id']}"] = diff
            max_collapse = max(max_collapse, diff)

    zetas = [0.0, 0.25, 0.5, 1.0, 2.0]
    regimes = [simulate_canonical_regime(z, tau_grid, tau_dense) for z in zetas]

    # Canonical Bode table for cross-check
    bode_data = {}
    for z in [0.25, 0.5, 1.0 / math.sqrt(2.0), 1.0, 2.0]:
        mag = 1.0 / np.sqrt((1.0 - r_grid**2) ** 2 + (2.0 * z * r_grid) ** 2)
        phase_deg = -np.degrees(np.arctan2(2.0 * z * r_grid, 1.0 - r_grid**2))
        key = "0.7071" if abs(z - 1.0 / math.sqrt(2.0)) < 1e-9 else f"{z:g}"
        bode_data[key] = {
            "zeta": z,
            "mag_lin": [float(v) for v in mag],
            "mag_dB": [float(20.0 * math.log10(v)) for v in mag],
            "phase_deg": [float(v) for v in phase_deg],
        }

    # Verify assertions
    assert max_collapse < 1e-9, f"Parametric collapse failed: {max_collapse}"
    max_cf_err = max(r["max_err_num_vs_cf"] for r in regimes)
    assert max_cf_err < 1e-9, f"Closed-form mismatch: {max_cf_err}"
    max_en_res = max(max(c["max_energy_balance_residual"] for c in circuits),
                     max(r["max_energy_residual"] for r in regimes))
    assert max_en_res < 1e-9, f"Energy residual too high: {max_en_res}"

    results = {
        "project": "TATTO-03",
        "engine": "Python NumPy/SciPy DOP853 (rtol=1e-11, atol=1e-13)",
        "tau_grid": [float(v) for v in tau_grid],
        "r_grid": [float(v) for v in r_grid],
        "parametric_collapse": {
            "target_zeta": 0.25,
            "pairwise_max_abs_diff": collapse_pairs,
            "max_abs_diff_all_pairs": max_collapse,
            "max_closed_form_err": max_cf_err,
            "max_energy_balance_residual": max_en_res,
            "passed": bool(max_collapse < 1e-9 and max_cf_err < 1e-9 and max_en_res < 1e-9),
        },
        "circuits": circuits,
        "regimes": regimes,
        "bode": bode_data,
    }

    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(results, indent=2), encoding="utf-8")
    make_validation_figure(results, tau_grid, r_grid)

    print("=== TATTO-03 PYTHON VALIDATION PASS ===")
    print(f"Max collapse diff (3 physical circuits, zeta=0.25): {max_collapse:.3e}")
    print(f"Max closed-form vs DOP853 error (5 regimes):        {max_cf_err:.3e}")
    print(f"Max energy balance residual:                        {max_en_res:.3e}")
    print(f"Wrote: {OUT_JSON}")
    print(f"Wrote: {OUT_FIG}")


if __name__ == "__main__":
    main()
