"""Publication-quality verification plots for CASM (Yu, 1998).

Reads CSV outputs from ./results/ (and compares against MCC/OCC in ../cam-clay/results/):
  - fig1_isotropic_compression.{pdf,png}
  - fig2_drained_triaxial.{pdf,png}
  - fig3_undrained_triaxial.{pdf,png}
  - fig4_yu1998_benchmarks.{pdf,png}
  - fig5_weald_clay_drained.{pdf,png}
  - fig6_weald_clay_undrained.{pdf,png}
"""

from pathlib import Path
import shutil

import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt


def _tex_usable() -> bool:
    if shutil.which("latex") is None:
        return False
    try:
        import os
        tex_cache = Path(os.environ.get("MPLCONFIGDIR", Path.home() / ".matplotlib")) / "tex.cache"
        tex_cache.mkdir(parents=True, exist_ok=True)
        probe = tex_cache / ".write_probe"
        probe.write_text("ok", encoding="utf-8")
        probe.unlink(missing_ok=True)
        with mpl.rc_context({
            "text.usetex": True,
            "font.family": "serif",
            "text.latex.preamble": r"\usepackage{amsmath}",
        }):
            f, a = plt.subplots(figsize=(1, 1))
            a.set_xlabel(r"$x$")
            f.canvas.draw()
            plt.close(f)
        return True
    except Exception:
        return False


USE_TEX = _tex_usable()
if USE_TEX:
    mpl.rcParams.update({
        "text.usetex": True,
        "font.family": "serif",
        "font.serif": ["Computer Modern Roman"],
        "text.latex.preamble": r"\usepackage{amsmath}",
    })
else:
    mpl.rcParams.update({
        "text.usetex": False,
        "font.family": "serif",
        "font.serif": ["STIXGeneral", "DejaVu Serif"],
        "mathtext.fontset": "stix",
    })

PCT = r"\%" if USE_TEX else "%"

mpl.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10.5,
    "legend.fontsize": 8.5,
    "xtick.labelsize": 9.5,
    "ytick.labelsize": 9.5,
    "axes.linewidth": 0.8,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.top": True,
    "ytick.right": True,
    "legend.frameon": True,
    "legend.framealpha": 0.94,
    "legend.edgecolor": "#CCCCCC",
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
})

LAMBDA = 0.15
KAPPA = 0.03
M = 1.20
NU0 = 2.00
P0_INIT = 100.0
R_CASM = 3.0
N_CASM = 2.0
BIG_LAMBDA = (LAMBDA - KAPPA) / LAMBDA

OUT = Path(__file__).parent
RESULTS = OUT / "results"
CAMCLAY_RESULTS = OUT.parent / "cam-clay" / "results"

# Colorblind-safe Okabe-Ito palette
C_CASM_NC = "#009E73"
C_CASM_OC = "#CC79A7"
C_MCC_NC = "#0072B2"
C_OCC_NC = "#D55E00"
C_ANA = "#222222"


def save_fig(fig: plt.Figure, stem: str) -> None:
    fig.savefig(OUT / f"{stem}.pdf")
    fig.savefig(OUT / f"{stem}.png")
    plt.close(fig)


def casm_ys(p0: float, r: float, n: float) -> tuple[np.ndarray, np.ndarray]:
    p = np.linspace(1e-3 * p0, p0, 300)
    rhs = np.maximum(0.0, -np.log(p / p0) / np.log(r))
    q = M * p * (rhs ** (1.0 / n))
    return p, q


def plot_isotropic() -> None:
    casm = pd.read_csv(RESULTS / "casm_isotropic.csv")
    mcc = pd.read_csv(CAMCLAY_RESULTS / "mcc_isotropic.csv")
    occ = pd.read_csv(CAMCLAY_RESULTS / "occ_isotropic.csv")

    fig, axes = plt.subplots(1, 2, figsize=(10.2, 4.1))

    ax = axes[0]
    p_ncl = np.geomspace(100.0, 620.0, 200)
    v_ncl = NU0 - LAMBDA * np.log(p_ncl / P0_INIT)
    p_url = np.geomspace(95.0, 420.0, 200)
    v_url = (NU0 - LAMBDA * np.log(4.0)) - KAPPA * np.log(p_url / 400.0)

    ax.plot(p_ncl, v_ncl, "-", color=C_ANA, lw=1.4, label=r"Analytical NCL ($\lambda=0.15$)")
    ax.plot(p_url, v_url, "--", color="#555555", lw=1.2, label=r"Analytical URL ($\kappa=0.03$)")
    ax.plot(casm["p_kPa"], casm["v_spec"], "o", ms=3.4, mfc="none", mec=C_CASM_NC, label="CASM (MPM)")
    ax.plot(mcc["p_kPa"], mcc["v_spec"], "+", ms=3.6, color=C_MCC_NC, alpha=0.8, label="MCC (MPM)")
    ax.plot(occ["p_kPa"], occ["v_spec"], "x", ms=3.0, color=C_OCC_NC, alpha=0.75, label="OCC (MPM)")
    ax.set_xscale("log")
    ax.set_xlabel(r"Mean effective stress $p'$ [kPa]")
    ax.set_ylabel(r"Specific volume $\nu = 1 + e$")
    ax.set_title(r"(a) Isotropic compression and swelling")
    ax.grid(True, which="both", ls=":", lw=0.5, alpha=0.6)
    ax.legend(loc="upper right")

    ax = axes[1]
    ev_ncl = np.linspace(0.0, (LAMBDA / NU0) * np.log(6.0), 200)
    ax.plot(ev_ncl * 100.0, P0_INIT * np.exp((NU0 / LAMBDA) * ev_ncl), "-", color=C_ANA, lw=1.4, label="Analytical NCL")
    ax.plot(casm["eps_v"] * 100.0, casm["p_kPa"], "-", color=C_CASM_NC, lw=1.9, label=r"CASM: $p'$")
    ax.plot(casm["eps_v"] * 100.0, casm["p0_kPa"], "--", color=C_CASM_OC, lw=1.5, label=r"CASM: $p_0$")
    ax.plot(mcc["eps_v"] * 100.0, mcc["p_kPa"], ":", color=C_MCC_NC, lw=1.7, label=r"MCC: $p'$")
    ax.set_xlabel(rf"Volumetric strain $\varepsilon_v$ [{PCT}]")
    ax.set_ylabel(r"Stress [kPa]")
    ax.set_title(r"(b) Hardening evolution ($p'$ and $p_0$)")
    ax.grid(True, ls=":", lw=0.5, alpha=0.6)
    ax.legend(loc="upper left")

    fig.tight_layout()
    save_fig(fig, "fig1_isotropic_compression")


def plot_drained() -> None:
    casm_nc = pd.read_csv(RESULTS / "casm_drained_nc.csv")
    casm_oc = pd.read_csv(RESULTS / "casm_drained_oc.csv")
    mcc_nc = pd.read_csv(CAMCLAY_RESULTS / "mcc_drained_nc.csv")
    occ_nc = pd.read_csv(CAMCLAY_RESULTS / "occ_drained_nc.csv")

    fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.3))

    ax = axes[0]
    p_csl = np.linspace(0.0, 210.0, 100)
    ax.plot(p_csl, M * p_csl, "--", color=C_ANA, lw=1.2, label=r"CSL ($q = M p'$)")
    pc, qc = casm_ys(P0_INIT, R_CASM, N_CASM)
    ax.plot(pc, qc, ":", color=C_CASM_NC, lw=1.2, label=r"CASM initial YS ($r=3, n=2$)")
    ax.plot(casm_nc["p_kPa"], casm_nc["q_kPa"], "-", color=C_CASM_NC, lw=2.0, label="CASM NC (OCR=1)")
    ax.plot(casm_oc["p_kPa"], casm_oc["q_kPa"], "--", color=C_CASM_OC, lw=2.0, label="CASM OC (OCR=5)")
    ax.plot(mcc_nc["p_kPa"], mcc_nc["q_kPa"], ":", color=C_MCC_NC, lw=1.6, label="MCC NC (ref.)")
    ax.plot(occ_nc["p_kPa"], occ_nc["q_kPa"], "-.", color=C_OCC_NC, lw=1.4, label="OCC NC (ref.)")
    ax.set_xlim(0, 205)
    ax.set_ylim(0, 250)
    ax.set_xlabel(r"Mean effective stress $p'$ [kPa]")
    ax.set_ylabel(r"Deviatoric stress $q$ [kPa]")
    ax.set_title(r"(a) Drained stress paths ($p'$–$q$)")
    ax.grid(True, ls=":", lw=0.5, alpha=0.6)

    ax = axes[1]
    ax.plot(casm_nc["eps_a"] * 100.0, casm_nc["q_kPa"], "-", color=C_CASM_NC, lw=2.0)
    ax.plot(casm_oc["eps_a"] * 100.0, casm_oc["q_kPa"], "--", color=C_CASM_OC, lw=2.0)
    ax.plot(mcc_nc["eps_a"] * 100.0, mcc_nc["q_kPa"], ":", color=C_MCC_NC, lw=1.6)
    ax.plot(occ_nc["eps_a"] * 100.0, occ_nc["q_kPa"], "-.", color=C_OCC_NC, lw=1.4)
    ax.set_xlabel(rf"Axial strain $\varepsilon_a$ [{PCT}]")
    ax.set_ylabel(r"Deviatoric stress $q$ [kPa]")
    ax.set_title(r"(b) Stress–strain response")
    ax.grid(True, ls=":", lw=0.5, alpha=0.6)

    ax = axes[2]
    ax.axhline(0.0, color="#666666", lw=0.8, ls=":")
    ax.plot(casm_nc["eps_a"] * 100.0, casm_nc["eps_v"] * 100.0, "-", color=C_CASM_NC, lw=2.0)
    ax.plot(casm_oc["eps_a"] * 100.0, casm_oc["eps_v"] * 100.0, "--", color=C_CASM_OC, lw=2.0)
    ax.plot(mcc_nc["eps_a"] * 100.0, mcc_nc["eps_v"] * 100.0, ":", color=C_MCC_NC, lw=1.6)
    ax.plot(occ_nc["eps_a"] * 100.0, occ_nc["eps_v"] * 100.0, "-.", color=C_OCC_NC, lw=1.4)
    ax.set_xlabel(rf"Axial strain $\varepsilon_a$ [{PCT}]")
    ax.set_ylabel(rf"Volumetric strain $\varepsilon_v$ [{PCT}] (comp. $+$)")
    ax.set_title(r"(c) Volumetric response")
    ax.grid(True, ls=":", lw=0.5, alpha=0.6)

    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(0.5, -0.02), ncol=3, fontsize=8.5)
    fig.tight_layout(rect=(0.0, 0.11, 1.0, 1.0))
    save_fig(fig, "fig2_drained_triaxial")


def plot_undrained() -> None:
    casm_nc = pd.read_csv(RESULTS / "casm_undrained_nc.csv")
    casm_oc = pd.read_csv(RESULTS / "casm_undrained_oc.csv")
    casm_occ = pd.read_csv(RESULTS / "casm_occ_undrained_nc.csv")
    mcc_nc = pd.read_csv(CAMCLAY_RESULTS / "mcc_undrained_nc.csv")
    occ_nc = pd.read_csv(CAMCLAY_RESULTS / "occ_undrained_nc.csv")

    p_cs_casm = P0_INIT * (R_CASM ** (-BIG_LAMBDA))
    p_cs_mcc = P0_INIT * (2.0 ** (-BIG_LAMBDA))
    p_cs_occ = P0_INIT * (np.e ** (-BIG_LAMBDA))

    fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.3))

    ax = axes[0]
    p_csl = np.linspace(0.0, 115.0, 100)
    ax.plot(p_csl, M * p_csl, "--", color=C_ANA, lw=1.2, label=r"CSL ($q = M p'$)")
    ax.plot(casm_nc["p_kPa"], casm_nc["q_kPa"], "-", color=C_CASM_NC, lw=2.0, label=r"CASM NC ($r=3, n=2$)")
    ax.plot(casm_oc["p_kPa"], casm_oc["q_kPa"], "--", color=C_CASM_OC, lw=2.0, label="CASM OC (OCR=5)")
    ax.plot(casm_occ["p_kPa"], casm_occ["q_kPa"], ":", color="#000000", lw=1.8, label=r"CASM-OCC ($r=e, n=1$)")
    ax.plot(mcc_nc["p_kPa"], mcc_nc["q_kPa"], "-", color=C_MCC_NC, lw=1.4, alpha=0.75, label="MCC NC (ref.)")
    ax.plot(occ_nc["p_kPa"], occ_nc["q_kPa"], "-", color=C_OCC_NC, lw=1.4, alpha=0.75, label="OCC NC (ref.)")

    ax.scatter([p_cs_casm], [M * p_cs_casm], s=60, marker="^", facecolor="white",
               edgecolor=C_CASM_NC, lw=1.6, zorder=6, label=r"CASM exact CS ($p_0 r^{-\Lambda}$)")
    ax.scatter([p_cs_mcc], [M * p_cs_mcc], s=50, marker="o", facecolor="white",
               edgecolor=C_MCC_NC, lw=1.4, zorder=6)
    ax.scatter([p_cs_occ], [M * p_cs_occ], s=50, marker="s", facecolor="white",
               edgecolor=C_OCC_NC, lw=1.4, zorder=6)
    ax.set_xlim(0, 112)
    ax.set_ylim(0, 92)
    ax.set_xlabel(r"Mean effective stress $p'$ [kPa]")
    ax.set_ylabel(r"Deviatoric stress $q$ [kPa]")
    ax.set_title(r"(a) Undrained ESP ($p'$–$q$)")
    ax.grid(True, ls=":", lw=0.5, alpha=0.6)

    ax = axes[1]
    ax.plot(casm_nc["eps_a"] * 100.0, casm_nc["q_kPa"], "-", color=C_CASM_NC, lw=2.0)
    ax.plot(casm_oc["eps_a"] * 100.0, casm_oc["q_kPa"], "--", color=C_CASM_OC, lw=2.0)
    ax.plot(casm_occ["eps_a"] * 100.0, casm_occ["q_kPa"], ":", color="#000000", lw=1.8)
    ax.plot(mcc_nc["eps_a"] * 100.0, mcc_nc["q_kPa"], "-", color=C_MCC_NC, lw=1.4, alpha=0.75)
    ax.plot(occ_nc["eps_a"] * 100.0, occ_nc["q_kPa"], "-", color=C_OCC_NC, lw=1.4, alpha=0.75)
    ax.set_xlabel(rf"Axial strain $\varepsilon_a$ [{PCT}]")
    ax.set_ylabel(r"Deviatoric stress $q$ [kPa]")
    ax.set_title(r"(b) Undrained shear response")
    ax.grid(True, ls=":", lw=0.5, alpha=0.6)

    ax = axes[2]
    ax.axhline(0.0, color="#666666", lw=0.8, ls=":")
    ax.plot(casm_nc["eps_a"] * 100.0, casm_nc["du_kPa"], "-", color=C_CASM_NC, lw=2.0)
    ax.plot(casm_oc["eps_a"] * 100.0, casm_oc["du_kPa"], "--", color=C_CASM_OC, lw=2.0)
    ax.plot(casm_occ["eps_a"] * 100.0, casm_occ["du_kPa"], ":", color="#000000", lw=1.8)
    ax.plot(mcc_nc["eps_a"] * 100.0, mcc_nc["du_kPa"], "-", color=C_MCC_NC, lw=1.4, alpha=0.75)
    ax.plot(occ_nc["eps_a"] * 100.0, occ_nc["du_kPa"], "-", color=C_OCC_NC, lw=1.4, alpha=0.75)
    ax.set_xlabel(rf"Axial strain $\varepsilon_a$ [{PCT}]")
    ax.set_ylabel(r"Excess pore pressure $\Delta u$ [kPa]")
    ax.set_title(r"(c) Excess pore-pressure evolution")
    ax.grid(True, ls=":", lw=0.5, alpha=0.6)

    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(0.5, -0.02), ncol=4, fontsize=8.3)
    fig.tight_layout(rect=(0.0, 0.11, 1.0, 1.0))
    save_fig(fig, "fig3_undrained_triaxial")


def plot_yu_benchmarks() -> None:
    fig, axes = plt.subplots(2, 2, figsize=(10.2, 7.6))
    colors_ocr = {1: "#0072B2", 2: "#009E73", 4: "#E69F00", 16: "#D55E00"}

    # (a) London clay drained (Yu 1998 Fig. 8)
    ax = axes[0, 0]
    for ocr, col in colors_ocr.items():
        df = pd.read_csv(RESULTS / f"london_drained_ocr{ocr}.csv")
        ax.plot(df["eps_a"] * 100.0, df["q_kPa"], "-", color=col, lw=1.8, label=f"OCR = {ocr}")
    ax.set_xlabel(rf"Axial strain $\varepsilon_1$ [{PCT}]")
    ax.set_ylabel(r"Deviatoric stress $q$ [kPa]")
    ax.set_title(r"(a) London clay drained (Yu, 1998 Fig. 8)")
    ax.grid(True, ls=":", lw=0.5, alpha=0.6)
    ax.legend(loc="upper left")

    # (b) London clay undrained (Yu 1998 Fig. 9)
    ax = axes[0, 1]
    for ocr, col in colors_ocr.items():
        df = pd.read_csv(RESULTS / f"london_undrained_ocr{ocr}.csv")
        ax.plot(df["eps_a"] * 100.0, df["q_kPa"], "-", color=col, lw=1.8, label=f"OCR = {ocr}")
    ax.set_xlabel(rf"Axial strain $\varepsilon_1$ [{PCT}]")
    ax.set_ylabel(r"Deviatoric stress $q$ [kPa]")
    ax.set_title(r"(b) London clay undrained (Yu, 1998 Fig. 9)")
    ax.grid(True, ls=":", lw=0.5, alpha=0.6)
    ax.legend(loc="lower right")

    # (c) Ottawa sand static liquefaction q-eps1 (Yu 1998 Fig. 20)
    os_df = pd.read_csv(RESULTS / "ottawa_fig20.csv")
    os_meas_qe = pd.read_csv(RESULTS / "yu1998_fig20_measured_q_eps.csv", comment="#")
    os_meas_pq = pd.read_csv(RESULTS / "yu1998_fig20_measured_pq.csv", comment="#")

    os_lam, os_kap, os_M, os_nu0, os_gamma, os_p0 = 0.0168, 0.005, 1.19, 1.793, 1.864, 475.0
    os_xi0 = os_nu0 + os_lam * np.log(os_p0) - os_gamma
    os_r = np.exp(os_xi0 / (os_lam - os_kap))
    os_big_lam = (os_lam - os_kap) / os_lam
    os_p_cs = os_p0 * (os_r ** (-os_big_lam))

    ax = axes[1, 0]
    ax.plot(os_df["eps_a"] * 100.0, os_df["q_kPa"], "-", color="#0072B2", lw=2.0, label="CASM (MPM)")
    ax.scatter(os_meas_qe["eps_a_pct"], os_meas_qe["q_kPa"], s=28, marker="s",
               color="#111111", zorder=5, label="Measured (Sasitharan et al., 1994)")
    ax.set_xlim(0, 5.1)
    ax.set_ylim(0, 250)
    ax.set_xlabel(rf"Axial strain $\varepsilon_1$ [{PCT}]")
    ax.set_ylabel(r"Deviatoric stress $q$ [kPa]")
    ax.set_title(r"(c) Loose Ottawa sand $q$–$\varepsilon_1$ (Yu, 1998 Fig. 20)")
    ax.grid(True, ls=":", lw=0.5, alpha=0.6)
    ax.legend(loc="upper right", fontsize=8.0)

    # (d) Ottawa sand static liquefaction ESP p'-q (Yu 1998 Fig. 20)
    ax = axes[1, 1]
    p_csl = np.linspace(0.0, 220.0, 100)
    ax.plot(p_csl, os_M * p_csl, "--", color=C_ANA, lw=1.1, label=r"CSL ($M=1.19$)")
    ax.plot(os_df["p_kPa"], os_df["q_kPa"], "-", color="#0072B2", lw=2.0, label="CASM (MPM)")
    ax.scatter(os_meas_pq["p_kPa"], os_meas_pq["q_kPa"], s=28, marker="s",
               color="#111111", zorder=5, label="Measured (Sasitharan et al., 1994)")
    ax.scatter([os_p_cs], [os_M * os_p_cs], s=60, marker="o", facecolor="white",
               edgecolor="#0072B2", lw=1.6, zorder=6, label=r"Exact CS ($p_0 r^{-\Lambda}$)")
    ax.set_xlim(0, 505)
    ax.set_ylim(0, 255)
    ax.set_xlabel(r"Mean effective stress $p'$ [kPa]")
    ax.set_ylabel(r"Deviatoric stress $q$ [kPa]")
    ax.set_title(r"(d) Loose Ottawa sand $p'$–$q$ (Yu, 1998 Fig. 20)")
    ax.grid(True, ls=":", lw=0.5, alpha=0.6)
    ax.legend(loc="upper left", fontsize=8.0)

    fig.tight_layout()
    save_fig(fig, "fig4_yu1998_benchmarks")


def print_summary() -> None:
    p_cs_casm = P0_INIT * (R_CASM ** (-BIG_LAMBDA))
    p_cs_occ = P0_INIT * (np.e ** (-BIG_LAMBDA))
    c_u = pd.read_csv(RESULTS / "casm_undrained_nc.csv").iloc[-1]
    co_u = pd.read_csv(RESULTS / "casm_occ_undrained_nc.csv").iloc[-1]
    os_df = pd.read_csv(RESULTS / "ottawa_fig20.csv")
    i_pk = os_df["q_kPa"].idxmax()

    print("=== CASM Undrained NC Critical-State Check (eps_a = 25%) ===")
    print(f"CASM (r=3, n=2): p'_num={c_u['p_kPa']:.4f} kPa vs exact={p_cs_casm:.4f} kPa | q/p'={c_u['q_kPa']/c_u['p_kPa']:.5f} (M={M})")
    print(f"CASM-OCC (r=e,n=1): p'_num={co_u['p_kPa']:.4f} kPa vs exact={p_cs_occ:.4f} kPa | q/p'={co_u['q_kPa']/co_u['p_kPa']:.5f} (M={M})")
    print(f"\n=== Ottawa Sand Static Liquefaction (Yu 1998 Fig. 20) ===")
    print(f"q_peak={os_df.loc[i_pk, 'q_kPa']:.2f} kPa at eps_1={os_df.loc[i_pk, 'eps_a']*100:.2f}% -> q_end={os_df.iloc[-1]['q_kPa']:.2f} kPa at eps_1=5%")


def plot_weald_clay() -> None:
    """Compare CASM (MPM) and OCC (MPM) against Bishop & Henkel (1957) Weald clay (Yu, 1998 Figs. 13-16)."""
    # Drained: Fig. 13 (OCR=1) and Fig. 14 (OCR=24)
    c_nc = pd.read_csv(RESULTS / "weald_casm_nc_drained.csv")
    o_nc = pd.read_csv(RESULTS / "weald_occ_nc_drained.csv")
    m_nc = pd.read_csv(RESULTS / "yu1998_fig13_weald_nc_drained.csv", comment="#")
    c_oc = pd.read_csv(RESULTS / "weald_casm_oc_drained.csv")
    o_oc = pd.read_csv(RESULTS / "weald_occ_oc_drained.csv")
    m_oc = pd.read_csv(RESULTS / "yu1998_fig14_weald_oc_drained.csv", comment="#")

    fig, axes = plt.subplots(2, 2, figsize=(10.2, 7.6), sharex=True)

    ax = axes[0, 0]
    ax.plot(c_nc["eps_a"] * 100.0, c_nc["q_kPa"], "-", color="#0072B2", lw=2.0, label="CASM (MPM)")
    ax.plot(o_nc["eps_a"] * 100.0, o_nc["q_kPa"], "--", color="#888888", lw=1.6, label="OCC (MPM)")
    ax.scatter(m_nc["eps_a_pct"], m_nc["q_kPa"], s=28, marker="s", color="#111111", zorder=5,
               label="Measured (Bishop & Henkel, 1957)")
    ax.set_xlim(0, 20.4)
    ax.set_ylim(0, 350)
    ax.set_ylabel(r"Deviatoric stress $q$ [kPa]")
    ax.set_title(r"(a) Drained NC (OCR=1, $p'_0=207$ kPa; Fig. 13)")
    ax.grid(True, ls=":", lw=0.5, alpha=0.6)

    ax = axes[0, 1]
    ax.plot(c_oc["eps_a"] * 100.0, c_oc["q_kPa"], "-", color="#0072B2", lw=2.0)
    ax.plot(o_oc["eps_a"] * 100.0, o_oc["q_kPa"], "--", color="#888888", lw=1.6)
    ax.scatter(m_oc["eps_a_pct"], m_oc["q_kPa"], s=28, marker="s", color="#111111", zorder=5)
    ax.set_ylim(0, 132)
    ax.set_ylabel(r"Deviatoric stress $q$ [kPa]")
    ax.set_title(r"(b) Drained OC (OCR=24, $p'_0=34.5$ kPa; Fig. 14)")
    ax.grid(True, ls=":", lw=0.5, alpha=0.6)

    ax = axes[1, 0]
    ax.axhline(0.0, color="#666666", lw=0.7, ls=":")
    ax.plot(c_nc["eps_a"] * 100.0, -c_nc["eps_v"] * 100.0, "-", color="#0072B2", lw=2.0)
    ax.plot(o_nc["eps_a"] * 100.0, -o_nc["eps_v"] * 100.0, "--", color="#888888", lw=1.6)
    ax.scatter(m_nc["eps_a_pct"], m_nc["neg_eps_v_pct"], s=28, marker="s", color="#111111", zorder=5)
    ax.set_ylim(-10, 0.4)
    ax.set_xlabel(rf"Axial strain $\varepsilon_1$ [{PCT}]")
    ax.set_ylabel(rf"Volumetric strain $-\varepsilon_p$ [{PCT}] (dilation $+$)")
    ax.grid(True, ls=":", lw=0.5, alpha=0.6)

    ax = axes[1, 1]
    ax.axhline(0.0, color="#666666", lw=0.7, ls=":")
    ax.plot(c_oc["eps_a"] * 100.0, -c_oc["eps_v"] * 100.0, "-", color="#0072B2", lw=2.0)
    ax.plot(o_oc["eps_a"] * 100.0, -o_oc["eps_v"] * 100.0, "--", color="#888888", lw=1.6)
    ax.scatter(m_oc["eps_a_pct"], m_oc["neg_eps_v_pct"], s=28, marker="s", color="#111111", zorder=5)
    ax.set_ylim(-2, 6)
    ax.set_xlabel(rf"Axial strain $\varepsilon_1$ [{PCT}]")
    ax.set_ylabel(rf"Volumetric strain $-\varepsilon_p$ [{PCT}] (dilation $+$)")
    ax.grid(True, ls=":", lw=0.5, alpha=0.6)

    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(0.5, -0.01), ncol=3, fontsize=8.8)
    fig.tight_layout(rect=(0.0, 0.05, 1.0, 1.0))
    save_fig(fig, "fig5_weald_clay_drained")

    # Undrained: Fig. 15 (OCR=1) and Fig. 16 (OCR=24)
    c_nc = pd.read_csv(RESULTS / "weald_casm_nc_undrained.csv")
    o_nc = pd.read_csv(RESULTS / "weald_occ_nc_undrained.csv")
    m_nc = pd.read_csv(RESULTS / "yu1998_fig15_weald_nc_undrained.csv", comment="#")
    c_oc = pd.read_csv(RESULTS / "weald_casm_oc_undrained.csv")
    o_oc = pd.read_csv(RESULTS / "weald_occ_oc_undrained.csv")
    m_oc = pd.read_csv(RESULTS / "yu1998_fig16_weald_oc_undrained.csv", comment="#")

    fig, axes = plt.subplots(2, 2, figsize=(10.2, 7.6), sharex=True)

    ax = axes[0, 0]
    ax.plot(c_nc["eps_a"] * 100.0, c_nc["q_kPa"], "-", color="#0072B2", lw=2.0, label="CASM (MPM)")
    ax.plot(o_nc["eps_a"] * 100.0, o_nc["q_kPa"], "--", color="#888888", lw=1.6, label="OCC (MPM)")
    ax.scatter(m_nc["eps_a_pct"], m_nc["q_kPa"], s=28, marker="s", color="#111111", zorder=5,
               label="Measured (Bishop & Henkel, 1957)")
    ax.set_xlim(0, 20.4)
    ax.set_ylim(0, 160)
    ax.set_ylabel(r"Deviatoric stress $q$ [kPa]")
    ax.set_title(r"(a) Undrained NC (OCR=1, $p'_0=207$ kPa; Fig. 15)")
    ax.grid(True, ls=":", lw=0.5, alpha=0.6)

    ax = axes[0, 1]
    ax.plot(c_oc["eps_a"] * 100.0, c_oc["q_kPa"], "-", color="#0072B2", lw=2.0)
    ax.plot(o_oc["eps_a"] * 100.0, o_oc["q_kPa"], "--", color="#888888", lw=1.6)
    ax.scatter(m_oc["eps_a_pct"], m_oc["q_kPa"], s=28, marker="s", color="#111111", zorder=5)
    ax.set_ylim(0, 120)
    ax.set_ylabel(r"Deviatoric stress $q$ [kPa]")
    ax.set_title(r"(b) Undrained OC (OCR=24, $p'_0=34.5$ kPa; Fig. 16)")
    ax.grid(True, ls=":", lw=0.5, alpha=0.6)

    ax = axes[1, 0]
    ax.axhline(0.0, color="#666666", lw=0.7, ls=":")
    ax.plot(c_nc["eps_a"] * 100.0, c_nc["du_kPa"], "-", color="#0072B2", lw=2.0)
    ax.plot(o_nc["eps_a"] * 100.0, o_nc["du_kPa"], "--", color="#888888", lw=1.6)
    ax.scatter(m_nc["eps_a_pct"], m_nc["du_kPa"], s=28, marker="s", color="#111111", zorder=5)
    ax.set_ylim(0, 160)
    ax.set_xlabel(rf"Axial strain $\varepsilon_1$ [{PCT}]")
    ax.set_ylabel(r"Excess pore pressure $\Delta u$ [kPa]")
    ax.grid(True, ls=":", lw=0.5, alpha=0.6)

    ax = axes[1, 1]
    ax.axhline(0.0, color="#666666", lw=0.7, ls=":")
    ax.plot(c_oc["eps_a"] * 100.0, c_oc["du_kPa"], "-", color="#0072B2", lw=2.0)
    ax.plot(o_oc["eps_a"] * 100.0, o_oc["du_kPa"], "--", color="#888888", lw=1.6)
    ax.scatter(m_oc["eps_a_pct"], m_oc["du_kPa"], s=28, marker="s", color="#111111", zorder=5)
    ax.set_ylim(-60, 30)
    ax.set_xlabel(rf"Axial strain $\varepsilon_1$ [{PCT}]")
    ax.set_ylabel(r"Excess pore pressure $\Delta u$ [kPa]")
    ax.grid(True, ls=":", lw=0.5, alpha=0.6)

    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(0.5, -0.01), ncol=3, fontsize=8.8)
    fig.tight_layout(rect=(0.0, 0.05, 1.0, 1.0))
    save_fig(fig, "fig6_weald_clay_undrained")


if __name__ == "__main__":
    plot_isotropic()
    plot_drained()
    plot_undrained()
    plot_yu_benchmarks()
    plot_weald_clay()
    print_summary()
