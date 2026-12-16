#!/usr/bin/env python3
"""
Post-processing and comparison plots for the hydraulic conductivity (k)
sensitivity study ('semi_implicit' vs 'full_explicit') in 1D Terzaghi consolidation.
"""

import json
import re
import xml.etree.ElementTree as ET
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

try:
    import pyvista as pv
except ImportError as exc:
    raise ImportError(
        "PyVista is required to read .vtu outputs. Install it with: pip install pyvista matplotlib"
    ) from exc

BASE_DIR = Path(__file__).resolve().parent
STUDY_DIR = BASE_DIR / "sensitivity"
FIG_DIR = STUDY_DIR / "figures"

K_VALUES = [5e-3, 5e-4, 1e-4, 1e-5, 1e-6, 1e-7]
FORMULATIONS = ["semi_implicit", "full_explicit"]
TARGET_SIM_TIME = 3.5  # Reference full simulation duration (s)


def format_k_label(k: float) -> str:
    mantissa, exp = f"{k:.0e}".split("e")
    return f"{mantissa}e{int(exp)}"


def terzaghi_pore_pressure(
    z: np.ndarray, t: float, p0: float, H: float, cv: float, n_terms: int = 200
) -> np.ndarray:
    """Analytical 1D Terzaghi excess pore pressure (drained at z = H, impermeable at z = 0)."""
    if t <= 0.0:
        return np.full_like(z, p0, dtype=float)
    m = np.arange(n_terms)[:, None]
    M = 0.5 * np.pi * (2.0 * m + 1.0)
    z_d = (H - z)[None, :]
    series = (2.0 / M) * np.sin(M * z_d / H) * np.exp(-(M ** 2) * cv * t / (H ** 2))
    return p0 * np.sum(series, axis=0)


def terzaghi_settlement(
    t: np.ndarray, u_inf: float, H: float, cv: float, n_terms: int = 200
) -> np.ndarray:
    """Analytical 1D Terzaghi surface settlement u_z(t) = U(t) * u_inf."""
    t_arr = np.atleast_1d(t).astype(float)
    m = np.arange(n_terms)[:, None]
    M = 0.5 * np.pi * (2.0 * m + 1.0)
    Tv = cv * t_arr[None, :] / (H ** 2)
    U = 1.0 - np.sum((2.0 / (M ** 2)) * np.exp(-(M ** 2) * Tv), axis=0)
    U = np.where(t_arr <= 0.0, 0.0, U)
    return u_inf * U


def parse_elapsed_seconds(text: str) -> float | None:
    """Parses 'Total time : 00h 01m 23.45s' into total seconds."""
    m = re.search(r"(?:Total|Elapsed)\s+time\s*:\s*(\d+)h\s*(\d+)m\s*([\d.]+)s", text)
    if not m:
        return None
    return int(m.group(1)) * 3600.0 + int(m.group(2)) * 60.0 + float(m.group(3))


def parse_console_metrics(console_path: Path) -> dict:
    """Extracts dt, critical dt, total time, and Steps/s from console.out."""
    txt = console_path.read_text(encoding="utf-8", errors="ignore")

    dt_m = re.search(r"Time step\s*:\s*([0-9.eE+-]+)", txt)
    crit_m = re.search(r"Crit\. step\s*:\s*([0-9.eE+-]+)\s*s\s*[\[\(]([^\]\)]+)[\]\)]", txt)
    sps_m = re.search(r"Steps/s\s*:\s*([0-9.eE+-]+)", txt)
    elapsed_s = parse_elapsed_seconds(txt)

    return {
        "dt": float(dt_m.group(1)) if dt_m else np.nan,
        "crit_dt": float(crit_m.group(1)) if crit_m else np.nan,
        "criterion": crit_m.group(2).strip() if crit_m else "N/A",
        "steps_per_sec": float(sps_m.group(1)) if sps_m else np.nan,
        "elapsed_s": elapsed_s if elapsed_s is not None else np.nan,
    }


def load_pvd_series(case_dir: Path) -> list[tuple[float, Path]]:
    """Returns sorted list of (time, vtu_path) from particles/particleTimeSerie.pvd."""
    pvd_candidates = [
        case_dir / "particles" / "particleTimeSerie.pvd",
        case_dir / "results" / "particleTimeSerie.pvd",
    ]
    pvd_file = next((p for p in pvd_candidates if p.exists()), None)
    if pvd_file is None:
        found = sorted(case_dir.rglob("*.pvd"))
        pvd_file = found[0] if found else None
    if pvd_file is None:
        return []

    tree = ET.parse(pvd_file)
    entries = []
    for ds in tree.findall(".//DataSet"):
        t_val = float(ds.attrib["timestep"])
        rel_file = ds.attrib["file"]
        vtu_path = (pvd_file.parent / rel_file).resolve()
        if vtu_path.exists():
            entries.append((t_val, vtu_path))
    return sorted(entries, key=lambda x: x[0])


def read_vtu_profile(vtu_path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Reads particle z-coordinates, pore pressure, and vertical displacement from a .vtu file."""
    mesh = pv.read(vtu_path)
    z = mesh.points[:, 2]

    p_field = next(
        (k for k in mesh.point_data.keys() if "pore" in k.lower() or "pressure" in k.lower()),
        None,
    )
    if p_field is None:
        raise KeyError(f"Pore pressure array not found in {vtu_path}. Available: {list(mesh.point_data.keys())}")
    p = np.asarray(mesh.point_data[p_field], dtype=float)

    u_field = next(
        (k for k in mesh.point_data.keys() if "displacement" in k.lower()),
        None,
    )
    if u_field is not None:
        u_arr = np.asarray(mesh.point_data[u_field], dtype=float)
        uz = u_arr[:, 2] if u_arr.ndim == 2 else u_arr
    else:
        uz = np.zeros_like(z)

    z_round = np.round(z, 6)
    z_unique = np.unique(z_round)
    p_avg = np.array([p[z_round == zv].mean() for zv in z_unique])
    uz_avg = np.array([uz[z_round == zv].mean() for zv in z_unique])

    return z_unique, p_avg, uz_avg


def get_analytical_constants(sample_json: Path) -> dict:
    """Computes M_s, c_v, initial pore pressure p0, and final settlement u_inf from JSON."""
    cfg = json.loads(sample_json.read_text(encoding="utf-8"))

    mat_dict = cfg.get("material") or cfg.get("materials")
    mat = next(iter(mat_dict.values())) if isinstance(mat_dict, dict) else mat_dict[0]

    E = float(mat["young"])
    nu = float(mat["poisson"])
    n = float(mat["porosity"])
    Kf = float(mat["bulk_fluid"])
    rho_f = float(mat["density_fluid"])
    g_ref = float(mat.get("reference_gravity", 9.81))

    body_dict = cfg["body"]
    body = next(iter(body_dict.values())) if isinstance(body_dict, dict) else body_dict[0]
    H = float(body["point_p2"][2] - body["point_p1"][2])

    q0 = 0.0
    if "load_distributed_box" in cfg:
        load_dict = cfg["load_distributed_box"]
        first_load = next(iter(load_dict.values())) if isinstance(load_dict, dict) else load_dict[0]
        q0 = abs(float(first_load["load"][2]))

    Ms = E * (1.0 - nu) / ((1.0 + nu) * (1.0 - 2.0 * nu))

    if "initial_pressure_box" in cfg:
        p_dict = cfg["initial_pressure_box"]
        first_p = next(iter(p_dict.values())) if isinstance(p_dict, dict) else p_dict[0]
        p0 = float(first_p["pressure"])
    else:
        p0 = q0 / (1.0 + (n * Ms) / Kf)

    u_inf = (q0 / Ms) * H
    cv_factor = 1.0 / (rho_f * g_ref * (1.0 / Ms + n / Kf))

    return {"H": H, "q0": q0, "p0": p0, "u_inf": u_inf, "cv_factor": cv_factor, "Ms": Ms}


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.3})

    # Collect performance and timestep metrics for all available runs
    records = {scheme: [] for scheme in FORMULATIONS}
    sample_json = None

    for scheme in FORMULATIONS:
        for k in K_VALUES:
            case_name = f"{scheme}_k_{format_k_label(k)}"
            case_dir = STUDY_DIR / case_name
            console_file = case_dir / "console.out"
            json_file = case_dir / f"{case_name}.json"

            if not console_file.exists():
                continue
            if sample_json is None and json_file.exists():
                sample_json = json_file

            cfg = json.loads(json_file.read_text(encoding="utf-8"))
            sim_time = float(cfg["time"])
            metrics = parse_console_metrics(console_file)
            metrics["k"] = k
            metrics["case_dir"] = case_dir
            metrics["sim_time"] = sim_time

            # Scale elapsed wall-clock time to full TARGET_SIM_TIME (3.5 s) if run was capped
            if np.isfinite(metrics["elapsed_s"]) and sim_time > 0:
                metrics["wall_time_full_s"] = metrics["elapsed_s"] * (TARGET_SIM_TIME / sim_time)
            else:
                metrics["wall_time_full_s"] = np.nan

            records[scheme].append(metrics)

    if sample_json is None:
        raise RuntimeError(f"No completed cases found in '{STUDY_DIR}'.")

    phys = get_analytical_constants(sample_json)

    # -------------------------------------------------------------------------
    # FIGURE 1: Allowable time step dt vs k
    # -------------------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(7.2, 4.6))
    for scheme, marker, label in [
        ("semi_implicit", "o", "Semi-implicit (pressure projection)"),
        ("full_explicit", "s", "Full explicit"),
    ]:
        data = records[scheme]
        if not data:
            continue
        ks = [d["k"] for d in data]
        dts = [d["dt"] for d in data]
        ax.loglog(ks, dts, marker=marker, linewidth=2, markersize=7, label=label)

    ax.axvline(4.74e-4, color="gray", linestyle="--", linewidth=1.2, label=r"$k_{\mathrm{crit}} \approx 4.74\times 10^{-4}\ \mathrm{m/s}$")
    ax.set_xlabel(r"Hydraulic conductivity $k$ [m/s]")
    ax.set_ylabel(r"Time step $\Delta t = 0.2\,\Delta t_{\mathrm{cr}}$ [s]")
    ax.set_title("Stability Time Step vs. Hydraulic Conductivity")
    ax.legend()
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig1_timestep_vs_k.png", dpi=300)
    plt.close(fig)

    # -------------------------------------------------------------------------
    # FIGURE 2: Throughput (Steps/s) and Total Wall-Clock Time (t = 3.5 s)
    # -------------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.5))

    for scheme, marker, label in [
        ("semi_implicit", "o", "Semi-implicit"),
        ("full_explicit", "s", "Full explicit"),
    ]:
        data = records[scheme]
        if not data:
            continue
        ks = [d["k"] for d in data]
        sps = [d["steps_per_sec"] for d in data]
        wt = [d["wall_time_full_s"] for d in data]

        ax1.semilogx(ks, sps, marker=marker, linewidth=2, markersize=7, label=label)
        ax2.loglog(ks, wt, marker=marker, linewidth=2, markersize=7, label=label)

    ax1.set_xlabel(r"Hydraulic conductivity $k$ [m/s]")
    ax1.set_ylabel("Solver throughput [Steps/s]")
    ax1.set_title("Per-Step Computational Throughput")
    ax1.legend()

    ax2.set_xlabel(r"Hydraulic conductivity $k$ [m/s]")
    ax2.set_ylabel(f"Wall-clock time for $t = {TARGET_SIM_TIME}\\,\\mathrm{{s}}$ [s]")
    ax2.set_title("Total Simulation Cost vs. Permeability")
    ax2.legend()

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_computational_cost_vs_k.png", dpi=300)
    plt.close(fig)

    # -------------------------------------------------------------------------
    # FIGURE 3: Excess Pore Pressure Profiles p(z, t) vs Terzaghi Analytical
    # Compare at k = 1e-4 m/s (where Darcy-drag already restricts explicit)
    # -------------------------------------------------------------------------
    k_compare = 1e-4
    lbl_compare = format_k_label(k_compare)
    semi_dir = STUDY_DIR / f"semi_implicit_k_{lbl_compare}"
    exp_dir = STUDY_DIR / f"full_explicit_k_{lbl_compare}"

    if semi_dir.exists() and exp_dir.exists():
        semi_series = load_pvd_series(semi_dir)
        exp_series = load_pvd_series(exp_dir)

        if semi_series and exp_series:
            fig, ax = plt.subplots(figsize=(6.8, 5.2))
            z_exact = np.linspace(0.0, phys["H"], 200)
            cv = phys["cv_factor"] * k_compare

            # Pick 4 representative time snapshots across the simulation
            indices = np.linspace(1, len(semi_series) - 1, 4, dtype=int)
            colors = plt.cm.viridis(np.linspace(0.15, 0.85, len(indices)))

            for idx, col in zip(indices, colors):
                t_target, vtu_semi = semi_series[idx]
                _, vtu_exp = min(exp_series, key=lambda item: abs(item[0] - t_target))

                z_s, p_s, _ = read_vtu_profile(vtu_semi)
                z_e, p_e, _ = read_vtu_profile(vtu_exp)
                p_ana = terzaghi_pore_pressure(z_exact, t_target, phys["p0"], phys["H"], cv)

                ax.plot(p_ana / phys["p0"], z_exact / phys["H"], "-", color=col, linewidth=1.8, label=f"Terzaghi ($t={t_target:.2f}$ s)")
                ax.plot(p_s / phys["p0"], z_s / phys["H"], "o", color=col, markersize=5, fillstyle="none")
                ax.plot(p_e / phys["p0"], z_e / phys["H"], "x", color=col, markersize=5)

            # Legend handles for markers
            ax.plot([], [], "ko", fillstyle="none", label="Semi-implicit (MPM)")
            ax.plot([], [], "kx", label="Full explicit (MPM)")

            ax.set_xlabel(r"Normalized excess pore pressure $p / p_0$ [-]")
            ax.set_ylabel(r"Normalized elevation $z / H$ [-]")
            ax.set_title(rf"Pore Pressure Dissipation ($k = 10^{{-4}}\ \mathrm{{m/s}}$)")
            ax.legend(loc="lower right", fontsize=8.5)
            fig.tight_layout()
            fig.savefig(FIG_DIR / "fig3_pore_pressure_profiles.png", dpi=300)
            plt.close(fig)

    # -------------------------------------------------------------------------
    # FIGURE 4: Surface Settlement u_z(t) for Semi-Implicit across k values
    # -------------------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(7.5, 4.8))
    k_plot_list = [5e-3, 5e-4, 1e-4, 1e-5]
    colors = plt.cm.plasma(np.linspace(0.1, 0.85, len(k_plot_list)))

    for k_val, col in zip(k_plot_list, colors):
        c_dir = STUDY_DIR / f"semi_implicit_k_{format_k_label(k_val)}"
        series = load_pvd_series(c_dir)
        if not series:
            continue

        times, uz_top_num = [], []
        for t_val, vtu_path in series:
            _, _, uz_prof = read_vtu_profile(vtu_path)
            times.append(t_val)
            uz_top_num.append(abs(uz_prof[-1]))

        t_dense = np.linspace(0.0, max(times), 200)
        cv = phys["cv_factor"] * k_val
        uz_ana = terzaghi_settlement(t_dense, phys["u_inf"], phys["H"], cv)

        ax.plot(t_dense, uz_ana * 1e3, "-", color=col, linewidth=1.6, label=rf"Terzaghi ($k={format_k_label(k_val)}$)")
        ax.plot(times[::2], np.array(uz_top_num)[::2] * 1e3, "o", color=col, markersize=4.5)

    ax.plot([], [], "ko", markersize=4.5, label="Semi-implicit MPM")
    ax.set_xlabel("Time $t$ [s]")
    ax.set_ylabel("Top surface settlement $|u_z|$ [mm]")
    ax.set_title("1D Consolidation Settlement: Semi-Implicit MPM vs. Terzaghi")
    ax.legend(fontsize=8.5, ncol=2)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig4_settlement_and_error.png", dpi=300)
    plt.close(fig)

    print(f"All comparison figures saved in '{FIG_DIR}/'.")


if __name__ == "__main__":
    main()