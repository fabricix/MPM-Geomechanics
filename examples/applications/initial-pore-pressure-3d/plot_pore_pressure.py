#!/usr/bin/env python3
"""
Compare the initial 3D hydrostatic pore pressure field (t = 0) across the three
phreatic surface approximations (plane, quadratic, and thin-plate spline RBF)
along a mid-dam cross-section (y ~= 10 m).
"""

import json
import os
import xml.etree.ElementTree as ET
import numpy as np
import matplotlib.pyplot as plt

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

CASES = [
    ("01_plane", "dam_plane.json", "Plane (3 points)"),
    ("02_quadratic", "dam_quadratic.json", "Quadratic (9 points)"),
    ("03_rbf_tps", "dam_rbf.json", "RBF / TPS (12 points)"),
]


def configure_style():
    plt.rcParams.update(
        {
            "font.family": "serif",
            "font.serif": ["STIXGeneral", "DejaVu Serif", "Times New Roman"],
            "mathtext.fontset": "stix",
            "font.size": 9.5,
            "axes.titlesize": 10.0,
            "axes.labelsize": 9.5,
            "axes.linewidth": 0.8,
            "axes.formatter.use_mathtext": True,
            "xtick.direction": "in",
            "ytick.direction": "in",
            "xtick.top": True,
            "ytick.right": True,
            "xtick.minor.visible": True,
            "ytick.minor.visible": True,
            "legend.fontsize": 8.0,
            "legend.fancybox": False,
            "legend.edgecolor": "0.75",
            "savefig.dpi": 300,
            "savefig.bbox": "tight",
            "pdf.fonttype": 42,
        }
    )


def read_vtu(filepath):
    tree = ET.parse(filepath)
    root = tree.getroot()
    pts_text = root.find(".//Points/DataArray").text.strip()
    pts = np.fromstring(pts_text, sep=" ").reshape(-1, 3)

    data = {"x": pts[:, 0], "y": pts[:, 1], "z": pts[:, 2]}
    for da in root.findall(".//PointData/DataArray"):
        name = da.attrib["Name"]
        n_comp = int(da.attrib.get("NumberOfComponents", 1))
        arr = np.fromstring(da.text.strip(), sep=" ")
        data[name] = arr.reshape(-1, n_comp) if n_comp > 1 else arr
    return data


def find_initial_vtu(case_dir):
    pvd_path = os.path.join(case_dir, "particles", "particleTimeSerie.pvd")
    if os.path.exists(pvd_path):
        tree = ET.parse(pvd_path)
        datasets = tree.findall(".//DataSet")
        if datasets:
            first_ds = min(datasets, key=lambda d: float(d.attrib["timestep"]))
            return os.path.join(case_dir, "particles", first_ds.attrib["file"])
    fallback = os.path.join(case_dir, "particles", "particles_1.vtu")
    return fallback if os.path.exists(fallback) else None


def main():
    configure_style()
    fig, axes = plt.subplots(1, 3, figsize=(11.2, 3.6), sharex=True, sharey=True)

    y_target = 10.0
    y_tol = 1.1
    scatter_handle = None

    for ax, (folder, json_name, title) in zip(axes, CASES):
        case_dir = os.path.join(SCRIPT_DIR, folder)
        vtu_path = find_initial_vtu(case_dir)
        json_path = os.path.join(case_dir, json_name)

        if vtu_path is None or not os.path.exists(vtu_path):
            ax.text(
                0.5,
                0.5,
                f"Run {folder}/{json_name}\nfirst",
                ha="center",
                va="center",
                transform=ax.transAxes,
                fontsize=9,
            )
            ax.set_title(title)
            continue

        data = read_vtu(vtu_path)
        mask = np.abs(data["y"] - y_target) <= y_tol
        x = data["x"][mask]
        z = data["z"][mask]
        p_kpa = data["Pressure"][mask] * 1.0e-3

        scatter_handle = ax.scatter(
            x, z, c=p_kpa, cmap="viridis", s=14, vmin=0.0, vmax=140.0, edgecolors="none"
        )

        # Overlay control points near y_target
        with open(json_path, "r", encoding="utf-8") as f:
            cfg = json.load(f)
        pts = cfg["initial_pressure_material"][0]["phreatic_surface"].get("points", [])
        pts_arr = np.asarray(pts, dtype=float)
        if len(pts_arr) > 0:
            pmask = np.abs(pts_arr[:, 1] - y_target) <= 10.5
            ax.scatter(
                pts_arr[pmask, 0],
                pts_arr[pmask, 2],
                c="#D55E00",
                marker="^",
                s=28,
                zorder=5,
                label="Control points",
            )

        ax.set_title(title)
        ax.set_xlabel(r"$x$ (m)")
        ax.set_xlim(-1.0, 45.0)
        ax.set_ylim(-0.5, 17.5)
        ax.grid(True, linestyle="--", linewidth=0.5, alpha=0.35)
        ax.legend(loc="upper right")

    axes[0].set_ylabel(r"$z$ (m)")

    if scatter_handle is not None:
        cbar = fig.colorbar(scatter_handle, ax=axes, fraction=0.025, pad=0.02)
        cbar.set_label(r"Initial pore pressure, $p_0$ (kPa)")

    fig.suptitle(r"3D Tailings Dam Initial Pore Pressure ($y \approx 10\ \mathrm{m}$ cross-section)", y=1.02)
    out_stem = os.path.join(SCRIPT_DIR, "phreatic_comparison")
    fig.savefig(f"{out_stem}.pdf")
    fig.savefig(f"{out_stem}.png")
    plt.close(fig)
    print(f"Saved {out_stem}.pdf and {out_stem}.png")


if __name__ == "__main__":
    main()
