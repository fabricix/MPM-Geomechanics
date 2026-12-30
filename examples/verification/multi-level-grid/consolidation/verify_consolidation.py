"""1D Terzaghi consolidation (two-phase semi_implicit hydromechanical coupling)
with local mesh refinement near the top drainage boundary.

Dependencies: numpy, matplotlib. Solver outputs stay outside the repository.
"""
from pathlib import Path
import argparse, json, subprocess, time, xml.etree.ElementTree as ET
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
CASES = ['multilevel', 'uniform-coarse', 'uniform-fine']
COLORS = {'multilevel': '#9b3d4b', 'uniform-coarse': '#6e7882', 'uniform-fine': '#2379a3'}
H = 2.0
E, NU = 10e6, 0.0
M = E * (1.0 - NU) / ((1.0 + NU) * (1.0 - 2.0 * NU))
RHO_F, N_POR, KF, K_HYD = 1000.0, 0.3, 500e6, 0.02
P0 = 10000.0
CV = K_HYD / (RHO_F * 9.81 * (N_POR / KF + 1.0 / M))


def terzaghi_p(z, t, n_terms=200):
    z = np.asarray(z)
    out = np.zeros_like(z, dtype=float)
    for m in range(n_terms):
        k = (2 * m + 1) * np.pi / 2.0
        out += ((-1) ** m / (2 * m + 1)) * np.cos(k * z / H) * np.exp(-(k ** 2) * CV * t / (H ** 2))
    return (4.0 * P0 / np.pi) * out


def read_vtu(path):
    tree = ET.parse(path)
    pts = np.fromstring(tree.find('.//Points/DataArray').text, sep=' ').reshape(-1, 3)
    arrays = {}
    for entry in tree.findall('.//PointData/DataArray'):
        data = np.fromstring(entry.text or '', sep=' ')
        n = int(entry.get('NumberOfComponents', 1))
        arrays[entry.get('Name')] = data.reshape(-1, n) if n > 1 else data
    return pts, arrays


def frame_paths(folder):
    return sorted((folder / 'particles').glob('particles_*.vtu'),
                  key=lambda p: int(p.stem.rsplit('_', 1)[1]))


def run_solver(executable, source_dir, work_dir):
    work_dir.mkdir(parents=True, exist_ok=True)
    (work_dir / 'input.json').write_text((source_dir / 'input.json').read_text())
    t0 = time.monotonic()
    with (work_dir / 'solver.log').open('w') as log:
        res = subprocess.run([str(executable), 'input.json'], cwd=work_dir,
                             stdout=log, stderr=subprocess.STDOUT)
    text = (work_dir / 'solver.log').read_text(errors='replace')
    if res.returncode or not frame_paths(work_dir) or 'Status : Completed' not in text:
        raise RuntimeError(f'Solver failed in {work_dir}; see solver.log')
    return time.monotonic() - t0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--executable', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True, help='Fresh solver output directory')
    args = parser.parse_args()
    exe = args.executable.resolve()
    out = args.output.resolve()
    if out.exists():
        raise SystemExit('Choose a fresh --output directory to preserve previous runs')
    out.mkdir(parents=True)

    profiles = {}
    for label in CASES:
        folder = out / label
        elapsed = run_solver(exe, HERE / label, folder)
        files = frame_paths(folder)
        hist = np.loadtxt(folder / 'time-energy.csv', delimiter=',', skiprows=1, ndmin=2)
        p0_pos, a0 = read_vtu(files[0])
        _, af = read_vtu(files[-1])
        if not all(np.isfinite(v).all() for v in af.values()):
            raise RuntimeError(f'Non-finite fields in {label}')
        mass = a0['Mass']
        t_final = float(hist[-1, 0])
        interior = p0_pos[:, 2] < 1.92
        p_num = af['Pressure']
        p_ex = terzaghi_p(p0_pos[:, 2], t_final)
        p_l2 = float(np.sqrt(np.average((p_num[interior] - p_ex[interior]) ** 2, weights=mass[interior])) / P0)
        tot_szz = af['Stress_ZZ'][interior] - p_num[interior]
        tot_err = float(np.sqrt(np.average((tot_szz - (-P0)) ** 2, weights=mass[interior])) / P0)
        p_base = float(np.average(p_num[p0_pos[:, 2] < 0.15], weights=mass[p0_pos[:, 2] < 0.15]))
        p_base_ex = float(terzaghi_p(0.0625, t_final))
        mass_drift = float(abs(af['Mass'].sum() / mass.sum() - 1.0))
        if mass_drift > 1e-10:
            raise RuntimeError(f'Mass conservation failed in {label}: {mass_drift}')
        if p_l2 > 0.12:
            raise RuntimeError(f'Pore pressure error exceeded tolerance in {label}: {p_l2}')
        print(label, json.dumps({
            'particles': int(len(mass)), 'wall_time_s': round(elapsed, 3),
            'Tv_final': round(CV * t_final / H ** 2, 3), 'p_L2_rel': p_l2,
            'total_szz_err_rel': tot_err, 'p_base_Pa': round(p_base, 2),
            'p_base_exact_Pa': round(p_base_ex, 2),
        }), flush=True)
        profiles[label] = (p0_pos, mass, af, t_final)

    figures = HERE / 'verification'
    figures.mkdir(exist_ok=True)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.8), layout='constrained')
    z_line = np.linspace(0, H, 200)
    t_ref = profiles['multilevel'][3]
    p_an = terzaghi_p(z_line, t_ref)
    axes[0].plot(p_an / P0, z_line, 'k--', lw=1.4, label='Terzaghi analytical')
    axes[1].plot((P0 - p_an) / P0, z_line, 'k--', lw=1.4, label='Analytical -sigma\'_zz / p0')
    for label in CASES:
        p0_pos, mass, af, _ = profiles[label]
        levels = np.unique(np.round(p0_pos[:, 2], 10))
        p_z = [np.average(af['Pressure'][np.isclose(p0_pos[:, 2], z, atol=1e-8)],
                          weights=mass[np.isclose(p0_pos[:, 2], z, atol=1e-8)]) / P0 for z in levels]
        s_z = [np.average(-af['Stress_ZZ'][np.isclose(p0_pos[:, 2], z, atol=1e-8)],
                          weights=mass[np.isclose(p0_pos[:, 2], z, atol=1e-8)]) / P0 for z in levels]
        axes[0].plot(p_z, levels, '.-', c=COLORS[label], label=label)
        axes[1].plot(s_z, levels, '.-', c=COLORS[label], label=label)
    for ax in axes:
        ax.axhline(1.5, color='#b68b4f', ls=':', lw=1.0, label='Refinement interface (z=1.5 m)')
        ax.grid(alpha=0.25)
        ax.legend(fontsize=8)
    axes[0].set(xlabel='Normalized pore pressure p / p0', ylabel='Height Z (m)',
                title=f'Pore pressure at t = {t_ref:.3f} s (Tv = {CV*t_ref/H**2:.2f})')
    axes[1].set(xlabel="Normalized effective stress -sigma'_zz / p0", ylabel='Height Z (m)',
                title='Effective vertical stress transfer')
    fig.suptitle('Two-phase semi-implicit Terzaghi consolidation with refined drainage zone')
    fig.savefig(figures / 'consolidation-pore-pressure.png', dpi=180)
    plt.close(fig)
    print('Finished:', out, flush=True)


if __name__ == '__main__':
    main()
