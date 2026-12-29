"""Uniform surface surcharge (surface_normal) + MUSL across a mixed coarse/fine top face,
and hanging-node nodal point load equilibrium verification.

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
E, NU, RHO = 10e6, 0.25, 2000.0
M = E * (1.0 - NU) / ((1.0 + NU) * (1.0 - 2.0 * NU))
Q = 10000.0
AREA = 1.0 * 0.25
F_POINT = -1000.0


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

    szz_exact = -Q
    sxx_exact = -NU / (1.0 - NU) * Q
    plot_data = {}

    for label in CASES:
        folder = out / label
        elapsed = run_solver(exe, HERE / label, folder)
        files = frame_paths(folder)
        p0, a0 = read_vtu(files[0])
        _, af = read_vtu(files[-1])
        if not all(np.isfinite(v).all() for v in af.values()):
            raise RuntimeError(f'Non-finite fields in {label}')
        mass = a0['Mass']
        mass_drift = float(abs(af['Mass'].sum() / mass.sum() - 1.0))
        sum_fz = float(af['External Force'][:, 2].sum())
        interior = p0[:, 2] < 0.75
        szz_l2_int = float(np.sqrt(np.average((af['Stress_ZZ'][interior] - szz_exact) ** 2, weights=mass[interior])) / Q)
        sxx_l2_int = float(np.sqrt(np.average((af['Stress_XX'][interior] - sxx_exact) ** 2, weights=mass[interior])) / abs(sxx_exact))
        uz_exact = -Q / M * p0[:, 2]
        uz_l2 = float(np.sqrt(np.average((af['Displacement'][:, 2] - uz_exact) ** 2, weights=mass)) / (Q / M))
        max_shear = float(max(np.max(np.abs(af[k][interior])) for k in ['Stress_XY', 'Stress_XZ', 'Stress_YZ']) / Q)

        if mass_drift > 1e-10:
            raise RuntimeError(f'Mass conservation failed in {label}: {mass_drift}')
        if abs(sum_fz - (-Q * AREA)) / (Q * AREA) > 1e-3:
            raise RuntimeError(f'Surface load sum mismatch in {label}: {sum_fz}')
        if szz_l2_int > 0.02 or uz_l2 > 0.03:
            raise RuntimeError(f'Accuracy threshold exceeded in {label}: szz_L2={szz_l2_int}, uz_L2={uz_l2}')

        metrics = {
            'particles': int(len(mass)), 'wall_time_s': round(elapsed, 3),
            'sum_Fz_N': round(sum_fz, 4), 'interior_szz_L2_rel': szz_l2_int,
            'interior_sxx_L2_rel': sxx_l2_int, 'uz_L2_rel': uz_l2,
            'interior_max_shear_rel': max_shear, 'mass_relative_drift': mass_drift,
        }
        print(label, json.dumps(metrics), flush=True)
        plot_data[label] = (p0, mass, af)

    # Hanging-node point load equilibrium check
    pt_folder = out / 'pointload-hanging'
    pt_elapsed = run_solver(exe, HERE / 'pointload-hanging', pt_folder)
    pt_files = frame_paths(pt_folder)
    _, a0_pt = read_vtu(pt_files[0])
    _, af_pt = read_vtu(pt_files[-1])
    vol0 = a0_pt['Mass'] / RHO
    int_szz = float(np.sum(af_pt['Stress_ZZ'] * vol0))
    pt_rel_err = abs(int_szz - F_POINT * 1.0) / abs(F_POINT * 1.0)
    if pt_rel_err > 1e-2:
        raise RuntimeError(f'Hanging-node point load equilibrium error too large: {pt_rel_err}')
    print('pointload-hanging', json.dumps({
        'particles': int(len(vol0)), 'wall_time_s': round(pt_elapsed, 3),
        'int_szz_dV_Nm': round(int_szz, 4), 'expected_Nm': F_POINT, 'rel_error': pt_rel_err,
    }), flush=True)

    figures = HERE / 'verification'
    figures.mkdir(exist_ok=True)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.8), layout='constrained')
    z_line = np.linspace(0, 1.0, 200)
    axes[0].axvline(Q / 1000.0, color='k', ls='--', label='Analytical (-q = 10 kPa)')
    axes[1].plot((Q / M) * z_line * 1000.0, z_line, 'k--', label='Analytical u_z(z)')

    def plot_profile(p0, mass, af, mask, style, color, label):
        p_sub, m_sub = p0[mask], mass[mask]
        szz_sub, uz_sub = -af['Stress_ZZ'][mask] / 1000.0, -af['Displacement'][mask, 2] * 1000.0
        levels = np.unique(np.round(p_sub[:, 2], 10))
        szz_z = [np.average(szz_sub[np.isclose(p_sub[:, 2], z, atol=1e-8)],
                            weights=m_sub[np.isclose(p_sub[:, 2], z, atol=1e-8)]) for z in levels]
        uz_z = [np.average(uz_sub[np.isclose(p_sub[:, 2], z, atol=1e-8)],
                           weights=m_sub[np.isclose(p_sub[:, 2], z, atol=1e-8)]) for z in levels]
        axes[0].plot(szz_z, levels, style, c=color, label=label)
        axes[1].plot(uz_z, levels, style, c=color, label=label)

    for label in CASES:
        p0, mass, af = plot_data[label]
        if label == 'multilevel':
            fine_mask = (p0[:, 0] > 0.25) & (p0[:, 0] < 0.50)
            plot_profile(p0, mass, af, fine_mask, '.-', '#9b3d4b', 'multilevel (fine column)')
            plot_profile(p0, mass, af, ~fine_mask, 'o--', '#d17b23', 'multilevel (coarse column)')
        else:
            plot_profile(p0, mass, af, np.ones(len(mass), dtype=bool), '.-', COLORS[label], label)

    axes[0].set(xlabel='Vertical compression -sigma_zz (kPa)', ylabel='Initial height Z (m)',
                title='MUSL + surface_normal: vertical stress')
    axes[1].set(xlabel='Downward settlement -u_z (mm)', ylabel='Initial height Z (m)',
                title='MUSL + surface_normal: vertical settlement')
    for ax in axes:
        ax.grid(alpha=0.25)
        ax.legend(fontsize=8)
    fig.suptitle('Uniform surface surcharge across mixed coarse/fine top face (MUSL)')
    fig.savefig(figures / 'surcharge-stress-displacement.png', dpi=180)
    plt.close(fig)
    print('Finished:', out, flush=True)


if __name__ == '__main__':
    main()
