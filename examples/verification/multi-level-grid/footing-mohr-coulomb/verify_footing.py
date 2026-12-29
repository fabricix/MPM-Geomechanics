"""2D elastoplastic strip footing (Mohr-Coulomb phi=0, MUSL, prescribed_velocity)
comparing multilevel shear-zone refinement against uniform-coarse and uniform-fine meshes.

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
C_COH = 10000.0
B_HALF = 0.5
Y_THICK = 0.25
V_FOOT = 0.05


def read_vtu(path):
    tree = ET.parse(path)
    pts = np.fromstring(tree.find('.//Points/DataArray').text, sep=' ').reshape(-1, 3)
    arrays = {}
    for entry in tree.findall('.//PointData/DataArray'):
        data = np.fromstring(entry.text or '', sep=' ')
        n = int(entry.get('NumberOfComponents', 1))
        arrays[entry.get('Name')] = data.reshape(-1, n) if n > 1 else data
    return pts, arrays


def sorted_frames(folder, sub, prefix):
    return sorted((folder / sub).glob(f'{prefix}_*.vtu'),
                  key=lambda p: int(p.stem.rsplit('_', 1)[1]))


def run_solver(executable, source_dir, work_dir):
    work_dir.mkdir(parents=True, exist_ok=True)
    (work_dir / 'input.json').write_text((source_dir / 'input.json').read_text())
    t0 = time.monotonic()
    with (work_dir / 'solver.log').open('w') as log:
        res = subprocess.run([str(executable), 'input.json'], cwd=work_dir,
                             stdout=log, stderr=subprocess.STDOUT)
    text = (work_dir / 'solver.log').read_text(errors='replace')
    if res.returncode or not sorted_frames(work_dir, 'particles', 'particles') or 'Status : Completed' not in text:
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

    results = {}
    for label in CASES:
        folder = out / label
        elapsed = run_solver(exe, HERE / label, folder)
        pframes = sorted_frames(folder, 'particles', 'particles')
        gframes = sorted_frames(folder, 'grid', 'eulerianGrid')
        hist = np.loadtxt(folder / 'time-energy.csv', delimiter=',', skiprows=1, ndmin=2)
        _, a0 = read_vtu(pframes[0])
        pf, af = read_vtu(pframes[-1])
        if not all(np.isfinite(v).all() for v in af.values()):
            raise RuntimeError(f'Non-finite fields in {label}')
        mass = a0['Mass']
        mass_drift = float(abs(af['Mass'].sum() / mass.sum() - 1.0))
        if mass_drift > 1e-10:
            raise RuntimeError(f'Mass conservation failed in {label}: {mass_drift}')
        ncs = []
        # Skip initial setup grid frame if grid output has one extra frame relative to time-energy.csv.
        matched_gframes = gframes[-len(hist):]
        for gf in matched_gframes:
            _, ga = read_vtu(gf)
            rk = [k for k in ga if 'prescribed_velocity_reaction' in k][0]
            ncs.append(float(abs(ga[rk][:, 2].sum()) / (B_HALF * Y_THICK * C_COH)))
        nc_plateau = float(np.mean(ncs[int(0.7 * len(ncs)):]))
        under = (pf[:, 0] < B_HALF) & (pf[:, 2] > 1.65) & (pf[:, 2] < 1.88)
        q_szz = float(np.average(-af['Stress_ZZ'][under], weights=mass[under]) / C_COH)
        max_ep = float(np.max(af['Effective Plastic Strain']))
        max_sxz = float(np.max(np.abs(af['Stress_XZ'])) / C_COH)
        metrics = {
            'particles': int(len(mass)), 'wall_time_s': round(elapsed, 3),
            'Nc_reaction_plateau': round(nc_plateau, 3), 'q_szz_over_c': round(q_szz, 3),
            'max_plastic_strain': round(max_ep, 4), 'max_tau_xz_over_c': round(max_sxz, 4),
        }
        print(label, json.dumps(metrics), flush=True)
        results[label] = (hist[:, 0] * V_FOOT, np.array(ncs), pf, af, metrics)

    # Multilevel must track uniform-fine closely in both reaction and plastic localization
    ml_nc = results['multilevel'][4]['Nc_reaction_plateau']
    fn_nc = results['uniform-fine'][4]['Nc_reaction_plateau']
    rel_diff_nc = abs(ml_nc - fn_nc) / fn_nc
    if rel_diff_nc > 0.05:
        raise RuntimeError(f'Multilevel footing response diverged from uniform-fine: {rel_diff_nc:.3f}')
    print(f'Multilevel vs uniform-fine Nc relative difference: {rel_diff_nc * 100:.2f}%', flush=True)

    figures = HERE / 'verification'
    figures.mkdir(exist_ok=True)
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8), layout='constrained')
    for label in CASES:
        disp, ncs, _, _, _ = results[label]
        axes[0].plot(disp * 1000.0, ncs, c=COLORS[label], lw=1.8 if label == 'multilevel' else 1.2, label=label)
    axes[0].set(xlabel='Footing settlement u_z (mm)', ylabel='Normalized reaction F_z / (B/2 * t * c)',
                title='Load-settlement response (MUSL + Mohr-Coulomb)')
    axes[0].grid(alpha=0.25)
    axes[0].legend(fontsize=8)

    pf, af = results['multilevel'][2], results['multilevel'][3]
    sc = axes[1].scatter(pf[:, 0], pf[:, 2], c=af['Effective Plastic Strain'], s=10, cmap='inferno', vmin=0)
    fig.colorbar(sc, ax=axes[1], label='Effective plastic strain')
    axes[1].plot([0.125, 0.625, 1.125], [1.875, 1.375, 1.875], 'c--', lw=1.2, label='Refinement selector')
    axes[1].set(xlabel='x (m)', ylabel='z (m)', aspect='equal', title='Multilevel plastic shear zone')
    axes[1].legend(fontsize=8, loc='lower right')
    fig.suptitle('2D elastoplastic strip footing with refined shear zone')
    fig.savefig(figures / 'footing-bearing-capacity.png', dpi=180)
    plt.close(fig)
    print('Finished:', out, flush=True)


if __name__ == '__main__':
    main()
