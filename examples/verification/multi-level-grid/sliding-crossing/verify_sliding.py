"""Large-deformation block crossing coarse -> fine -> coarse cell transitions:
  - Free rigid-body translation (sliding base, exact quadratic trajectory, zero stress)
  - Frictional STL TerrainContact sliding (Coulomb mu = 0.20, exact quadratic trajectory)

Dependencies: numpy, matplotlib. Solver outputs stay outside the repository.
"""
from pathlib import Path
import argparse, json, shutil, subprocess, time, xml.etree.ElementTree as ET
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
MODES = ['multilevel', 'uniform-coarse', 'uniform-fine']
COLORS = {'multilevel': '#9b3d4b', 'uniform-coarse': '#6e7882', 'uniform-fine': '#2379a3'}
A_FREE = 4.0
A_FRIC = 5.0 - 0.20 * 9.81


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


def run_solver(executable, source_dir, work_dir, copy_stl=False):
    work_dir.mkdir(parents=True, exist_ok=True)
    (work_dir / 'input.json').write_text((source_dir / 'input.json').read_text())
    if copy_stl:
        shutil.copy2(HERE / 'ground.stl', work_dir / 'ground.stl')
    t0 = time.monotonic()
    with (work_dir / 'solver.log').open('w') as log:
        res = subprocess.run([str(executable), 'input.json'], cwd=work_dir,
                             stdout=log, stderr=subprocess.STDOUT)
    text = (work_dir / 'solver.log').read_text(errors='replace')
    if res.returncode or not frame_paths(work_dir) or 'Status : Completed' not in text:
        raise RuntimeError(f'Solver failed in {work_dir}; see solver.log')
    return time.monotonic() - t0


def collect_trajectory(folder):
    files = frame_paths(folder)
    hist = np.loadtxt(folder / 'time-energy.csv', delimiter=',', skiprows=1, ndmin=2)
    _, a0 = read_vtu(files[0])
    mass = a0['Mass']
    times, ux, vx, uz = [], [], [], []
    for idx, f in enumerate(files):
        _, a = read_vtu(f)
        if not all(np.isfinite(v).all() for v in a.values()):
            raise RuntimeError(f'Non-finite fields in {f}')
        times.append(hist[idx, 0])
        ux.append(float(np.average(a['Displacement'][:, 0], weights=mass)))
        vx.append(float(np.average(a['Velocity'][:, 0], weights=mass)))
        uz.append(float(np.average(a['Displacement'][:, 2], weights=mass)))
    pf, af = read_vtu(files[-1])
    max_stress = float(max(np.max(np.abs(af[k])) for k in
                           ['Stress_XX', 'Stress_YY', 'Stress_ZZ', 'Stress_XY', 'Stress_XZ', 'Stress_YZ']))
    mass_drift = float(abs(af['Mass'].sum() / mass.sum() - 1.0))
    return np.array(times), np.array(ux), np.array(vx), np.array(uz), pf, max_stress, mass_drift, len(mass)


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

    curves = {'free': {}, 'frictional': {}}
    for family, accel, copy_stl in [('free', A_FREE, False), ('frictional', A_FRIC, True)]:
        for mode in MODES:
            name = f'{family}-{mode}'
            folder = out / name
            elapsed = run_solver(exe, HERE / name, folder, copy_stl=copy_stl)
            t, ux, vx, uz, pf, max_stress, mass_drift, npart = collect_trajectory(folder)
            ux_exact = 0.5 * accel * t[-1] ** 2
            vx_exact = accel * t[-1]
            ux_err = float(abs(ux[-1] - ux_exact) / ux_exact)
            vx_err = float(abs(vx[-1] - vx_exact) / vx_exact)
            if mass_drift > 1e-10:
                raise RuntimeError(f'Mass conservation failed in {name}: {mass_drift}')
            if family == 'free' and (ux_err > 1e-4 or max_stress > 1e-4):
                raise RuntimeError(f'Free crossing error in {name}: ux_err={ux_err}, max_stress={max_stress}')
            if family == 'frictional' and (ux_err > 0.01 or vx_err > 0.01):
                raise RuntimeError(f'Frictional crossing error in {name}: ux_err={ux_err}, vx_err={vx_err}')
            metrics = {
                'particles': npart, 'wall_time_s': round(elapsed, 3),
                'x_final_range_m': [round(float(pf[:, 0].min()), 3), round(float(pf[:, 0].max()), 3)],
                'ux_m': round(float(ux[-1]), 6), 'ux_exact_m': round(float(ux_exact), 6),
                'ux_rel_err': ux_err, 'vx_rel_err': vx_err,
                'uz_mean_m': float(uz[-1]), 'max_abs_stress_Pa': max_stress,
            }
            print(name, json.dumps(metrics), flush=True)
            curves[family][mode] = (t, ux, vx)

    figures = HERE / 'verification'
    figures.mkdir(exist_ok=True)
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.8), layout='constrained')
    for ax, (family, accel, title) in zip(axes, [
        ('free', A_FREE, 'Free translation across coarse -> fine -> coarse'),
        ('frictional', A_FRIC, 'Frictional STL TerrainContact (mu = 0.20)'),
    ]):
        t_ref = curves[family]['multilevel'][0]
        ax.plot(t_ref, 0.5 * accel * t_ref ** 2, 'k--', lw=1.4, label='Analytical 0.5*a*t^2')
        ax.axhspan(0.75, 1.25, color='#d17b23', alpha=0.12, label='Refined corridor crossing')
        for mode in MODES:
            t, ux, _ = curves[family][mode]
            ax.plot(t, ux, c=COLORS[mode], lw=1.6 if mode == 'multilevel' else 1.2, label=mode)
        ax.set(xlabel='Time (s)', ylabel='Mean horizontal displacement u_x (m)', title=title)
        ax.grid(alpha=0.25)
        ax.legend(fontsize=8)
    fig.suptitle('Large-deformation particle migration across level transitions')
    fig.savefig(figures / 'sliding-crossing-trajectories.png', dpi=180)
    plt.close(fig)
    print('Finished:', out, flush=True)


if __name__ == '__main__':
    main()
