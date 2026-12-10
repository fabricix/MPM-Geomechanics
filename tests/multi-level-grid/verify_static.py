"""Run the self-weight column benchmark with an existing solver executable.

Dependencies: numpy, matplotlib. Solver outputs stay outside the repository.
"""
from pathlib import Path
import argparse, json, re, subprocess, time, xml.etree.ElementTree as ET
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
RHO, GRAVITY, HEIGHT, AREA = 1000., 9.81, 1., .125**2
SCALE = RHO * GRAVITY * HEIGHT

def read_vtu(path):
    tree = ET.parse(path)
    points = np.fromstring(tree.find('.//Points/DataArray').text, sep=' ').reshape(-1, 3)
    arrays = {}
    for entry in tree.findall('.//PointData/DataArray'):
        data = np.fromstring(entry.text or '', sep=' ')
        n = int(entry.get('NumberOfComponents', 1))
        arrays[entry.get('Name')] = data.reshape(-1, n) if n > 1 else data
    return points, arrays

def frame_paths(folder):
    return sorted((folder/'particles').glob('particles_*.vtu'),
                  key=lambda p: int(p.stem.rsplit('_', 1)[1]))

def format_input(model):
    def compact_vector(match):
        values = json.loads(match.group())
        if len(values) == 3 and all(isinstance(v, (int, float)) for v in values):
            return json.dumps(values)
        return match.group()
    return re.sub(r'\[[^\[\]]*\]', compact_vector, json.dumps(model, indent=2))+'\n'

def mesh_height_levels(path):
    tree = ET.parse(path)
    points = np.fromstring(tree.find('.//Points/DataArray').text, sep=' ').reshape(-1, 3)
    cells = {a.get('Name'): np.fromstring(a.text, sep=' ', dtype=int)
             for a in tree.findall('.//Cells/DataArray')}
    heights = set()
    start = 0
    for end in cells['offsets']:
        vertices = points[cells['connectivity'][start:end]]
        start = end
        low, high = vertices.min(0), vertices.max(0)
        if np.all(low >= -1e-12) and np.all(high <= np.array([.125, .125, 1.])+1e-12):
            heights.update([round(low[2], 12), round(high[2], 12)])
    return sorted(heights)

def run_solver(executable, folder, model):
    folder.mkdir(parents=True, exist_ok=True)
    (folder/'input.json').write_text(format_input(model))
    start = time.monotonic()
    with (folder/'solver.log').open('w') as stream:
        result = subprocess.run([str(executable), 'input.json'], cwd=folder,
                                stdout=stream, stderr=subprocess.STDOUT)
    log = (folder/'solver.log').read_text(errors='replace')
    if result.returncode or not frame_paths(folder):
        raise RuntimeError(f'Solver did not finish {folder}; see solver.log')
    if 'Status : Completed' not in log and 'Elapsed time:' not in log:
        raise RuntimeError(f'Completion marker missing: {folder}')
    return time.monotonic()-start

def evaluate(folder, initial, mass, elapsed):
    history = np.loadtxt(folder/'time-energy.csv', delimiter=',', skiprows=1, ndmin=2)
    files = frame_paths(folder)
    if len(files) != len(history):
        raise RuntimeError(f'Output/time history mismatch: {folder}')
    expected = -SCALE*(1-initial[:,2])
    speed, shear, momentum, masses = [], [], [], []
    for file in files:
        _, a = read_vtu(file)
        if not all(np.isfinite(v).all() for v in a.values()):
            raise RuntimeError(f'Non-finite values in {file}')
        speed.append(float(np.linalg.norm(a['Velocity'], axis=1).max()))
        shear.append(float(max(np.abs(a[k]).max() for k in ['Stress_XY','Stress_XZ','Stress_YZ'])))
        momentum.append(np.sum(a['Mass'][:,None]*a['Velocity'],axis=0))
        masses.append(a['Mass'].sum())
    _, a = read_vtu(files[-1])
    error = a['Stress_ZZ']-expected
    levels = np.unique(np.round(initial[:,2],12))
    layered = np.array([[z, np.average(a['Stress_ZZ'][np.isclose(initial[:,2],z,atol=1e-10,rtol=0)],
                                weights=mass[np.isclose(initial[:,2],z,atol=1e-10,rtol=0)])] for z in levels])
    # Stress extrapolation is an estimate, NOT an exported support reaction.
    intercept = np.polyfit(layered[:3,0],layered[:3,1],1)[1]
    weight = mass.sum()*GRAVITY
    metrics = {'particles':len(mass),'wall_time_s':elapsed,'last_saved_time_s':float(history[-1,0]),
        'stress_L2_relative':float(np.sqrt(np.average(error**2,weights=mass))/SCALE),
        'stress_Linf_relative':float(np.max(abs(error))/SCALE),
        'max_shear_relative_over_history':max(shear)/SCALE,
        'final_max_speed_m_s':speed[-1], 'peak_speed_m_s':max(speed),
        'final_kinetic_energy_J':float(history[-1,1]),
        'mass_relative_drift':float(np.max(abs(np.array(masses)/mass.sum()-1))),
        'weight_N':float(weight),'base_force_estimated_from_stress_N':float(-intercept*AREA),
        'estimated_base_force_relative_error':float(abs(-intercept*AREA-weight)/weight),
        'support_reaction_directly_measured':False,'all_exported_fields_finite':True}
    return metrics, history, np.array(speed), np.array(shear), layered, error

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--executable',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True,help='Fresh solver output directory')
    args=parser.parse_args();exe=args.executable.resolve();out=args.output.resolve()
    if out.exists():raise SystemExit('Choose a fresh --output directory to preserve previous runs')
    out.mkdir(parents=True)
    models={label:json.loads((HERE/label/'input.json').read_text())
            for label in ['multilevel','uniform-coarse','uniform-fine']}
    plot_data={}
    for label,model in models.items():
        folder=out/label;elapsed=run_solver(exe,folder,model)
        initial,a=read_vtu(frame_paths(folder)[0])
        metrics,*curves=evaluate(folder,initial,a['Mass'],elapsed)
        plot_data[label]=(initial,a['Mass'],curves)
        print(label,json.dumps(metrics),flush=True)
    figures=HERE/'verification';figures.mkdir(exist_ok=True)
    colors={'multilevel':'#9b3d4b','uniform-coarse':'#6e7882','uniform-fine':'#2379a3'}
    fig,ax=plt.subplots(figsize=(6,5),layout='constrained')
    z=np.linspace(0,1,201);ax.plot(SCALE*(1-z)/1000,z,'k--',label='Analytical')
    for label in models:
        initial,mass,(history,speed,shear,layered,error)=plot_data[label]
        ax.plot(-layered[:,1]/1000,layered[:,0],'.-',ms=3,c=colors[label],label=label)
    ax.set(xlabel='Vertical compression (kPa)',ylabel='Initial height Z (m)',title='Self-weight: final vertical stress')
    for z_face in mesh_height_levels(out/'multilevel/grid/eulerianGrid_1.vtu'):
        ax.axhline(z_face,c='#d0d0d0',lw=.6,zorder=0)
    for z_interface in [.25,.375,.625,.75]:ax.axhline(z_interface,c='#b68b4f',ls=':',lw=.8)
    ax.grid(axis='x',alpha=.25);ax.legend(fontsize=8)
    fig.savefig(figures/'static-vertical-stress.png',dpi=180);plt.close(fig)
    # Mesh cross-section from the actual generated hexahedra, not a schematic.
    t=ET.parse(out/'multilevel/grid/eulerianGrid_1.vtu');pts=np.fromstring(t.find('.//Points/DataArray').text,sep=' ').reshape(-1,3)
    cc={v.get('Name'):np.fromstring(v.text,sep=' ',dtype=int) for v in t.findall('.//Cells/DataArray')};start=0
    from matplotlib.patches import Rectangle
    fig,ax=plt.subplots(figsize=(6,8),layout='constrained');bounds=set()
    for end in cc['offsets']:
        v=pts[cc['connectivity'][start:end]];start=end;lo=v.min(0);hi=v.max(0)
        if np.any(lo< -1e-12) or np.any(hi>np.array([.125,.125,1])+1e-12) or abs(lo[1])>1e-12:continue
        level=int(round(np.log2(.125/(hi[0]-lo[0]))));ax.add_patch(Rectangle(lo[[0,2]],hi[0]-lo[0],hi[2]-lo[2],facecolor=['#e5e5e5','#d6e9f1','#9ac8df'][level],edgecolor='#555',lw=.5));bounds.add((round(lo[2],8),level))
    particle_points,_=read_vtu(frame_paths(out/'multilevel')[0])
    projected=np.unique(np.round(particle_points[:,[0,2]],12),axis=0)
    ax.scatter(projected[:,0],projected[:,1],s=5,c='#263748',zorder=3,label='Particle centers (projection)')
    ax.plot([0,.125],[.5,.5],'r--',label='Refinement surface');ax.plot([0,.125],[0,0],'k-',lw=3)
    ax.set(xlim=(-.04,.35),ylim=(-.03,1.04),xlabel='x (m)',ylabel='Z (m)',aspect='equal',title='Static column: physical Eulerian mesh\nh = 0.125, 0.0625, 0.03125 m')
    ax.text(.14,.85,'Top free\nGravity down\nLateral faces:\nnormal v = 0',fontsize=9);ax.text(.14,.03,'Base fixed',fontsize=9);ax.legend(loc='upper right',fontsize=8)
    fig.savefig(figures/'static-column-model.png',dpi=180);plt.close(fig)
    print('Finished:',out,flush=True)

if __name__=='__main__':main()
