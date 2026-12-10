"""Elastic pulse through a multi-level column. Run from the repository root.

Use --plot-only to regenerate figures from existing solver outputs.
No stress-state files or JSON reports are created.
"""
from pathlib import Path
import argparse,json,subprocess,time,xml.etree.ElementTree as ET
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection

HERE=Path(__file__).resolve().parent
REFINED=['multilevel-base','multilevel-middle']
CASES=REFINED+['uniform-coarse','uniform-fine']
COLORS={'multilevel-base':'#d17b23','multilevel-middle':'#9b3d4b','uniform-coarse':'#6e7882','uniform-fine':'#2379a3'}
V0,T=1e-4,.0025
H=4.
PROBES=[.5,2.]

def pulse(t):
    t=np.asarray(t);return np.where((t>=0)&(t<=T),V0*np.sin(np.pi*np.clip(t,0,T)/T)**2,0.)

def read(path):
    tree=ET.parse(path)
    pts=np.fromstring(tree.find('.//Points/DataArray').text,sep=' ').reshape(-1,3)
    arrays={}
    for a in tree.findall('.//PointData/DataArray'):
        values=np.fromstring(a.text or '',sep=' ');n=int(a.get('NumberOfComponents',1))
        arrays[a.get('Name')]=values.reshape(-1,n) if n>1 else values
    return tree,pts,arrays

def frames(folder):
    return sorted((folder/'particles').glob('particles_*.vtu'),key=lambda p:int(p.stem.rsplit('_',1)[1]))

def physical_cells(path):
    tree,pts,_=read(path);data={a.get('Name'):np.fromstring(a.text,sep=' ',dtype=int) for a in tree.findall('.//Cells/DataArray')}
    start=0;result=[]
    for end in data['offsets']:
        v=pts[data['connectivity'][start:end]];start=end;lo,hi=v.min(0),v.max(0)
        if np.all(lo>=-1e-12) and np.all(hi<=np.array([.125,.125,H])+1e-12):result.append((lo,hi))
    return result

def process(folder,c,impedance):
    files=frames(folder);history=np.loadtxt(folder/'time-energy.csv',delimiter=',',skiprows=1,ndmin=2)
    if len(files)!=len(history):raise RuntimeError(f'Incomplete output history: {folder}')
    _,initial,a=read(files[0]);ids=a['Particle Id'];mass=a['Mass'];z,inv=np.unique(np.round(initial[:,2],12),return_inverse=True);weights=np.bincount(inv,weights=mass)
    velocities=[];stresses=[];peak_shear=0.;max_mass_drift=0.
    for f in files:
        _,_,a=read(f)
        if not all(np.isfinite(v).all() for v in a.values()):raise RuntimeError(f'Non-finite fields: {f}')
        if not np.array_equal(ids,a['Particle Id']):raise RuntimeError('Particle order changed')
        velocities.append(np.bincount(inv,weights=mass*a['Velocity'][:,2])/weights)
        stresses.append(np.bincount(inv,weights=mass*a['Stress_ZZ'])/weights)
        peak_shear=max(peak_shear,max(np.abs(a[k]).max() for k in ['Stress_XY','Stress_XZ','Stress_YZ']))
        max_mass_drift=max(max_mass_drift,abs(a['Mass'].sum()/mass.sum()-1))
    velocities=np.array(velocities);stresses=np.array(stresses)
    print(folder.name,':',len(mass),'particles;',len(files),'frames; finite fields; mass drift=',max_mass_drift,'; max shear Pa=',peak_shear,flush=True)
    if max_mass_drift>1e-10:raise RuntimeError(f'Mass conservation failed: {folder}')
    return {'time':history[:,0],'energy':history[:,1],'z':z,'v':velocities,'stress':stresses,'initial':initial}


def probe(data,height,impedance):
    v=np.array([np.interp(height,data['z'],x) for x in data['v']])
    stress=np.array([np.interp(height,data['z'],x) for x in data['stress']])
    return v,(v-stress/impedance)/2,(v+stress/impedance)/2


def transitions(cells):
    layers={round(float(lo[2]),12):round(float(hi[2]-lo[2]),12) for lo,hi in cells}
    ordered=sorted(layers.items())
    return [b[0] for a,b in zip(ordered,ordered[1:]) if a[1]!=b[1]]


def return_window(faces,height,c):
    above=[z for z in faces if z>height]
    if not above:return None
    window=((2*min(above)-height)/c,(2*max(above)-height)/c+T)
    if window[1]>=(2*H-height)/c:raise RuntimeError('Transition return overlaps top reflection')
    return window


def enlarge_formula_labels(fig):
    for ax in fig.axes:
        for label in (ax.xaxis.label,ax.yaxis.label):
            if label.get_text().startswith('$'):
                label.set_fontsize(2*label.get_fontsize())


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--executable',type=Path)
    p.add_argument('--plot-only',action='store_true')
    p.add_argument('--cases',nargs='+',choices=CASES,default=CASES,help='Cases to execute; all four remain in comparisons')
    args=p.parse_args()
    if not args.plot_only and args.executable is None:p.error('--executable is required for a new run')
    models={name:json.loads((HERE/name/'input.json').read_text()) for name in CASES}
    common=[{k:v for k,v in m.items() if k!='mesh'} for m in models.values()]
    if any(m!=common[0] for m in common[1:]):raise RuntimeError('Cases have different non-mesh inputs')
    mat=models[REFINED[0]]['material'][0];nu=mat['poisson'];rho=mat['density']
    c=np.sqrt(mat['young']*(1-nu)/(rho*(1+nu)*(1-2*nu)));impedance=rho*c
    for name in CASES:
        if args.plot_only or name not in args.cases:continue
        folder=HERE/name
        if frames(folder):raise RuntimeError(f'Existing results in {folder}; use --plot-only or fresh case directories')
        start=time.monotonic()
        with (folder/'solver.log').open('w') as log:
            r=subprocess.run([str(args.executable.resolve()),'input.json'],cwd=folder,stdout=log,stderr=subprocess.STDOUT)
        text=(folder/'solver.log').read_text(errors='replace')
        if r.returncode or ('Status : Completed' not in text and 'Elapsed time:' not in text):raise RuntimeError(f'Solver failed: {folder}')
        print(name,'completed in',round(time.monotonic()-start,2),'s',flush=True)
    results={name:process(HERE/name,c,impedance) for name in CASES}
    reference=results['uniform-fine']
    for name,data in results.items():
        if not np.array_equal(data['time'],reference['time']):raise RuntimeError(f'Mismatched observation times: {name}')
        if abs(data['time'][-1]-models[name]['time'])>1e-10:raise RuntimeError(f'Incomplete duration: {name}')
    cells={name:physical_cells(HERE/name/'grid/eulerianGrid_1.vtu') for name in REFINED}
    interfaces={name:transitions(cells[name]) for name in REFINED}
    expected={'multilevel-base':[1.,1.125],'multilevel-middle':[1.375,1.5,2.5,2.625]}
    for name in REFINED:
        if interfaces[name]!=expected[name]:raise RuntimeError(f'Unexpected mesh transitions: {name}: {interfaces[name]}')
    out=HERE/'verification';out.mkdir(exist_ok=True)
    print('Wave speed:',c,'m/s; transitions:',interfaces,flush=True)
    for height in PROBES:
        for name,data in results.items():
            t=data['time'];v,up,down=probe(data,height,impedance)
            direct=(t>=height/c)&(t<=height/c+T);exact=pulse(t[direct]-height/c)
            error=np.linalg.norm(v[direct]-exact)/np.linalg.norm(exact)
            print(f'Z={height:g} m, {name}: direct peak/V0={np.max(v[direct])/V0:.8g}; direct-window relative L2={error:.8g}',flush=True)
        for model in REFINED:
            window=return_window(interfaces[model],height,c)
            if window is None:
                print(f'{model}, Z={height:g} m: no transition above this probe',flush=True);continue
            for name in [model,'uniform-coarse','uniform-fine']:
                data=results[name];t=data['time'];_,up,down=probe(data,height,impedance)
                direct=(t>=height/c)&(t<=height/c+T);mask=(t>=window[0])&(t<=window[1]);denom=max(abs(up[direct]))
                _,_,ref_down=probe(reference,height,impedance)
                excess=down-ref_down
                print(f'{model} window {window[0]*1000:.3f}--{window[1]*1000:.3f} ms, Z={height:g} m, {name}: backward/incident={max(abs(down[mask]))/denom:.8g}; excess vs fine/incident={max(abs(excess[mask]))/denom:.8g}',flush=True)

    fig,axes=plt.subplots(2,2,figsize=(13,8),layout='constrained')
    for j,height in enumerate(PROBES):
        xmin,xmax=(0,10) if height==.5 else (3,14)
        max_down=0.
        for name,data in results.items():
            v,_,down=probe(data,height,impedance);t=data['time']
            axes[0,j].plot(t*1000,v/V0,c=COLORS[name],label=name)
            axes[1,j].plot(t*1000,down/V0,c=COLORS[name],label=name)
            mask=(t*1000>=xmin)&(t*1000<=xmax);max_down=max(max_down,float(max(abs(down[mask]))/V0))
        axes[0,j].plot(reference['time']*1000,pulse(reference['time']-height/c)/V0,'k--',label='Analytical direct pulse')
        for model in REFINED:
            window=return_window(interfaces[model],height,c)
            if window:axes[1,j].axvspan(window[0]*1000,window[1]*1000,color=COLORS[model],alpha=.12,label=model+' return window')
        axes[1,j].set_ylim(-max_down*1.15,max_down*1.15)
        for ax in axes[:,j]:ax.set(xlim=(xmin,xmax),xlabel='Time (ms)');ax.grid(alpha=.2);ax.legend(fontsize=7)
        axes[0,j].set(title=f'Velocity at Z = {height:g} m',ylabel=r'$\frac{v_z}{V_0}$')
        axes[1,j].set(title=f'Downward component at Z = {height:g} m',ylabel=r'$\frac{v_{\downarrow}}{V_0}=\frac{v_z+\sigma_{zz}/(\rho c)}{2V_0}$')
    fig.suptitle('Separate base and middle refinement: common uniform controls')
    enlarge_formula_labels(fig)
    fig.savefig(out/'wave-refined-region.png',dpi=180,bbox_inches='tight');plt.close(fig)

    fig,axes=plt.subplots(2,2,figsize=(13,8),layout='constrained')
    for row,model in enumerate(REFINED):
        for j,height in enumerate(PROBES):
            ax=axes[row,j];window=return_window(interfaces[model],height,c);top_return=(2*H-height)/c
            for name in [model,'uniform-coarse','uniform-fine']:
                data=results[name];_,_,down=probe(data,height,impedance)
                ax.plot(data['time']*1000,down/V0,c=COLORS[name],label=name)
            if window:ax.axvspan(window[0]*1000,window[1]*1000,color=COLORS[model],alpha=.14,label='Expected transition returns')
            else:ax.text(.03,.70,'No transition above this probe',transform=ax.transAxes,fontsize=8)
            if top_return<reference['time'][-1]:ax.axvspan(top_return*1000,18,color='#aaaaaa',alpha=.25,label='Top reflection can arrive')
            ax.set(title=f'{model}, Z = {height:g} m',xlabel='Time (ms)',ylabel=r'$\frac{v_{\downarrow}}{V_0}=\frac{v_z+\sigma_{zz}/(\rho c)}{2V_0}$',xlim=(0,18));ax.grid(alpha=.2);ax.legend(fontsize=7)
    fig.suptitle('Return windows evaluated separately for each refined model')
    enlarge_formula_labels(fig)
    fig.savefig(out/'wave-reflection.png',dpi=180,bbox_inches='tight');plt.close(fig)

    fig,axes=plt.subplots(2,2,figsize=(13,11),layout='constrained')
    for row,model in enumerate(REFINED):
        data=results[model];tt,zz=np.meshgrid(data['time'],data['z']);mask=tt>=(2*H-zz)/c
        up=(data['v']-data['stress']/impedance).T/(2*V0);down=(data['v']+data['stress']/impedance).T/(2*V0)
        for ax,field,title,limit in zip(axes[row],[up,down],['Upward','Downward'],[1.,max(.005,float(max(abs(down[~mask]))))]):
            im=ax.pcolormesh(data['time']*1000,data['z'],np.ma.array(field,mask=mask),shading='nearest',cmap='RdBu_r',vmin=-limit,vmax=limit)
            fig.colorbar(im,ax=ax,label='Characteristic velocity / V0')
            for face in interfaces[model]:ax.axhline(face,c='#a77b27',ls=':',lw=1)
            ax.set(title=model+': '+title,xlabel='Time (ms)',ylabel='Initial height Z (m)',ylim=(0,H))
    fig.suptitle('Separate refined models; theoretical top-return regions masked')
    fig.savefig(out/'wave-characteristics.png',dpi=180);plt.close(fig)

    fig,axes=plt.subplots(2,3,figsize=(14,8),layout='constrained')
    for j,snapshot in enumerate([.004,.006,.008]):
        index=int(np.argmin(abs(reference['time']-snapshot)));actual=reference['time'][index]
        z=np.linspace(0,H,800);v=pulse(actual-z/c)
        axes[0,j].plot(v/V0,z,'k--',lw=1.2,label='Analytical direct pulse');axes[1,j].plot(-v/V0,z,'k--',lw=1.2,label='Analytical direct pulse')
        for name,data in results.items():
            axes[0,j].plot(data['v'][index]/V0,data['z'],c=COLORS[name],label=name)
            axes[1,j].plot(data['stress'][index]/(impedance*V0),data['z'],c=COLORS[name],label=name)
        axes[0,j].set(title=f't = {actual*1000:.2f} ms',xlabel=r'$\frac{v_z}{V_0}$',ylabel='Initial height Z (m)')
        axes[1,j].set(xlabel=r'$\frac{\sigma_{zz}}{\rho c V_0}$',ylabel='Initial height Z (m)')
        for ax in axes[:,j]:
            for model in REFINED:
                for face in interfaces[model]:ax.axhline(face,color=COLORS[model],ls=':',lw=.6,alpha=.6)
            ax.grid(alpha=.2);ax.legend(fontsize=6)
    fig.suptitle('Elastic pulse: two independent refinement configurations')
    enlarge_formula_labels(fig)
    fig.savefig(out/'wave-profiles.png',dpi=180);plt.close(fig)

    fig,axes=plt.subplots(1,2,figsize=(10,9),layout='constrained')
    for ax,model in zip(axes,REFINED):
        lines=[]
        for lo,hi in cells[model]:
            if abs(lo[1])>1e-12:continue
            x,z=lo[[0,2]];X,Z=hi[[0,2]];lines.extend([[(x,z),(X,z)],[(X,z),(X,Z)],[(X,Z),(x,Z)],[(x,Z),(x,z)]])
        ax.add_collection(LineCollection(lines,colors='#637887',lw=.6))
        q=np.unique(np.round(results[model]['initial'][:,[0,2]],12),axis=0)
        ax.scatter(q[:,0],q[:,1],s=3,c='#253948',label='Particle centers (projection)')
        for face in interfaces[model]:ax.axhline(face,c=COLORS[model],ls=':',lw=.8)
        selector=np.array(models[model]['mesh']['refinement']['surface']['points'])
        ax.plot(selector[:,0],selector[:,2],'r-',lw=1.5,label='Refinement selector')
        ax.plot([0,.125],[0,0],'k-',lw=2)
        ax.scatter([.0625]*len(PROBES),PROBES,marker='D',s=25,c='#bf4c35',label='Probes')
        for height in PROBES:ax.text(.18,height,f'Z={height:g} m',fontsize=9,va='center')
        ax.text(.18,3.5,'Lateral normal velocity = 0\nTop reflecting',fontsize=9)
        ax.text(.18,.1,'Smooth pulse at base\nNo gravity or damping',fontsize=9)
        ax.set(xlim=(-.06,1.0),ylim=(-.1,4.15),xlabel='x (m)',ylabel='Initial height Z (m)',aspect='equal',title=model)
        ax.legend(loc='upper left',bbox_to_anchor=(0,-.07),fontsize=7)
    fig.suptitle('Two independent Eulerian meshes and initial particle distributions')
    fig.savefig(out/'wave-column-model.png',dpi=180);plt.close(fig)
    print('Figures written to',out,flush=True)


if __name__=='__main__':main()
