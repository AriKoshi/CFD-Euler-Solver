"""Post-process the Mach 0.5, 8 degree, t=16 airfoil runs. No solver changes."""
from pathlib import Path
import csv
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection

root = Path(__file__).resolve().parent
out = root / 'sonic_analysis'
out.mkdir(exist_ok=True)

def read(name):
    path = root / name
    if not path.is_file():
        raise SystemExit(f'Missing {name}. Save this script beside the simulation CSV files.')
    d = np.atleast_1d(np.genfromtxt(path, delimiter=',', names=True))
    if not len(d) or any(not np.isfinite(d[k]).all() for k in d.dtype.names):
        raise SystemExit(f'Empty or nonfinite data in {name}')
    return d

def grid(name, rows, cols):
    d = np.sort(read(name),order=['j','i'])
    j,i = np.indices((rows,cols))
    if len(d)!=rows*cols or not np.array_equal(d['i'],i.ravel()) or not np.array_equal(d['j'],j.ravel()):
        raise SystemExit(f'Wrong dimensions or missing cell indices in {name}')
    return d.reshape(rows,cols)

def analyze(label, prefix, n, m, mesh):
    flow = grid(prefix+'_flow.csv',m,n)
    nodes = grid(mesh,m+1,n+1)
    x,y = nodes['x'],nodes['y']
    # Counterclockwise cell polygons in (j,i) ordering.
    corners = [np.s_[:-1,:-1],np.s_[1:,:-1],np.s_[1:,1:],np.s_[:-1,1:]]
    X,Y = [np.stack([v[s] for s in corners],axis=-1) for v in (x,y)]
    cross = X*np.roll(Y,-1,axis=-1) - Y*np.roll(X,-1,axis=-1)
    area = cross.sum(axis=-1)/2
    if np.any(area<=0):
        raise SystemExit(f'Invalid cell areas in {mesh}')
    for coord,values in [('x',X),('y',Y)]:
        center = ((values+np.roll(values,-1,axis=-1))*cross).sum(axis=-1)/(6*area)
        if np.max(np.abs(center-flow[coord]))>1e-7:
            raise SystemExit(f'{mesh} does not match {prefix}_flow.csv')
    mach=flow['mach']
    j,i=np.unravel_index(mach.argmax(),mach.shape)
    mask=mach>1
    # Count face-connected regions, including neighbors across the periodic seam.
    unseen=set(zip(*np.where(mask)))
    sizes=[]
    while unseen:
        stack=[unseen.pop()]
        size=0
        while stack:
            r,c=stack.pop()
            size+=1
            for nb in [(r-1,c),(r+1,c),(r,(c+1)%n),(r,(c-1)%n)]:
                if nb in unseen:
                    unseen.remove(nb)
                    stack.append(nb)
        sizes.append(size)
    row=dict(grid=label,cells=m*n,peak_M=mach[j,i],peak_x=flow['x'][j,i],
             peak_y=flow['y'][j,i],cells_above_M1=int(mask.sum()),regions=len(sizes),
             largest_region_cells=max(sizes,default=0),area_over_c2=area[mask].sum(),
             area_above_M1_01=area[mach>1.01].sum())
    print(f"\n{label}   Peak Mach {mach[j,i]:.6f} at ({row['peak_x']:.5f}, {row['peak_y']:.5f})")
    print(f"M > 1: {mask.sum()} cells, {len(sizes)} regions, area/c^2 = {row['area_over_c2']:.7g}")
    print(f"M > 1.01: area/c^2 = {row['area_above_M1_01']:.7g}")
    f=read(prefix+'_forces.csv')
    t=f['time']
    if t[0]>14 or abs(t[-1]-16)>1e-7 or np.any(np.diff(t)<=0):
        raise SystemExit(f'Check time coverage in {prefix}_forces.csv')
    for k in ['cl','cd']:
        z=np.r_[np.interp(14,t,f[k]), f[k][t>14]]
        row[k]=z[-1]
        row[k+'_range']=np.ptp(z)
        row[k+'_drift']=z[-1]-z[0]
        print(f'{k.upper()} = {z[-1]:.7f}   range = {np.ptp(z):.6g}   drift = {z[-1]-z[0]:+.6g} (t=14 to 16)')
    np.savetxt(out/(label+'_supersonic.csv'),np.column_stack([flow[k][mask] for k in ['i','j','x','y','mach','pressure']]+[area[mask]]),
               delimiter=',',header='i,j,x,y,mach,pressure,area_over_c2',comments='',fmt=['%d','%d']+['%.12g']*5)
    return row,x,y,flow,f,X,Y

medium='mesh_160x64.csv' if (root/'mesh_160x64.csv').exists() else 'airfoil_mesh.csv'
cases=[analyze('Medium','airfoil_8deg_t16',160,64,medium),
       analyze('Fine','fine_8deg',320,128,'mesh_320x128.csv')]
with (out/'summary.csv').open('w',newline='') as fp:
    writer=csv.DictWriter(fp,fieldnames=cases[0][0].keys())
    writer.writeheader()
    writer.writerows(c[0] for c in cases)
fig,axs=plt.subplots(2,2,figsize=(12,7.5),layout='constrained')
fig.suptitle('NACA 0012   /   Mach 0.5   /   8°   /   t = 16',fontsize=16)
vmax=max(1.05,max(c[0]['peak_M'] for c in cases))
for col,(row,x,y,d,f,X,Y) in enumerate(cases):
    ax=axs[0,col]
    img=ax.pcolormesh(x,y,d['mach'],cmap='viridis',vmin=0.4,vmax=vmax,shading='flat')
    ax.fill(x[0],y[0],color='#18202e')
    mask=d['mach']>1
    if mask.any():
        polygons=np.stack((X[mask],Y[mask]),axis=-1)
        ax.add_collection(LineCollection(np.concatenate((polygons,polygons[:,:1]),axis=1),colors='white',linewidths=.75))
    ax.scatter(row['peak_x'],row['peak_y'],marker='+',color='black',s=90,lw=1.6)
    ax.set(xlim=(-.03,.22),ylim=(-.035,.135),aspect='equal',xlabel='x/c',ylabel='y/c',
           title=f"{row['grid']}   |   Peak M = {row['peak_M']:.4f}   |   {mask.sum()} cells above 1")
    for a,k in zip(axs[1],['cl','cd']):
        a.plot(f['time'],f[k],label=row['grid'],color=['#14648d','#b24d14'][col])
        a.set_xlim(14,16)
        # Set limits only from late samples.
        vals=np.concatenate([c[4][k][c[4]['time']>=14] for c in cases])
        pad=max(.12*np.ptp(vals),1e-6)
        a.set_ylim(vals.min()-pad,vals.max()+pad)
        a.set(xlabel='Simulation time',ylabel=k.upper(),title='Lift coefficient' if k=='cl' else 'Pressure drag coefficient')
        a.grid(alpha=.25)
        a.legend()
fig.colorbar(img,ax=axs[0,:],label='Mach number',shrink=.85)
fig.savefig(out/'comparison.png',dpi=200)
print('White outlines show whole cells with center Mach > 1. Black + marks peak Mach.')
print('Saved to',out)
plt.show()
