"""Fine-grid histories and fixed wall-adjacent row. Run beside the CSV files."""
from pathlib import Path
import csv
import numpy as np
import matplotlib.pyplot as plt

root=Path(__file__).resolve().parent
out=root/'review_8deg'
out.mkdir(exist_ok=True)
def load(prefix,kind):
    path=root/(prefix+'_'+kind+'.csv')
    if not path.exists():
        raise SystemExit(f'Missing {path}. Put this script beside all three sets of CSV files.')
    data=np.atleast_1d(np.genfromtxt(path,names=True,delimiter=',',encoding='utf-8-sig'))
    if not len(data) or any(not np.isfinite(data[k]).all() for k in data.dtype.names):
        raise SystemExit(f'Invalid data in {path}')
    return data

fig,axes=plt.subplots(2,3,figsize=(13,7),layout='constrained')
fig.suptitle('NACA 0012   /   Mach 0.5   /   8 degrees   /   Fine grid',fontsize=15)
results=[]
for t,color in zip((16,24,32),('#687583','#d06a18','#006a83')):
    prefix='fine_8deg'+('' if t==16 else f'_t{t}')
    f,h,r=[load(prefix,k) for k in ('flow','forces','residuals')]
    if (f['pressure']<=0).any() or (f['density']<=0).any():
        raise SystemExit('Nonpositive pressure or density in '+prefix)
    metrics={'t':t,'peak_M':f['mach'].max(),'cells_M_gt_1':int(sum(f['mach']>1))}
    print(f'\nt={t}   peak M={metrics["peak_M"]:.5f}   M>1 cells={metrics["cells_M_gt_1"]}')
    for d in (h,r):
        if abs(d['time'][-1]-t)>1e-5 or d['time'][0]>t-1.95 or np.any(np.diff(d['time'])<=0):
            raise SystemExit('Check history times in '+prefix)
    for k,d in [('cl',h),('cd',h),('rms',r),('max',r)]:
        v=d[k][d['time']>=t-2]
        metrics[k]=v[-1]
        metrics[k+'_drift']=v[-1]-v[0]
        metrics[k+'_range']=np.ptp(v)
        print(f'{k:4} end {v[-1]:.8g}   drift {v[-1]-v[0]:+.4g}   range {np.ptp(v):.4g}')
    # This mesh numbers upper surface cells from trailing edge toward nose.
    row=np.sort(f[(f['j']==0)&(f['y']>0)&(f['x']>=0)&(f['x']<=.16)],order='x')
    x,m,p,rho=[row[k] for k in ('x','mach','pressure','density')]
    if len(x)<3: raise SystemExit('Missing upper surface samples')
    # Ideal gas, gamma=1.4 and p_inf=rho_inf=1. Fixed row, not a streamline.
    s=(np.log(p)-1.4*np.log(rho))/.4
    candidates=np.flatnonzero((m[:-1]>1)&(m[1:]<=1)&(np.diff(p)>0)&(abs(np.diff(row['i']))==1))
    metrics['crossings_j0']=len(candidates)
    if len(candidates):
        q=max(candidates,key=lambda i:(p[i+1]-p[i])/np.hypot(x[i+1]-x[i],row['y'][i+1]-row['y'][i]))
        mid=(x[q]+x[q+1])/2
        metrics.update(mid_x=mid,p_ratio=p[q+1]/p[q],delta_s_R=s[q+1]-s[q])
        print(f'j=0 crossing x/c ~ {mid:.5f}   p2/p1={p[q+1]/p[q]:.4f}   delta s/R={s[q+1]-s[q]:+.5g}')
        for ax in axes[0]: ax.axvline(mid,color=color,alpha=.4,ls=':')
    else: print('No compressive sonic crossing on j=0 in the sampled interval.')
    results.append(metrics)
    for ax,y in zip(axes[0],(m,p,s)):
        ax.plot(x,y,'.-',color=color,label=f't={t}',ms=4)
    for ax,k in zip(axes[1],('cl','cd')):
        ax.plot(h['time'],h[k],color=color)
    for k,ls in [('rms','-'),('max','--')]:
        axes[1,2].semilogy(r['time'],r[k],ls,color=color,label=k if t==32 else None)
for ax,title in zip(axes.flat,['Mach','Static pressure','Entropy relative to freestream / R','Lift coefficient','Pressure drag coefficient','Residuals']):
    ax.set_title(title)
    ax.grid(alpha=.22)
for ax in axes[0]: ax.set_xlabel('Upper row j=0, x/c')
for ax in axes[1]: ax.set_xlabel('Simulation time'); ax.set_xlim(14,32)
axes[0,0].axhline(1,color='black',ls='--',lw=.8)
axes[0,0].legend()
axes[1,2].legend()
with (out/'summary.csv').open('w',newline='') as file:
    writer=csv.DictWriter(file,fieldnames=list(dict.fromkeys(k for row in results for k in row)))
    writer.writeheader()
    writer.writerows(results)
fig.savefig(out/'comparison.png',dpi=180)
print('\nDrift and range use the final two time units of each run.')
print('Dotted lines mark adjacent-cell crossings. Numerical dissipation also changes entropy.')
print('Saved summary.csv and comparison.png in',out)
plt.show()
