"""NACA 0012, Mach 0.5. Run from CFD_Solver with Python, NumPy and Matplotlib."""
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

root=Path(__file__).resolve().parent
src=root/'sweep_analysis'/'sweep_summary.csv'
out=root/'lift_comparison'
if not src.exists():
    raise SystemExit(f'Missing {src}. Save compare_lift.py in CFD_Solver.')
d=np.atleast_1d(np.genfromtxt(src,names=True,delimiter=',',encoding='utf-8-sig'))
d=np.sort(d,order='degrees')
x,y=d['degrees'],d['CL']
if not np.array_equal(x,[0,2,4,6,8]) or not np.isfinite(y).all():
    raise SystemExit('Expected one finite CL at each angle 0, 2, 4, 6 and 8 degrees.')
out.mkdir(exist_ok=True)
pg=2*np.pi*np.pi/180/np.sqrt(1-.5**2)
slope,intercept=np.polyfit(x[:3],y[:3],1)
early=(y[1]-y[0])/2
# Visual reading only. Do not extrapolate into an experimental CL curve.
ref=.13
print(f'0-4 deg fitted slope {slope:.6f}/deg; 0-2 deg slope {early:.6f}/deg')
print(f'Thin airfoil with Prandtl-Glauert {pg:.6f}/deg; fit difference {100*(slope/pg-1):+.2f}%')
print('NASA TM 86777, Fig. 4: roughly 0.13/deg by eye, no exact experimental error inferred.')
np.savetxt(out/'lift.csv',np.column_stack([x,y,pg*x,y-pg*x]),delimiter=',',
           header='degrees,CL_Euler,CL_linear_PG,CL_minus_linear_PG',comments='',fmt='%.9g')
plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False})
fig,(a,b)=plt.subplots(1,2,figsize=(12,5.4),gridspec_kw={'width_ratios':[1.25,1]})
fig.subplots_adjust(left=.08,right=.95,top=.76,bottom=.25,wspace=.38)
fig.text(.06,.91,'NACA 0012    /    Lift at Mach 0.5',fontsize=19,weight='bold',color='#163853')
fig.text(.06,.845,'Euler solver   •   10,240 cells   •   t = 16   •   Same mesh for all five angles',color='#455767')
a.plot(x,y,'o-',lw=2.3,color='#126a8c',label='Computed lift')
a.plot(x,x*pg,'--',color='#b54c1e',lw=2,label='Linear theory + PG correction')
a.set(xlabel='Angle of attack (degrees)',ylabel='Lift coefficient',xticks=x)
a.legend(frameon=False,loc='upper left',fontsize=10)
a.grid(alpha=.18)
for i,(val,name,col) in enumerate([(slope,'Euler fit, 0–4°','#126a8c'),(early,'Euler, 0–2°','#126a8c'),(pg,'Linear theory + PG','#b54c1e'),(ref,'NASA Fig. 4, visual estimate','#475866')]):
    b.scatter(val,3-i,s=65,color=col,marker='D' if i==3 else 'o')
    b.text(.006,3-i,name,va='center',fontsize=10)
    b.text(val+.005,3-i,f'{val:.4f}' if i!=3 else '≈0.13',va='center',fontsize=10,color=col)
b.set(xlim=(0,max(.17,slope+.04,early+.04)),ylim=(-.5,3.5),yticks=[],xlabel='Lift slope per degree',xticks=[0,.04,.08,.12,.16])
b.grid(axis='x',alpha=.18)
b.spines['left'].set_visible(False)
fig.text(.06,.09,'Source: McCroskey & Baeder (1985), NASA TM 86777, Fig. 4, upper left. The experiment is shown only as a slope estimate.',fontsize=9,color='#465769')
fig.text(.06,.045,'PG = Prandtl–Glauert. The linear approximation is most useful at small angles. The comparison does not assess drag or shock position.',fontsize=9,color='#465769')
fig.savefig(out/'lift.png',dpi=200)
print('Saved',out)
plt.show()
