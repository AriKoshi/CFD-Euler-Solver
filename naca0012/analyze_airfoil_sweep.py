"""Run beside airfoil_*deg_t16_*.csv. Uses NumPy and Matplotlib."""
import csv
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parent
angles = [0, 2, 4, 6, 8]
out = root / "sweep_analysis"
out.mkdir(exist_ok=True)
colors = ["#45546a", "#007c83", "#2563c1", "#933a95", "#ce511c"]
plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.alpha": .22, "font.size": 10})

def read(prefix, kind, columns):
    file = root / f"{prefix}_{kind}.csv"
    if not file.is_file():
        raise ValueError(f"Missing {file.name}")
    arr = np.atleast_1d(np.genfromtxt(file, names=True, delimiter=","))
    if len(arr) < 2 or not set(columns.split()).issubset(arr.dtype.names):
        raise ValueError(f"Check rows and column names in {file.name}")
    if any(not np.isfinite(arr[k]).all() for k in arr.dtype.names):
        raise ValueError(f"Nonfinite data in {file.name}")
    if "time" in arr.dtype.names:
        if np.any(np.diff(arr["time"]) <= 0) or abs(arr["time"][-1]-16)>1e-7:
            raise ValueError(f"Check time sequence and final time in {file.name}")
    return arr

def reference(alpha):
    # Thin-airfoil slope with Prandtl-Glauert correction, for context only.
    return 2*np.pi*np.radians(alpha)/np.sqrt(1-.5**2)

fig, axes = plt.subplots(2, 2, figsize=(12, 8), layout="constrained")
fig.suptitle("NACA 0012   |   Mach 0.5   |   Euler solver at t = 16", fontsize=16)
lift, drag, polar, pressure = axes.flat
hist, h = plt.subplots(3, 1, figsize=(10, 8), sharex=True, layout="constrained")
hist.suptitle("Final two simulation time units   |   Force and residual histories", fontsize=15)
rows = []
print("Ranges are sampled maximum minus minimum from t = 14 to 16.")
print(" deg       CL          CD       CL range    CD range    RMS at 16    peak Mach")
for angle, color in zip(angles, colors):
    prefix = f"airfoil_{angle}deg_t16"
    try:
        f = read(prefix, "forces", "time cl cd max_cp")
        r = read(prefix, "residuals", "time rms")
        w = read(prefix, "wall", "i x cp normal_x normal_y length")
        field = read(prefix, "flow", "i j mach")
        if len(field)!=10240 or len(w)!=160:
            raise ValueError("Expected 10240 cells and 160 wall faces")
        if min(f['time'][0],r['time'][0]) < 0 or max(f['time'][0],r['time'][0])>14:
            raise ValueError("Need histories covering t = 14 to 16")
        w = np.sort(w, order="i")
        if not np.array_equal(w["i"],np.arange(160)):
            raise ValueError("Missing or repeated wall index")
        # Independent force integration from the wall CSV, chord = 1.
        fx,fy = [np.sum(w["cp"]*w["length"]*w[n]) for n in ("normal_x","normal_y")]
        a = np.radians(angle)
        cl,cd = f["cl"][-1],f["cd"][-1]
        check = [fy*np.cos(a)-fx*np.sin(a),fx*np.cos(a)+fy*np.sin(a)]
        if not np.allclose(check,[cl,cd],atol=1e-8,rtol=1e-7):
            raise ValueError("Wall and force files disagree. Check case names")
        late = f[f["time"]>=14]
        if len(late)<5:
            raise ValueError("Too few samples in the final two time units")
    except (ValueError, OSError, IndexError) as exc:
        print(f"Skipping {angle} deg. {exc}")
        continue
    dl,dd = np.ptp(late["cl"]),np.ptp(late["cd"])
    peak = np.max(field["mach"])
    rms = r["rms"][-1]
    print(f"{angle:4d}  {cl:10.6f}  {cd:10.6f}  {dl:10.3g}  {dd:10.3g}  {rms:10.3g}  {peak:10.4f}")
    rows.append([angle,cl,cd,reference(angle),cl-reference(angle),dl,dd,
                 late["cl"][-1]-late["cl"][0],late["cd"][-1]-late["cd"][0],
                 rms,peak,np.min(w["cp"]),np.max(w["cp"]),len(late)])
    for part,style in [(w[:80],"-"),(w[80:],"--")]:
        pressure.plot(part["x"],part["cp"],style,color=color,lw=1.6,
                      label=f"{angle}°" if style=="-" else None)
    for ax,key in zip(h[:2],["cl","cd"]):
        ax.plot(late["time"],late[key],color=color,label=f"{angle}°")
    m = r["time"]>=14
    h[2].semilogy(r["time"][m],r["rms"][m],color=color)
if not rows:
    raise SystemExit("No usable cases. Put this script in the folder with your solver CSV files.")
with (out/"sweep_summary.csv").open("w",newline="") as fp:
    writer=csv.writer(fp)
    writer.writerow("degrees,CL,CD,CL_linear_reference,CL_minus_reference,CL_range,CD_range,CL_end_minus_start,CD_end_minus_start,RMS_final,max_cell_Mach,Cp_min,Cp_max,window_samples".split(","))
    writer.writerows(rows)
a,cl,cd=np.asarray(rows).T[:3]
lift.plot(a,cl,"o-",color="#145b8e",label="Computed")
lift.plot(angles,reference(angles),"--",color="#69778a",label="Linear theory + PG correction")
lift.legend(frameon=False)
drag.plot(a,cd,"o-",color="#007c83")
polar.plot(cd,cl,"o-",color="#933a95")
for x,y,t in zip(cd,cl,a):
    polar.annotate(f"{int(t)}°",(x,y),xytext=(6,0),textcoords="offset points")
polar.margins(x=.16)
pressure.invert_yaxis()
pressure.legend(ncol=3,fontsize=9,frameon=False)
for ax,title,x,y in [(lift,"Lift curve","Angle (degrees)","CL"),
                     (drag,"Computed pressure drag","Angle (degrees)","CD"),
                     (polar,"Numerical drag polar","CD","CL"),
                     (pressure,"Upper surface solid / lower dashed","x/c","Cp")]:
    ax.set(title=title,xlabel=x,ylabel=y)
for ax in (lift,drag):
    ax.set_xticks(angles)
for ax,lab in zip(h,["CL","CD","RMS residual"]):
    ax.set(ylabel=lab,xlim=(14,16))
h[0].legend(ncol=5,frameon=False)
h[2].set_xlabel("Simulation time")
fig.savefig(out/"aerodynamics.png",dpi=200)
hist.savefig(out/"convergence.png",dpi=200)
print(f"Processed {len(rows)}/5 cases. Saved results in {out}")
plt.show()
