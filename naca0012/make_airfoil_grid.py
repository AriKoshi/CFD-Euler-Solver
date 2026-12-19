import numpy as np
import argparse


parser = argparse.ArgumentParser(description="Generate a NACA 0012 O-grid")
parser.add_argument("Nt", type=int, help="Even circumferential cell count")
parser.add_argument("Nr", type=int, help="Radial cell count")
parser.add_argument("--plot", action="store_true", help="Save mesh PNG")
args = parser.parse_args()
Nt, Nr = args.Nt, args.Nr
if Nt < 8 or Nt % 2 or Nr < 2:
    parser.error("Use even Nt >= 8 and Nr >= 2.")
stem = f"mesh_{Nt}x{Nr}"



thickness = 0.12
radius = 6.0

# Generate NACA 0012 surface
theta = np.linspace(0, 2*np.pi, 20001)

xc = 0.5 * (1.0 + np.cos(theta))

yt = 5.0 * thickness * (
    0.2969 * np.sqrt(xc)
    - 0.1260 * xc
    - 0.3516 * xc**2
    + 0.2843 * xc**3
    - 0.1036 * xc**4
)

ys = np.sign(np.sin(theta)) * yt
ys[0] = 0.0
ys[-1] = 0.0

# Redistribute surface points by arc length
arc = np.concatenate((
    [0.0],
    np.cumsum(
        np.hypot(np.diff(xc), np.diff(ys))
    )
))

s = np.linspace(0, arc[-1], Nt + 1)

wall = np.column_stack((
    np.interp(s, arc, xc),
    np.interp(s, arc, ys)
))

wall[-1] = wall[0]

# Generate the circular farfield boundary
angle = np.linspace(0, 2*np.pi, Nt + 1)

farfield = np.column_stack((
    0.5 + radius * np.cos(angle),
    radius * np.sin(angle)
))

farfield[-1] = farfield[0]

# Concentrate mesh cells near the airfoil
eta = np.linspace(0, 1, Nr + 1)

stretch = np.expm1(3 * eta) / np.expm1(3)

nodes = (
    wall[None, :, :] * (1 - stretch[:, None, None])
    + farfield[None, :, :] * stretch[:, None, None]
)

# Calculate quadrilateral cell areas
corners = np.stack([
    nodes[:-1, :-1],
    nodes[1:, :-1],
    nodes[1:, 1:],
    nodes[:-1, 1:]
], axis=2)

X = corners[..., 0]
Y = corners[..., 1]

areas = 0.5 * np.sum(
    X * np.roll(Y, -1, axis=2)
    - Y * np.roll(X, -1, axis=2),
    axis=2
)

# Verify mesh quality
print("NACA 0012 BODY-FITTED MESH")
print("Total cells:", Nt * Nr)
print("Total vertices:", (Nt + 1) * (Nr + 1))
print("Minimum cell area:", areas.min())
print("Maximum cell area:", areas.max())
print("Invalid cells:", np.sum(areas <= 0))
print("Airfoil thickness:", np.ptp(wall[:, 1]))

if not np.isfinite(areas).all() or np.any(areas <= 0):
    raise ValueError("Mesh has invalid cells")
# Export mesh coordinates
J, I = np.indices((Nr + 1, Nt + 1))

mesh_data = np.column_stack([
    I.ravel(),
    J.ravel(),
    nodes[..., 0].ravel(),
    nodes[..., 1].ravel()
])

np.savetxt(
    stem + ".csv",
    mesh_data,
    delimiter=",",
    header="i,j,x,y",
    comments="",
    fmt=["%d", "%d", "%.12e", "%.12e"]
)

print("Saved", stem + ".csv")
if not args.plot:
    raise SystemExit(0)
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
fig, axes = plt.subplots(1, 2, figsize=(14, 6))

for ax in axes:

    for j in range(Nr + 1):

        ax.plot(
            nodes[j, :, 0],
            nodes[j, :, 1],
            color="gray",
            linewidth=0.35
        )

    for i in range(Nt + 1):

        ax.plot(
            nodes[:, i, 0],
            nodes[:, i, 1],
            color="gray",
            linewidth=0.35
        )

    ax.fill(wall[:, 0], wall[:, 1], color="black")
    ax.set_aspect("equal")
    ax.set_xlabel("X")
    ax.set_ylabel("Y")

axes[0].set_title("Full O-Grid Mesh")

axes[1].set_title("Near-Airfoil Mesh")
axes[1].set_xlim(-0.15, 1.15)
axes[1].set_ylim(-0.35, 0.35)

plt.tight_layout()
plt.savefig(stem + ".png", dpi=300)
plt.close(fig)
