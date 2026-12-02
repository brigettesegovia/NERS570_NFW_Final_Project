
import numpy as np
import matplotlib.pyplot as plt


# MESH PARAMETERS

nx = 6
ny = 7
nz = 8

L = 5.0

dx = L / (nx - 1)
dy = L / (ny - 1)
dz = L / (nz - 1)


# Particle data from test_pic.cpp
particles = [
    {
        "mass": 8.0,
        "pos": np.array([1.25, 2.5, 3.75])
    },
    {
        "mass": 4.0,
        "pos": np.array([0.0, 0.5, 0.75])
    }
]


# CIC PARTICLE ASSIGNMENT

def cic_assignment(position):

    gx = position[0] / dx
    gy = position[1] / dy
    gz = position[2] / dz

    i, j, k = int(np.floor(gx)), int(np.floor(gy)), int(np.floor(gz))

    u = gx - np.floor(gx)
    v = gy - np.floor(gy)
    w = gz - np.floor(gz)

    wx = [1.0 - u, u]
    wy = [1.0 - v, v]
    wz = [1.0 - w, w]

    contributions = []

    for a in range(2):
        for b in range(2):
            for c in range(2):

                ni = i + a
                nj = j + b
                nk = k + c

                if not (0 <= ni < nx and
                        0 <= nj < ny and
                        0 <= nk < nz):
                    continue

                weight = wx[a] * wy[b] * wz[c]

                contributions.append(
                    (ni, nj, nk, weight)
                )

    return contributions


# GRID POINT VOLUMES

def grid_volume(i, j, k):

    boundary_count = 0

    if i == 0 or i == nx - 1:
        boundary_count += 1

    if j == 0 or j == ny - 1:
        boundary_count += 1

    if k == 0 or k == nz - 1:
        boundary_count += 1

    return (dx * dy * dz) / (2**boundary_count)


# CALCULATE MESH DENSITY

density = np.zeros((nx, ny, nz))

for particle in particles:

    mass = particle["mass"]
    position = particle["pos"]

    contributions = cic_assignment(position)

    for i, j, k, weight in contributions:

        volume = grid_volume(i, j, k)

        density[i, j, k] += mass * weight / volume


print("Total particle mass:",
      sum(p["mass"] for p in particles))

print("Total deposited mass:",
      np.sum([
          density[i, j, k] * grid_volume(i, j, k)
          for i in range(nx)
          for j in range(ny)
          for k in range(nz)
      ]))


# PLOT 1: 3D CIC ASSIGNMENT

particle = particles[0]
position = particle["pos"]
mass = particle["mass"]

contributions = cic_assignment(position)

fig = plt.figure(figsize=(10, 8))
ax = fig.add_subplot(111, projection="3d")

# Plot all mesh points
x_grid = np.linspace(0, L, nx)
y_grid = np.linspace(0, L, ny)
z_grid = np.linspace(0, L, nz)

X, Y, Z = np.meshgrid(
    x_grid, y_grid, z_grid, indexing="ij"
)

ax.scatter(
    X.flatten(), Y.flatten(), Z.flatten(),
    color="lightgray", s=12, alpha=0.25,
    label="Mesh points"
)

# Extract CIC contributions
points = np.array([
    [i * dx, j * dy, k * dz]
    for i, j, k, weight in contributions
])

weights = np.array([
    weight for i, j, k, weight in contributions
])

# Plot neighboring grid points
scatter = ax.scatter(
    points[:, 0], points[:, 1], points[:, 2],
    c=weights,
    s=100 + 1200 * weights,
    cmap="viridis",
    edgecolors="black",
    label="CIC grid points"
)

# Plot particle
ax.scatter(
    position[0], position[1], position[2],
    color="red", marker="*", s=300,
    edgecolors="black", label="Particle"
)

# Connect particle to its neighboring grid points
for point in points:
    ax.plot(
        [position[0], point[0]],
        [position[1], point[1]],
        [position[2], point[2]],
        color="gray", linestyle="--", alpha=0.5
    )

fig.colorbar(scatter, ax=ax, label="CIC weight", shrink=0.7)

ax.set_xlabel("X")
ax.set_ylabel("Y")
ax.set_zlabel("Z")

ax.set_title("3D Cloud-in-Cell Particle Assignment")

ax.legend()

plt.tight_layout()
plt.savefig("pic_cic_assignment.png", dpi=200)


# PLOT 2: 3D DENSITY DISTRIBUTION

fig = plt.figure(figsize=(10, 8))
ax = fig.add_subplot(111, projection="3d")

# Find grid points with nonzero density
indices = np.where(density > 0)

x = indices[0] * dx
y = indices[1] * dy
z = indices[2] * dz

rho = density[indices]

scatter = ax.scatter(
    x, y, z,
    c=rho,
    s=80 + 400 * rho / np.max(rho),
    cmap="inferno",
    edgecolors="black"
)

fig.colorbar(scatter, ax=ax, label="Density", shrink=0.7)

ax.set_xlabel("X")
ax.set_ylabel("Y")
ax.set_zlabel("Z")

ax.set_title("3D Mesh Density Distribution")

plt.tight_layout()
plt.savefig("pic_density_3d.png", dpi=200)


# PLOT 3: 2D DENSITY SLICES

fig, axes = plt.subplots(1, 3, figsize=(15, 5))

# Select central slices
mid_x = nx // 2
mid_y = ny // 2
mid_z = nz // 2

slices = [
    (
        density[:, :, mid_z].T,
        "XY Slice",
        "X", "Y",
        [0, L, 0, L]
    ),
    (
        density[:, mid_y, :].T,
        "XZ Slice",
        "X", "Z",
        [0, L, 0, L]
    ),
    (
        density[mid_x, :, :].T,
        "YZ Slice",
        "Y", "Z",
        [0, L, 0, L]
    )
]

for ax, (data, title, xlabel, ylabel, extent) in zip(axes, slices):

    im = ax.imshow(
        data,
        origin="lower",
        extent=extent,
        interpolation="nearest",
        cmap="inferno",
        aspect="auto"
    )

    ax.set_title(title)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)

    fig.colorbar(im, ax=ax, label="Density")

fig.suptitle("2D Slices Through the Mesh Density Field")

plt.tight_layout()
plt.savefig("pic_density_slices.png", dpi=200)
plt.show()

print("\nPlots saved successfully!")
