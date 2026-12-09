import numpy as np
import matplotlib.pyplot as plt
import os

# Create a folder for the figures
os.makedirs("figures", exist_ok=True)


# 1. DEFINE THE ORIGINAL MATRIX AND RIGHT-HAND-SIDE VECTOR

A = np.array([
    [ 4.0, -1.0,  0.0],
    [-1.0,  4.0, -1.0],
    [ 0.0, -1.0,  4.0]
])

b = np.array([1.0, 2.0, 3.0])


# 2. ILU(0) FACTORIZATION

L = np.array([
    [1.0,       0.0,      0.0],
    [-0.25,     1.0,      0.0],
    [0.0,      -4.0/15.0, 1.0]
])

U = np.array([
    [4.0, -1.0,  0.0],
    [0.0,  3.75, -1.0],
    [0.0,  0.0,  56.0/15.0]
])


# 3. FORWARD SUBSTITUTION: Lz = b

z = np.linalg.solve(L, b)


# 4. BACKWARD SUBSTITUTION: Ux = z

x = np.linalg.solve(U, z)


# 5. CALCULATE THE RESIDUAL

Ax = A @ x

residual_vector = b - Ax

residual_norm = np.linalg.norm(residual_vector)

# Compare against the exact solution
exact_solution = np.linalg.solve(A, b)


# 6. PRINT NUMERICAL RESULTS

print("\nORIGINAL MATRIX A:")
print(A)

print("\nLOWER TRIANGULAR MATRIX L:")
print(L)

print("\nUPPER TRIANGULAR MATRIX U:")
print(U)

print("\nRIGHT-HAND-SIDE VECTOR b:")
print(b)

print("\nFORWARD SUBSTITUTION: Lz = b")
print("Intermediate vector z:")
print(z)

print("\nBACKWARD SUBSTITUTION: Ux = z")
print("Final solution x:")
print(x)

print("\nEXACT SOLUTION FROM NUMPY:")
print(exact_solution)

print("\nRESIDUAL VECTOR b - Ax:")
print(residual_vector)

print("\nRESIDUAL NORM:")
print(residual_norm)


# 7. FUNCTION TO PLOT MATRICES AS HEATMAPS

def plot_matrix(ax, matrix, title):

    image = ax.imshow(
        matrix,
        cmap="coolwarm",
        interpolation="nearest"
    )

    ax.set_title(title)
    ax.set_xlabel("Column")
    ax.set_ylabel("Row")

    ax.set_xticks(range(matrix.shape[1]))
    ax.set_yticks(range(matrix.shape[0]))

    # Display numerical values inside each cell
    for i in range(matrix.shape[0]):
        for j in range(matrix.shape[1]):

            ax.text(
                j, i,
                f"{matrix[i, j]:.3f}",
                ha="center",
                va="center",
                color="black"
            )

    plt.colorbar(image, ax=ax, fraction=0.046, pad=0.04)


# 8. VISUALIZE A, L, AND U

fig, axes = plt.subplots(1, 3, figsize=(15, 5))

plot_matrix(axes[0], A, "Original Matrix A")
plot_matrix(axes[1], L, "Lower Triangular Matrix L")
plot_matrix(axes[2], U, "Upper Triangular Matrix U")

fig.suptitle(
    "ILU(0) Factorization",
    fontsize=16
)

plt.tight_layout()

# Save figure
fig.savefig(
    "figures/ILU0_Factorization.png",
    dpi=300,
    bbox_inches="tight"
)

plt.show()


# 9. VISUALIZE THE VECTORS DURING SUBSTITUTION

fig, axes = plt.subplots(1, 3, figsize=(14, 5))

vectors = [b, z, x]

titles = [
    "Original RHS Vector b",
    "Forward Substitution: z",
    "Backward Substitution: x"
]

for ax, vector, title in zip(axes, vectors, titles):

    ax.bar(
        range(len(vector)),
        vector
    )

    ax.set_title(title)
    ax.set_xlabel("Vector Index")
    ax.set_ylabel("Value")

    ax.set_xticks(range(len(vector)))

    for i, value in enumerate(vector):

        ax.text(
            i,
            value + 0.03,
            f"{value:.4f}",
            ha="center"
        )

fig.suptitle(
    "Vector Changes During ILU Application",
    fontsize=16
)

plt.tight_layout()

# Save figure
fig.savefig(
    "figures/ILU_Vector_Substitution.png",
    dpi=300,
    bbox_inches="tight"
)

plt.show()


# 10. VISUALIZE THE RESIDUAL

fig, ax = plt.subplots(figsize=(7, 5))

ax.bar(
    range(len(residual_vector)),
    residual_vector
)

ax.axhline(0, linewidth=1)

ax.set_title(
    f"Residual Vector: b - Ax\n"
    f"Residual Norm = {residual_norm:.3e}"
)

ax.set_xlabel("Vector Index")
ax.set_ylabel("Residual")

ax.set_xticks(range(len(residual_vector)))

plt.tight_layout()

# Save figure
fig.savefig(
    "figures/ILU_Residual.png",
    dpi=300,
    bbox_inches="tight"
)

plt.show()


# 11. CONFIRM SAVED FIGURES

print("\nFIGURES SAVED SUCCESSFULLY:")
print("figures/ILU0_Factorization.png")
print("figures/ILU_Vector_Substitution.png")
print("figures/ILU_Residual.png")