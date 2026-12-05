from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parent
results = root / "results"
figures = root / "figures"
figures.mkdir(exist_ok=True)

order = ["1SPY", "1AP4", "1MXL"]

labels = ["Calcium-free", "Calcium-bound", "Calcium + TnI"]

colors = ["#4C78A8", "#2A9D8F", "#E28B42"]
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 11,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.dpi": 150,
        "savefig.dpi": 300,
    }
)


def save_figure(fig, name):
    fig.tight_layout()
    fig.savefig(figures / f"{name}.png", bbox_inches="tight")
    fig.savefig(figures / f"{name}.pdf", bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {name}")


def boxplot(ax, df, column, ylabel, title):
    values = [df.loc[df["PDB"] == pdb, column].values for pdb in order]

    bp = ax.boxplot(
        values, tick_labels=labels, patch_artist=True, showmeans=True, showfliers=False
    )

    for patch, color in zip(bp["boxes"], colors):
        patch.set_facecolor(color)
        patch.set_alpha(0.45)
    rng = np.random.default_rng(279)

    for i, (group, color) in enumerate(zip(values, colors), start=1):
        jitter = rng.uniform(-0.12, 0.12, len(group))

        ax.scatter(i + jitter, group, color=color, s=13, alpha=0.65, zorder=3)

    ax.set_ylabel(ylabel)
    ax.set_title(title, loc="left", fontweight="bold")
    ax.tick_params(axis="x", rotation=20)


rmsd = pd.read_csv(results / "backbone_rmsd.csv")
angles = pd.read_csv(results / "interhelical_angles.csv")

fig, axes = plt.subplots(1, 3, figsize=(12, 4.5))

boxplot(axes[0], rmsd, "RMSD", "Backbone RMSD (Å)", "A  Backbone RMSD")

boxplot(axes[1], angles, "AB_Angle", "Angle (degrees)", "B  Helices A/B")

boxplot(axes[2], angles, "CD_Angle", "Angle (degrees)", "C  Helices C/D")
axes[1].set_ylim(75, 145)
axes[2].set_ylim(75, 145)

save_figure(fig, "figure1_structural_changes")

sasa = pd.read_csv(results / "sasa_results.csv")

fig, axes = plt.subplots(1, 2, figsize=(9, 4.5))

boxplot(axes[0], sasa, "Patch_SASA", "Patch SASA (Å²)", "A  Intrinsic patch exposure")

complexed = sasa[sasa["PDB"] == "1MXL"]
for _, row in complexed.iterrows():
    axes[1].plot(
        [1, 2],
        [row["Patch_SASA"], row["Actual_Patch_SASA"]],
        color=colors[2],
        alpha=0.25,
    )

axes[1].scatter(np.ones(len(complexed)), complexed["Patch_SASA"], color=colors[2], s=15)

axes[1].scatter(
    np.full(len(complexed), 2), complexed["Actual_Patch_SASA"], color="#666666", s=15
)

axes[1].plot(
    [1, 2],
    [complexed["Patch_SASA"].mean(), complexed["Actual_Patch_SASA"].mean()],
    color="black",
    marker="o",
    linewidth=2.5,
    label="Mean",
)

axes[1].set_xticks([1, 2], ["TnI removed", "TnI retained"])

axes[1].set_ylabel("Patch SASA (Å²)")
axes[1].set_title("B  Patch shielding by TnI", loc="left", fontweight="bold")
axes[1].legend(frameon=False)

save_figure(fig, "figure2_surface_accessibility")

matrix = pd.read_csv(results / "pairwise_rmsd_matrix.csv", index_col=0).values

disp = pd.read_csv(results / "displacement_summary.csv")

fig, axes = plt.subplots(1, 2, figsize=(12, 5))

im = axes[0].imshow(matrix, cmap="viridis", vmin=0, interpolation="nearest")

axes[0].set_xticks([19.5, 59.5, 99.5], order)
axes[0].set_yticks([19.5, 59.5, 99.5], order)

for boundary in [39.5, 79.5]:
    axes[0].axvline(boundary, color="white", lw=1)
    axes[0].axhline(boundary, color="white", lw=1)

axes[0].set_title("A  Pairwise backbone RMSD", loc="left", fontweight="bold")

fig.colorbar(im, ax=axes[0], label="RMSD (Å)")

for pdb, label, color in zip(order, labels, colors):

    subset = disp[disp["PDB"] == pdb].sort_values("Residue")

    axes[1].plot(
        subset["Residue"], subset["mean"], label=label, color=color, linewidth=1.7
    )


helices = {"A": (14, 25), "B": (38, 47), "C": (54, 64), "D": (74, 85)}

for helix, (start, end) in helices.items():
    axes[1].axvspan(start, end, color="gray", alpha=0.10)

    axes[1].text(
        (start + end) / 2,
        0.97,
        helix,
        transform=axes[1].get_xaxis_transform(),
        ha="center",
        va="top",
    )

axes[1].set_xlabel("Residue number")
axes[1].set_ylabel("Mean Cα displacement (Å)")
axes[1].set_xlim(1, 89)
axes[1].set_title("B  Residue displacement", loc="left", fontweight="bold")
axes[1].legend(
    frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=3, fontsize=9
)
save_figure(fig, "figure3_ensemble_comparison")


convergence = pd.read_csv(results / "sasa_convergence.csv")

robustness = pd.read_csv(results / "rmsd_sensitivity.csv")

fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))

for pdb, color in zip(order, colors):

    subset = convergence[convergence["PDB"] == pdb].sort_values("Sampling_Points")

    axes[0].plot(
        subset["Sampling_Points"],
        subset["Relative_Difference_Percent"],
        marker="o",
        color=color,
        label=pdb,
    )

axes[0].set_xlabel("Sampling points per atom")
axes[0].set_ylabel("Difference from 1200-point SASA (%)")
axes[0].set_xticks([100, 300, 600, 1200])
axes[0].set_title("A  SASA numerical sensitivity", loc="left", fontweight="bold")
axes[0].legend(frameon=False)

pair_labels = [
    f"{a}\n{b}" for a, b in zip(robustness["Structure_1"], robustness["Structure_2"])
]

x = np.arange(len(robustness))
width = 0.35

axes[1].bar(
    x - width / 2,
    robustness["Mean_RMSD"],
    width,
    color="#4C78A8",
    label="Residues 1–89",
)

axes[1].bar(
    x + width / 2,
    robustness["Trimmed_Mean_RMSD"],
    width,
    color="#999999",
    label="Residues 5–85",
)

axes[1].set_xticks(x, pair_labels)
axes[1].set_ylabel("Mean pairwise RMSD (Å)")
axes[1].set_title("B  Terminal residue sensitivity", loc="left", fontweight="bold")
axes[1].legend(frameon=False)

save_figure(fig, "figure4_sensitivity")

print("\nAll figures generated.")
