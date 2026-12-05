from pathlib import Path
from PIL import Image
import numpy as np
import matplotlib.pyplot as plt

figures = Path(__file__).resolve().parent / "figures"


def combine_images(files, titles, output):
    images = [Image.open(figures / file).convert("RGB") for file in files]
    bounds = []
    for image in images:
        arr = np.array(image)

        mask = np.any(arr < 235, axis=2)
        y, x = np.where(mask)

        bounds.append([x.min(), y.min(), x.max() + 1, y.max() + 1])
    margin = 60

    crop = (
        max(0, min(b[0] for b in bounds) - margin),
        max(0, min(b[1] for b in bounds) - margin),
        min(images[0].width, max(b[2] for b in bounds) + margin),
        min(images[0].height, max(b[3] for b in bounds) + margin),
    )

    fig, axes = plt.subplots(2, 2, figsize=(8, 8))

    for ax, image, title in zip(axes.flat, images, titles):
        ax.imshow(image.crop(crop))
        ax.set_title(title, loc="left", fontsize=12, fontweight="bold")
        ax.axis("off")

    fig.tight_layout()

    for extension in ["png", "pdf"]:
        fig.savefig(
            figures / f"{output}.{extension}",
            dpi=300,
            bbox_inches="tight",
            facecolor="white",
        )

    plt.close(fig)
    print(f"Saved {output}")


combine_images(
    [
        "pymol_apo_helices.png",
        "pymol_calcium_helices.png",
        "pymol_bound_helices.png",
        "pymol_overlay.png",
    ],
    [
        "A  Calcium-free (1SPY)",
        "B  Calcium-bound (1AP4)",
        "C  Calcium + TnI (1MXL)",
        "D  Structural superposition",
    ],
    "figure5_structural_conformations",
)

combine_images(
    [
        "pymol_apo_patch.png",
        "pymol_calcium_patch.png",
        "pymol_bound_patch.png",
        "pymol_bound_with_tni.png",
    ],
    [
        "A  Calcium-free (1SPY)",
        "B  Calcium-bound (1AP4)",
        "C  TnI removed (1MXL)",
        "D  TnI retained (1MXL)",
    ],
    "figure6_binding_interface",
)

print("\nAll combined figures generated.")
