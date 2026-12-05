from pathlib import Path
from pymol import cmd

structures = {
    "apo": ("1SPY", 36, "A"),
    "calcium": ("1AP4", 23, "A"),
    "bound": ("1MXL", 20, "C"),
}

patch = "20+23+24+26+27+36+41+44+48+57+60+77+80+81"
helices = {"A": "14-25", "B": "38-47", "C": "54-64", "D": "74-85"}


def make_figures(root="."):
    root = Path(root).expanduser().resolve()
    figures = root / "figures"
    figures.mkdir(exist_ok=True)
    cmd.delete("all")
    cmd.set_color("apo_blue", [0.298, 0.471, 0.659])
    cmd.set_color("calcium_teal", [0.165, 0.616, 0.561])
    cmd.set_color("bound_orange", [0.886, 0.545, 0.259])
    cmd.set_color("tni_purple", [0.580, 0.404, 0.741])
    cmd.set_color("patch_gold", [0.95, 0.65, 0.15])

    colors = {"apo": "apo_blue", "calcium": "calcium_teal", "bound": "bound_orange"}

    for name, (pdb, model, chain) in structures.items():
        cmd.load(str(root / "data" / f"{pdb}.pdb"), "temp")

        cmd.create(name, "temp", model, 1)
        cmd.delete("temp")

        cmd.remove(f"{name} and hydro")
        cmd.remove(f"{name} and solvent")
        cmd.create(f"surf_{name}", f"{name} and chain {chain} and polymer.protein")

        print(f"Loaded {pdb}, model {model}, chain {chain}")
    reference = "apo and chain A and resi 1-89 and name N+CA+C+O"

    for name, (_, _, chain) in structures.items():

        if name == "apo":
            continue

        mobile = f"{name} and chain {chain} " "and resi 1-89 and name N+CA+C+O"

        result = cmd.align(mobile, reference, cycles=0, mobile_state=1, target_state=1)

        print(f"{name}: RMSD = {result[0]:.4f} A")
        print(f"Aligned atoms: {result[1]}")

        assert result[1] == 356

        cmd.align(
            f"surf_{name} and name N+CA+C+O",
            reference,
            cycles=0,
            mobile_state=1,
            target_state=1,
        )
    cmd.bg_color("white")
    cmd.set("orthoscopic", 1)
    cmd.set("ray_shadows", 0)
    cmd.set("antialias", 2)
    cmd.set("ray_opaque_background", 1)
    cmd.set("specular", 0.15)
    cmd.set("surface_quality", 2)

    def save_image(filename):
        cmd.png(str(figures / filename), width=1800, height=1400, dpi=300, ray=1)

        print(f"Saved {filename}")

    cmd.hide("everything", "all")
    cmd.disable("all")

    for name, (_, _, chain) in structures.items():
        cmd.enable(name)
        cmd.show("cartoon", f"{name} and chain {chain}")
        cmd.color(colors[name], name)

    cmd.orient("apo or calcium or bound")
    cmd.zoom("apo or calcium or bound", buffer=1)

    overlay_view = cmd.get_view()

    save_image("pymol_overlay.png")
    cmd.save(str(figures / "troponin_overlay.pse"))

    for name, (_, _, chain) in structures.items():
        cmd.disable("all")
        cmd.hide("everything", "all")
        cmd.enable(name)

        tnc = f"{name} and chain {chain}"

        cmd.show("cartoon", tnc)
        cmd.color(colors[name], tnc)

        for helix, residues in helices.items():
            start, end = map(int, residues.split("-"))
            midpoint = (start + end) // 2

            cmd.label(f"{tnc} and resi {midpoint} and name CA", f'"{helix}"')

        cmd.set("label_color", "black")
        cmd.set("label_size", 26)
        cmd.set("label_outline_color", "white")
        cmd.set("label_position", [0, 0, 5])
        cmd.set_view(overlay_view)

        save_image(f"pymol_{name}_helices.png")

        cmd.hide("labels", "all")

    cmd.orient(f"surf_bound and resi {patch}")
    cmd.zoom("surf_apo or surf_calcium or surf_bound", buffer=4)

    surface_view = cmd.get_view()

    for name in structures:
        cmd.disable("all")
        cmd.hide("everything", "all")

        surface = f"surf_{name}"

        cmd.enable(surface)
        cmd.show("surface", surface)
        cmd.color("gray80", surface)
        cmd.color("patch_gold", f"{surface} and resi {patch}")

        cmd.set_view(surface_view)

        save_image(f"pymol_{name}_patch.png")

    cmd.enable("bound")
    cmd.hide("everything", "bound")
    cmd.show("cartoon", "bound and chain I")
    cmd.color("tni_purple", "bound and chain I")

    cmd.set_view(surface_view)

    save_image("pymol_bound_with_tni.png")
    cmd.save(str(figures / "troponin_interface.pse"))

    print("\nAll PyMOL figures generated.")


cmd.extend("make_figures", make_figures)
