"""Standalone PyMOL entry point. No CHEMSMART installation needed in PyMOL."""

import json
import math
import os
import runpy
from pathlib import Path


def match_atoms(rows, atoms):
    """Match loaded XYZ by element and coordinates even if PyMOL reorders it."""
    remaining = {atom.index: atom for atom in atoms}
    indices = []
    for _, label, _, *xyz in rows:
        symbol = label.rstrip("0123456789")
        if symbol in ("D", "T"):
            symbol = "H"
        matches = [
            i
            for i, atom in remaining.items()
            if atom.symbol == symbol and math.dist(atom.coord, xyz) < 0.0001
        ]
        if len(matches) != 1:
            raise ValueError(
                f"Cannot uniquely map {label}. Check or remove the stale visualization XYZ."
            )
        indices.append(matches[0])
        del remaining[matches[0]]
    if remaining:
        raise ValueError("Unexpected extra atoms in visualization XYZ.")
    return indices


def render_labels(cmd, style, rows, indices, field):
    """Keep the group ball-and-stick style and editable heavy-atom labels."""
    runpy.run_path(style)["pymol_style"]("population")
    cmd.set("ray_opaque_background", 1)
    cmd.set("orthoscopic", 1)
    cmd.set("sphere_scale", 0.22, "population and not elem H")
    cmd.set("label_color", "black")
    cmd.set("label_color", "white", "population and elem N")
    cmd.set("label_outline_color", "white")
    cmd.set("label_size", 15)
    cmd.set("float_labels", 1)
    for index, (_, label, value, *_) in zip(indices, rows):
        selection = f"population and index {index}"
        cmd.alter(selection, f"name={label!r}; {field}={value}")
        if label.rstrip("0123456789") not in ("H", "D", "T"):
            cmd.label(selection, repr(f"{value:.2f}"))
    cmd.viewport(1063, 797)
    cmd.orient("population")
    cmd.zoom("population", buffer=0.8, complete=1)


def render(cmd, folder):
    data = json.loads((folder / "atoms.json").read_text())
    rows = data["rows"]
    field = "b" if data["mode"] == "mulliken-spin" else "partial_charge"
    cmd.load(data["source"], "population")
    model = cmd.get_model("population")
    indices = match_atoms(rows, model.atom)
    if data["style"]:
        render_labels(cmd, data["style"], rows, indices, field)
    else:
        radii = render_spheres(cmd, data, indices, field)
    cmd.save(str(folder / "map.pse"))
    if not data["png"]:
        return
    if data["display"] != "table":
        cmd.png(
            str(folder / "map.png"), width=2126, height=1594, dpi=300, ray=1
        )
        return
    render_table_model(cmd, folder, model, rows, indices, radii)


def render_spheres(cmd, data, indices, field):
    rows = data["rows"]
    cmd.hide("everything")
    cmd.show("sticks", "population")
    cmd.show("spheres", "population")
    cmd.set("stick_radius", 0.065)
    cmd.set("stick_color", "gray70")
    cmd.set_color("positive_pop", [0, 91 / 255, 171 / 255])
    cmd.set_color("negative_pop", [199 / 255, 0, 0])
    cmd.set_color("zero_pop", [77 / 255] * 3)
    radii = []
    for index, (_, label, value, *_) in zip(indices, rows):
        selection = f"population and index {index}"
        radius = 0.105 + 0.21 * math.sqrt(abs(value))
        radii.append(radius)
        cmd.alter(selection, f"name={label!r}; {field}={value}; vdw={radius}")
        cmd.color(
            (
                "positive_pop"
                if value > 0
                else "negative_pop" if value < 0 else "zero_pop"
            ),
            selection,
        )
        if data["display"] == "table":
            cmd.label(selection, repr(f"{label} {value:+.4f}"))
    cmd.hide("labels")
    cmd.rebuild()
    cmd.bg_color("white")
    cmd.set("opaque_background", 1)
    cmd.set("orthoscopic", 1)
    table = data["display"] == "table"
    cmd.viewport(*((1400, 1400) if table else (1063, 797)))
    cmd.orient("population")
    cmd.zoom("population", buffer=1.2, complete=1)
    return radii


def render_table_model(cmd, folder, model, rows, indices, radii):
    lookup = {index: i for i, index in enumerate(indices)}
    bonds = [
        [lookup[model.atom[j].index] for j in bond.index]
        for bond in model.bond
    ]
    view = cmd.get_view()
    scale = 700 / (
        abs(view[11])
        * math.tan(math.radians(cmd.get_setting_float("field_of_view") / 2))
    )
    points = []
    for row, radius in zip(rows, radii):
        delta = [row[3 + i] - view[12 + i] for i in range(3)]
        x, y = [
            view[9 + j] + sum(delta[i] * view[3 * i + j] for i in range(3))
            for j in range(2)
        ]
        points.append((700 + scale * x, 700 - scale * y, scale * radius))
    cmd.png(str(folder / "model.png"), width=1400, height=1400, dpi=300, ray=1)
    (folder / "view.json").write_text(json.dumps([points, bonds]))


if __name__ in ("__main__", "pymol"):
    from pymol import cmd

    render(cmd, Path(os.environ["CHEMSMART_MAP"]))
