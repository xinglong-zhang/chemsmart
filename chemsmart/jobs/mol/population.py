"""Validated Gaussian atomic populations and publication PNG export."""

import csv
import json
import math

import numpy as np

PROPERTIES = {
    "mulliken-charge": ("mulliken_atomic_charges", "Mulliken charge"),
    "mulliken-spin": ("mulliken_spin_densities", "Mulliken spin population"),
}


def population_rows(molecule, mode):
    """Pair Gaussian center numbers with the selected geometry, never by dict order."""
    if mode not in PROPERTIES:
        raise ValueError(f"Unknown population {mode}")
    values = getattr(molecule, PROPERTIES[mode][0], None)
    geometry = getattr(molecule, "_mulliken_geometry", None)
    missing = f"Missing {mode}. Select a final Gaussian log with a matching Mulliken table."
    if not values or not geometry:
        raise ValueError(missing)
    centers, masses, header = geometry
    if mode == "mulliken-spin" and "spin densities" not in header:
        raise ValueError(missing)
    n = molecule.num_atoms
    mismatch = "Incomplete or mismatched Gaussian atom mapping. Check the final geometry and table."
    if len(centers) != n or len(values) != n or (masses and len(masses) < n):
        raise ValueError(mismatch)
    rows = []
    for i, (symbol, number, xyz, center) in enumerate(
        zip(
            molecule.symbols,
            molecule.atomic_numbers,
            molecule.positions,
            centers,
        ),
        1,
    ):
        value = values.get(f"{symbol}{i}")
        if (
            center[:2] != [str(i), str(number)]
            or not np.allclose(
                np.array(center[-3:], float), xyz, atol=1e-6, rtol=0
            )
            or value is None
            or not math.isfinite(value)
        ):
            raise ValueError(mismatch)
        if symbol == "H" and masses:
            symbol = {2: "D", 3: "T"}.get(round(float(masses[i - 1])), symbol)
        rows.append((i, f"{symbol}{i}", value, *xyz.tolist()))
    return rows


def _draw_table(folder, title, rows):
    """Place atom IDs and a signed population table beside the model."""
    from PIL import Image, ImageDraw, ImageFont

    points, bonds = json.loads((folder / "view.json").read_text())
    obstacles = points.copy()
    for first, second in bonds:
        x, y, _ = points[first]
        u, v, _ = points[second]
        obstacles.extend(
            (x + t * (u - x), y + t * (v - y), 6)
            for t in np.arange(0.1, 1, 0.1)
        )
    font = ImageFont.truetype("arial.ttf", 29)
    bold = ImageFont.truetype("arialbd.ttf", 33)
    height = max(1594, 240 + 44 * len(rows))
    page = Image.new("RGB", (2126, height), "white")
    top = (height - 1400) // 2
    with Image.open(folder / "model.png") as model:
        page.paste(model.convert("RGB"), (70, top))
    draw = ImageDraw.Draw(page)
    ink = "#4D4D4D"
    draw.text((1560, 60), title + " (e)", font=bold, fill=ink)
    for x, text, color in [
        (1560, "+ Positive", "#005BAB"),
        (1820, "- Negative", "#C70000"),
    ]:
        draw.text((x, 118), text, font=font, fill=color)
    for j, (_, label, value, *_) in enumerate(rows):
        y = 205 + j * 44
        color = "#005BAB" if value > 0 else "#C70000" if value < 0 else ink
        draw.text((1560, y), label, font=font, fill=ink, anchor="lm")
        draw.text(
            (2010, y), f"{value:+.4f}", font=font, fill=color, anchor="rm"
        )
    occupied = []
    for (_, label, *_), (x, y, r) in zip(rows, points):
        candidates = []
        for distance in (r + 36, r + 60, r + 90, r + 130):
            for angle in np.arange(0, 2 * math.pi, math.pi / 8):
                a, b = x + distance * math.cos(angle), y + distance * math.sin(
                    angle
                )
                if not (0 < a < 1400 and 0 < b < 1400):
                    continue
                clearance = min(
                    math.hypot(
                        max(abs(a - u) - 34, 0), max(abs(b - v) - 18, 0)
                    )
                    - s
                    for u, v, s in obstacles
                )
                overlap = any(
                    abs(a - u) < 76 and abs(b - v) < 40 for u, v in occupied
                )
                candidates.append(
                    (
                        overlap,
                        max(0, 3 - clearance),
                        distance,
                        -clearance,
                        a,
                        b,
                    )
                )
        *_, distance, _, a, b = min(candidates)
        occupied.append((a, b))
        if distance > r + 45:
            draw.line(
                (
                    70 + x + (a - x) * r / distance,
                    top + y + (b - y) * r / distance,
                    70 + a,
                    top + b,
                ),
                fill=ink,
                width=2,
            )
        draw.text(
            (70 + a, top + b),
            label,
            font=font,
            anchor="mm",
            fill=ink,
            stroke_width=4,
            stroke_fill="white",
        )
    page.save(folder / "map.png", dpi=(300, 300))


def _write_csv(folder, title, rows):
    with (folder / "map.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(
            [
                "gaussian_atom_index",
                "atom_label",
                title.lower().replace(" ", "_") + "_e",
                "x_angstrom",
                "y_angstrom",
                "z_angstrom",
            ]
        )
        writer.writerows(rows)


def export_population(job, folder, outputs):
    """Publish only requested files after PyMOL validates the mapping."""
    title = PROPERTIES[job.population][1]
    if ".png" in outputs and job.display == "table":
        _draw_table(folder, title, job.rows)
    if ".csv" in outputs:
        _write_csv(folder, title, job.rows)
    for suffix, destination in outputs.items():
        (folder / ("map" + suffix)).replace(destination)
