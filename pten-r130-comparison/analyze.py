"""Compare PTEN model coordinates in the phosphatase-domain frame."""

import argparse
import csv
from dataclasses import dataclass
import json
from pathlib import Path

from Bio.SeqUtils import seq1
import numpy as np


HERE = Path(__file__).resolve().parent
LOOPS = {"WPD": tuple(range(88, 99)), "P": tuple(range(123, 131)), "TI": tuple(range(160, 172))}
CORE = tuple(i for i in range(16, 186) if all(i not in loop for loop in LOOPS.values()))
VARIANTS = {"WT": "R", "R130Q": "Q", "R130P": "P"}
COLORS = {"WT": "#252F3D", "R130Q": "#006AA6", "R130P": "#C34925", "1D5R": "#71804D"}


@dataclass
class Structure:
    xyz: dict
    residues: dict
    ca_b: dict
    source: Path

    def atom(self, residue, name="CA"):
        return self.xyz[residue, name]

    def trace(self, residues):
        return np.array([self.atom(i) for i in residues])


def load(path):
    xyz, residues, ca_b, occupancy = {}, {}, {}, {}
    for line in path.read_text(encoding="ascii").splitlines():
        if not line.startswith("ATOM  ") or line[21] != "A" or line[16] not in " A":
            continue
        i = int(line[22:26])
        assert not line[26].strip(), f"Unexpected insertion code in {path}"
        atom = line[12:16].strip()
        key = (i, atom)
        fraction = float(line[54:60])
        if key in xyz and occupancy[key] >= fraction:
            continue
        occupancy[key] = fraction
        xyz[key] = np.array([float(line[j:j+8]) for j in (30, 38, 46)])
        residues[i] = seq1(line[17:20])
        if atom == "CA":
            ca_b[i] = float(line[60:66])
    assert xyz and all(np.isfinite(p).all() for p in xyz.values()), path
    return Structure(xyz, residues, ca_b, path)


def fit(model, reference, residues):
    moving, target = model.trace(residues), reference.trace(residues)
    mean_moving, mean_target = moving.mean(axis=0), target.mean(axis=0)
    u, _, vh = np.linalg.svd((moving - mean_moving).T @ (target - mean_target))
    rotation = u @ np.diag([1, 1, np.sign(np.linalg.det(u @ vh))]) @ vh
    shift = mean_target - mean_moving @ rotation
    return Structure(
        {key: point @ rotation + shift for key, point in model.xyz.items()},
        model.residues, model.ca_b, model.source,
    )


def distances(model, reference, residues, atom="CA"):
    return np.array([np.linalg.norm(model.atom(i, atom) - reference.atom(i, atom)) for i in residues])


def rms(values):
    return float(np.sqrt(np.mean(np.square(values))))


def angle(a, b, c, d):
    axis = c - b
    axis /= np.linalg.norm(axis)
    left, right = a - b, d - c
    left -= np.dot(left, axis) * axis
    right -= np.dot(right, axis) * axis
    return float(np.degrees(np.arctan2(np.dot(np.cross(axis, left), right), np.dot(left, right))))


def geometry(model):
    def gap(i, a, j, b):
        return float(np.linalg.norm(model.atom(i, a) - model.atom(j, b)))

    def torsion(*keys):
        return angle(*(model.atom(*key) for key in keys))

    return {
        "D92_130_CA_A": gap(92, "CA", 130, "CA"),
        "D92_C124_CA_A": gap(92, "CA", 124, "CA"),
        "C124_130_CA_A": gap(124, "CA", 130, "CA"),
        "D92_carboxylate_C124_SG_min_A": min(gap(92, atom, 124, "SG") for atom in ("OD1", "OD2")),
        "phi130_deg": torsion((129, "C"), (130, "N"), (130, "CA"), (130, "C")),
        "psi130_deg": torsion((130, "N"), (130, "CA"), (130, "C"), (131, "N")),
        "omega129_130_deg": torsion((129, "CA"), (129, "C"), (130, "N"), (130, "CA")),
    }


def compare(label, variant, model, reference, core):
    fitted = fit(model, reference, core)
    d92_carboxylate = np.array([fitted.atom(92, atom) for atom in ("OD1", "OD2")])
    ref_carboxylate = np.array([reference.atom(92, atom) for atom in ("OD1", "OD2")])
    row = {
        "comparison": label, "variant": variant, "model": str(model.source.relative_to(HERE)),
        "reference": str(reference.source.relative_to(HERE)), "core_n": len(core),
        "core_CA_RMSD_A": rms(distances(fitted, reference, core)),
        "C124_SG_shift_A": float(np.linalg.norm(fitted.atom(124, "SG") - reference.atom(124, "SG"))),
        "D92_carboxylate_O_RMSD_A": min(rms(np.linalg.norm(d92_carboxylate - xyz, axis=1))
                                       for xyz in (ref_carboxylate, ref_carboxylate[::-1])),
    }
    per_residue = []
    for name, ids in LOOPS.items():
        ca = distances(fitted, reference, ids)
        bb = np.concatenate([distances(fitted, reference, ids, a) for a in ("N", "CA", "C", "O")])
        row.update({f"{name}_CA_RMSD_A": rms(ca), f"{name}_backbone_RMSD_A": rms(bb),
                    f"{name}_CA_max_A": float(ca.max()), f"{name}_CA_max_residue": ids[int(ca.argmax())]})
        for i, delta in zip(ids, ca):
            per_residue.append({"comparison": label, "variant": variant, "loop": name, "position": i,
                                "CA_shift_A": float(delta)})
    current, baseline = geometry(model), geometry(reference)
    row.update(current)
    for key, value in current.items():
        delta = value - baseline[key]
        row[f"delta_{key}"] = (delta + 180) % 360 - 180 if key.endswith("_deg") else delta
    return row, per_residue


def validate(model, sequence, variant):
    assert sorted(model.ca_b) == list(range(1, 404)), model.source
    expected = sequence[:129] + VARIANTS[variant] + sequence[130:]
    assert "".join(model.residues[i] for i in range(1, 404)) == expected, model.source
    expected_atoms = {"R": ("NE", "CZ", "NH1", "NH2"), "Q": ("OE1", "NE2"), "P": ("CG", "CD")}
    assert all((130, atom) in model.xyz for atom in expected_atoms[expected[129]]), model.source


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def crystal_tartrate_contact(crystal):
    contacts = []
    for line in crystal.source.read_text(encoding="ascii").splitlines():
        if line.startswith("HETATM") and line[17:26] == "TLA A1352" and line[76:78].strip() == "O":
            xyz = np.array([float(line[j:j+8]) for j in (30, 38, 46)])
            for atom in ("NE", "NH1", "NH2"):
                contacts.append({"Arg130_atom": atom, "tartrate_1352_atom": line[12:16].strip(),
                                 "distance_A": float(np.linalg.norm(crystal.atom(130, atom) - xyz))})
    assert len(contacts) == 18
    return sorted(contacts, key=lambda row: row["distance_A"])


def draw(destination, crystal, groups, core):
    import matplotlib.pyplot as plt

    ids = LOOPS["WPD"] + LOOPS["P"]
    reference = crystal.trace(ids)
    center = reference.mean(axis=0)
    _, _, axis = np.linalg.svd(reference - center, full_matrices=False)
    figure, panels = plt.subplots(1, len(groups), figsize=(6.4 * len(groups), 5.9), squeeze=False,
                                  sharex=True, sharey=True, layout="constrained")
    for panel, (label, models) in zip(panels[0], groups.items()):
        coincident = all(np.array_equal(models["WT"].trace(ids), model.trace(ids)) for model in models.values())
        plotted = {"WT": models["WT"]} if coincident else models
        for variant, model in {"1D5R": crystal, **plotted}.items():
            fitted = fit(model, crystal, core)
            for loop_index, loop in enumerate((LOOPS["WPD"], LOOPS["P"])):
                points = (fitted.trace(loop) - center) @ axis[:2].T
                legend = "WT / R130Q / R130P" if variant == "WT" and coincident else variant
                panel.plot(*points.T, label=legend if loop_index == 0 else None, color=COLORS[variant],
                           linewidth=1.9, linestyle="--" if variant == "1D5R" else "-", alpha=0.88,
                           marker=".", markersize=4, zorder=3 if variant == "1D5R" else 2)
        for i, name, offset in ((92, "D92", (5, 8)), (124, "C124", (5, -12)), (130, "130", (6, 5))):
            point = (crystal.atom(i) - center) @ axis[:2].T
            panel.annotate(name, point, xytext=offset, textcoords="offset points", fontsize=10)
        for i, name, offset in ((88, "WPD loop", (14, -8)), (123, "P loop", (-45, 10))):
            point = (crystal.atom(i) - center) @ axis[:2].T
            panel.annotate(name, point, xytext=offset, textcoords="offset points", fontsize=10, color="#444444")
        panel.set_title(label)
        panel.set_xlabel("Projection 1 (Å)")
        panel.set_aspect("equal", adjustable="box")
        panel.grid(color="#E9E9E9", linewidth=0.7)
        panel.legend(loc="best", frameon=False)
    panels[0, 0].set_ylabel("Projection 2 (Å)")
    figure.suptitle("PTEN catalytic loops  |  Cα traces aligned to 1D5R")
    figure.savefig(destination, dpi=180)
    plt.close(figure)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--foldx-only", action="store_true")
    args = parser.parse_args()
    sequence = (HERE / "inputs/WT.fasta").read_text(encoding="utf8").splitlines()[1]
    crystal = load(HERE / "inputs/1D5R.pdb")
    assert all(crystal.residues[i] == sequence[i - 1] for i in CORE + sum(LOOPS.values(), ()))
    core = tuple(i for i in CORE if i in crystal.ca_b)
    assert len(core) == len(CORE) == 139
    foldx_paths = {"FoldX 5 (AFDB WT)": HERE / "foldx"}
    if not args.foldx_only:
        foldx_paths["FoldX 5 (shared WT)"] = HERE / "foldx-shared-wt"
    groups, paired = {}, {}
    for label, folder in foldx_paths.items():
        groups[label] = {name: load(folder / filename) for name, filename in
                         (("WT", "PTEN.pdb"), ("R130Q", "PTEN_1.pdb"), ("R130P", "PTEN_2.pdb"))}
        paired[label] = {name: load(folder / f"WT_PTEN_{i}.pdb")
                         for i, name in enumerate(("R130Q", "R130P"), 1)}
        for model in paired[label].values():
            validate(model, sequence, "WT")
    if not args.foldx_only:
        af2 = {}
        for variant in VARIANTS:
            matches = list((HERE / "af2").glob(f"{variant}_unrelaxed_rank_001_*.pdb"))
            assert len(matches) == 1, matches
            af2[variant] = load(matches[0])
        groups["AlphaFold2"] = af2
        assert groups["FoldX 5 (shared WT)"]["WT"].source.read_bytes() == af2["WT"].source.read_bytes()

    rows, positions, confidence = [], [], []
    for method, models in groups.items():
        for variant, model in models.items():
            validate(model, sequence, variant)
            if method == "AlphaFold2":
                scores_path, = (HERE / "af2").glob(f"{variant}_scores_rank_001_*.json")
                score = json.loads(scores_path.read_text(encoding="utf8"))
                assert len(score["plddt"]) == 403 and np.allclose(
                    score["plddt"], [model.ca_b[i] for i in range(1, 404)], atol=0.011,
                )
                confidence.append({"variant": variant, "pTM": score["ptm"],
                                   "mean_pLDDT": float(np.mean(score["plddt"])),
                                   **{f"{name}_mean_pLDDT": float(np.mean([model.ca_b[i] for i in ids]))
                                      for name, ids in LOOPS.items()},
                                   **{f"pLDDT_{i}": model.ca_b[i] for i in (92, 124, 130)}})
            references = [(f"{method} vs 1D5R", crystal), (f"{method} vs own WT input", models["WT"])]
            if variant in paired.get(method, {}):
                references.append((f"{method} vs paired repacked WT", paired[method][variant]))
            for label, ref in references:
                row, local = compare(label, variant, model, ref, core)
                rows.append(row)
                positions.extend(local)
    crystal_row, _ = compare("1D5R reference", "WT", crystal, crystal, core)
    rows.insert(0, crystal_row)
    destination = HERE / ("readouts-foldx" if args.foldx_only else "readouts")
    destination.mkdir(exist_ok=True)
    write_csv(destination / "geometry.csv", rows)
    write_csv(destination / "residue-displacements.csv", positions)
    write_csv(destination / "1D5R-Arg130-tartrate.csv", crystal_tartrate_contact(crystal))
    if confidence:
        write_csv(destination / "af2-confidence.csv", confidence)
    figure_groups = {key: value for key, value in groups.items()
                     if args.foldx_only or key != "FoldX 5 (AFDB WT)"}
    draw(destination / "loop-overlay.png", crystal, figure_groups, core)
    print(f"Wrote {len(rows)} geometry rows and {len(positions)} residue shifts to {destination}")


if __name__ == "__main__":
    main()
