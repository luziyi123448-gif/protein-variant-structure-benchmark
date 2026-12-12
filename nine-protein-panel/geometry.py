"""Compare AlphaFold2 outputs and reference coordinates using canonical residue numbers."""

import csv
from pathlib import Path

from Bio.Align import PairwiseAligner
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.SeqUtils import seq1
import numpy as np


ROOT = Path(__file__).resolve().parent


def span(start, end):
    return tuple(range(start, end + 1))


CASES = {
    "KRAS": {
        "accession": "P01116", "af_span": (1, 169), "window": (1, 169),
        "regions": {"P-loop": span(10, 17), "Switch I": span(25, 40), "Switch II": span(58, 76)},
        "distances": {"CA12-35": (12, "CA", 35, ("CA",)), "CA35-60": (35, "CA", 60, ("CA",))},
        "pdbs": {"WT": "4OBE", "G12C": "4LDJ", "G12D": "5US4", "G12V": "4TQ9", "G13D": "4TQA"},
        "af_only": ("Q61H",),
    },
    "BRAF": {
        "accession": "P15056", "af_span": (448, 723), "window": (448, 723),
        "regions": {"alphaC": span(491, 506), "A-loop": span(594, 623)},
        "distances": {"K483CA-E501CA": (483, "CA", 501, ("CA",)),
                      "K483NZ-E501O": (483, "NZ", 501, ("OE1", "OE2"))},
        "pdbs": {"WT": "8VYO", "V600E": "8VYP"},
        "af_only": ("V600K", "K601E", "D594G"),
    },
    "MAP2K1": {
        "accession": "Q02750", "af_span": (45, 392), "window": (45, 382),
        "regions": {"alphaC": span(104, 117), "activation segment": span(208, 233), "121 neighborhood": span(119, 125)},
        "distances": {"K97CA-E114CA": (97, "CA", 114, ("CA",)),
                      "K97NZ-E114O": (97, "NZ", 114, ("OE1", "OE2"))},
        "pdbs": {"WT": "3EQI", "C121S": "7F2X"},
        "unfit": span(261, 301),
    },
    "PTPN11": {
        "accession": "Q06124", "af_span": (1, 528), "window": (1, 525),
        "regions": {"N-SH2": span(6, 102), "C-SH2": span(112, 215), "PTP WPD-loop": span(421, 431),
                    "PTP P-loop": span(458, 466)},
        "distances": {"D61CA-R465CA": (61, "CA", 465, ("CA",)), "D61CA-C459CA": (61, "CA", 459, ("CA",)),
                      "D425CA-C459CA": (425, "CA", 459, ("CA",)), "CA461-R465CA": (461, "CA", 465, ("CA",))},
        "pdbs": {"WT": "4DGP", "E76K": "6CRF", "A461T": "4OHD", "E139D": "4NWG", "D61G": "4H1O"},
        "fit": span(250, 515),
    },
    "PIK3CA": {
        "accession": "P42336", "window": (1, 1068),
        "regions": {"C2": span(330, 480), "helical": span(526, 695), "catalytic loop": span(912, 920),
                    "activation loop": span(933, 957), "C-terminal": span(1040, 1068)},
        "distances": {}, "fit": span(700, 1038),
        "pdbs": {"WT": "7MYO", "H1047R": "8GUB", "E542K": "8GUA", "E545K": "8GUD"},
    },
}


def best_atom(atoms, key, point, quality):
    if key not in atoms or quality > atoms[key][1]:
        atoms[key] = (point, quality)


def read_crystal(pdb, sequence, site_variant, limit):
    data = MMCIF2Dict(str(ROOT / "inputs" / "pdb" / f"{pdb}.cif"))
    position = int(site_variant[1:-1]) if site_variant != "WT" else None
    label_map = None
    if pdb in ("7F2X", "3SLS"):
        # These constructs renumber the sequence after an internal deletion.
        expected = sequence[:position-1] + site_variant[-1] + sequence[position:] if position else sequence
        construct = "".join(data["_entity_poly.pdbx_seq_one_letter_code_can"][0].split())
        aligner = PairwiseAligner(match_score=2, mismatch_score=-4, open_gap_score=-8, extend_gap_score=-0.3)
        aligned = aligner.align(expected, construct)[0].aligned
        label_map = {b+delta+1: a+delta+1 for (a, a_end), (b, _) in zip(*aligned) for delta in range(a_end-a)
                     if expected[a+delta] == construct[b+delta]}
    names = ("label_atom_id", "label_comp_id", "label_alt_id", "auth_asym_id", "auth_seq_id", "label_seq_id",
             "Cartn_x", "Cartn_y", "Cartn_z", "occupancy", "pdbx_PDB_model_num")
    by_chain, residues = {}, {}
    first_model = data["_atom_site.pdbx_PDB_model_num"][0]
    for atom, res, alt, chain, index, label, x, y, z, occ, model in zip(*(data[f"_atom_site.{name}"] for name in names)):
        if model != first_model or not index.lstrip("-").isdigit():
            continue
        pos = label_map.get(int(label), -1) if label_map is not None and label.isdigit() else int(index)
        if not limit[0] <= pos <= limit[1] or seq1(res, custom_map={"SEP": "S", "TPO": "T", "MSE": "M"}) == "X":
            continue
        by_chain.setdefault(chain, {})
        residues.setdefault(chain, {})[pos] = seq1(res, custom_map={"SEP": "S", "TPO": "T", "MSE": "M"})
        best_atom(by_chain[chain], (pos, atom), np.array([x, y, z], dtype=float), (float(occ), alt in (".", "?", "A")))
    rank = []
    for chain, atoms in by_chain.items():
        ids = [pos for pos, name in atoms if name == "CA"]
        score = sum(residues[chain][pos] == (site_variant[-1] if pos == position else sequence[pos-1]) for pos in ids)
        rank.append((score, chain, len(ids)))
    assert rank, (pdb, limit, first_model, "no atoms in requested range")
    count, chain, total = sorted(rank, key=lambda row: (-row[0], row[1]))[0]
    assert count > 110 and count / total > .94, (pdb, rank)
    observed = residues[chain].get(position) if position else None
    if observed is not None:
        assert observed == site_variant[-1], (pdb, chain, site_variant, observed)
    atoms = {key: xyz for key, (xyz, _) in by_chain[chain].items()}
    return atoms, chain, observed or ("unresolved" if position else "WT reference"), count, total


def read_af(gene, variant, seq, af_span):
    matches = list((ROOT / "af2" / gene).glob(f"{variant}_unrelaxed_rank_001_*.pdb"))
    if not matches:
        return None
    assert len(matches) == 1, matches
    atoms, residues, plddt = {}, {}, {}
    for line in matches[0].read_text(encoding="ascii").splitlines():
        if not line.startswith("ATOM  "):
            continue
        name, pos = line[12:16].strip(), int(line[22:26]) + af_span[0] - 1
        atoms[pos, name] = np.array([float(line[i:i+8]) for i in (30, 38, 46)])
        if name == "CA":
            residues[pos] = seq1(line[17:20])
            plddt[pos] = float(line[60:66])
    expected = seq[af_span[0]-1:af_span[1]]
    if variant != "WT":
        index = int(variant[1:-1]) - af_span[0]
        assert expected[index] == variant[0]
        expected = expected[:index] + variant[-1] + expected[index+1:]
    assert "".join(residues[i] for i in span(*af_span)) == expected
    return atoms, plddt


def rmsd(xyz):
    return float(np.sqrt(np.mean(np.sum(np.square(xyz), axis=1))))


def fit(mobile, reference, ids):
    a, b = (np.array([coords[i, "CA"] for i in ids]) for coords in (mobile, reference))
    ca, cb = a.mean(axis=0), b.mean(axis=0)
    u, _, vh = np.linalg.svd((a-ca).T @ (b-cb))
    rotation = u @ np.diag([1, 1, np.sign(np.linalg.det(u @ vh))]) @ vh
    return {key: (x-ca) @ rotation + cb for key, x in mobile.items()}


def gap(atoms, definition):
    i, a, j, alternatives = definition
    if (i, a) not in atoms:
        return None
    distances = [np.linalg.norm(atoms[i, a]-atoms[j, b]) for b in alternatives if (j, b) in atoms]
    return float(min(distances)) if distances else None


def write(path, rows):
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        fields = list(dict.fromkeys(k for row in rows for k in row))
        writer = csv.DictWriter(handle, fields)
        writer.writeheader()
        writer.writerows(rows)


def examine(gene, case):
    seq = "".join((ROOT / "inputs" / f'{case["accession"]}.fasta').read_text(encoding="ascii").splitlines()[1:])
    crystal = {v: read_crystal(p, seq, v, case["window"]) for v, p in case["pdbs"].items()}
    af = {v: result for v in (*crystal, *case.get("af_only", ()))
          if "af_span" in case and (result := read_af(gene, v, seq, case["af_span"])) is not None}
    measurements, absolute = [], []
    for route, group in (("experiment", {v: r[0] for v, r in crystal.items()}),
                         ("AlphaFold2", {v: r[0] for v, r in af.items()})):
        for v, atoms in group.items():
            for metric, definition in case["distances"].items():
                absolute.append({"gene": gene, "variant": v, "method": route, "metric": metric,
                                 "value_A": gap(atoms, definition)})
    excluded = set(case.get("unfit", ())) | {i for ids in case["regions"].values() for i in ids}
    default_fit = tuple(i for i in span(*case["window"]) if i not in excluded)
    fit_region = case.get("fit", default_fit)
    for v in dict.fromkeys((*crystal, *af)):
        if v == "WT":
            continue
        use_crystal = v in crystal
        use_af = v in af and "WT" in af
        experimental = [crystal[g][0] for g in ("WT", v)] if use_crystal else []
        predicted = [af[g][0] for g in ("WT", v)] if use_af else []
        all_coords = experimental + predicted
        common = {i for i in span(*case["window"]) if all((i, "CA") in atoms for atoms in all_coords)}
        fit_ids = tuple(i for i in fit_region if i in common)
        assert len(fit_ids) > 55, (gene, v, len(fit_ids))
        if use_crystal:
            reference = experimental[0]
        else:
            reference = predicted[0]
        vectors = [fit(atoms, reference, fit_ids) for atoms in all_coords]
        for name, positions in {"fit core": fit_ids, **case["regions"]}.items():
            ids = tuple(i for i in positions if i in common)
            row = {"gene": gene, "variant": v, "region": name, "common_CA": len(ids), "defined_CA": len(positions),
                   "fit_CA": len(fit_ids), "pdb_WT": case["pdbs"]["WT"] if use_crystal else "",
                   "pdb_mut": case["pdbs"].get(v, ""), "pdb_WT_chain": crystal["WT"][1] if use_crystal else "",
                   "pdb_mut_chain": crystal[v][1] if use_crystal else "",
                   "site_observed": crystal[v][2] if use_crystal else ""}
            if ids:
                xyz = [np.array([atoms[i, "CA"] for i in ids]) for atoms in vectors]
                if use_crystal:
                    row["experiment_WT_mut_RMSD_A"] = rmsd(xyz[1]-xyz[0])
                if use_af:
                    row["AF2_WT_mut_RMSD_A"] = rmsd(xyz[-1]-xyz[-2])
                    row["AF2_mut_mean_pLDDT"] = float(np.mean([af[v][1][i] for i in ids]))
                if use_crystal and use_af:
                    row["AF2_WT_vs_exp_WT_RMSD_A"] = rmsd(xyz[2]-xyz[0])
                    row["AF2_mut_vs_exp_mut_RMSD_A"] = rmsd(xyz[3]-xyz[1])
                    d_exp, d_af = xyz[1]-xyz[0], xyz[3]-xyz[2]
                    norm = np.linalg.norm(d_exp) * np.linalg.norm(d_af)
                    row["displacement_cosine"] = float(np.vdot(d_exp, d_af) / norm) if norm else None
            measurements.append(row)
    return measurements, absolute


if __name__ == "__main__":
    comparisons = [
        ("KRAS", {"WT": "4OBE", "G12D": "7F0W"}),
        ("BRAF", {"WT": "8VYU", "V600E": "8VYS"}),
        ("MAP2K1", {"WT": "3SLS", "C121S": "7F2X"}),
    ]
    results = [examine(gene, case) for gene, case in CASES.items()]
    sensitivity = [examine(gene, {**CASES[gene], "pdbs": pdbs, "af_only": ()}) for gene, pdbs in comparisons]
    out = ROOT / "readouts"
    out.mkdir(exist_ok=True)
    for i, name in enumerate(("geometry.csv", "distances.csv")):
        rows = [row for result in results for row in result[i]]
        write(out / name, rows)
        print(name, len(rows))
    write(out / "reference-sensitivity.csv", [row for result in sensitivity for row in result[0]])
