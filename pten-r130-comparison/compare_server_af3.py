"""Compare downloaded AlphaFold Server models to the existing PTEN models."""

import json
import re
from zipfile import ZipFile

from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.SeqUtils import seq1
import numpy as np

from analyze import CORE, HERE, VARIANTS, Structure, compare, draw, load, validate, write_csv


def load_cif(handle, source):
    data = MMCIF2Dict(handle)
    keys = ("label_asym_id", "label_seq_id", "label_atom_id", "label_comp_id", "Cartn_x", "Cartn_y",
            "Cartn_z", "B_iso_or_equiv")
    columns = [data[f"_atom_site.{key}"] for key in keys]
    if len(set(columns[0])) != 1:
        raise ValueError(f"Expected one protein chain in {source}")
    xyz, residues, confidence = {}, {}, {}
    for _, position, atom, residue, x, y, z, score in zip(*columns, strict=True):
        i = int(position)
        key = (i, atom)
        if key in xyz:
            raise ValueError(f"Duplicate atom {key} in {source}")
        xyz[key] = np.array([x, y, z], dtype=float)
        residues[i] = seq1(residue)
        if atom == "CA":
            confidence[i] = float(score)
    assert all(np.isfinite(point).all() for point in xyz.values()), source
    return Structure(xyz, residues, confidence, source)


def load_archive(path, expected, variant, sequence):
    from io import StringIO

    models = {}
    with ZipFile(path) as archive:
        request_name, = [name for name in archive.namelist() if name.endswith("_job_request.json")]
        request = json.loads(archive.read(request_name))
        if isinstance(request, list):
            request, = request
        chain = request["sequences"][0]["proteinChain"]
        wanted = expected["sequences"][0]["proteinChain"]
        assert len(request["sequences"]) == 1 and chain["sequence"] == wanted["sequence"]
        assert [str(seed) for seed in request["modelSeeds"]] == ["42"]
        assert chain.get("useStructureTemplate") is False or chain.get("templates") == []
        msa_names = [name for name in archive.namelist() if "_unpaired_msa_chains_" in name and name.endswith(".a3m")]
        assert len(msa_names) == 1, f"Expected one unpaired MSA in {path}"
        used = msa_rows(archive.read(msa_names[0]).decode("ascii"))
        assert used[0] == wanted["sequence"], path
        for name in archive.namelist():
            match = re.search(r"_model_(\d+)\.cif$", name)
            if match is None:
                continue
            rank = int(match[1])
            assert rank not in models
            model = load_cif(StringIO(archive.read(name).decode("utf8")), path.parent / name)
            validate(model, sequence, variant)
            models[rank] = model
    assert set(models) == set(range(5)), path
    return models, set(used[1:])


def msa_rows(a3m):
    return ["".join(line.split()) for line in a3m.splitlines() if line.strip() and not line.startswith((">", "#"))]


def main():
    inputs = json.loads((HERE / "PTEN-AF3-server-seed0.json").read_text(encoding="utf8"))
    sequence = (HERE / "inputs/WT.fasta").read_text(encoding="utf8").splitlines()[1]
    server = HERE / "af3-server"
    groups, alignments = {}, {}
    for variant, expected in zip(VARIANTS, inputs, strict=True):
        archive = server / f"{variant}.zip"
        groups[variant], alignments[variant] = load_archive(archive, expected, variant, sequence)

    af2_alignment = set(msa_rows(inputs[0]["sequences"][0]["proteinChain"]["unpairedMsa"])[1:])
    msa_summary = []
    for variant, msa in alignments.items():
        wt_msa = alignments["WT"]
        msa_summary.append({"variant": variant, "unique_homolog_rows": len(msa),
                            "shared_with_AF3_WT": len(msa & wt_msa), "AF3_WT_union": len(msa | wt_msa),
                            "shared_with_AF2_input": len(msa & af2_alignment), "AF2_input_unique_rows": len(af2_alignment)})
    write_csv(server / "msa-overlap.csv", msa_summary)

    af2 = {variant: load(next((HERE / "af2").glob(f"{variant}_unrelaxed_rank_001_*.pdb"))) for variant in VARIANTS}
    foldx = {variant: load(HERE / "foldx-shared-wt" / name)
             for variant, name in zip(VARIANTS, ("PTEN.pdb", "PTEN_1.pdb", "PTEN_2.pdb"), strict=True)}
    crystal = load(HERE / "inputs/1D5R.pdb")
    rows, shifts = [], []
    for variant, models in groups.items():
        for rank, model in sorted(models.items()):
            references = [("AF2 same sequence", af2[variant]), ("FoldX same sequence", foldx[variant]), ("1D5R", crystal)]
            if variant != "WT":
                references.extend((f"AF3 WT rank {wt_rank}", wt) for wt_rank, wt in sorted(groups["WT"].items()))
            for label, reference in references:
                row, local = compare(label, variant, model, reference, CORE)
                rows.append({"AF3_rank": rank, **row, "AF3_D92_pLDDT": model.ca_b[92],
                             "AF3_C124_pLDDT": model.ca_b[124], "AF3_130_pLDDT": model.ca_b[130]})
                shifts.extend({"AF3_rank": rank, **entry} for entry in local)
    write_csv(server / "geometry.csv", rows)
    write_csv(server / "residue-displacements.csv", shifts)
    draw(server / "loop-overlay.png", crystal, {"AF3 top ranked": {v: m[0] for v, m in groups.items()},
                                                "AF2": af2, "FoldX shared WT": foldx}, CORE)
    print(f"Validated 15 AF3 structures and wrote {len(rows)} coordinate comparisons")


if __name__ == "__main__":
    main()
