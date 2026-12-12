"""Predict matched WT and mutant constructs with one local AlphaFold2 model per sequence."""

import argparse
import msvcrt
import os
from pathlib import Path
import subprocess
import sys
import time


ROOT = Path(__file__).resolve().parent
LOCK = Path(os.environ.get("GPU_LOCK_PATH", ".gpu.lock"))
RUNTIME = "/opt/codex-protein-structure-starter"
COMPAT = os.environ.get("COLABFOLD_COMPAT", "./colabfold_batch_compat.py")
CASES = {
    "KRAS": (1, 169, ("G12C", "G12D", "G12V", "G13D", "Q61H")),
    "BRAF": (448, 723, ("V600E", "V600K", "K601E", "D594G")),
    "MAP2K1": (45, 392, ("C121S",)),
    "PTPN11": (1, 528, ("E76K", "A461T", "E139D", "D61G")),
}


def prepare(gene):
    start, end, variants = CASES[gene]
    fasta = (ROOT / "inputs/WT-constructs.fasta").read_text(encoding="ascii").splitlines()
    expected = fasta[fasta.index(f">{gene}") + 1]
    msa = (ROOT / f"msa-search/{gene}.a3m").read_text(encoding="ascii").splitlines()
    assert msa[0] == f"#{end - start + 1}\t1" and msa[1].startswith(">") and msa[2] == expected
    directory = ROOT / "query-a3m" / gene
    directory.mkdir(parents=True, exist_ok=True)
    queries = {"WT": expected}
    for variant in variants:
        offset = int(variant[1:-1]) - start
        assert expected[offset] == variant[0]
        queries[variant] = expected[:offset] + variant[-1] + expected[offset+1:]
    for label, sequence in queries.items():
        (directory / f"{label}.a3m").write_text(
            "\n".join([msa[0], msa[1], sequence, *msa[3:]]) + "\n", encoding="ascii", newline="\n",
        )
    print(gene, len(queries), "queries;", sum(line.startswith(">") for line in msa) - 1, "shared MSA hits", flush=True)
    return len(queries)


def run(gene):
    expected_count = prepare(gene)
    windows = ROOT.as_posix()
    linux = f"/mnt/{windows[0].lower()}{windows[2:]}"
    command = ["wsl.exe", "-d", "Ubuntu", "--cd", linux, "--", "env",
               "XLA_PYTHON_CLIENT_PREALLOCATE=false", "JAX_PLATFORMS=cuda,cpu",
               f"JAX_COMPILATION_CACHE_DIR={RUNTIME}/jax-cache", "XLA_FLAGS=--xla_gpu_autotune_level=0",
               f"{RUNTIME}/env/bin/python", COMPAT, f"query-a3m/{gene}", f"af2/{gene}",
               "--model-type", "alphafold2_ptm", "--model-order", "1", "--num-models", "1",
               "--num-recycle", "3", "--num-seeds", "1", "--random-seed", "0", "--max-msa", "64:128",
               "--data", f"{RUNTIME}/models/alphafold2_ptm", "--use-pallas", "false",
               "--compile-mode", "fast", "--disable-unified-memory"]
    (ROOT / "af2").mkdir(exist_ok=True)
    LOCK.touch(exist_ok=True)
    with LOCK.open("r+b") as guard:
        while True:
            try:
                guard.seek(0)
                msvcrt.locking(guard.fileno(), msvcrt.LK_NBLCK, 1)
                break
            except OSError:
                print(gene, "waiting for the existing GPU lock", flush=True)
                time.sleep(10)
        try:
            with (ROOT / "af2" / f"{gene}-console.log").open("ab", buffering=0) as log:
                log.write((subprocess.list2cmdline(command) + "\n").encode("utf8"))
                result = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=False)
        finally:
            guard.seek(0)
            msvcrt.locking(guard.fileno(), msvcrt.LK_UNLCK, 1)
    observed_count = len(list((ROOT / "af2" / gene).glob("*_unrelaxed_rank_001_*.pdb")))
    print(gene, f"{observed_count}/{expected_count} PDB", f"process exit {result.returncode}", flush=True)
    return result.returncode == 0 and observed_count == expected_count


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("gene", nargs="+", choices=CASES)
    results = [run(gene) for gene in parser.parse_args().gene]
    sys.exit(0 if all(results) else 1)
