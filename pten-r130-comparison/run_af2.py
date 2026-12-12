"""Run three AlphaFold2 queries with a shared MSA and the existing GPU guard."""

import msvcrt
import os
from pathlib import Path
import subprocess
import sys
import time


HERE = Path(__file__).resolve().parent
LOCK = Path(os.environ.get("GPU_LOCK_PATH", ".gpu.lock"))
RUNTIME = "/opt/codex-protein-structure-starter"
COMPAT = os.environ.get("COLABFOLD_COMPAT", "./colabfold_batch_compat.py")


def prepare_msa():
    sequence = "".join((HERE / "inputs/WT.fasta").read_text(encoding="utf8").splitlines()[1:])
    original = (HERE / "msa-search/WT.a3m").read_text(encoding="utf8").splitlines()
    assert len(sequence) == 403 and sequence[129] == "R"
    assert original[0] == "#403\t1" and original[1].startswith(">") and original[2] == sequence
    destination = HERE / "query-a3m"
    destination.mkdir(exist_ok=True)
    for name, residue in (("WT", "R"), ("R130Q", "Q"), ("R130P", "P")):
        query = sequence[:129] + residue + sequence[130:]
        (destination / f"{name}.a3m").write_text(
            "\n".join([original[0], original[1], query, *original[3:]]) + "\n",
            encoding="utf8", newline="\n",
        )
    print(f"Matched queries: 403 aa, {sum(x.startswith('>') for x in original)-1} common alignment rows.", flush=True)


def main():
    prepare_msa()
    windows_path = HERE.as_posix()
    linux_path = f"/mnt/{windows_path[0].lower()}{windows_path[2:]}"
    cmd = [
        "wsl.exe", "-d", "Ubuntu", "--cd", linux_path, "--", "env",
        "XLA_PYTHON_CLIENT_PREALLOCATE=false", "JAX_PLATFORMS=cuda,cpu",
        f"JAX_COMPILATION_CACHE_DIR={RUNTIME}/jax-cache",
        "XLA_FLAGS=--xla_gpu_autotune_level=0", "TF_ENABLE_ONEDNN_OPTS=0",
        f"{RUNTIME}/env/bin/python", COMPAT, "query-a3m", "af2",
        "--model-type", "alphafold2_ptm", "--model-order", "1", "--num-models", "1",
        "--num-recycle", "3", "--num-seeds", "1", "--random-seed", "0",
        "--max-msa", "64:128", "--data", f"{RUNTIME}/models/alphafold2_ptm",
        "--use-pallas", "false", "--compile-mode", "fast", "--disable-unified-memory",
    ]
    LOCK.touch(exist_ok=True)
    with LOCK.open("r+b") as guard:
        while True:
            try:
                guard.seek(0)
                msvcrt.locking(guard.fileno(), msvcrt.LK_NBLCK, 1)
                break
            except OSError:
                print("Waiting for the existing GPU lock.", flush=True)
                time.sleep(15)
        try:
            with (HERE / "af2-console.log").open("ab", buffering=0) as log:
                log.write((subprocess.list2cmdline(cmd) + "\n").encode("utf8"))
                code = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=False).returncode
                if code == 0 and len(list((HERE / "af2").glob("*_unrelaxed_rank_001_*.pdb"))) != 3:
                    print("AlphaFold2 did not write all three expected models. See af2/log.txt.", flush=True)
                    return 1
                return code
        finally:
            guard.seek(0)
            msvcrt.locking(guard.fileno(), msvcrt.LK_UNLCK, 1)


if __name__ == "__main__":
    sys.exit(main())
