"""Compare cached archives to Zenodo's ZIP directory and selected inputs to tar members."""

from concurrent.futures import ThreadPoolExecutor
import csv
from pathlib import Path
import re
import subprocess
import sys
import tarfile
from zipfile import ZipFile
import zlib
from Bio.SeqUtils import seq1

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from yang_fetch import Remote, ROOT
from analyze import load

GMX = ['/mnt/e/pten-md-env/bootstrap/bin/micromamba', '--no-rc', 'run',
       '-p', '/mnt/e/pten-md-env/gromacs', 'gmx']


def verify(info):
    path = ROOT / info.filename
    crc = 0
    with path.open('rb') as source:
        while chunk := source.read(8 * 1024 * 1024):
            crc = zlib.crc32(chunk, crc)
    assert path.stat().st_size == info.file_size and crc == info.CRC, path
    directory = ROOT / path.name.removesuffix('.tar.gz')
    verified = set()
    with tarfile.open(path, 'r|gz') as source:
        for member in source:
            name = Path(member.name).name
            if not member.isfile() or not (name in {'R130P.pdb', 'pten.pdb'} or
                                           name.startswith('500ns') and name.endswith(('.tpr', '.xtc', '.trr'))):
                continue
            with source.extractfile(member) as archived, (directory / name).open('rb') as local:
                while chunk := archived.read(8 * 1024 * 1024):
                    assert chunk == local.read(len(chunk)), (directory, name)
                assert not local.read(1)
            verified.add(name)
    assert len(verified) == 3
    files = {Path(name).suffix: name for name in verified}
    tpr = directory / files['.tpr']
    with subprocess.Popen([*GMX, 'dump', '-s', str(tpr)], stdout=subprocess.PIPE,
                          stderr=subprocess.DEVNULL, text=True) as process:
        residues = {}
        in_protein = False
        for line in process.stdout:
            if line.lstrip().startswith('moltype ('):
                in_protein = line.strip() == 'moltype (0):'
            if not in_protein:
                continue
            match = re.match(r'\s*residue\[\s*(\d+)\]=\{name="(\w+)", nr=(\d+),', line)
            if match and int(match[1]) + 1 == int(match[3]) <= 403:
                i = int(match[3])
                assert i not in residues
                residues[i] = seq1(match[2])
        assert process.wait() == 0
    seq = ''.join(residues[i] for i in range(1, 404))
    pdb = load(directory / files['.pdb'])
    assert ''.join(pdb.residues[i] for i in range(1, 404)) == seq
    wt = (HERE.parent / 'inputs/WT.fasta').read_text().splitlines()[1]
    changes = ' '.join(f'{aa}{i}{b}' for i, (aa, b) in enumerate(zip(wt, seq), 1) if aa != b)
    assert changes == ('R130P Y155S S170I' if path.name.startswith('R130P') else ''), changes
    return dict(member=info.filename, zip_crc32=f'{crc:08x}', structure=files['.pdb'],
                topology=files['.tpr'], trajectory=files.get('.xtc', files.get('.trr')),
                changes_vs_canonical_wt=changes or 'none',
                residue_130=residues[130], residue_155=residues[155], residue_170=residues[170])


if __name__ == '__main__':
    names = [f'{v}-{i}.tar.gz' for v in ('wt', 'R130P') for i in range(1, 4)]
    with Remote() as remote, ZipFile(remote) as zip_archive:
        members = [zip_archive.getinfo(name) for name in names]
    with ThreadPoolExecutor(max_workers=2) as pool:
        rows = list(pool.map(verify, members))
    with (HERE / 'archive-sequence-audit.csv').open('w', newline='', encoding='utf8') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    for row in rows:
        print(row['member'], row['zip_crc32'], row['changes_vs_canonical_wt'], flush=True)
