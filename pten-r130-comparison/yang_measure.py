"""Measure Asp92–130 Cα distances from the authors' GROMACS archive."""
import csv
import os
from pathlib import Path
import re
import shutil
import subprocess
import tarfile

import matplotlib.pyplot as plt
import numpy as np

from analyze import geometry, load

ROOT = Path(__file__).resolve().parent / 'yang-md'
GMX = ['/mnt/e/pten-md-env/bootstrap/bin/micromamba', '--no-rc', 'run',
       '-p', '/mnt/e/pten-md-env/gromacs', 'gmx']


def gmx(work, *args, stdin=None):
    result = subprocess.run([*GMX, *args], cwd=work, input=stdin, text=True, capture_output=True,
                            env={**os.environ, 'GMX_MAXBACKUP': '-1'})
    if result.returncode:
        raise RuntimeError(result.stderr[-4000:])
    return result.stdout


def unpack(label, partial=False):
    work = ROOT / label
    work.mkdir(exist_ok=True)
    source = ROOT / (f'{label}.tar.ranged.part' if partial else f'{label}.tar.gz')
    with tarfile.open(source, 'r|gz') as archive:
        try:
            for member in archive:
                if member.isfile() and Path(member.name).suffix in {'.pdb', '.tpr', '.xtc', '.trr', '.log', '.gro', '.mdp'}:
                    dest = work / Path(member.name).name
                    with archive.extractfile(member) as src, dest.open('wb') as handle:
                        shutil.copyfileobj(src, handle, 64 * 1024)
        except (tarfile.ReadError, EOFError):
            if not partial:
                raise
    return work


def select_atoms(work, tpr, label):
    gmx(work, 'editconf', '-f', tpr.name, '-o', f'{tpr.stem}-input.gro')
    data = (work / f'{tpr.stem}-input.gro').read_text().splitlines()
    picked = []
    for index, line in enumerate(data[2:-1], 1):
        if line[10:15].strip() == 'CA' and int(line[:5]) in (92, 130):
            picked.append((index, int(line[:5]), line[5:10].strip(), [float(line[i:i+8]) for i in (20, 28, 36)]))
    assert [x[1:3] for x in picked] == [(92, 'ASP'), (130, 'ARG' if label.startswith('wt') else 'PRO')], picked
    return [x[0] for x in picked], float(np.linalg.norm(np.subtract(picked[0][3], picked[1][3]))) * 10


def measure(label, partial=False):
    work = unpack(label, partial)
    print(label, sorted(x.name for x in work.iterdir()), flush=True)
    tpr, = list(work.glob('500ns*.tpr'))
    trajectory, = list(work.glob('500ns*.xtc')) or list(work.glob('500ns*.trr'))
    atoms, start = select_atoms(work, tpr, label)
    em_start = None
    if (work / 'em.tpr').exists():
        _, em_start = select_atoms(work, work / 'em.tpr', label)
    sel = f'atomnr {atoms[0]} plus atomnr {atoms[1]}'
    gmx(work, 'distance', '-f', trajectory.name, '-s', tpr.name, '-select', sel,
        '-oall', 'D92-130.xvg', '-xvg', 'none', '-pbc', '-rmpbc')
    x = np.loadtxt(work / 'D92-130.xvg', ndmin=2)
    assert np.isfinite(x).all() and np.all(np.diff(x[:, 0]) > 0)
    times, values = (x[:, 0] - x[0, 0]) / 1000, x[:, 1] * 10
    assert len(x) >= (2 if partial else 100) and (partial or times[-1] >= 499), (label, len(x), times[-1])
    with (work / 'D92-130.csv').open('w', newline='') as handle:
        writer = csv.writer(handle)
        writer.writerow(['original_time_ps', 'elapsed_ns', 'distance_A'])
        writer.writerows(zip(x[:, 0], times, values))
    log_files = sorted(work.glob('500ns*.log'))
    state = {'replicate': label, 'TPR': tpr.name, 'trajectory': trajectory.name, 'atom92': atoms[0], 'atom130': atoms[1],
             'frames': len(x), 'first_ps': x[0, 0], 'last_ps': x[-1, 0], 'em_input_A': em_start,
             'saved_interval_ns': float(np.median(np.diff(times))), 'production_input_A': start,
             'first_frame_A': values[0], 'final_frame_A': values[-1]}
    pdbs = list(work.glob('*.pdb'))
    if len(pdbs) == 1:
        initial = load(pdbs[0])
        assert initial.residues[92] == 'D' and initial.residues[130] == ('R' if label.startswith('wt') else 'P')
        state['archive_pdb'] = pdbs[0].name
        state['archive_pdb_A'] = geometry(initial)['D92_130_CA_A']
    for a, b in ((0, 10), (0, 50), (50, 100), (100, 200), (200, 300), (300, 400), (400, 501), (0, 501)):
        sample = values[(times >= a) & (times < b)]
        if len(sample) and (not partial or b <= times[-1]):
            state[f'mean_{a}_{min(b,500)}ns_A'] = np.mean(sample)
    if log_files:
        log = log_files[0].read_text(errors='replace')
        for field in ('init-step', 'tinit', 'nstxout-compressed', 'nsteps', 'dt'):
            value = re.search(rf'(?m)^\s*{field}\s*=\s*(\S+)', log)
            if value:
                state[field] = value[1]
    return state, times, values


def main():
    labels = [f'{v}-{i}' for v in ('wt', 'R130P') for i in range(1, 4)]
    from concurrent.futures import ThreadPoolExecutor

    with ThreadPoolExecutor(max_workers=3) as pool:
        results = list(pool.map(measure, labels))
    rows = [r[0] for r in results]
    with (ROOT / 'summary.csv').open('w', newline='') as handle:
        fields = list(dict.fromkeys(key for row in rows for key in row))
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    common_time = results[0][1]
    for _, times, _ in results[1:]:
        common_time = np.intersect1d(common_time, times)
    assert len(common_time) >= 100
    common_distances = np.array([v[np.searchsorted(t, common_time)] for _, t, v in results])
    means = np.vstack((common_distances[:3].mean(axis=0), common_distances[3:].mean(axis=0)))
    with (ROOT / 'matched-frames.csv').open('w', newline='') as handle:
        writer = csv.writer(handle)
        writer.writerow(['elapsed_ns', *labels, 'WT_mean_A', 'R130P_mean_A', 'R130P_minus_WT_A'])
        writer.writerows(zip(common_time, *common_distances, *means, means[1]-means[0]))
    fig, axs = plt.subplots(3, 1, sharex=True, sharey=True, figsize=(9, 7), layout='constrained')
    for index, ax in enumerate(axs):
        for offset, color, label in ((0, '#00678c', 'WT'), (3, '#b53b2a', 'R130P')):
            state, t, v = results[index + offset]
            ax.plot(t, v, color=color, alpha=.20, linewidth=.6)
            starts = np.arange(0, 500, 5)
            mean = [np.mean(v[(t >= i) & (t < i+5)]) if np.any((t >= i) & (t < i+5)) else np.nan for i in starts]
            ax.plot(starts+2.5, mean, color=color, linewidth=1.35, label=label)
            ax.scatter([0], [state['production_input_A']], color=color, s=24, zorder=5)
        ax.set_title(f'Archive replicate {index+1}', loc='left', fontsize=10)
        ax.set_ylabel('Distance (Å)')
        ax.grid(alpha=.22)
    axs[0].legend(loc='upper right', frameon=False)
    axs[-1].set_xlabel('Production trajectory elapsed time (ns)')
    fig.suptitle('PTEN Asp92–130 Cα distance in Yang et al. trajectories')
    fig.savefig(ROOT / 'D92-130-traces.png', dpi=180)
    fig, ax = plt.subplots(figsize=(9, 4.4), layout='constrained')
    for group, color, name in ((common_distances[:3], '#00678c', 'WT'),
                               (common_distances[3:], '#b53b2a', 'R130P')):
        mean, sd = group.mean(axis=0), group.std(axis=0, ddof=1)
        ax.fill_between(common_time, mean-sd, mean+sd, color=color, alpha=.15)
        ax.plot(common_time, mean, color=color, label=name, linewidth=1.6)
    ax.set(xlabel='Production trajectory elapsed time (ns)', ylabel='Distance (Å)',
           title='Asp92–130 Cα distance at shared saved times  |  Mean ± 1 SD across 3 replicates')
    ax.legend(frameon=False)
    ax.grid(alpha=.22)
    fig.savefig(ROOT / 'D92-130-replicate-means.png', dpi=180)


if __name__ == '__main__':
    main()
