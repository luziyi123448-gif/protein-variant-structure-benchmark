"""Measure catalytic-loop geometry in archived PTEN MD and AF coordinates."""

import csv
import io
from pathlib import Path
import re
import sys
from zipfile import ZipFile

import numpy as np
from Bio.SeqUtils import seq1

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT))
from analyze import CORE as FULL_CORE, LOOPS, Structure, geometry, load, validate, write_csv
from compare_server_af3 import load_cif


LABELS = [f'{name}-{i}' for name in ('wt', 'R130P') for i in range(1, 4)]
WINDOWS = {'0-500': (0, 500), '50-500': (50, 500), '250-500': (250, 500),
           '350-450': (350, 450), '400-500': (400, 500)}
WPD, P = LOOPS['WPD'], LOOPS['P']
CORE = tuple(i for i in FULL_CORE if i != 155)
MEASURED = {'WPD': WPD, 'P': P, 'P_without_130': P[:-1],
            'WPD_90_93': tuple(range(90, 94)), 'P_121_131': tuple(range(121, 132))}


def frames(path, expected):
    atoms, residues = {}, {}
    for line in path.read_text(encoding='ascii').splitlines():
        if line.startswith('TITLE'):
            time = float(re.search(r'\bt=\s*([\d.]+)', line)[1]) / 1000
        elif line.startswith('ATOM  '):
            i = int(line[22:26])
            key = i, line[12:16].strip()
            assert key not in atoms
            atoms[key] = [float(line[j:j+8]) for j in (30, 38, 46)]
            if key[1] == 'CA':
                residues[i] = line[17:20]
        elif line.startswith('ENDMDL'):
            actual = ''.join(seq1(residues[i]) for i in range(16, 186))
            assert actual == expected[15:185], (path, time)
            yield time, Structure({k: np.array(v) for k, v in atoms.items()}, {}, {}, path)
            atoms, residues = {}, {}


def rmsd(points, target):
    return float(np.sqrt(np.mean(np.sum((points - target) ** 2, axis=-1))))


def superpose(moving, fixed, points):
    m, f = moving.mean(axis=0), fixed.mean(axis=0)
    u, _, vh = np.linalg.svd((moving - m).T @ (fixed - f))
    rotate = u @ np.diag([1, 1, np.sign(np.linalg.det(u @ vh))]) @ vh
    return (points - m) @ rotate + f


def describe(model, ref, crystal, first):
    row = geometry(model)
    row['H93_130_CA_A'] = np.linalg.norm(model.atom(93) - model.atom(130))
    row['H123_130_CA_A'] = np.linalg.norm(model.atom(123) - model.atom(130))
    row['WPD_P_centroids_A'] = np.linalg.norm(model.trace(WPD).mean(axis=0) - model.trace(P).mean(axis=0))
    ca = model.trace(tuple(range(16, 186)))
    rc, xc = ref.trace(CORE), crystal.trace(CORE)
    mc = model.trace(CORE)
    fitted = superpose(mc, rc, ca)
    crystal_fitted = superpose(mc, xc, ca)
    first_fitted = superpose(mc, first.trace(CORE), ca)
    row['core_CA_RMSD_A'] = rmsd(fitted[np.array(CORE) - 16], rc)
    for name, ids in MEASURED.items():
        trace, target = model.trace(ids), ref.trace(ids)
        selection = np.array(ids) - 16
        row[f'{name}_CA_RMSD_A'] = rmsd(fitted[selection], target)
        row[f'{name}_CA_RMSD_1D5R_A'] = rmsd(crystal_fitted[selection], crystal.trace(ids))
        row[f'{name}_CA_RMSD_from_start_A'] = rmsd(first_fitted[selection], first.trace(ids))
        row[f'{name}_shape_RMSD_A'] = rmsd(superpose(trace, target, trace), target)
        row[f'{name}_CA_Rg_A'] = rmsd(trace, trace.mean(axis=0))
    return row, fitted


def summarize(rows, category):
    result = []
    metrics = [k for k in rows[0] if k.endswith('_A')]
    for run in dict.fromkeys(r[category] for r in rows):
        candidates = [r for r in rows if r[category] == run]
        windows = WINDOWS if 'time_ns' in rows[0] else {'all': None}
        for name, limits in windows.items():
            sample = candidates if limits is None else [r for r in candidates if limits[0] <= r['time_ns'] <= limits[1]]
            for key in metrics:
                values = np.array([r[key] for r in sample])
                low, high = np.quantile(values, [0.1, 0.9])
                result.append({category: run, 'window_ns': name, 'metric': key, 'n': len(values),
                               'mean': values.mean(), 'median': np.median(values), 'p10': low, 'p90': high,
                               'min': values.min(), 'max': values.max()})
    return result


def read_existing_distances():
    path = ROOT / 'yang-md/matched-frames.csv'
    with path.open(newline='', encoding='utf8') as handle:
        return {float(r['elapsed_ns']): r for r in csv.DictReader(handle)}


def main():
    sequence = (ROOT / 'inputs/WT.fasta').read_text().splitlines()[1]
    crystal = load(ROOT / 'inputs/1D5R.pdb')
    archived = load(ROOT / 'yang-md/wt-1/pten.pdb')
    prior = read_existing_distances()
    assert len(sequence) == 403 and sorted(prior) == list(range(0, 501, 5))
    md, vectors = [], {}
    max_difference = 0.0
    for label in LABELS:
        variant = 'WT' if label.startswith('wt') else 'R130P'
        tpr, = (ROOT / 'yang-md' / label).glob('500ns*.tpr')
        gro = tpr.with_name(tpr.stem + '-input.gro')
        residues = {}
        for line in gro.read_text().splitlines()[2:-1]:
            i = int(line[:5])
            if 1 <= i <= len(sequence) and line[10:15].strip() == 'CA':
                assert i not in residues, (gro, i)
                residues[i] = seq1(line[5:10].strip())
        expected = ''.join(residues[i] for i in range(1, len(sequence) + 1))
        differences = [(i, wt, md_aa) for i, (wt, md_aa) in enumerate(zip(sequence, expected), 1) if wt != md_aa]
        assert differences == ([] if variant == 'WT' else [(130, 'R', 'P'), (155, 'Y', 'S'), (170, 'S', 'I')]), (label, differences)
        print(f'{label}: sequence differences against canonical WT: {differences}', flush=True)
        series = list(frames(HERE / 'frames' / f'{label}.pdb', expected))
        assert [time for time, _ in series] == list(range(0, 501, 5)), label
        vectors[label] = []
        for time, model in series:
            values, aligned = describe(model, archived, crystal, series[0][1])
            difference = abs(values['D92_130_CA_A'] - float(prior[time][label]))
            max_difference = max(max_difference, difference)
            md.append(dict(run=label, variant=variant, time_ns=time, **values))
            vectors[label].append(aligned)
    assert max_difference < 0.025, max_difference
    print(f'606 frames, max |D92-130 - prior gmx distance| = {max_difference:.4f} A', flush=True)
    write_csv(HERE / 'trajectory-metrics.csv', md)
    write_csv(HERE / 'trajectory-summary.csv', summarize(md, 'run'))

    per_residue, shape_pairs, md_displacements = [], [], {}
    for name, (lo, hi) in WINDOWS.items():
        avg = {label: np.array(coords)[lo//5:hi//5+1].mean(axis=0) for label, coords in vectors.items()}
        wt = np.array([avg[label] for label in LABELS[:3]]).mean(axis=0)
        md_displacements[name] = {label: avg[label] - wt for label in LABELS[3:]}
        for label in LABELS:
            delta = avg[label] - wt
            for i in WPD + P:
                dx, dy, dz = delta[i-16]
                per_residue.append(dict(window_ns=name, run=label, residue=i,
                                        dx_A=dx, dy_A=dy, dz_A=dz, displacement_A=np.linalg.norm(delta[i-16])))
        for a, label in enumerate(LABELS):
            for other in LABELS[a+1:]:
                for loop, ids in MEASURED.items():
                    ix = np.array(ids) - 16
                    a_trace, b_trace = avg[label][ix], avg[other][ix]
                    shape_pairs.append(dict(window_ns=name, first=label, second=other, loop=loop,
                                            mean_coordinate_RMSD_A=rmsd(a_trace, b_trace),
                                            mean_internal_shape_RMSD_A=rmsd(superpose(a_trace, b_trace, a_trace), b_trace)))
    write_csv(HERE / 'residue-displacements.csv', per_residue)
    write_csv(HERE / 'replicate-mean-rmsd.csv', shape_pairs)

    af2 = {v: load(next((ROOT / 'af2').glob(f'{v}_unrelaxed_rank_001_*.pdb'))) for v in ('WT', 'R130P', 'R130Q')}
    af3 = {}
    for v in af2:
        validate(af2[v], sequence, v)
        with ZipFile(ROOT / 'af3-server' / f'{v}.zip') as z:
            af3[v] = []
            for n in sorted(x for x in z.namelist() if re.search(r'_model_\d+\.cif$', x)):
                model = load_cif(io.StringIO(z.read(n).decode()), Path(n))
                validate(model, sequence, v)
                af3[v].append(model)
        assert len(af3[v]) == 5
    predictions, directions = [], []
    for method, models in (('AF2', {v: [m] for v, m in af2.items()}), ('AF3', af3)):
        for variant, members in models.items():
            for model_index, model in enumerate(members):
                for ref_index, ref in enumerate(models['WT']):
                    values, _ = describe(model, ref, crystal, ref)
                    common, af_coords = describe(model, archived, crystal, ref)
                    _, wt_coords = describe(ref, archived, crystal, ref)
                    for key in ('WPD_CA_RMSD_A', 'P_CA_RMSD_A', 'P_without_130_CA_RMSD_A'):
                        values['against_archive_' + key] = common[key]
                    for key in ('D92_130_CA_A', 'D92_C124_CA_A', 'WPD_P_centroids_A', 'H93_130_CA_A',
                                'P_CA_Rg_A', 'C124_130_CA_A'):
                        ref_values, _ = describe(ref, ref, crystal, ref)
                        values['delta_' + key] = values[key] - ref_values[key]
                    predictions.append(dict(method=method, variant=variant, model_index=model_index,
                                            wt_index=ref_index, **values))
                    if variant == 'R130P':
                        af_delta = af_coords - wt_coords
                        for window in ('250-500', '400-500'):
                            for run, md_delta in md_displacements[window].items():
                                for loop in ('WPD', 'P', 'P_without_130'):
                                    ix = np.array(MEASURED[loop]) - 16
                                    a, b = af_delta[ix].ravel(), md_delta[ix].ravel()
                                    directions.append(dict(method=method, model_index=model_index, wt_index=ref_index,
                                                           window_ns=window, run=run, loop=loop,
                                                           cosine=(a @ b) / (np.linalg.norm(a) * np.linalg.norm(b)),
                                                           af_displacement_rms_A=np.linalg.norm(a) / np.sqrt(len(ix)),
                                                           md_displacement_rms_A=np.linalg.norm(b) / np.sqrt(len(ix))))
    write_csv(HERE / 'prediction-metrics.csv', predictions)
    write_csv(HERE / 'prediction-md-directions.csv', directions)


if __name__ == '__main__':
    main()
