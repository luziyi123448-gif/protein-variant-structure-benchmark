"""Render the trajectory comparisons from the saved numeric results."""

import csv
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np

HERE = Path(__file__).resolve().parent
COLORS = {'R130P-1': '#0072b2', 'R130P-2': '#c54f12', 'R130P-3': '#00845e'}
PANEL_METRICS = [
    ('D92_130_CA_A', 'D92–130 Cα distance'),
    ('D92_C124_CA_A', 'D92–C124 Cα distance'),
    ('WPD_CA_RMSD_A', 'WPD-loop Cα RMSD to archive WT input'),
    ('P_CA_RMSD_A', 'P-loop Cα RMSD to archive WT input'),
]


def read(filename):
    with (HERE / filename).open(newline='', encoding='utf8') as handle:
        return list(csv.DictReader(handle))


def main():
    plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False,
                         'axes.labelcolor': '#27354a', 'text.color': '#152439',
                         'xtick.color': '#37475b', 'ytick.color': '#37475b',
                         'font.family': 'DejaVu Sans', 'savefig.dpi': 220})
    fig, axes = plt.subplots(2, 2, sharex=True, figsize=(11, 7.1))
    fig.subplots_adjust(left=.08, right=.97, bottom=.13, top=.80, wspace=.21, hspace=.32)
    md = read('trajectory-metrics.csv')
    runs = {label: [r for r in md if r['run'] == label]
            for label in ('wt-1', 'wt-2', 'wt-3', *COLORS)}
    for ax, (key, label) in zip(axes.flat, PANEL_METRICS):
        ax.set_axisbelow(True)
        ax.grid(axis='y', linewidth=.55, color='#dce3ed')
        ax.axvspan(400, 500, color='#e6edf7', alpha=.68, linewidth=0, zorder=0)
        for run, records in runs.items():
            time = np.array([float(r['time_ns']) for r in records])
            values = np.array([float(r[key]) for r in records])
            ax.plot(time, values, color=COLORS.get(run, '#9ca6b5'),
                    linewidth=1.4 if run in COLORS else .8,
                    alpha=.91 if run in COLORS else .67, solid_joinstyle='round')
        ax.set_title(label, loc='left', fontsize=11.5, fontweight='bold')
        ax.set_ylabel('Å')
        ax.set_xlim(0, 500)
        ax.set_xticks(np.arange(0, 501, 100))
    for ax in axes[-1]:
        ax.set_xlabel('Simulation time (ns)')
    handles = [Line2D([], [], color='#9ca6b5', label='WT, 3 replicates'),
               *(Line2D([], [], color=color, label=f'Archive replicate {label[-1]}')
                 for label, color in COLORS.items()),
               Patch(facecolor='#e6edf7', label='400–500 ns')]
    fig.text(.08, .955, 'PTEN catalytic loops across the six archived trajectories',
             fontsize=19, fontweight='bold')
    fig.text(.08, .915, 'Archive replicates labeled R130P carry R130P / Y155S / S170I.',
             fontsize=11, color='#37475b')
    fig.legend(handles=handles, ncol=5, frameon=False, loc='upper left',
               bbox_to_anchor=(.07, .89), fontsize=9.5)
    fig.text(.08, .043, 'Saved coordinates sampled every 5 ns. Loop RMSDs use a common phosphatase-core alignment.',
             fontsize=9.5, color='#37475b')
    fig.savefig(HERE / 'trajectory-comparison.png')
    plt.close(fig)


if __name__ == '__main__':
    main()
