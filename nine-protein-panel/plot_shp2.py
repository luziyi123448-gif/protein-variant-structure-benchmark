"""Plot SHP2 experimental, AlphaFold2 and existing project MD distances."""

import argparse
import csv
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


ROOT = Path(__file__).resolve().parent / "readouts"
NAMES = ("D61–C459", "461–R465", "D425–C459")
METRICS = dict(zip(NAMES, ("D61CA-C459CA", "CA461-R465CA", "D425CA-C459CA")))
MD_METRICS = dict(zip(NAMES, ("D61_C459_CA", "461_R465_CA", "D425_C459_CA")))
METHODS = {"experiment": ("X-ray", "#263747"), "MD": ("Closed-start MD", "#007E77"),
           "AlphaFold2": ("AlphaFold2", "#B84725")}


def main(md_source):
    md = json.loads(md_source.read_text(encoding="utf8"))
    assert md["state"] == "complete"
    source = md["windows"]["full"]
    with (ROOT / "distances.csv").open(encoding="utf-8-sig") as f:
        distances = {(r["method"], r["variant"], r["metric"]): float(r["value_A"])
                     for r in csv.DictReader(f) if r["gene"] == "PTPN11" and r["value_A"]}
    rows = []
    for method, (label, _) in METHODS.items():
        for metric in NAMES:
            if method == "MD":
                data = source[MD_METRICS[metric]]
                wt, mutant = (10 * data["group_means"][v] for v in ("WT", "A461T"))
                n_positive = sum(float(x) > 0 for x in data["by_block_vs_wt"]["A461T"].values())
                assert len(data["by_block_vs_wt"]["A461T"]) == 3
            else:
                wt, mutant = (distances[method, v, METRICS[metric]] for v in ("WT", "A461T"))
                n_positive = None
            rows.append({"method": label, "metric": metric, "WT_A": wt, "A461T_A": mutant,
                         "delta_A": mutant - wt, "MD_replicate_delta_positive_of_3": n_positive})
    with (ROOT / "SHP2-A461T-three-methods.csv").open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    lookup = {(row["method"], row["metric"]): row for row in rows}
    fig, (left, right) = plt.subplots(1, 2, figsize=(11.3, 4.4), layout="constrained")
    for offset, (method, (label, color)) in enumerate(METHODS.items()):
        x = np.arange(3) + (offset-1) * 0.16
        if method == "MD":
            y = [lookup[label, NAMES[0]][f"{v}_A"] for v in ("WT", "A461T")]
            left.plot(x[[0, 2]], y, "o", color=color, label=label)
        else:
            y = [distances[method, v, METRICS[NAMES[0]]] for v in ("WT", "E76K", "A461T")]
            left.plot(x, y, "o", color=color, label=label)
        y = np.arange(len(NAMES)) + (offset-1) * 0.22
        delta = [lookup[label, metric]["delta_A"] for metric in NAMES]
        right.barh(y, delta, height=.19, color=color)
        for height, value in zip(y, delta):
            right.text(value + (.05 if value > 0 else -.05), height, f"{value:+.2f}",
                       va="center", ha="left" if value > 0 else "right", fontsize=9)
    left.set(xticks=range(3), xticklabels=("WT", "E76K", "A461T"), ylabel="Cα distance (Å)",
             title="D61 to C459 separates SHP2 domain poses")
    left.legend(frameon=False, loc="center right")
    right.set(yticks=range(3), yticklabels=NAMES, xlim=(-4.95, .75), xlabel="A461T minus WT (Å)",
              title="The same three readouts for A461T")
    right.invert_yaxis()
    right.axvline(0, color="#555555", linewidth=.8)
    left.grid(axis="y", alpha=.23)
    right.grid(axis="x", alpha=.23)
    fig.savefig(ROOT / "SHP2-three-methods.png", dpi=180)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("md_source", type=Path)
    main(parser.parse_args().md_source)
