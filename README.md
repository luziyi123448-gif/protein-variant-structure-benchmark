# Multi-Method Structural Benchmark of Oncogenic & RASopathy Protein Variants

**Human–AI Collaborative Research Benchmark | Public Sequences & Experimental Coordinates Only**  
**Contributor:** Ziyi Lu (Soochow University) · [github.com/luziyi123448-gif](https://github.com/luziyi123448-gif)

> **Scope & Transparency Statement**  
> This repository hosts scripts, lightweight geometry readouts, and benchmark figures comparing **experimental crystal/cryo-EM structures (RCSB PDB / PDBe)**, **local AlphaFold2 (ColabFold 1.6.2)**, **FoldX 5**, and **published/explicit molecular dynamics readouts** across nine cancer/RASopathy proteins (`1,277` protein–PDB pairs) and PTEN Arg130 variants.  
> All heavy raw files (MSAs `.a3m`, mmCIF/PDB ensembles, Zenodo/GROMACS `.xtc/.trr` trajectories) are excluded for repository portability and can be regenerated/downloaded via the included public API scripts. No unpublished third-party laboratory datasets or confidential files are included.

---

## Sub-projects

1. **[Nine-Protein Structural Evidence Panel](nine-protein-panel/README.md)** (`nine-protein-panel/`)
   - Cross-references 9 target proteins (`KRAS`, `PTPN11/SHP2`, `PIK3CA`, `BRAF`, `MAP2K1/MEK1`, `MAP2K2/MEK2`, `PTEN`, `RAF1`, `SOS1`) across `1,277` UniProt–PDB pairings (`pdb_catalog.py`, `geometry.py`, `run_af2.py`).
   - Quantifies where template-free monomeric AlphaFold2 underestimates large conformational shifts observed in matched crystal pairs (e.g., SHP2 E76K N-SH2 domain `59.37 Å` vs `11.98 Å`; MEK1 C121S `15.15 Å` vs `0.52 Å`; BRAF V600E `7.18 Å` vs `0.23 Å`) and compares three independent routes on SHP2 A461T.
2. **[PTEN R130Q / R130P Structural & Energy Comparison](pten-r130-comparison/README.md)** (`pten-r130-comparison/`)
   - Compares local AlphaFold2 (`run_af2.py`), FoldX 5 `BuildModel` (two WT baselines: local AF2 WT vs AlphaFold DB v6 WT), and published GROMACS MD trajectory reassessment (`r130p-reassessment/PTEN-R130P-复评.md`).
   - Highlights two structural caveats for protein engineering: (a) minimal backbone RMSD (`0.044–0.069 Å` in R130Q) still abolishes activity due to loss of the catalytic Arg130 guanidinium group; (b) FoldX `ΔΔG` for R130Q flips sign (`+0.620` vs `-0.623 kcal/mol`) depending on the WT starting structure.

---

## Representative Figures

### SHP2 Three-Method Geometric Comparison (Crystal vs Closed-State MD vs AF2)
![SHP2 Three Methods](nine-protein-panel/readouts/SHP2-three-methods.png)

### PTEN Catalytic Loop Overlay (WPD-loop & P-loop under 1D5R Alignment)
![PTEN Loop Overlay](pten-r130-comparison/readouts/loop-overlay.png)
