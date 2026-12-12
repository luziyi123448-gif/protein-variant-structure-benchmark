# PTEN WT、R130Q、R130P 的结构对照

2026-11-13 本机实跑。以人 PTEN [UniProt P60484](https://www.uniprot.org/uniprotkb/P60484/entry) 的 403 aa 编号为准。

## 方法和产物

- **AlphaFold2 直接预测**。ColabFold 1.6.2，`alphafold2_ptm` 模型 1，种子 0，3 次 recycle，`max-msa 64:128`。对公开 WT 序列取得 MMseqs2 MSA，原始 A3M 有 8,283 条非查询行。三次推理保留同源行，仅替换查询行第 130 位。使用本地 RTX 5070 Ti 和 DeepMind 权重，没有结构模板、初始坐标或 Amber relaxation。`run_af2.py` 复用本机 GPU 锁，`af2/config.json`、`af2/log.txt` 保存设置和运行结果。三个 `*_unrelaxed_rank_001_*.pdb` 均核对了完整 403 aa 序列及第 130 位原子身份。[ColabFold](https://doi.org/10.1038/s41592-022-01488-1) · [AlphaFold2](https://github.com/google-deepmind/alphafold)
- **FoldX 5**。使用本机已有 FoldX 5，对三组共用的本次 AlphaFold2 WT 坐标运行 `BuildModel`，两项突变各 `--numberOfRuns=1`。按同样命令在已有 [AlphaFold DB P60484 v6](https://alphafold.ebi.ac.uk/entry/P60484) WT 上做输入敏感性对照。两组采用与本机既有 PTEN 工作流相同的直接 `BuildModel` 调用，保留原始 WT、两份突变体和各自的重排 WT。`PTEN_1.pdb` 对应 R130Q，`PTEN_2.pdb` 对应 R130P，`WT_PTEN_1.pdb` 和 `WT_PTEN_2.pdb` 为对应的配对 WT。[FoldX BuildModel](https://foldxsuite.crg.eu/command/BuildModel)
- **测量**。对齐链 A 的 139 个 Cα，范围 16–185，排除 WPD-loop 88–98、P-loop 123–130、TI-loop 160–171。每个模型分别与其 WT 输入及 1D5R 比较，FoldX 另与对应重排 WT 比较。几何测量均使用三维坐标。叠图采用相同参考系，在 1D5R 两条环的前两个主成分方向上投影。`analyze.py` 生成 `readouts/` 内的总表、逐位移、置信度、晶体接触表和图。[环定义](https://doi.org/10.1021/acs.jcim.2c00441) · [1D5R 实验坐标](https://www.rcsb.org/structure/1D5R)

FoldX 在所选工作目录执行下列命令。`individual_list.txt` 使用 LF 换行。

```sh
foldx5 --command=BuildModel --pdb=PTEN.pdb --mutant-file=individual_list.txt --numberOfRuns=1
```

## 共享 WT 的测量结果

| 方法和序列 | WPD Cα RMSD，Å | P-loop Cα RMSD，Å | D92–130 Cα，Å | D92 羧酸 O–C124 Sγ 最短距，Å | 130 φ/ψ，° |
|---|---:|---:|---:|---:|---:|
| 共享 WT | 0.000 | 0.000 | 7.377 | 6.060 | −61.6 / −47.9 |
| FoldX R130Q | 0.000 | 0.000 | 7.377 | 6.210 | −61.6 / −47.9 |
| FoldX R130P | 0.000 | 0.000 | 7.377 | 6.428 | −61.6 / −47.9 |
| AlphaFold2 R130Q | 0.069 | 0.044 | 7.373 | 6.038 | −60.9 / −47.6 |
| AlphaFold2 R130P | 0.395 | 0.295 | 6.970 | 4.869 | −55.4 / −42.5 |

- **R130Q**。AlphaFold2 两条环的差值小于 0.07 Å。FoldX 保持骨架，D92 羧酸 O–C124 Sγ 的变化取决于 WT 起点。共享 WT 路线的配对距离为 6.393→6.210 Å，AFDB v6 路线为 5.694→9.895 Å，后者来自 D92 侧链重排。
- **R130P**。AlphaFold2 的最大 WPD-loop Cα 位移在 D92（0.674 Å），最大 P-loop Cα 位移在 A126（0.405 Å）。D92–C124 Cα 从 8.423 缩到 7.615 Å。FoldX 保留两条环的骨架坐标。共享 WT 路线的 C124 Sγ 相对原始输入位移 0.498 Å，配对重排 WT 的 Sγ 已经移到同一位置。
- **WT 校对**。本次 AlphaFold2 WT 与 1D5R 的 WPD/P-loop Cα RMSD 分别为 0.766/0.896 Å。1D5R 含酒石酸，R130 NH2 至其 O41 为 2.63 Å。晶体为截短构建体，含酒石酸及结晶条件差异。上述 WT 差距提供量级参考。R130P 的 D92 pLDDT 为 82.38，WT 为 89.81，置信度与实际催化活性是不同量。[1D5R](https://www.rcsb.org/structure/1D5R) · [pLDDT 变异评估](https://doi.org/10.1371/journal.pone.0282689)
- **FoldX 能量项**。原始 `Dif_PTEN.fxout` 中，AFDB v6 输入的 R130Q/R130P ΔΔG 为 +0.620/−0.517 kcal/mol，共享 WT 输入为 −0.623/−1.243 kcal/mol。Yang 的发布表 `paras.txt` 给出 +1.827/−0.753 kcal/mol。R130Q 在本次两种输入之间已改变符号。这些数值是模型分数，实验对照见下。[Yang 原始发布材料](https://zenodo.org/records/15023200)

## 实验能约束到哪里

1. R130Q 与 R130P 都失去 WT Arg130 的带正电胍基。1D5R 给出胍基与结合在活性口袋中酒石酸的直接近邻。Han 等测到 R130Q 体外磷脂磷酸酶活性丧失。Mighell 等的酵母功能分数为 R130Q −2.040（SE 0.348）、R130P −3.153（SE 0.480）。Post 等在 HEK293 细胞测得两者抑制 pAKT 的功能受损。R130Q 的功能读出说明，明显的环骨架偏移并非解释功能损失的必要前提。[Han 2000](https://aacrjournals.org/cancerres/article/60/12/3147/506344/Functional-Evaluation-of-PTEN-Missense-Mutations) · [Mighell 2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC5986715/) · [Post 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7190743/)
2. R130P 活细胞 FLIM 探针的荧光寿命较 WT 增加 0.54 ± 0.002 ns（254 个细胞）。作者将其解释为紧凑闭合态受扰动。该实验读出取自两端标记，所测尺度无法定位 D92、C124 或两个环。此次未找到能核对 R130Q、R130P 局部原子坐标的实验结构。[FLIM Fig. 8](https://pmc.ncbi.nlm.nih.gov/articles/PMC11978514/#Fig8)
3. 本次 R130P 的 AlphaFold2 静态 D92–130 Cα 距离缩短 0.407 Å，Yang 的 R130P 分子动力学轨迹报告距离增大。两次计算采样条件不同。当前 AlphaFold2 每序列只有一个模型和种子，模型是无膜、无底物的单体静态坐标，环位移及距离方向仍待实验验证。[Yang 2025 Fig. 9](https://pmc.ncbi.nlm.nih.gov/articles/PMC11785095/)
