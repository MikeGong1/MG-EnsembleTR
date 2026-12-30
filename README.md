# MGEnsembleTR

Consensus tandem repeat genotyping and local VCF repair based on EnsembleTR. Reuses genotype votes and reduces per-sample allocations.

**The benchmark uses a fixed-order replay of a modified baseline.** Copy-number definitions differ from upstream, and a fresh run can choose different representative alleles.

This repository builds on [gymrek-lab/EnsembleTR](https://github.com/gymrek-lab/EnsembleTR). See the [baseline documentation](https://github.com/MikeGong1/MGEnsembleTR/blob/f808bc5dcc1ebe2335a27a344bbb0150e323049b/README.md) and the [MG source revision](https://github.com/MikeGong1/MGEnsembleTR/tree/45fe72110eb43be8004e826da27604ce0437d1e3) for the two code snapshots.

## What changed

- [ensembletr/recordcluster.py](ensembletr/recordcluster.py) — Reuses votes and output representations for samples with identical genotype and quality inputs at a locus. Retains scalar scoring and editable sample views.
- [ensembletr/overlap_repair.py](ensembletr/overlap_repair.py) — Limits work to the records involved in local repair.
- [scripts/prepare_low_memory.py](scripts/prepare_low_memory.py) — Prepares a separate environment that defers statistical imports. Optional scripts/ensemble-pack uses the one-pass indexing support in MGHTSlib.

## Performance and memory

The matched baseline is the existing repair-capable revision f808bc5. Three single-core runs on Xeon Platinum 8358 replayed identical inputs and graph order against archived outputs. The table covers process startup through VCF writing. Compression and indexing are excluded. The first optimized consensus run included a wait and was retained.

These measurements come from development builds. Unless specified otherwise, elapsed time and peak RSS are medians across runs. A fresh build can differ with the compiler, linked libraries and input. Times are wall-clock seconds. Speedup is baseline time divided by MG time. Peak RSS is in MiB. Negative RSS changes indicate savings.

| Workload | Baseline (s) | MG (s) | Speedup | Baseline RSS | MG RSS | RSS change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Consensus, eight windows | 118.3911 | 1.5066 | 78.58× | 112.52 | 68.09 | -39.5% |
| Local repair, 62 input rows | 16.2488 | 0.4767 | 34.09× | 110.99 | 69.15 | -37.7% |

## Result agreement and limits

Fixed-order replay matched VCF, stdout, diagnostics and applicable audit files. Compressed files and indexes also matched in the packaging check. Independent runs can resolve ties differently. Against upstream 1.0.0 and 1.0.1, 106 and 95 of 127 records differed respectively, including 81 and 85 with an NCOPY difference. Their single-run times were 123.266 s and 117.302 s with 111.94 and 112.06 MiB, versus 1.500 s and 67.81 MiB here. Those are different results, so no equivalent-output speedup is claimed against either upstream release.

The change in `NCOPY` predates the performance work. [Upstream 1.0.1](https://github.com/gymrek-lab/EnsembleTR/blob/dbda15bcf92c2416fb011d1337ddfead1b4d77b6/ensembletr/recordcluster.py) uses the contributing caller’s repeat count. [The modified definition](ensembletr/recordcluster.py#L825) divides the length of the final GT-selected consensus allele by PERIOD and rounds to two decimals. Padding a call to a common span can therefore change the reported count. In the [included test](ensembletr/tests/test_consensus_ncopy.py), a three-base motif and final lengths of 11 and 8 give 3.67 and 2.67 copies. The caller reports 3.0 and 2.0. The genotype remains 1/0. This difference persists with fixed allele order. The full-consensus comparison did not invoke the separate `--baseline-vcf` repair mode. The comparison does not assign a cause to every discordant row.

There is also an order-dependent choice. With one node per caller and no HipSTR node, [the resolver](ensembletr/recordcluster.py#L503-L512) takes the first node in the component. The representative supplies the flank-extension flag (EXP). Candidate deduplication also uses a [set](ensembletr/recordcluster.py#L1029). A fixed string hash seed alone did not stabilize the output. In eight launches of a synthetic case the optimized build produced five EXP orderings. In a separate three-round comparison with an earlier optimized build, some allele sequences and EXP values changed, but unordered NCOPY pairs, unordered GB pairs and missingness agreed. This check does not establish deterministic VCF output.

## Quick start

Run these commands in an environment with the [upstream prerequisites](https://github.com/MikeGong1/MGEnsembleTR/blob/f808bc5dcc1ebe2335a27a344bbb0150e323049b/README.md). Replace example paths with your own.

```bash
git clone --branch mg-optimized https://github.com/MikeGong1/MGEnsembleTR.git
cd MGEnsembleTR
python -m pip install .
EnsembleTR --help
```

[Build and usage notes](MG.md) · [Source changes](https://github.com/MikeGong1/MGEnsembleTR/compare/f808bc5dcc1ebe2335a27a344bbb0150e323049b...45fe72110eb43be8004e826da27604ce0437d1e3)

## License

See the [upstream license](LICENSE). MITNC applies only to separately licensable original MG contributions, including the new documentation and benchmark commentary. Upstream materials, third-party components, and rights already granted remain governed by their existing terms. See [MIT + NO CLAUDE (MITNC-1.0)](LICENSE-MG.txt) for the exclusion and its scope.

## Citation

Please cite the original method and identify the software revision used in your analysis. For this MG source snapshot, cite [MikeGong1, MGEnsembleTR (2026), 45fe72110eb4](https://github.com/MikeGong1/MGEnsembleTR/tree/45fe72110eb43be8004e826da27604ce0437d1e3). [CITATION.cff](CITATION.cff) contains the software citation.

- [A deep population reference panel of tandem repeat variation. Nature Communications, 2023](https://doi.org/10.1038/s41467-023-42278-3)
