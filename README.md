# MG-EnsembleTR

In a single-core 127-row comparison, EnsembleTR 1.0.1 ran in 117.30 s at 112.06 MiB peak RSS. MG ran in 1.50 s at 67.81 MiB (39.5% lower).

**Why results differ.** 95 rows differed, including 85 with a change in NCOPY. Upstream takes repeat counts from the input caller. MG divides the final allele length, including aligned flanks, by the repeat period. Graph order can also affect representative alleles and EXP. These timings compare different outputs.

## Quick start

Download the Linux x86-64 archive and its SHA-256 file from [v1.0.0](https://github.com/MikeGong1/MG-EnsembleTR/releases/tag/v1.0.0). Run these commands in the download directory, replacing the example inputs with your own.

```bash
sha256sum -c MG-EnsembleTR-v1.0.0-linux-x86_64.tar.gz.sha256
tar -xzf MG-EnsembleTR-v1.0.0-linux-x86_64.tar.gz
export PATH="$PWD/MG-EnsembleTR-v1.0.0-linux-x86_64/bin:$PATH"
EnsembleTR --vcfs gangstr.vcf.gz,hipstr.vcf.gz --ref ref.fa --out consensus.vcf
```

Provide sorted, indexed caller VCFs and their matching reference. Use --baseline-vcf only for local repair. [Upstream documentation](https://github.com/gymrek-lab/EnsembleTR).

## Citation and license

Cite [MikeGong1, MG-EnsembleTR v1.0.0](https://github.com/MikeGong1/MG-EnsembleTR/releases/tag/v1.0.0) and the original research listed in [CITATION.cff](CITATION.cff).

[MIT + NO CLAUDE (MITNC-1.0)](LICENSE-MG.txt) covers separately licensable original MG contributions. Upstream and third-party licenses remain in effect.
