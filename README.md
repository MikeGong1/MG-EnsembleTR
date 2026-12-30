# MGEnsembleTR

In a single-core 127-row comparison, EnsembleTR 1.0.1 ran in 117.30 s at 112.06 MiB peak RSS. MG ran in 1.50 s at 67.81 MiB (39.5% lower).

**Why results differ.** 95 rows differed, including 85 with a change in NCOPY. Upstream takes repeat counts from the input caller. MG divides the final allele length, including aligned flanks, by the repeat period. Graph order can also affect representative alleles and EXP. These timings compare different outputs.
