# MG-EnsembleTR

Reuse per-locus genotype votes and reduce consensus allocations

The main changes are in ensembletr/recordcluster.py. See scripts/prepare_low_memory.py for the optional lean environment. The optional scripts/ensemble-pack command needs bgzip from MG-HTSlib with --tabix support. Tie and allele ordering can depend on graph traversal.

Base revision `f808bc5dcc1ebe2335a27a344bbb0150e323049b`
