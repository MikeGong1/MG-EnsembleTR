"""Exercise the optimized path against the scalar rules on the same allele graph."""
from types import SimpleNamespace

import numpy as np
import pytest
from pyfaidx import Fasta
from trtools.utils.tr_harmonizer import VcfTypes

from ensembletr import recordcluster as rc, utils, vcfio


def test_sample_permutation_and_field_lifetime():
    names = ["C", "A", "B", "A"]
    output = ["A", "B", "C"]
    columns = rc.SampleColumns(names, output)
    assert tuple(columns.indices(output)) == (1, 2, 0)
    with pytest.raises(ValueError):
        columns.index("X")

    requests = []
    for q in (0.125, 0.625):
        def read(name):
            requests.append(name)
            return np.array([[np.nan], [q], [1.005], [0.3]], dtype=np.float32)

        record = SimpleNamespace(POS=1, REF="AC", format=read)
        ro = rc.RecordObj(record, VcfTypes.gangstr, columns, SimpleNamespace(motif="AC"))
        assert list(ro.sample_scores(output)) == [q, 1, None]
        assert ro.GetScore("A") == q
        assert type(ro.GetScore("B")) is int
        assert np.isnan(ro.GetScore("C"))
    assert requests == ["Q", "Q"]


def test_packed_indices_retain_sign_order_and_missing_values():
    gt = np.array([[32767, 0, 0], [1, -1, 1], [-1, -2, 0], [0, 1, 0]], dtype=np.int16)
    record = SimpleNamespace(POS=1, REF="AC", genotype=SimpleNamespace(array=lambda: gt))
    hm = SimpleNamespace(motif="AC", alt_alleles=range(32767))
    names = ["a", "b", "c", "d"]
    ro = rc.RecordObj(record, VcfTypes.gangstr, names, hm)
    assert ro.GetCalledAlleles() == {0, 1, -1, 32767}
    assert list(ro.sample_calls(names)) == [(32768 << 16) + 1, 2 << 16, 0, (1 << 16) + 2]


def test_ambiguous_motif_preserves_first_left_expansion():
    # S expands as G, C in that order; both are allowed by N.
    assert utils.MotifEquality("AS", "AN") == (True, "AG")
    assert utils.MotifEquality("AN", "AS") == (True, "AC")
    assert utils.MotifEquality("N" * 24, "TCAG" * 6) == (True, "ACTG" * 6)
    assert utils.MotifEquality("AAAAAN", "CCCCCN") == (False, None)


@pytest.mark.parametrize("include_eh", [True, False])
def test_reader_and_consensus_on_one_graph(tmp_path, include_eh):
    # All caller columns are in different orders. The caller-specific extra
    # samples must not enter consensus, and nested numeric keys must retain
    # both near-tie precision and Python int vs NumPy float semantics.
    common = ["A", "B", "C", "D", "E", "F", "G", "H"]
    case = [
        ("source=adVNTR", "VID=1;RU=AC", "GT:ML", "ACAC", "ACACAC", 2),
        ('ALT=<ID=STR3,Description="three">', "VARID=1;RU=AC;RL=4;END=6",
         "GT:REPCN:REPCI", "C", "<STR3>", 2),
        ("command=HipSTR", "START=3;END=6;PERIOD=2", "GT:Q", "ACAC", "ACACAC", 3),
        ("command=GangSTR", "RU=AC", "GT:Q", "ACAC", "ACACAC", 3),
    ]
    paths = []
    for k, (source, info, fmt, ref, alt, pos) in enumerate(case):
        path = tmp_path / f"caller{k}.vcf"
        paths.append(str(path))
        names = common[k:] + common[:k] + [f"extra{k}"]
        with path.open("w") as out:
            out.write(f"##fileformat=VCFv4.2\n##contig=<ID=chr1,length=10>\n##{source}\n")
            for kind, fields in (("INFO", ("RU", "VID", "VARID", "RL", "END", "START", "PERIOD")),
                                 ("FORMAT", ("GT", "ML", "Q", "REPCI", "REPCN"))):
                for field in fields:
                    typ = ("Integer" if field in ("RL", "END", "START", "PERIOD")
                           else "Float" if field in ("ML", "Q") else "String")
                    out.write(f'##{kind}=<ID={field},Number=1,Type={typ},Description="{field}">\n')
            out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(names) + "\n")
            cells = []
            for name in names:
                i = common.index(name) if name in common else 0
                if i == 4 or (i == 6 and k == 1):
                    cells.append("./.:.:." if k == 1 else "./.:.")
                elif k == 1:
                    cells.append("0/1:2/3:2-2/3-3" if i % 2 else "1/1:3/3:3-3/3-4")
                else:
                    gt = ("0/0", "0/1", "1/0", "1/1")[(i + k) % 4]
                    q = ("1.005", "1", "0", "0.125", ".", "0.995", "0.5", "0.85")[i]
                    cells.append(gt + ":" + q)
            out.write(f"chr1\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\t{info}\t{fmt}\t" + "\t".join(cells) + "\n")
    if not include_eh:
        # Float quality columns can share packed genotype/score keys.
        paths.pop(1)
    path = tmp_path / "ref.fa"
    path.write_text(">chr1\nACACACACAC\n")
    with Fasta(str(path)) as fasta:
        readers = vcfio.Readers(paths, fasta)
        assert sorted(readers.samples) == common
        cluster, = readers.getMergableCalls().RecordClusters
        resolver = rc.RecordResolver(cluster)
        assert resolver.Resolve()
        fast = list(resolver.SampleFields())
        original = resolver.resolution_score["A"]
        resolver.resolution_score["A"] = 0.33
        assert list(resolver.SampleFields())[cluster.samples.index("A")].split(":")[4] == "0.33"
        resolver.resolution_score["A"] = original
        assert fast == list(resolver.SampleFields())
        expected = {}
        for sample in cluster.samples:
            calls = cluster.GetSampleCall(sample)
            scores = cluster.GetQualScore(sample)
            ids, support, score, counts = resolver.GetConnectedCompForSingleCall(calls, scores)
            pair = resolver.ResolveSequenceForSingleCall(ids, calls, sample, cluster.hipstr_allele_frequency)
            expected[sample] = (pair, support, score, counts)
        for sample, (pair, support, score, counts) in expected.items():
            assert resolver.resolved_prealleles[sample] == pair
            assert resolver.resolution_method[sample] == support
            assert resolver.resolution_score[sample] == score
            assert list(resolver.allele_support[sample].items()) == list(counts.items())
        assert fast == list(resolver.SampleFields())
        resolver.update()
        assert fast == list(resolver.SampleFields())
        assert resolver.Resolve() and fast == list(resolver.SampleFields())
        resolver.sample_to_info["A"]["GB"] = "edited"
        assert list(resolver.SampleFields())[cluster.samples.index("A")].split(":")[1] == "edited"
        for wrapper in readers.vcfwrappers:
            wrapper.vcfreader.close()
