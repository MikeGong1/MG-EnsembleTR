"""
Classes to keep track of mergeable records
"""

import trtools.utils.tr_harmonizer as trh
from collections import defaultdict
from itertools import combinations
from functools import cached_property, lru_cache
import networkx as nx
import numpy as np
import sys

from . import utils as utils

CC_PREFIX = 'cc'

convert_type_to_idx = {trh.VcfTypes.advntr: 0,
                       trh.VcfTypes.eh: 1,
                       trh.VcfTypes.hipstr: 2,
                       trh.VcfTypes.gangstr: 3,
                       }

class SampleColumns:
    """Index one reader's actual sample order, retaining list.index semantics."""

    def __init__(self, samples, output=None):
        self.names = samples
        self.output = output
        self.order = None
        if output is not None:
            order = tuple(map(self._positions().get, output))
            if None not in order:
                self.order = order

    def _positions(self):
        by_name = {}
        for i, sample in enumerate(self.names):
            by_name.setdefault(sample, i)
        return by_name

    @cached_property
    def by_name(self):
        return self._positions()

    def indices(self, samples):
        if samples is self.output and self.order is not None:
            return self.order
        return map(self.index, samples)

    def index(self, sample):
        try:
            return self.by_name[sample]
        except KeyError:
            raise ValueError(f"{sample!r} is not in list") from None


class RecordObj:
    r"""
    Main object to store a VCF record and associated metadata

    Parameters
    ----------
    rec : cyvcf2.VCF.vcfrecord
       VCF record for the object
    vcf_type: trh.TRRecordHarmonizer.vcftype
       Type of the VCF file
    vcf_samples: list or SampleColumns
       Names in the actual reader order, or a shared index of those names.
    harmonized: trh.TRRecord, optional
       The same record, if already harmonized by Readers.
    """
    def __init__(self, rec, vcf_type, vcf_samples, harmonized=None):
        self.cyvcf2_record = rec
        self.vcf_type = vcf_type
        self.hm_record = harmonized if harmonized is not None else trh.HarmonizeRecord(vcf_type, rec)
        # Closed, one-based span of the alleles used below. HipSTR may
        # include flanks outside INFO/START and INFO/END in its full alleles.
        self.pos = rec.POS
        if vcf_type in (trh.VcfTypes.advntr, trh.VcfTypes.eh):
            self.pos += 1
        if vcf_type == trh.VcfTypes.eh:
            self.end = rec.end
            if self.end - self.pos + 1 != rec.INFO["RL"]:
                raise ValueError(f"ExpansionHunter POS/END/RL disagree at {rec.CHROM}:{rec.POS}")
        else:
            self.end = self.pos + len(rec.REF) - 1
        self.motif = self.hm_record.motif
        self.prepend_seq = ''
        self.append_seq = ''
        self.columns = (vcf_samples if isinstance(vcf_samples, SampleColumns)
                        else SampleColumns(vcf_samples))
        self.vcf_samples = self.columns.names
        self._call_strings = {}
        self._eh_scores = {}

    @cached_property
    def _diploid(self):
        # cyvcf2's packed representation pads mixed ploidy and uses int16.
        # Only use it when both indices can be encoded without loss.
        if len(self.hm_record.alt_alleles) > np.iinfo(np.int16).max:
            return None
        genotype = self.cyvcf2_record.genotype
        if genotype is None:
            return None
        gt = genotype.array()
        # Padded missing calls are ignored. A called haploid must keep
        # cyvcf2's original list representation, including its phase bit.
        if gt.shape[1] == 3 and not np.any((gt[:, 0] != -1) & (gt[:, 1] == -2)):
            return gt[:, :2]
        return None

    @cached_property
    def genotypes(self):
        return self.cyvcf2_record.genotypes

    @cached_property
    def _quality(self):
        # cyvcf2 materializes the entire column even for one sample.
        if self.vcf_type == trh.VcfTypes.eh:
            return (self.cyvcf2_record.format("REPCI"), self.cyvcf2_record.format("REPCN"))
        return self.cyvcf2_record.format("ML" if self.vcf_type == trh.VcfTypes.advntr else "Q")

    def GetCalledAlleles(self):
        r"""
        Get the set of all alternate alleles
        with at least one calls

        Returns
        -------
        al_idx : set of int
            Set of called alleles (based on REF/ALT fields)
        """
        if self._diploid is not None:
            # As in the scalar loop, insert alleles in reader order and keep
            # the second allele even for a partial call such as 0/.
            valid = self._diploid[self._diploid[:, 0] != -1]
            return set(valid.ravel().tolist())
        al_idx = set()
        for call in self.genotypes:
            if call[0] != -1 and len(call) == 3:
                al_idx.add(call[0])
                al_idx.add(call[1])
        return al_idx

    def GetROSampleCall(self, sample):
        r"""
        Get the genotype of a single sample

        Parameters
        ----------
        samp_idx : int
           Index of the sample

        Returns
        -------
        sample_gt : [int, int, bool]
           Corresponds to the genotype alleles and phasing
           (based on cyvcf2 representation)
        """
        samp_idx = self.columns.index(sample)
        return self.genotypes[samp_idx]

    def GetSampleString(self, sample):
        r"""
        Get a user-readable string of a sample's genotype

        Parameters
        ----------
        samp_idx : int
           Index of the sample

        Returns
        -------
        callstr : str
            Format is "caller=allele1,allele2"
            Caller is one of gangstr/hipstr/eh/advntr
            Alleles are given in copy number        
        """
        return self._call_string(self.GetROSampleCall(sample))

    def _call_string(self, call):
        if call is None or call[0] == -1:
            return self.vcf_type.name + "=."
        key = (call[0], call[1])
        if key not in self._call_strings:
            hm = self.hm_record
            lengths = (hm.ref_allele_length if i == 0 else hm.alt_allele_lengths[i - 1] for i in key)
            self._call_strings[key] = self.vcf_type.name + "=" + ",".join(str(round(x, 2)) for x in lengths)
        return self._call_strings[key]

    def GetScore(self, sample):
        r"""
        Get the score of a sample's genotype
        For HipSTR/GangSTR, use "FORMAT/Q"
        For adVNTR: use "FORMAT/ML"
        For ExpansionHunter, use a custom score based on
            FORMAT/REPCN and FORMAT/REPCI

        Parameters
        ----------
        samp_idx : int
           Index of the sample

        Returns
        -------
        score : float
           Indicates confidence in the call (0=low, 1=high)      
        """
        i = self.columns.index(sample)
        if self.vcf_type == trh.VcfTypes.eh:
            intervals, copies = self._quality
            return self._eh_score(intervals[i], copies[i])
        if self.vcf_type in convert_type_to_idx:
            return min(self._quality[i][0], 1)
        return 0

    def _eh_score(self, intervals, copies):
        if intervals == "." or copies == ".":
            return 0
        key = intervals, copies
        value = self._eh_scores.get(key)
        if value is None:
            value = utils.GetEHScore(intervals, copies, len(self.cyvcf2_record.INFO["RU"]))
            # Invalid CN returns an integer zero and prints once per occurrence.
            if isinstance(value, float):
                self._eh_scores[key] = value
        return value

    def _packed_gt(self):
        # Zero represents a missing call, including a padded missing haploid.
        # Widen before shifting: the largest int16 allele plus one
        # would set the sign bit of a signed 32-bit packed key.
        pairs = self._diploid.astype(np.int64) + 1
        keys = (pairs[:, 0] << 16) | pairs[:, 1]
        keys[pairs[:, 0] == 0] = 0
        return keys

    def sample_calls(self, samples):
        """Use one integer key per diploid call without changing allele order."""
        order = self.columns.indices(samples)
        if self._diploid is not None:
            keys = self._packed_gt()
            return map(keys.tolist().__getitem__, order)
        return map(tuple, map(self.genotypes.__getitem__, order))

    def sample_scores(self, samples):
        order = self.columns.indices(samples)
        if self.vcf_type == trh.VcfTypes.eh:
            intervals, copies = self._quality
            for i in order:
                yield self._eh_score(intervals[i], copies[i])
        else:
            quality = self._quality[:, 0]
            for i in order:
                value = quality[i]
                if value != value:  # use a single key for missing scores
                    yield None
                else:
                    yield 1 if value > 1 else value


class RecordCluster:
    r"""
    Class to keep track of a list of mergeable records

    Parameters
    ----------
    recobjs : list of RecordObj
       list of record objects to be merged
    ref_genome : pyfaidx.Fasta
       reference genome
    motif : str
       repeat motif
    samples : list of str
       List of samples to analyze

    """
    def __init__(self, recobjs, ref_genome, motif, samples):
        self.motif = motif
        self.vcf_types = [False] * len(convert_type_to_idx.keys())
        self.samples = samples
        self.fasta = ref_genome        
        self.record_objs = recobjs
        self.first_pos = -1
        self.last_pos = -1
        self.last_end = -1
        self.chrom = recobjs[0].cyvcf2_record.CHROM
        self.update(motif)
        # Only initial records contributed frequencies in the original code.
        # Do not include HipSTR added later by AppendRecordObject.
        self._hipstr = next((ro for ro in reversed(recobjs) if ro.vcf_type == trh.VcfTypes.hipstr), None)

    @cached_property
    def hipstr_allele_frequency(self):
        return self.GetHipSTR_freqs(self._hipstr) if self._hipstr is not None else {}

    def GetHipSTR_freqs(self, ro):
        freqs = defaultdict(int)
        for call in ro.hm_record.vcfrecord.gt_bases:
            call = call.split("|")
            if len(call) < 2:
                continue
            freqs[call[0]] += 1
            freqs[call[1]] += 1
        return freqs

    def AppendRecordObject(self, ro, mutual_motif):
        r"""
        Add a record object to the RecordCluster
        and update associated metadata

        Parameters
        ----------
        ro : RecordObj
           the Record Object to be added
        """
        self.record_objs.append(ro)
        self.update(mutual_motif)

    def update(self, mutual_motif):
        r"""
        Update prepend/append sequences
        of individual record objects so they
        start and end at the same location.
        Extends all alleles to the maximum region
        spanned by all records in the cluster.
        """
        first = min(rec.pos for rec in self.record_objs)
        last = max(rec.end for rec in self.record_objs)
        same_span = first == self.first_pos and last == self.last_end
        self.first_pos, self.last_end = first, last
        self.motif = mutual_motif.upper()

        print(
            f"Analysing record cluster ranged in {self.record_objs[0].cyvcf2_record.CHROM}:{self.first_pos}-{self.last_end}.")
        if not same_span:
            self.reference_sequence = self.fasta[self.chrom][first - 1:last].seq.upper()
        if len(self.reference_sequence) != self.last_end - self.first_pos + 1:
            raise ValueError(f"Incomplete FASTA interval {self.chrom}:{self.first_pos}-{self.last_end}")
        for rec in self.record_objs:
            self.vcf_types[convert_type_to_idx[rec.vcf_type]] = True
            rec.reference_sequence = self.reference_sequence
            rec.prepend_seq = self.reference_sequence[:rec.pos - self.first_pos]
            rec.append_seq = self.reference_sequence[rec.end - self.first_pos + 1:]

    def GetRawCalls(self):
        r"""
        Get string of inputs to use for debug info in VCF

        Returns
        -------
        out_dict : (dict of str: str)
           Key=sample, Value=comma-separated list of genotypes
        """
        out_dict = {}
        for sample in self.samples:
            samp_call_list = [ro.GetSampleString(sample) for ro in self.record_objs]
            out_dict[sample] = '|'.join(samp_call_list)
        return out_dict        

    def GetSampleCall(self, sample):
        r"""
        Get calls for an individual sample
        
        Parameters
        ----------
        sample : str

        Returns
        -------
        ret_dict : (dict of str: str)
           Key=VCF type, Value=sample call
        """
        ret_dict = {}
        for rec in self.record_objs:
            if rec.vcf_type in ret_dict:
                raise ValueError("Multiple records with same VCF type: " + str(rec.vcf_type))
            ret_dict[rec.vcf_type] = rec.GetROSampleCall(sample)
        return ret_dict

    def GetQualScore(self, sample):
        r"""
        Get quality scores for an individual sample

        Paramters
        ---------
        sample : str

        Returns
        -------
        ret_dict : (dict of str: str)
           Key=VCF type, Value=sample quality score
        """
        ret_dict = {}
        for rec in self.record_objs:
            if rec.vcf_type in ret_dict:
                raise ValueError("Multiple records with same VCF type: " + str(rec.vcf_type))
            score = rec.GetScore(sample)
            if ~np.isnan(score):
                ret_dict[rec.vcf_type] = score
        return ret_dict

class OverlappingRegion:
    """
    OverlappingRegion includes 1 or more record clusters.
    These RCs can have different motifs.
    """
    def __init__(self, rcs):
        self.RecordClusters = rcs

    def GetMotifs(self):
        ret = []
        for rc in self.RecordClusters:
            ret.append(rc.motif)
        return ret

class Allele:
    """
    Object to store alleles (nodes)

    Parameters
    ----------
    ro : RecordObj
       record object from which the allele originates
    al_idx : int
       Allele index (0=ref, 1+ =alt alleles)

    Attributes
    ----------
    allele_sequence : str
       Full string of the allele
    allele_size : int
       Length difference from the reference genome (in bp)

    TODO: get rid of allele_ncopy, reference_ncopy
    """
    def __init__(self, ro, al_idx):
        self.record_object = ro
        self.al_idx = al_idx
        alleles = []
        if ro.hm_record.full_alleles is None:
            alleles = [ro.hm_record.ref_allele]+ro.hm_record.alt_alleles
        else:
            alleles = [ro.hm_record.full_alleles[0]] + ro.hm_record.full_alleles[1]
        allele_lengths = [ro.hm_record.ref_allele_length] + ro.hm_record.alt_allele_lengths
        self.reference_sequence = ro.reference_sequence
        # A length-only EH allele with reference length supplies no evidence
        # for a different sequence. Explicit sequence ALTs retain their bases.
        if al_idx == 0 or (ro.vcf_type == trh.VcfTypes.eh and len(alleles[al_idx]) == ro.end - ro.pos + 1):
            self.allele_sequence = self.reference_sequence
        else:
            self.allele_sequence = ro.prepend_seq + alleles[al_idx] + ro.append_seq
        self.allele_size = len(self.allele_sequence) - len(self.reference_sequence)
        self.allele_ncopy = round(allele_lengths[al_idx],2)
        self.reference_ncopy = round(ro.hm_record.ref_allele_length,2)
        self.exp_flag = (len(ro.prepend_seq) > 0) or (len(ro.append_seq) > 0)


    def GetVCFType(self):
        return self.record_object.vcf_type

class PreAllele:
    def __init__(self, allele, callers):
        self.reference_sequence = allele.reference_sequence
        self.allele_sequence = allele.allele_sequence
        self.reference_ncopy = allele.reference_ncopy
        self.allele_ncopy = allele.allele_ncopy
        self.al_idx = allele.al_idx
        self.support = callers
        self.exp_flag = allele.exp_flag
    
    def add_support(self, callers):
        for caller in callers:
            if caller not in self.support:
                self.support.append(caller)

class ConnectedComponent:
    """
    Subgraph corresponding to nodes mapped to a single allele
    """
    def __init__(self, ccid, subgraph):
        self.cc_id = ccid
        self.subgraph = subgraph
        self.uniq_callers = self.GetUniqueCallers()
        self.caller_to_nodes = self.GetCallerToNodes()
        self.resolved_prealleles = self.GetResolvedPreAlleles()

    def GetUniqueCallers(self):
        uniq_callers = set()
        for node in self.subgraph.nodes():
            uniq_callers.add(node.GetVCFType())
        return uniq_callers

    def GetCallerToNodes(self):
        caller_to_nodes = {}
        for node in self.subgraph.nodes():
            if node.GetVCFType() not in caller_to_nodes:
                caller_to_nodes[node.GetVCFType()] = [node]
            else:
                caller_to_nodes[node.GetVCFType()].append(node)
        return caller_to_nodes

    def GetResolvedPreAlleles(self):
        resolved_prealleles = {}
        # If number of nodes == number of callers: 1-1-1
        if len(self.uniq_callers) == len(self.subgraph.nodes()):
            if trh.VcfTypes.hipstr in self.uniq_callers:
                tmp_node = self.caller_to_nodes[trh.VcfTypes.hipstr][0]
            else:
                tmp_node = list(self.subgraph.nodes())[0]
            pa = PreAllele(tmp_node, self.uniq_callers)
            resolved_prealleles['any'] = pa

        # If not 1-1-1    
        else:
            # This should only happen if hipSTR node exists
            # If that's not true, something bad happened...
            if trh.VcfTypes.hipstr not in self.uniq_callers:
                raise ValueError("HipSTR doesn't exist and we have a discrepancy!")

            # only one hipstr node
            if len(self.caller_to_nodes[trh.VcfTypes.hipstr]) == 1:
                for caller in self.uniq_callers:
                    print(caller, len(self.caller_to_nodes[caller]))
                sys.exit("This should not happen")
                sys.exit(0)
                tmp_node = self.caller_to_nodes[trh.VcfTypes.hipstr][0]
                pa = PreAllele(tmp_node, [trh.VcfTypes.hipstr])
                for node in self.subgraph:
                    if node != tmp_node and node.allele_sequence == tmp_node.allele_sequence:
                        pa.add_support([node.GetVCFType()])
                resolved_preallele['any'] = pa

            # More than one hipstr node: we need to assign 
            # different hipstr nodes for different allele idx
            else:
                tmp_node = None
                for node1 in self.subgraph:
                    if node1.GetVCFType() == trh.VcfTypes.hipstr:
                        if node1.al_idx not in resolved_prealleles:
                            tmp_node = node1
                            pa = PreAllele(tmp_node, [trh.VcfTypes.hipstr])
                            for node2 in self.subgraph:
                                if node2 != tmp_node and node2.allele_sequence == tmp_node.allele_sequence:
                                    pa.add_support([node2.GetVCFType()])
                            resolved_prealleles[node1.al_idx] = pa

        return resolved_prealleles

class ClusterGraph:
    """
    Keeps track of graph of alleles called by each method

    Parameters
    ----------
    record_cluster : RecordCluster
       record cluster to build a graph out of 
    """

    def __init__(self, record_cluster):
        self.rclust = record_cluster
        self.graph = self.BuildGraph()

        # Get list of connected components
        # Sorted by the number of nodes in each
        sorted_ccs = sorted(nx.algorithms.components.connected_components(self.graph), \
                    key=len, reverse=True)
        self.connected_comps = [ConnectedComponent(CC_PREFIX+str(i), \
                                        self.graph.subgraph(sorted_ccs[i]).copy()) \
                                    for i in range(len(sorted_ccs))]

        self._nodes = {}
        for node in self.graph.nodes:
            self._nodes.setdefault((node.GetVCFType(), node.al_idx), node)
        self._components = {node: i for i, cc in enumerate(self.connected_comps)
                            for node in cc.subgraph}

    def BuildGraph(self):
        r"""
        Build the allele graph
        """
        allele_list = self.GetAlleleList()
        graph = nx.Graph()

        # Add nodes - one for each allele
        for al in allele_list:
            graph.add_node(al)

        # Pairs within a size bucket retain the original neighbor order.
        by_size = defaultdict(list)
        for node in allele_list:
            by_size[node.allele_size].append(node)
        for group in by_size.values():
            for left, right in combinations(group, 2):
                if left.GetVCFType() != right.GetVCFType():
                    graph.add_edge(left, right)
        return graph

    def GetAlleleList(self):
        """
        Get list of Alleles called at least
        once across all RecordObj objects
        """
        alist = []
        for ro in self.rclust.record_objs:
            called_alleles = ro.GetCalledAlleles()
            for al_idx in called_alleles:
                allele = Allele(ro, al_idx)
                alist.append(allele)
        return alist

    def GetNodeObject(self, vcf_type, al_idx):
        return self._nodes.get((vcf_type, al_idx))

    def GetSubgraphIndexForNode(self, node):
        return self._components.get(node)

    def GetSubgraphSize(self, ccid):
        if ccid < 0 or ccid >= len(self.connected_comps):
            return None
        return len(self.connected_comps[ccid].subgraph.nodes())
        


class _Outcome:
    """A selected allele pair and its evidence, shared within a single locus."""
    __slots__ = ("pair", "methods", "counts", "raw", "empty", "prefix", "suffix")

    def __init__(self, pair, methods, counts, raw):
        self.pair, self.methods, self.counts, self.raw = pair, methods, counts, raw
        self.empty = any(pa.al_idx != 0 and not pa.allele_sequence for pa in pair)

    def format(self, table, ref):
        if not self.pair or self.empty:
            self.prefix = ".:.:.:.:"
            gts = als = "."
        else:
            calls = [table[pa.allele_sequence if pa.al_idx else ref] for pa in self.pair]
            self.prefix = ":".join(("/".join(c[0] for c in calls),
                                    "/".join(c[1] for c in calls),
                                    ",".join(c[2] for c in calls),
                                    "/".join("1" if pa.exp_flag else "0" for pa in self.pair))) + ":"
            gts = "|".join(map(str, self.methods))
            als = ",".join(f"{k}|{v}" for k, v in self.counts.items())
        self.suffix = ":" + ":".join((gts, als, self.raw))
        self.raw = None

    def field(self, score):
        text = "." if self.empty or score == -1 else str(score)
        return self.prefix + text + self.suffix

    def genotype(self):
        return dict(zip(("GT", "GB", "NCOPY", "EXP"), self.prefix.split(":")))


class _Call:
    """One exact combination of resolved alleles and rounded sample score."""
    __slots__ = ("outcome", "score", "field")

    def __init__(self, outcome, score):
        self.outcome = outcome
        self.score = score
        self.field = None


class RecordResolver:
    """
    Main class to resolve info for a record cluster

    Parameters
    ----------
    rc : RecordCluster
       the record cluster being resolved

    Attributes
    ----------
    rc_graph : ClusterGraph
       keeps track of alleles across records being merged
    resolved : bool
       Set to True once the record cluster has been resolved
    resolution_score : dict (str: float)
       Key=sample, Value=resolution score
       (i.e. all callers agreed)
    """
    _sample_views = ("resolved_prealleles", "resolution_method", "allele_support",
                     "empty_call", "sample_to_info")

    def __init__(self, rc):
        self.record_cluster = rc
        self.rc_graph = ClusterGraph(rc)
        self.resolved = False

        self.ref = rc.reference_sequence
        self.alts = []
        self.nocall = False
        self._calls = {}

    def Resolve(self):
        cluster = self.record_cluster
        methods = [rec.vcf_type for rec in cluster.record_objs]
        if len(set(methods)) != len(methods) and cluster.samples:
            cluster.GetSampleCall(cluster.samples[0])  # preserve duplicate caller error

        for name in self._sample_views:
            self.__dict__.pop(name, None)
        self.__dict__.pop("_outcomes", None)
        self.__dict__.pop("resolution_score", None)
        self._calls = {}
        self._resolve_samples(cluster, methods)
        self._format_outcomes(call.outcome for call in self._calls.values())
        self.resolved = True
        return True

    def _resolve_samples(self, cluster, methods):
        # Genotype patterns determine votes, support counts, and INPUTS. The
        # score depends only on the grouping of voters and the ordered scores.
        layouts = {}
        votes = []
        unanimous = []

        # All caches are per locus. Eviction only repeats the same calculation.
        @lru_cache(maxsize=512)
        def pattern(gts):
            gts = tuple(((g >> 16) - 1, (g & 0xffff) - 1) if isinstance(g, int) else g for g in gts)
            gt = dict(zip(methods, gts))
            groups, counts = self._group_calls(gt)
            # Two allele pairs can have the same vote pattern but different
            # sequence choices. Share scores, not the chosen prealleles.
            layout = tuple(tuple(group) for group in groups.values())
            index = layouts.setdefault(layout, len(layouts))
            if index == len(votes):
                votes.append(dict(enumerate(layout)))
                unanimous.append(tuple(methods.index(m) for m in layout[0]) if len(layout) == 1 else ())
            raw = "|".join(r._call_string(c) for r, c in zip(cluster.record_objs, gts))
            return index, tuple(groups), gt, counts, raw, {}

        # A capped Q is a Python int. NumPy scores of equal value can round
        # differently after addition, so numeric cache keys must retain types.
        @lru_cache(maxsize=512, typed=True)
        def choose(layout, *scores):
            if not votes[layout]:
                return None, -1
            if unanimous[layout]:
                # One pair can win without building a score map. Keep both
                # sums, division, and int zero as in ResolveScore: replacing
                # the normalized weight with 1 changes scalar types.
                total = peak = 0
                for i in unanimous[layout]:
                    q = scores[i]
                    if q is None:
                        raise KeyError(methods[i])
                    total += q
                    if q > peak:
                        peak = q
                weight = total / (0 + total) if total != 0 else 0
                winner, score = 0, weight * peak
            else:
                quality = {m: q for m, q in zip(methods, scores) if q is not None}
                winner, score = self.ResolveScore(quality, votes[layout])
            assert self.TestScore(score)
            return winner, round(score, 2)

        def resolve(sample, gts, scores):
            index, choices, gt, counts, raw, winners = pattern(gts)
            winner, score = choose(index, *scores)
            if winner not in winners:
                ids = choices[winner] if winner is not None else ()
                pair = self.ResolveSequenceForSingleCall(ids, gt, sample, None)
                support = self._support(votes[index][winner]) if ids else []
                winners[winner] = _Outcome(pair, support, counts, raw)
            return _Call(winners[winner], score)

        records = cluster.record_objs
        calls = self._calls
        if all(r.vcf_type != trh.VcfTypes.eh and r._diploid is not None
               and r.columns.order is not None and cluster.samples is r.columns.output
               and r._quality is not None and r._quality.dtype == np.float32 for r in records):
            # Each key holds an ordered genotype plus the exact Q/ML bits.
            # Read scalars in the original order on cache misses. The key
            # includes every input to the vote, including capped/missing Q.
            def keys(r):
                packed = (r._packed_gt().astype(np.uint64) << 32) | r._quality[:, 0].view(np.uint32)
                return map(packed.tolist().__getitem__, r.columns.order)

            quality = [(r._quality[:, 0], r.columns.order) for r in records]

            @lru_cache(maxsize=512)
            def combined(row):
                # index and sample are the current column. Equal rows carry
                # identical input bits; sample names only label error messages.
                scores = []
                for values, order in quality:
                    q = values[order[index]]
                    scores.append(None if q != q else (1 if q > 1 else q))
                return resolve(sample, tuple(k >> 32 for k in row), scores)

            for index, (sample, row) in enumerate(zip(cluster.samples, zip(*map(keys, records)))):
                calls[sample] = combined(row)
        else:
            genotypes = zip(*(rec.sample_calls(cluster.samples) for rec in records))
            qualities = zip(*(rec.sample_scores(cluster.samples) for rec in records))
            for sample, gts, scores in zip(cluster.samples, genotypes, qualities):
                calls[sample] = resolve(sample, gts, scores)

    @cached_property
    def _outcomes(self):
        return {s: c.outcome for s, c in self._calls.items()}

    @cached_property
    def resolution_score(self):
        return {s: c.score for s, c in self._calls.items()}

    def _format_outcomes(self, columns):
        used = {}
        # First appearance of an ALT counts even in a call containing an empty allele.
        outcomes = dict.fromkeys(columns)
        self.nocall = not any(o.pair for o in outcomes)
        for outcome in outcomes:
            for pa in outcome.pair:
                seq = pa.allele_sequence
                if pa.al_idx != 0 and seq and seq != self.ref:
                    used[seq] = used.get(seq, False) or not outcome.empty
        self.alts = [seq for seq, called in used.items() if called]
        period = len(self.record_cluster.motif)
        table = {seq: (str(i), str(len(seq) - len(self.ref)), str(round(len(seq) / period, 2)))
                 for i, seq in enumerate([self.ref] + self.alts)}
        for outcome in outcomes:
            outcome.format(table, self.ref)

    def update(self):
        """Rebuild the genotype table after manually changing resolved alleles."""
        by_sample = {s: _Outcome(pair, [], {}, "") for s, pair in self.resolved_prealleles.items()}
        self._format_outcomes(by_sample.values())
        self.empty_call = {s: o.empty for s, o in by_sample.items()}
        self.sample_to_info = {s: o.genotype() for s, o in by_sample.items()}

    # Materialize the public, mutable per-sample dictionaries only on demand.
    @cached_property
    def resolved_prealleles(self):
        return {s: list(o.pair) for s, o in self._outcomes.items()}

    @cached_property
    def resolution_method(self):
        return {s: list(o.methods) for s, o in self._outcomes.items()}

    @cached_property
    def allele_support(self):
        return {s: o.counts.copy() for s, o in self._outcomes.items()}

    @cached_property
    def empty_call(self):
        return {s: o.empty for s, o in self._outcomes.items()}

    @cached_property
    def sample_to_info(self):
        return {s: o.genotype() for s, o in self._outcomes.items()}

    def SampleFields(self):
        # API clients can edit the per-sample dictionaries after resolving.
        if any(name in self.__dict__ for name in self._sample_views):
            raw = self.record_cluster.GetRawCalls()
            for sample in self.record_cluster.samples:
                yield ":".join((self.GetSampleGT(sample), self.GetSampleGB(sample),
                                self.GetSampleNCOPY(sample), self.GetExpandedFlag(sample),
                                self.GetSampleScore(sample), self.GetSampleGTS(sample),
                                self.GetSampleALS(sample), raw[sample]))
            return
        calls = self._calls
        for sample in self.record_cluster.samples:
            call = calls[sample]
            if "resolution_score" in self.__dict__:
                yield call.outcome.field(self.resolution_score[sample])
                continue
            if call.field is None:
                call.field = call.outcome.field(call.score)
            yield call.field

    def GetSampleScore(self, sample):
        if self.resolution_score[sample] == -1 or self.empty_call[sample]:
            return "."
        return str(self.resolution_score[sample])

    def GetSampleGTS(self, sample):
        if len(self.resolution_method[sample]) == 0 or self.empty_call[sample]:
            return "."
        return '|'.join([str(method) for method in self.resolution_method[sample]])

    def GetSampleALS(self, sample):
        if not self.allele_support[sample] or self.empty_call[sample]:
            return "."
        return ",".join([str(key) + "|" + str(val) for key,val in self.allele_support[sample].items()])

    def GetSampleGT(self, sample):
        return self.sample_to_info[sample]["GT"]

    def GetSampleGB(self, sample):
        return self.sample_to_info[sample]["GB"]

    def GetSampleNCOPY(self, sample):
        return self.sample_to_info[sample]["NCOPY"]

    def GetExpandedFlag(self, sample):
        return self.sample_to_info[sample]['EXP']

    def TestScore(self, score):
        if np.isnan(score):
            return False
        if score < 0 or score > 1:
            return False
        return True

    def GetConnectedCompForSingleCall(self, samp_call, samp_qual_scores):
        r"""

        Parameters
        ----------
        samp_call: dict(vcftype:allele)
                allele: [al1, al2, BOOL] or [-1, BOOL] for no calls

        Returns
        -------
        ret_cc_ids : list of int
           indices of CCs of resolved call
        score : float
           Score of caller agreement
        sup_method : list
           Supporting method for the ret_cc_ids
        allele_size_support: dict
            Key=bp diff of allele and the ref genome, Value=number of times we saw this allele.
        """
        groups, counts = self._group_calls(samp_call)
        if not groups:
            return [], [], -1, {}
        ids, score = self.ResolveScore(samp_qual_scores, groups)
        assert self.TestScore(score)
        return list(ids), self._support(groups[ids]), round(score, 2), counts

    def _group_calls(self, samp_call):
        groups = defaultdict(list)
        counts = {}
        for method, call in samp_call.items():
            if call[0] == -1:
                continue
            ids = []
            for idx in call[:2]:
                node = self.rc_graph.GetNodeObject(method, idx)
                ids.append(self.rc_graph.GetSubgraphIndexForNode(node))
                counts[node.allele_size] = counts.get(node.allele_size, 0) + 1
            groups[tuple(sorted(ids))].append(method)
        return groups, counts

    @staticmethod
    def _support(methods):
        support = [0, 0, 0, 0]
        for method in methods:
            support[convert_type_to_idx[method]] += 1
        return support

    def ResolveScore(self, samp_qual_scores, method_cc):
        r"""

        Parameters
        ----------
        samp_qual_scores : (dict of str: str)
           Key=VCF type, Value=sample quality score

        method_cc : (dict of tuple)
           Key=pair of ccids, Value, list of supporting methods
        Returns
        -------
        ret_cc_ids : list of int
           indices of CCs of resolved call
        max_score : float
           score of ret_cc_ids
        """

        scores = {}
        sum_scores = 0
        max_seen_score = 0
        for pair in method_cc:
            score = 0
            for method in method_cc[pair]:
                score += samp_qual_scores[method]
                if samp_qual_scores[method] > max_seen_score:
                    max_seen_score = samp_qual_scores[method]
            sum_scores += score
            scores[pair] = score
        if sum_scores != 0:
            for pair in scores:
                scores[pair] = scores[pair]/sum_scores
        else:
            scores[pair] = 0

        max_score = max(scores.values())
        max_pair = []
        for pair in scores:
            if scores[pair] == max_score:
                max_pair.append(pair)

        if len(max_pair) == 1:
            pair = max_pair[0]
            return pair, max_score * max_seen_score

        else:  # ties
            for method in ['hipstr', 'gangstr', 'eh', 'advntr']:  # break ties with giving priority to methods
                for pair in max_pair:
                    for method_ in method_cc[pair]:
                        if method_.value == method:
                            return pair, max_score * max_seen_score

    def ResolveSequenceForSingleCall(self, ccid_list, samp_call, sample, hipstr_allele_frequency):
        if len(ccid_list) == 0: return []
        pre_allele_list = []
        for cc_id in ccid_list:
            connected_comp = self.rc_graph.connected_comps[cc_id]
            resolved_prealleles = connected_comp.resolved_prealleles
            if "any" in resolved_prealleles:
                pre_allele_list.append(resolved_prealleles["any"])
                continue

            elif trh.VcfTypes.hipstr in connected_comp.uniq_callers and \
                trh.VcfTypes.hipstr in samp_call and samp_call[trh.VcfTypes.hipstr][0] != -1:
                self.ResolveHipSTRcall(connected_comp, resolved_prealleles, pre_allele_list,
                                       samp_call, sample, hipstr_allele_frequency)

            else:
                # TODO. For now just return a random allele if we don't have hipstr
                pre_allele_list.append(list(resolved_prealleles.values())[0])
        pre_allele_list = list(set(pre_allele_list))

        if len(pre_allele_list) == 1:
            return [pre_allele_list[0], pre_allele_list[0]]

        if len(pre_allele_list) == 3:
            # Case: GangSTR call is 10bp-12bp and it was selected as the best call
            # but we have a hipstr call of 10bp-10bp with different sequences as well
            n_copies = []
            for i in range(len(pre_allele_list)):
                n_copies.append(pre_allele_list[i].allele_ncopy)
            n_copies.sort()
            if n_copies[0] == n_copies[1] or n_copies[1] == n_copies[2]:
                for pa in pre_allele_list:
                    if pa.allele_ncopy == n_copies[1]:
                        pre_allele_list.remove(pa)
                        return pre_allele_list

        if len(pre_allele_list) == 4:
            raise ValueError("4 alleles were seen across callers for sample: " + sample)

        return pre_allele_list

    def ResolveHipSTRcall(self, connected_comp, resolved_prealleles, pre_allele_list, samp_call,
                          sample, hipstr_allele_frequency):
        call = samp_call[trh.VcfTypes.hipstr]
        added_alleles = 0
        for al_idx in call[0:2]:
            if al_idx in resolved_prealleles:  # If call was actually made by HipSTR
                pre_allele_list.append(resolved_prealleles[al_idx])
                added_alleles += 1
        if added_alleles == 0:
            if hipstr_allele_frequency is None:
                hipstr_allele_frequency = self.record_cluster.hipstr_allele_frequency
            max_freq_hipstr = 0
            max_freq_pa = ""
            for key in resolved_prealleles:
                if resolved_prealleles[key].allele_sequence in hipstr_allele_frequency:
                    if hipstr_allele_frequency[resolved_prealleles[key].allele_sequence] > max_freq_hipstr:
                        max_freq_hipstr = hipstr_allele_frequency[resolved_prealleles[key].allele_sequence]
                        max_freq_pa = resolved_prealleles[key]
            if max_freq_pa == "": # HipSTR alleles were expanded, add a random allele
                max_freq_pa = list(resolved_prealleles.values())[0]
            pre_allele_list.append(max_freq_pa)

