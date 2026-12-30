"""
Various utilities used by EnsembleTR
"""

import math
from functools import lru_cache
import trtools.utils.utils as utils

IUPAC_map_dict = {'R': ['A', 'G'], 'Y': ['C', 'T'], 'S': ['G', 'C'],
                  'W': ['A', 'T'], 'K': ['G', 'T'], 'M': ['A', 'C'], 'B': ['G', 'C', 'T'],
                  'D': ['A', 'G', 'T'], 'H': ['A', 'C', 'T'], 'V': ['A', 'C', 'G'],
                  'N': ['A', 'C', 'G', 'T']}

def GetEHScore(conf_invs, CNs, ru_len):
    r"""
    Compute a confidence score for EH genotypes
    
    Parameters
     ----------
    conf_invs : str
        FORMAT/REPCI field from EH
    CNs : str
        FORMAT/REPCN field from EH
    ru_len : int
        Repeat unit length (bp)

    Returns
    -------
    score : float
        Confidence score. 0=low, 1=high
    """
    conf_invs = conf_invs.split("/")
    CNs = CNs.split("/")
    try:
        CNs = [(int(CN) * ru_len) for CN in CNs]
    except:
        print(f"Invalid copy numbers or intervals: {CNs}, {conf_invs}")
        return 0
    score1 = CalcEHAlleleScore(conf_invs[0], CNs[0])
    score2 = CalcEHAlleleScore(conf_invs[1], CNs[1])
    return 0.8 * min(score1, score2) + 0.2 * max(score1, score2)

def CalcEHAlleleScore(conf_inv, allele):
    r"""
    Compute an allele-specific score for
    EH genotypes

    Parameters
    ----------
    conf_inv : str
       low-high (based on one allele in FORMAT/REPCI field)
    allele : int
       Inferred allele (based on one allele in FORMAT/REPCN field)

    Returns
    -------
    score : float
       Confidence score for the allele. 0=low, 1=high
    """
    conf_inv = conf_inv.split("-")
    dist = abs(int(conf_inv[0]) - int(conf_inv[1]))
    if dist > 100:
         return 0
    if allele == 0:
         return 1/math.exp(4 * (dist))
    return 1/math.exp(4 * (dist) / int(allele))


_COMPLEMENT = str.maketrans("ACGT", "TGCA")


@lru_cache(maxsize=4096)
def MotifEquality(motif_1, motif_2):
    """Return the first common canonical motif in left expansion order."""
    if len(motif_1) != len(motif_2) or not motif_1:
        return False, None
    left = ["".join(IUPAC_map_dict.get(c, c.upper())) for c in motif_1]
    right = ["".join(IUPAC_map_dict.get(c, c.upper())) for c in motif_2]
    # TRTools also validates the alphabet when canonicalizing concrete motifs.
    first = utils.GetCanonicalMotif("".join(c[0] for c in left))
    second = utils.GetCanonicalMotif("".join(c[0] for c in right))
    if first == second:
        return True, first
    if all(len(c) == 1 for c in left + right):
        return False, None

    # For each rotation on each strand, choose the earliest allowed base at
    # each position. Compare ranks in the original (not alphabetical) order.
    best = None
    reverse = [c.translate(_COMPLEMENT) for c in reversed(right)]
    for strand in (right, reverse):
        for offset in range(len(strand)):
            rank = []
            for bases, allowed in zip(left, strand[offset:] + strand[:offset]):
                for i, base in enumerate(bases):
                    if base in allowed:
                        rank.append(i)
                        break
                else:
                    break
            else:
                if best is None or rank < best:
                    best = rank
    if best is None:
        return False, None
    match = "".join(bases[i] for bases, i in zip(left, best))
    return True, utils.GetCanonicalMotif(match)


def GetAllPossibleSequences(motif):
    r"""
    Computing all the possible sequences that a motif can be considering IUPAC characters.
    For example, a motif with sequence RGG can be both AGG and GGG. Divide and conquer method is
    used to form all possible sequences.

    Parameters
    ----------
    motif : str
       motif

    Returns
    -------
    All possible sequences : list of str
    """
    possible_seqs = []
    if len(motif) < 1:
        return []
    elif len(motif) == 1:
        if motif[0] in IUPAC_map_dict:
            return IUPAC_map_dict[motif[0]]
        else:
            return motif[0]
    else:
        first_part = GetAllPossibleSequences(motif[0:int(len(motif)/2)])
        second_part = GetAllPossibleSequences(motif[int(len(motif)/2):])
        for seq1 in first_part:
            for seq2 in second_part:
                possible_seqs.append(seq1 + seq2)
    return possible_seqs

