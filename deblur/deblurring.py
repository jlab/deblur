# -----------------------------------------------------------------------------
# Copyright (c) 2013, The Deblur Development Team.
#
# Distributed under the terms of the BSD 3-clause License.
#
# The full license is in the file LICENSE, distributed with this software.
# -----------------------------------------------------------------------------

from operator import attrgetter

import numpy as np
import logging

from deblur.sequence import Sequence


def get_default_error_profile():
    """Return the default error profile for deblurring
    based on illumina run data
    """
    error_dist = [1, 0.06, 0.02, 0.02, 0.01,
                  0.005, 0.005, 0.005, 0.001, 0.001,
                  0.001, 0.0005]
    return error_dist


def get_sequences(input_seqs):
    """Returns a list of Sequences

    Parameters
    ----------
    input_seqs : iterable of (str, str)
        The list of input sequences in (label, sequence) format

    Returns
    -------
    list of Sequence

    Raises
    ------
    ValueError
        If no sequences where found in `input_seqs`
        If all the sequences do not have the same length either aligned or
        unaligned.
    """
    try:
        seqs = [Sequence(id, seq) for id, seq in input_seqs]
    except Exception:
        seqs = []

    if len(seqs) == 0:
        logger = logging.getLogger(__name__)
        logger.warning('No sequences found in fasta file!')
        return None

    # Check that all the sequence lengths (aligned and unaligned are the same)
    aligned_lengths = set(s.length for s in seqs)
    unaligned_lengths = set(s.unaligned_length for s in seqs)

    if len(aligned_lengths) != 1 or len(unaligned_lengths) != 1:
        raise ValueError(
            "Not all sequence have the same length. Aligned lengths: %s, "
            "sequence lengths: %s"
            % (", ".join(map(str, aligned_lengths)),
               ", ".join(map(str, unaligned_lengths))))

    seqs = sorted(seqs, key=attrgetter('frequency'), reverse=True)
    return seqs


def deblur(input_seqs, mean_error=0.005,
           error_dist=None,
           indel_prob=0.01, indel_max=3):
    """Deblur the reads

    Parameters
    ----------
    input_seqs : iterable of (str, str)
        The list of input sequences in (label, sequence) format. The label
        should include the sequence count in the 'size=X' format.
    mean_error : float, optional
        The mean illumina error, used for original sequence estimate.
        Default: 0.005
    error_dist : list of float, optional
        A list of error probabilities. The length of the list determines the
        amount of hamming distances taken into account. Default: None, use
        the default error profile (from get_default_error_profile() )
    indel_prob : float, optional
        Indel probability (same for N indels). Default: 0.01
    indel_max : int, optional
        The maximal number of indels expected by errors. Default: 3

    Results
    -------
    list of Sequence
        The deblurred sequences

    Notes
    -----
    mean_error is used only for normalizing the peak height before deblurring.
    The array 'error_dist' represents the error distribution, where
    Xi = max frequency of error hamming. The length of this array - 1 limits
    the hamming distance taken into account, i.e. if the length if `error_dist`
    is 10, sequences up to 10 - 1 = 9 hamming distance will be taken into
    account
    """
    logger = logging.getLogger(__name__)

    if error_dist is None:
        error_dist = get_default_error_profile()
    logger.debug('Using error profile %s' % error_dist)

    # Get the sequences
    seqs = get_sequences(input_seqs)
    if seqs is None:
        logger.warning('no sequences deblurred')
        return None
    logger.info('deblurring %d sequences' % len(seqs))

    # fix the original frequencies of each read error using the
    # mean error profile
    mod_factor = pow((1 - mean_error), seqs[0].unaligned_length)
    error_dist = np.array(error_dist) / mod_factor

    max_h_dist = len(error_dist) - 1

    for seq_i in seqs:
        # no need to remove neighbors if freq. is <=0
        if seq_i.frequency <= 0:
            continue

        # Correct for the fact that many reads are expected to be mutated
        num_err = error_dist * seq_i.frequency

        # if it's low level, just continue
        if num_err[1] < 0.1:
            continue

        # Compare to all other sequences and calculate hamming dist
        seq_i_len = len(seq_i.sequence.rstrip('-'))
        for seq_j in seqs:
            # Ignore current sequence
            if seq_i == seq_j:
                continue

            # Calculate the hamming distance
            h_dist = np.count_nonzero(np.not_equal(seq_i.np_sequence,
                                                   seq_j.np_sequence))

            # If far away, don't need to correct
            if h_dist > max_h_dist:
                continue

            # Close, so lets calculate exact distance

            # We stop checking in the shortest sequence after removing trailing
            # indels. We need to do this in order to avoid double counting
            # the insertions/deletions
            length = min(seq_i_len, len(seq_j.sequence.rstrip('-')))
            sub_seq_i = seq_i.np_sequence[:length]
            sub_seq_j = seq_j.np_sequence[:length]

            mask = (sub_seq_i != sub_seq_j)
            # find all indels
            mut_is_indel = np.logical_or(sub_seq_i[mask] == 4,
                                         sub_seq_j[mask] == 4)
            num_indels = mut_is_indel.sum()
            if num_indels > 0:
                # need to account for indel in one sequence not solved in the
                # other (so we have '-' at the end. Need to ignore it in the
                # total count)
                h_dist = np.count_nonzero(
                    np.not_equal(seq_i.np_sequence[:length],
                                 seq_j.np_sequence[:length]))

            num_substitutions = h_dist - num_indels

            correction_value = num_err[num_substitutions]

            if num_indels > indel_max:
                correction_value = 0
            elif num_indels > 0:
                # remove errors due to (PCR?) indels (saw in 22 mock mixture)
                correction_value = correction_value * indel_prob

            # met all the criteria - so correct the frequency of the neighbor
            seq_j.frequency -= correction_value

    result = [s for s in seqs if round(s.frequency) > 0]
    logger.info('%d unique sequences left following deblurring' % len(result))
    return result


def _psa_to_matrices(fp_psa, ordered_seq_labels):
    """Reads vsearch usearch_global (--self) pairwise alignment output file.

    Parameters
    ----------
    fp_psa : string
        Filepath of vsearch usearch_global output. Must contain certain
        columns in this order. See first code line.
    ordered_seq_labels : [str]
        As multithreading cannot guarantee order of alignment results, we
        need to re-sort according to a given order.

    Returns
    -------
    Four np arrays with information about pairwise alignments, namely:
        - diffColumns: how many columns in the alignment are different
        - endgaps: how many trailing / leading gaps exists (vsearch does not
                   account for, by default)
        - gaps: number of alignment columns with gaps (not at begin/end)
        - mismatches: number of base substitution in alignment, also
                      accounting +1 for replacements with N
    Pairs not reported by vsearch (too distant) have diffColumns = BIG.

    Raises
    ------
    Value error IF unexpected number of alignments is found in file.
    """
    # parse vsearch pairwise alignment data
    dt = np.dtype([('query', 'U200'), ('target', 'U200'),
                   ('qilo', 'i4'), ('ql', 'i4'), ('qihi', 'i4'),
                   ('tilo', 'i4'), ('tl', 'i4'), ('tihi', 'i4'),
                   ('diffs', 'i4'), ('gaps', 'i4'), ('mism', 'i4')])
    vs = np.loadtxt(fp_psa, delimiter='\t', dtype=dt, comments=None, ndmin=1)

    n = len(ordered_seq_labels)
    # note: order of alignments in the fp_psa file is random IF multiple
    # threads are used. Since sequence order is important for deblur, we
    # expect ordered labels from caller
    idx = {lab: k for k, lab in enumerate(ordered_seq_labels)}
    i = np.fromiter((idx[q] for q in vs['query']),
                    dtype=np.intp, count=len(vs))
    j = np.fromiter((idx[t] for t in vs['target']),
                    dtype=np.intp, count=len(vs))

    # unaligned nucleotides at the ends of the alignments; vsearch does not
    # count those as gaps
    endgaps_per_pair = ((vs['qilo'] - 1) +         # leading in query
                        (vs['ql'] - vs['qihi']) +  # trailing in query
                        (vs['tilo'] - 1) +         # leading in target
                        (vs['tl'] - vs['tihi']))   # trailing in target

    # each pair may be reported twice (A->B and B->A), possibly with slightly
    # different alignments. Keep the closer one, deterministically
    # independent of output order.
    lo, hi = np.minimum(i, j), np.maximum(i, j)
    order = np.lexsort((vs['diffs'] + endgaps_per_pair, hi, lo))
    lo_s, hi_s = lo[order], hi[order]
    first = np.ones(len(order), dtype=bool)
    first[1:] = (lo_s[1:] != lo_s[:-1]) | (hi_s[1:] != hi_s[:-1])
    sel, a, b = order[first], lo_s[first], hi_s[first]

    n = len(ordered_seq_labels)
    BIG = np.iinfo(np.int32).max // 4
    diffColumns = np.full((n, n), BIG, dtype=np.int32)
    endgaps = np.zeros((n, n), dtype=np.int32)
    gaps = np.zeros((n, n), dtype=np.int32)
    mismatches = np.zeros((n, n), dtype=np.int32)
    for A, v in ((diffColumns, vs['diffs']),
                 (endgaps, endgaps_per_pair),
                 (gaps, vs['gaps']),
                 (mismatches, vs['mism'])):
        A[a, b] = v[sel]
        A[b, a] = v[sel]
    return diffColumns, endgaps, gaps, mismatches


def deblur_psa(fp_seqs_derep_noartifacts, fp_psa, mean_error=0.005,
               error_dist=None,
               indel_prob=0.01, indel_max=3):
    """Deblur the reads, based on all-against-all pairwise sequence alignments.

    Parameters
    ----------
    fp_seqs_derep_noartifacts : string
        Filepath to trimmed, dereplicated, artifact free, abundance sorted
        fastA file with sequences.
    fp_psa : string
        result file of pairwise_sequence_alignments, i.e.
        vsearch usearch_global
    mean_error : float, optional
        The mean illumina error, used for original sequence estimate.
        Default: 0.005
    error_dist : list of float, optional
        A list of error probabilities. The length of the list determines the
        amount of hamming distances taken into account. Default: None, use
        the default error profile (from get_default_error_profile() )
    indel_prob : float, optional
        Indel probability (same for N indels). Default: 0.01
    indel_max : int, optional
        The maximal number of indels expected by errors. Default: 3

    Results
    -------
    list of Sequence
        The deblurred sequences

    Notes
    -----
    mean_error is used only for normalizing the peak height before deblurring.
    The array 'error_dist' represents the error distribution, where
    Xi = max frequency of error hamming. The length of this array - 1 limits
    the hamming distance taken into account, i.e. if the length if `error_dist`
    is 10, sequences up to 10 - 1 = 9 hamming distance will be taken into
    account
    """
    logger = logging.getLogger(__name__)

    if error_dist is None:
        error_dist = get_default_error_profile()
    logger.debug('Using error profile %s' % error_dist)

    # as vsearch pairwise alignment order in file is not guaranteed, we
    # here obtain correctly (i.e. abundance decreasing) ordered sequences
    seqs = []
    with open(fp_seqs_derep_noartifacts) as f:
        header = None
        for line in f:
            if line.startswith('>'):
                header = line.strip()
            else:
                seqs.append(Sequence(header[1:], line.strip()))
    labels = [s.label for s in seqs]
    if len(seqs) <= 0:
        logger.warning('no sequences deblurred')
        return None
    logger.info('deblurring %d sequences' % len(seqs))

    # read pairwise alignment results
    diffColumns, endgaps, gaps, mismatches = _psa_to_matrices(fp_psa, labels)

    # fix the original frequencies of each read error using the
    # mean error profile
    mod_factor = pow((1 - mean_error), seqs[0].unaligned_length)
    error_dist = np.array(error_dist) / mod_factor

    max_h_dist = len(error_dist) - 1

    freq = np.array([s.frequency for s in seqs], dtype=float)
    dist = diffColumns + endgaps
    indel = gaps + endgaps

    for i in range(len(seqs)):
        # no need to remove neighbors if freq. is <=0
        if freq[i] <= 0:
            continue

        # Correct for the fact that many reads are expected to be mutated
        num_err = error_dist * freq[i]

        # if it's low level, just continue
        if num_err[1] < 0.1:
            continue

        # Compare to all other sequences and calculate hamming dist
        js = np.flatnonzero(dist[i] <= max_h_dist)
        if js.size == 0:
            continue

        corr = num_err[mismatches[i, js]]
        ind = indel[i, js]
        corr = np.where(
            ind > indel_max,
            0.0,
            np.where(ind > 0, corr * indel_prob, corr))
        freq[js] -= corr

    for s, f in zip(seqs, freq):
        s.frequency = f

    result = [s for s in seqs if round(s.frequency) > 0]
    logger.info('%d unique sequences left following deblurring' % len(result))
    return result
