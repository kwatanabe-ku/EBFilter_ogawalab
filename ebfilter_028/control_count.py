#! /usr/bin/env python3

import re
import sys

ReIndel = re.compile(r'([\+\-])([0-9]+)([ACGTNacgtn]+)')
ReStart = re.compile(r'\^.')
ReEnd = re.compile(r'\$')

# CIGAR operations as pysam's get_aligned_pairs(matches_only=True) walks them (pysam 0.23,
# libcalignedsegment.pyx): M/=/X give aligned pairs, I/S/P advance the query, D/N the reference,
# H and B advance neither.
_MATCH_OPS = (0, 7, 8)
_QUERY_OPS = (1, 4, 6)
_REF_OPS = (2, 3)


def aligned_blocks(read):
    """Gapless aligned blocks [query_start, ref_start, length] of get_aligned_pairs(matches_only=True), in order.

    Query and reference positions both increase strictly along the blocks, so a position is aligned exactly
    when it falls inside one block.
    """
    blocks = []
    cigar = read.cigartuples
    if not cigar:
        return blocks
    qpos = 0
    rpos = read.reference_start
    for op, length in cigar:
        if op in _MATCH_OPS:
            if length:
                blocks.append((qpos, rpos, length))
            qpos += length
            rpos += length
        elif op in _QUERY_OPS:
            qpos += length
        elif op in _REF_OPS:
            rpos += length
    return blocks


def _query_at(blocks, ref_pos):
    """Query position aligned to ref_pos, or None."""
    for qstart, rstart, length in blocks:
        if ref_pos < rstart:
            return None
        if ref_pos < rstart + length:
            return qstart + ref_pos - rstart
    return None


def _has_query(blocks, qpos):
    for qstart, _, length in blocks:
        if qpos < qstart:
            return False
        if qpos < qstart + length:
            return True
    return False


def _has_ref(blocks, rpos):
    for _, rstart, length in blocks:
        if rpos < rstart:
            return False
        if rpos < rstart + length:
            return True
    return False


############################################################
def ismutated(reads, chr, pos, ref, alt, return_query_pos=False, return_verbose=False):
    # pos: 0-based
    # return_query_pos: return query position of the mutation only when SNV
    # return_verbose: return True if del or ins is matched, despite the length of indel.
    #
    # 0.2.8.4: the aligned blocks of the CIGAR replace the list scans of get_aligned_pairs(matches_only=True)
    # (query_indices / ref_indices below are those lists); every condition is the same.

    ismut         = [False] * len(reads)
    query_poses   = [None]  * len(reads)
    ismut_verbose = [False] * len(reads)

    if ref != '-' and alt != '-': #SNV
        for k, read in enumerate(reads):
            query_pos = _query_at(aligned_blocks(read), pos)
            if query_pos is not None:
                query_poses[k] = query_pos
                if read.query_sequence[query_pos] == alt:
                    ismut[k] = True

    elif ref == '-': #ins
        n_ins = len(alt)
        for k, read in enumerate(reads):
            blocks = aligned_blocks(read)
            query_pos = _query_at(blocks, pos)
            if query_pos is None:
                continue
            # query_indices[-1]: the last aligned query position
            last_query = blocks[-1][0] + blocks[-1][2] - 1

            if query_pos < last_query and not _has_query(blocks, query_pos + 1):
                ismut_verbose[k] = True

            if query_pos < last_query - n_ins and \
                not any(_has_query(blocks, query_pos + 1 + s) for s in range(n_ins)) and \
                _has_query(blocks, query_pos + 1 + n_ins) and \
                read.query_sequence[query_pos + 1 : query_pos + n_ins + 1] == alt:
                    ismut[k] = True

    else: #del
        n_del = len(ref)
        pos_before = pos - 1
        for k, read in enumerate(reads):
            blocks = aligned_blocks(read)
            if not _has_ref(blocks, pos_before):
                continue
            # ref_indices[-1]: the last aligned reference position
            last_ref = blocks[-1][1] + blocks[-1][2] - 1

            if pos_before < last_ref and not _has_ref(blocks, pos_before + 1):
                ismut_verbose[k] = True

            if pos_before < last_ref - n_del and \
                not any(_has_ref(blocks, pos_before + 1 + s) for s in range(n_del)) and \
                _has_ref(blocks, pos_before + 1 + n_del):
                    ismut[k] = True

    returns = [ismut]
    if return_query_pos:
        returns.append(query_poses)
    if return_verbose:
        returns.append(ismut_verbose)

    return tuple(returns)


# the flag bits of --ff that varcount excludes
def exclude_flag_value(filter_flags):
    exclude_flags = 0

    filter_flags_list = filter_flags.split(',')
    if 'UNMAP' in filter_flags_list:
        exclude_flags += 4
    if 'MUNMAP' in filter_flags_list:
        exclude_flags += 8
    if 'SECONDARY' in filter_flags_list:
        exclude_flags += 256
    if 'QCFAIL' in filter_flags_list:
        exclude_flags += 512
    if 'DUP' in filter_flags_list:
        exclude_flags += 1024
    if 'SUPPLEMENTARY' in filter_flags_list:
        exclude_flags += 2048
    return exclude_flags

# the 0-based position that varcount reads (pos: 1-indexed; a deletion is read at the base before it)
def fetch_pos(pos, alt):
    if alt == '-':
        return pos - 2
    else:
        return pos - 1

# verbose=True for control samples,
# in which indel is counted even when the length of indel is not exactly matched.
# reads (v0.2.8): None fetches the reads of the position; a list gives them, already filtered by flag (--ff; 2026/12/01:
# non-proper pairs, reads with an unmapped mate and unpaired reads are counted too, as in the samtools path),
# in file order (count_group in run.py)
def varcount(chr, pos, ref, alt, h_bamfile, mapping_qual_thres, base_qual_thres, filter_flags, verbose, reads=None):
#pos: 1-indexed = genomon output format

    exclude_flags = exclude_flag_value(filter_flags)

    pos_0ind = fetch_pos(pos, alt)

    #pileup is slow...
    if reads is None:
        reads = [read for read in h_bamfile.fetch(chr, pos_0ind, pos_0ind + 1)
                 if read.flag & exclude_flags == 0 and not read.is_unmapped]

    if len(reads) == 0:
        return [0] * 14

    ismut, query_poses, ismut_verbose = \
            ismutated(reads, chr, pos-1, ref, alt, return_query_pos=True, return_verbose=True)

    # Reads with deletion over the base are excluded for SNV, because they have no aligned query position.
    #
    # 0.2.8.4: one pass over the reads. A read passes the thresholds when its MAPQ (and, for SNV, the base
    # quality at the position) reaches them; this replaces the membership tests in the list of passing reads
    # (equal dictionaries have equal qualities, so the counts are the same).
    is_snv = ref != '-' and alt != '-'

    depth_p = depth_m = depth_p_whole = depth_m_whole = 0
    qnames_over = set()
    qnames_whole = set()
    # variant reads: [strand +, strand -] counts and read names, with and without the thresholds
    alt_p = alt_m = alt_p_whole = alt_m_whole = 0
    alt_qnames, alt_qnames_whole = set(), set()
    # verbose (control) indel counts: an indel of any length
    vrb_p = vrb_m = vrb_p_whole = vrb_m_whole = 0
    vrb_qnames, vrb_qnames_whole = set(), set()

    for k, read in enumerate(reads):
        if is_snv:
            query_pos = query_poses[k]
            if query_pos is None:
                continue
            base_qual = read.query_qualities[query_pos] if read.query_qualities is not None else 0
            over = read.mapping_quality >= mapping_qual_thres and base_qual >= base_qual_thres
        else:
            over = read.mapping_quality >= mapping_qual_thres

        qname = read.query_name
        plus = not read.is_reverse

        qnames_whole.add(qname)
        if plus:
            depth_p_whole += 1
        else:
            depth_m_whole += 1
        if over:
            qnames_over.add(qname)
            if plus:
                depth_p += 1
            else:
                depth_m += 1

        if ismut[k]:
            alt_qnames_whole.add(qname)
            if plus:
                alt_p_whole += 1
            else:
                alt_m_whole += 1
            if over:
                alt_qnames.add(qname)
                if plus:
                    alt_p += 1
                else:
                    alt_m += 1

        if verbose and not is_snv and ismut_verbose[k]:
            vrb_qnames_whole.add(qname)
            if plus:
                vrb_p_whole += 1
            else:
                vrb_m_whole += 1
            if over:
                vrb_qnames.add(qname)
                if plus:
                    vrb_p += 1
                else:
                    vrb_m += 1

    depth_all = len(qnames_over)
    depth_all_whole = len(qnames_whole)

    if verbose:
        if is_snv:
            # For SNV the verbose counts are the variant reads themselves.
            vrb_p, vrb_m, vrb_p_whole, vrb_m_whole = alt_p, alt_m, alt_p_whole, alt_m_whole
            vrb_qnames, vrb_qnames_whole = alt_qnames, alt_qnames_whole

        return (vrb_p,   depth_p,
                vrb_m,   depth_m,
                len(vrb_qnames), depth_all,
                vrb_p_whole,   depth_p_whole,
                vrb_m_whole,   depth_m_whole,
                len(vrb_qnames_whole), depth_all_whole,
                len(alt_qnames),
                len(alt_qnames_whole))

    else:
        return (alt_p,   depth_p,
                alt_m,   depth_m,
                len(alt_qnames), depth_all,
                alt_p_whole,   depth_p_whole,
                alt_m_whole,   depth_m_whole,
                len(alt_qnames_whole), depth_all_whole,
                0, 0)


# verbose=True for control samples,
# in which indel is counted even when the length of indel is not exactly matched.
def varCount_samtools(ref, alt,
                      depth, baseBar, qual_list, mapqs, qnames,
                      base_qual_thres, mapping_qual_thres, verbose):

    var = ""
    if ref != "-" and alt != "-":
        var = alt
    else:
        if ref == "-":
            var = "+" + alt
        elif alt == "-":
            var = "-" + ref

    # depth is the text of the pileup column (0.2.8.4: compared as a number)
    if int(depth) == 0: return [0] * 14

    results = [0] * 14

    baseBar = ReStart.sub( '', baseBar )
    baseBar = baseBar.replace('$','')

    isindel = (ref == '-') | (alt == '-')

    qname_list = qnames.split(',')
    qnames_alt       = {'p':[], 'm':[]}
    qnames_alt_whole = {'p':[], 'm':[]}
    qnames_verbose_alt       = {'p':[], 'm':[]}
    qnames_verbose_alt_whole = {'p':[], 'm':[]}

    #
    # Look for deletion/insertion and save info in 'indel' dictionary
    #
    #   ([\+\-])[0-9]+[ACGTNacgtn]+
    #
    # m.group(1): + or - (deletion/insertion)
    # m.group(2): number of deletion/insertion
    # m.group(3): nucleotides
    #
    deleted = 0
    iter = ReIndel.finditer( baseBar )
    for m in iter:
        site = m.start()
        indeltype = m.group( 1 )
        num = m.group( 2 )
        varChar = m.group( 3 )[ 0:int( num ) ]

        k_base_before = site - deleted - 1
        baseqname = qname_list[ k_base_before ]
        isbasemapq = 33 + mapping_qual_thres <= ord(mapqs[ k_base_before ])

        if isindel and var[0] == indeltype:
            if indeltype == '+':
                is_same = var[1:] == varChar.upper()
            else:
                is_same = len(var[1:]) == len(varChar)

            isplus = 'p' if varChar.isupper() else 'm'

            if verbose:
                qnames_verbose_alt_whole[isplus].append(baseqname)
                if isbasemapq:
                    qnames_verbose_alt[isplus].append(baseqname)

            if is_same:
                qnames_alt_whole[isplus].append(baseqname)
                if isbasemapq:
                    qnames_alt[isplus].append(baseqname)

        baseBar = baseBar[ 0:site - deleted ] + baseBar[ site + int(num) + len( num ) + 1 - deleted: ]
        deleted += 1 + len( num ) + int( num )

    # error check
    if any([ len(baseBar) != len(qual_list),
             len( baseBar ) != len(mapqs),
             len( baseBar ) != len(qname_list) ]):
        print(baseBar + '\n' + qual_list + mapqs, file=sys.stderr)
        print("lengths of bases and qualities are different!", file=sys.stderr)
        sys.exit(1)

    #
    # Count mismatch
    #

    isplus  = [x.isupper() for x in baseBar]
    isminus = [x.islower() for x in baseBar]
    isnotdel = [(x != '#') & (x != '*') for x in baseBar]
    # exclude # and *

    ismapqual   = [33 + mapping_qual_thres <= ord(mapq) for mapq in mapqs]
    isqual      = [(33 + base_qual_thres <= ord(baseq)) & (33 + mapping_qual_thres <= ord(mapq))
                    for baseq, mapq in zip(qual_list, mapqs)]

    if isindel:
        depth_p = sum([x & y for x, y in zip(ismapqual,  isplus  )])
        depth_m = sum([x & y for x, y in zip(ismapqual,  isminus )])
        depth_all = len(set([qname for qname, x,y in zip(qname_list, isnotdel, ismapqual) if x & y]))
        if verbose:
            results[0] = len(qnames_verbose_alt['p'])
            results[2] = len(qnames_verbose_alt['m'])
            results[4] = len(set(qnames_verbose_alt['p'] + qnames_verbose_alt['m']))
            results[6] = len(qnames_verbose_alt_whole['p'])
            results[8] = len(qnames_verbose_alt_whole['m'])
            results[10]= len(set(qnames_verbose_alt_whole['p'] + qnames_verbose_alt_whole['m']))
            results[12]= len(set(qnames_alt['p'] + qnames_alt['m']))
            results[13]= len(set(qnames_alt_whole['p'] + qnames_alt_whole['m']))
        else:
            results[0] = len(qnames_alt['p'])
            results[2] = len(qnames_alt['m'])
            results[4] = len(set(qnames_alt['p'] + qnames_alt['m']))
            results[6] = len(qnames_alt_whole['p'])
            results[8] = len(qnames_alt_whole['m'])
            results[10]= len(set(qnames_alt_whole['p'] + qnames_alt_whole['m']))
    else:
        depth_p   = sum([x & y for x, y in zip(isqual,  isplus )])
        depth_m   = sum([x & y for x, y in zip(isqual,  isminus)])
        depth_all = len(set([qname for qname, q1, q2 in zip(qname_list, isqual, isnotdel) if q1 and q2]))
        results[0] = sum([q & (base == var)         for base, q in zip(baseBar, isqual)])
        results[2] = sum([q & (base == var.lower()) for base, q in zip(baseBar, isqual)])
        results[4] = len(set([qname for base, q, qname in zip(baseBar, isqual, qname_list) if q and (base.upper() == var)]))
        results[6] = baseBar.count(var)
        results[8] = baseBar.count(var.lower())
        results[10]= len(set([qname for base, qname in zip(baseBar, qname_list) if base.upper() == var]))
        results[12]= results[4]
        results[13]= results[10]

    depth_p_whole   = sum(isplus)
    depth_m_whole   = sum(isminus)
    depth_all_whole = len(set([qname for qname, x in zip(qname_list, isnotdel) if x]))

    results[1] = depth_p
    results[3] = depth_m
    results[5] = depth_all
    results[7] = depth_p_whole
    results[9] = depth_m_whole
    results[11] = depth_all_whole

    return results
