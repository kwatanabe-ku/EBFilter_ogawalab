#! /usr/bin/env python3

import os
import re
import sys
import tempfile
from collections import defaultdict
from contextlib import closing
from multiprocessing import Pool

import pysam

import control_count
import get_eb_score
import process_samtools
from utils import py2_round

MAX_GROUP_CANDIDATES = 32
MAX_GROUP_SPAN = 25000

# Text as Python 2 read and wrote it: no newline translation, any bytes kept (0.2.8.4)
TEXT = process_samtools.TEXT

# CRAM decoding (0.2.8.4): only the fields EBFilter reads (QNAME, FLAG, RNAME, POS, MAPQ, CIGAR, SEQ, QUAL;
# htslib SAM_* bits 0x63F) and no MD/NM generation. htslib ignores these options for BAM.
ALIGNMENT_FORMAT_OPTIONS = [b'required_fields=0x63F', b'decode_md=0']


def count_group(h_bamfile, chrom, poses, exclude_flags, count, first):
    """Count candidates in input order from one coordinate-sorted fetch."""
    reads_at = [[] for _ in poses]
    done = 0
    reads = h_bamfile.fetch(chrom, poses[0], poses[-1] + 1)
    for read in reads:
        # 0.2.8 (2026/12/01): every mapped read not excluded by --ff, as in the samtools path (proper pairs only before)
        if read.flag & exclude_flags or read.is_unmapped:
            continue
        start = read.reference_start
        # Later alignments cannot overlap a position before this start.
        while done < len(poses) and poses[done] < start:
            try:
                count(first + done, reads_at[done])
            except Exception:
                # pysam 0.13 can retain CRAM buffers if a usable iterator is
                # abandoned partway through a fetch.
                for unused in reads:
                    pass
                raise
            reads_at[done] = None
            done += 1
        end = read.reference_end if read.reference_end is not None else start + 1
        x = done
        while x < len(poses) and poses[x] < end:
            reads_at[x].append(read)
            x += 1
    for i in range(done, len(poses)):
        count(first + i, reads_at[i])


def getvarcount_pysam(path_bam, targetMutationFile, n_mutation, mapping_qual_thres, base_qual_thres, filter_flags, verbose, group_gap):
    muts = []
    with open(targetMutationFile, 'r', **TEXT) as mutations:
        for line in mutations:
            fields = line.rstrip('\n').split('\t')
            muts.append((fields[0], int(fields[1]), fields[3], fields[4]))

    counts = [None] * n_mutation
    exclude_flags = control_count.exclude_flag_value(filter_flags)
    group_span = min(group_gap, MAX_GROUP_SPAN)
    print('Start count variant reads in ' + path_bam)
    pysam.set_verbosity(2)  # suppress htslib warnings (errors are still shown), as up to 0.2.8 (2026/11/24)

    with pysam.AlignmentFile(path_bam, 'rb', format_options=ALIGNMENT_FORMAT_OPTIONS) as bam:
        def count(i, reads):
            chrom, pos, ref, alt = muts[i]
            counts[i] = control_count.varcount(chrom, pos, ref, alt, bam, mapping_qual_thres,
                                               base_qual_thres, filter_flags, verbose, reads=reads)

        first = 0
        while first < len(muts):
            chrom, pos, _, alt = muts[first]
            poses = [control_count.fetch_pos(pos, alt)]
            next_index = first + 1
            while len(poses) < MAX_GROUP_CANDIDATES and group_span > 0 and next_index < len(muts):
                next_chrom, pos, _, alt = muts[next_index]
                if next_chrom != chrom:
                    break
                next_pos = control_count.fetch_pos(pos, alt)
                if next_pos < poses[-1] or next_pos - poses[0] > group_span:
                    break
                poses.append(next_pos)
                next_index += 1

            try:
                if len(poses) == 1:
                    count(first, None)
                else:
                    count_group(bam, chrom, poses, exclude_flags, count, first)
            except (IOError, ValueError) as exc:
                raise IOError('Error reading {} at {}:{}-{}: {}'.format(
                    path_bam, chrom, poses[0] + 1, poses[-1] + 1, exc))
            first = next_index

    return counts


def getvarcount_samtools(pileup, targetMutationFile, n_mutation, mapping_qual_thres, base_qual_thres, verbose):
    candidates_by_anchor = defaultdict(list)
    counts = [[0] * 14] * n_mutation

    with open(targetMutationFile, 'r', **TEXT) as mutations:
        for index, line in enumerate(mutations):
            chrom, start, _, ref, alt = line.rstrip('\n').split('\t')[:5]
            anchor = control_count.fetch_pos(int(start), alt) + 1
            # Different alleles and duplicate input rows may share one anchor.
            candidates_by_anchor[chrom, anchor].append((index, ref, alt))

    with open(pileup, 'r', **TEXT) as lines:
        for line in lines:
            fields = line.rstrip('\n').split('\t')
            chrom, anchor = fields[0], int(fields[1])
            for index, ref, alt in candidates_by_anchor.get((chrom, anchor), ()):
                depth, bases, qualities, mapqs, qnames = fields[3:8]
                counts[index] = control_count.varCount_samtools(
                    ref, alt, depth, bases, qualities, mapqs, qnames,
                    base_qual_thres, mapping_qual_thres, verbose)

    return counts

def poolfun(args):
    fun = args[0]
    res = fun(*args[1:])
    return res

def EBFilter_worker(    targetMutationFile,
                        targetBamPath,
                        controlBamPathList,
                        outputPath,
                        mapping_qual_thres,
                        base_qual_thres,
                        filter_flags,
                        region,
                        method,
                        thread_num,
                        epsilon,
                        debug_mode,
                        group_gap):

    with open(controlBamPathList, 'r', **TEXT) as hcontrolbam:
        bams_ref = [x.strip('\n') for x in hcontrolbam.readlines() if x != '\n']

    with open(targetMutationFile, 'r', **TEXT) as mutations:
        n_mutation = sum(1 for _ in mutations)
    n_reference = len(bams_ref)

    if method == 'pysam':
        # Randomizing the order to distribute access to the bam files was pointless.
        order_shuffleref = list(range(n_reference))
        # random.shuffle(order_shuffleref)

        list_vardepth_target = getvarcount_pysam(targetBamPath, targetMutationFile, n_mutation,
                                           mapping_qual_thres, base_qual_thres, filter_flags, False, group_gap)
        list_list_vardepth_controls = [None] * n_reference

        if thread_num == 1:
            for k in order_shuffleref:
                bam_ref  = bams_ref[k]
                list_list_vardepth_controls[k] = getvarcount_pysam(bam_ref, targetMutationFile, n_mutation,
                                                             mapping_qual_thres, base_qual_thres, filter_flags, True, group_gap)
        else:
            args = [(getvarcount_pysam,
                    bams_ref[k], targetMutationFile, n_mutation,
                    mapping_qual_thres, base_qual_thres, filter_flags, True, group_gap)
                    for k in order_shuffleref]

            with closing(Pool( processes = thread_num-1 )) as p:
                    ress = p.map(poolfun, args)
                    p.terminate()

            for res, k in zip(ress, order_shuffleref):
                list_list_vardepth_controls[k] = res

    else: #method == 'samtools':
        ##########
        # generate pileup files
        process_samtools.anno2pileup(targetMutationFile, outputPath + '.pileup', targetBamPath, controlBamPathList, filter_flags, region, thread_num)
        ##########

        list_vardepth_target = getvarcount_samtools(
                outputPath + '.pileup_target', targetMutationFile, n_mutation, mapping_qual_thres, base_qual_thres, False)

        list_list_vardepth_controls = [None] * n_reference
        order_shuffleref = list(range(n_reference))

        if thread_num == 1:
            for k in order_shuffleref:
                pileup_file = outputPath + '.pileup_' + str(k)
                list_list_vardepth_controls[k] = getvarcount_samtools(
                        pileup_file, targetMutationFile, n_mutation, mapping_qual_thres, base_qual_thres, True)
        else:
            args = [(getvarcount_samtools,
                    outputPath + '.pileup_' + str(k), targetMutationFile, n_mutation, mapping_qual_thres, base_qual_thres, True)
                    for k in order_shuffleref]

            with closing(Pool( processes = thread_num-1 )) as p:
                    ress = p.map(poolfun, args)
                    p.terminate()

            for res, k in zip(ress, order_shuffleref):
                list_list_vardepth_controls[k] = res

    write_output(targetMutationFile, outputPath, list_vardepth_target, list_list_vardepth_controls,
                 epsilon, debug_mode)

    # delete intermediate files
    if debug_mode == False and method == 'samtools':
        os.remove(outputPath + '.pileup_target')

        for k in range(n_reference):
            os.remove(outputPath + '.pileup_' + str(k))


def score_columns(vardepth_target, vardepth_controls, epsilon, debug_mode=False):
    """The EBFilter columns of one candidate (eight, then seven more with --debug), as text."""

    # If depths are 0 in all references, output is 0
    EB_score = 0 # if the variant is complex, we ignore that
    EB_score_whole = 0
    alpha_p = beta_p = alpha_n = beta_n = '---'
    alpha_p_w = beta_p_w = alpha_n_w = beta_n_w = '---'
    maxvarNum_ctrl  = "---"
    maxvarRate_ctrl = "---"
    maxvarNum_ctrl_whole   = "---"
    maxvarRate_ctrl_whole  = "---"
    maxvarNum_ctrl_strict  = "---"
    maxvarRate_ctrl_strict = "---"

    if any([sum(x)>0 for x in vardepth_controls]):
        ### Fix v0.2.6
        EB_score,       (alpha_p, beta_p, alpha_n, beta_n) = \
                    get_eb_score.get_eb_score(vardepth_target, vardepth_controls, epsilon)
        EB_score_whole, (alpha_p_w, beta_p_w, alpha_n_w, beta_n_w) = \
                    get_eb_score.get_eb_score(vardepth_target, vardepth_controls, epsilon, whole=True)

        varNum_ctrl   = [x[4] for x in vardepth_controls]
        depthNum_ctrl = [x[5] for x in vardepth_controls]
        varNum_ctrl_whole   = [x[10] for x in vardepth_controls]
        depthNum_ctrl_whole = [x[11] for x in vardepth_controls]
        varNum_ctrl_strict  = [x[12] for x in vardepth_controls]
        # varNum_ctrl_strict_whole = [x[13] for x in vardepth_controls]

        # Python 2 rounding (0.2.8.4): half away from zero, always a float
        maxvarNum_ctrl  = max(varNum_ctrl)
        maxvarRate_ctrl = py2_round( max([float(v) / d if d != 0 else 0 for v, d in zip(varNum_ctrl, depthNum_ctrl)]), 3)
        maxvarNum_ctrl_whole  = max(varNum_ctrl_whole)
        maxvarRate_ctrl_whole = py2_round( max([float(v) / d if d != 0 else 0 for v, d in zip(varNum_ctrl_whole, depthNum_ctrl_whole)]), 3)
        maxvarNum_ctrl_strict  = max(varNum_ctrl_strict)
        maxvarRate_ctrl_strict = py2_round( max([float(v) / d if d != 0 else 0 for v, d in zip(varNum_ctrl_strict, depthNum_ctrl)]), 3)

    columns = [str(EB_score),       str(maxvarNum_ctrl),       str(maxvarRate_ctrl),
               str(EB_score_whole), str(maxvarNum_ctrl_whole), str(maxvarRate_ctrl_whole),
               str(maxvarNum_ctrl_strict), str(maxvarRate_ctrl_strict)]
    if debug_mode:
        ### Fix v0.2.6
        columns += ['{}/{}'.format(vardepth_target[4],vardepth_target[5]),
                    '{}/{};{}/{}'.format(vardepth_target[0],vardepth_target[1],vardepth_target[2],vardepth_target[3]),
                    '{}/{}'.format(vardepth_target[10],vardepth_target[11]),
                    '{}/{};{}/{}'.format(vardepth_target[6],vardepth_target[7],vardepth_target[8],vardepth_target[9]),
                    ','.join(['{}/{}'.format(x[4],x[5]) for x in vardepth_controls]),
                    '{},{},{},{}'.format(alpha_p, beta_p, alpha_n, beta_n),
                    '{},{},{},{}'.format(alpha_p_w, beta_p_w, alpha_n_w, beta_n_w)]
    return columns


def write_output(targetMutationFile, outputPath, list_vardepth_target, list_list_vardepth_controls,
                 epsilon, debug_mode):
    """Add the EBFilter columns to each candidate row.

    0.2.8.4: the rows go to a temporary file next to the output, which replaces the output only when complete;
    an existing output is kept and no partial file is left when writing fails.
    """
    output_dir = os.path.dirname(os.path.abspath(outputPath))
    fd, tmp_path = tempfile.mkstemp(prefix='.' + os.path.basename(outputPath) + '.', suffix='.tmp', dir=output_dir)
    try:
        # mkstemp creates the file with mode 0600; give it the mode that open() would.
        umask = os.umask(0)
        os.umask(umask)
        os.fchmod(fd, 0o666 & ~umask)
        with open(fd, 'w', **TEXT) as hOUT, open(targetMutationFile, 'r', **TEXT) as hIN:
            for k, line in enumerate(hIN):
                F = line.rstrip('\n').split('\t')
                vardepth_target   = list_vardepth_target[k]
                vardepth_controls = [list_vardepth_control[k] for list_vardepth_control in list_list_vardepth_controls]
                # add the score and write the vcf record
                hOUT.write('\t'.join(F + score_columns(vardepth_target, vardepth_controls, epsilon, debug_mode)) + '\n')
        os.replace(tmp_path, outputPath)
    except BaseException:
        try:
            os.remove(tmp_path)
        except OSError:
            pass
        raise


def main(args):

    # should add validity check for arguments
    targetMutationFile  = args.targetMutationFile
    targetBamPath       = args.targetBamPath
    controlBamPathList  = args.controlBamPathList
    outputPath          = args.outputPath

    mapping_qual_thres  = args.q
    base_qual_thres     = args.Q
    filter_flags        = args.ff
    thread_num          = args.t
    is_anno             = True if args.f == 'anno' else False
    is_loption          = args.loption
    region              = args.region
    epsilon             = args.epsilon
    method              = args.method
    debug_mode          = args.debug
    group_gap           = args.group_gap

    # file existence check
    if not os.path.exists(targetMutationFile):
        print("No target mutation file: " + targetMutationFile, file=sys.stderr)
        sys.exit(1)

    if not os.path.exists(targetBamPath):
        print("No target bam file: " + targetBamPath, file=sys.stderr)
        sys.exit(1)

    if not os.path.exists(targetBamPath + ".bai") and not os.path.exists(re.sub(r'bam$', "bai", targetBamPath)) and \
       not os.path.exists(targetBamPath + ".crai") and not os.path.exists(re.sub(r'bam$', "crai", targetBamPath)):
        print("No index for target bam file: " + targetBamPath, file=sys.stderr)
        sys.exit(1)

    if not os.path.exists(controlBamPathList):
        print("No control list file: " + controlBamPathList, file=sys.stderr)
        sys.exit(1)

    with open(controlBamPathList, 'r', **TEXT) as hIN:
        for file in hIN:
            file = file.rstrip()
            if not os.path.exists(file):
                print("No control bam file: " + file, file=sys.stderr)
                sys.exit(1)

            if not os.path.exists(file + ".bai") and not os.path.exists(re.sub(r'bam$', "bai", file)) and \
               not os.path.exists(file + ".crai") and not os.path.exists(re.sub(r'bam$', "crai", file)):
                print("No index control bam file: " + file, file=sys.stderr)
                sys.exit(1)

    # single: samtools
    # pair  : pysam
    # Discriminate by 'bases / bases_tumor' column.
    if not is_loption or not region:
        method = 'pysam'

    elif method not in ('samtools', 'pysam'):
        with open(targetMutationFile, 'r', **TEXT) as f:
            firstitems = f.readline().strip('\n').split('\t')

            n_col_bases = 100
            for k, item in enumerate(firstitems):
                if ',' in item:
                    n_col_bases = k
                    break

            if n_col_bases <= 8 : #single: 7
                method = 'samtools'
            else:
                method = 'pysam'

    if is_anno == True:
        EBFilter_worker(    targetMutationFile,
                            targetBamPath,
                            controlBamPathList,
                            outputPath,
                            mapping_qual_thres,
                            base_qual_thres,
                            filter_flags,
                            region,
                            method,
                            thread_num,
                            epsilon,
                            debug_mode,
                            group_gap)

    else:
        print("This version of EBfilter does not support vcf file.", file=sys.stderr)
        sys.exit(1)
