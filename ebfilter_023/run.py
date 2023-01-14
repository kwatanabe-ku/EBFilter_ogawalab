#! /usr/bin/env python

import get_eb_score, control_count
import sys, os, re,  random
import pysam
from multiprocessing import Pool
from contextlib import closing


def getvarcount(path_bam, targetMutationFile, n_mutation, mapping_qual_thres, base_qual_thres, filter_flags, verbose):

    hIN = open(targetMutationFile, 'r')
    
    h_bamfile = pysam.Samfile(path_bam, "rb")
        
    list_vardepth = [None] * n_mutation

    for k, line in enumerate(hIN):
        F = line.rstrip('\n').split('\t')
        chr, pos, _, ref, alt = F[0], int(F[1]), F[2], F[3], F[4]
        
        vardepths = control_count.varcount(
                        chr, pos, ref, alt, h_bamfile,
                        mapping_qual_thres, base_qual_thres, filter_flags, verbose)
                        
        list_vardepth[k] = vardepths

    hIN.close()
    h_bamfile.close()
    
    return list_vardepth
    
def poolfun(args):
    fun = args[0]
    res = fun(*args[1:])
    return res
        
def EBFilter_worker_anno(targetMutationFile, targetBamPath, controlBamPathList, outputPath,
                         mapping_qual_thres, base_qual_thres, filter_flags, thread_num, epsilon, debug_mode):

    with open(controlBamPathList, 'r') as hcontrolbam:
        bams_ref = [x.strip('\n') for x in hcontrolbam.readlines() if x != '\n']
    
    n_mutation = sum([1 for _ in open(targetMutationFile)])
    n_reference = len(bams_ref)
    
    # Randomizing the order to distribute access to the bam files was pointless.
    order_shuffleref = range(n_reference)
    # random.shuffle(order_shuffleref)
    
    list_vardepth_target = getvarcount(targetBamPath, targetMutationFile, n_mutation,
                                       mapping_qual_thres, base_qual_thres, filter_flags, False)
    
    list_list_vardepth_controls = [None] * n_reference
    
    if thread_num == 1:
        for k in order_shuffleref:
            bam_ref  = bams_ref[k]
            list_list_vardepth_controls[k] = getvarcount(bam_ref, targetMutationFile, n_mutation, 
                                                         mapping_qual_thres, base_qual_thres, filter_flags, True)
    else:
        args = [(getvarcount,
                bams_ref[k], targetMutationFile, n_mutation,
                mapping_qual_thres, base_qual_thres, filter_flags, True)
                for k in order_shuffleref]
                
        with closing(Pool( processes = thread_num-1 )) as p:
                ress = p.map(poolfun, args)
                p.terminate()
                
        for res, k in zip(ress, order_shuffleref):
            list_list_vardepth_controls[k] = res



    hIN = open(targetMutationFile, 'r')    
    hOUT = open(outputPath, 'w')
    
    for k, line in enumerate(hIN):
        F = line.rstrip('\n').split('\t')
        
        EB_score = "." # if the variant is complex, we ignore that
        maxCount_var_control = "---"
        maxRate_var_control = "---"
        
        vardepth_target   = list_vardepth_target[k]
        vardepth_controls = [list_vardepth_control[k] for list_vardepth_control in list_list_vardepth_controls]
        
        if any([sum(x)>0 for x in vardepth_controls]):
            EB_score = get_eb_score.get_eb_score(vardepth_target, vardepth_controls, epsilon)
        
            varCounts_control_all   = [x[4] for x in vardepth_controls]
            depthCounts_control_all = [x[5] for x in vardepth_controls]
        
            maxCount_var_control = max(varCounts_control_all)
            maxRate_var_control = round( max([float(v) / d if d != 0 else 0 for v, d in zip(varCounts_control_all, depthCounts_control_all)]), 3)
            
        # add the score and write the vcf record
        if debug_mode == False:    
            print >> hOUT, '\t'.join(F + [str(EB_score), str(maxCount_var_control), str(maxRate_var_control)])
        else:
            print >> hOUT, '\t'.join(F + [str(EB_score), str(maxCount_var_control), str(maxRate_var_control),
                                     ','.join(['{}/{}'.format(x,y) for x, y in zip(varCounts_control_all, depthCounts_control_all)])
                                     ])

    hIN.close()
    hOUT.close()
    

def main(args):

    # should add validity check for arguments
    targetMutationFile = args.targetMutationFile
    targetBamPath = args.targetBamPath
    controlBamPathList = args.controlBamPathList
    outputPath = args.outputPath

    mapping_qual_thres = args.q
    base_qual_thres = args.Q
    filter_flags = args.ff
    thread_num = args.t
    is_anno = True if args.f == 'anno' else False
    epsilon = args.epsilon
    debug_mode = args.debug

    # file existence check
    if not os.path.exists(targetMutationFile):
        print >> sys.stderr, "No target mutation file: " + targetMutationFile
        sys.exit(1)

    if not os.path.exists(targetBamPath):
        print >> sys.stderr, "No target bam file: " + targetBamPath
        sys.exit(1)

    if not os.path.exists(targetBamPath + ".bai") and not os.path.exists(re.sub(r'bam$', "bai", targetBamPath)):
        print >> sys.stderr, "No index for target bam file: " + targetBamPath
        sys.exit(1)


    if not os.path.exists(controlBamPathList):
        print >> sys.stderr, "No control list file: " + controlBamPathList 
        sys.exit(1)

    with open(controlBamPathList) as hIN:
        for file in hIN:
            file = file.rstrip()
            if not os.path.exists(file):
                print >> sys.stderr, "No control bam file: " + file 
                sys.exit(1)

            if not os.path.exists(file + ".bai") and not os.path.exists(re.sub(r'bam$', "bai", file)):
                print >> sys.stderr, "No index control bam file: " + file 
                sys.exit(1)

    if is_anno == True:
        EBFilter_worker_anno(targetMutationFile, targetBamPath, controlBamPathList, outputPath, mapping_qual_thres, base_qual_thres, filter_flags, thread_num, epsilon, debug_mode)
    else: 
        print >> sys.stderr, "This version of EBfilter does not support vcf file."
        sys.exit(1)