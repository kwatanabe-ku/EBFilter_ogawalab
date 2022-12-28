#! /usr/bin/env python

import process_anno
import get_eb_score
import sys, os, subprocess, re, multiprocessing 

region_exp = re.compile('^([^ \t\n\r\f\v,]+):(\d+)\-(\d+)')

def EBFilter_worker_anno(targetMutationFile, targetBamPath, controlBamPathList, outputPath, mapping_qual_thres, base_qual_thres, filter_flags, is_loption, region, debug_mode):

    controlFileNum = sum(1 for line in open(controlBamPathList, 'r'))

    ##########
    # generate pileup files
    process_anno.anno2pileup(targetMutationFile, outputPath + '.pileup', targetBamPath, controlBamPathList, mapping_qual_thres, base_qual_thres, filter_flags, is_loption, region)
    ##########

    # load pileup files
    pos2pileup_target = {}
    pos2pileup_control = {}

    # target
    with open(outputPath + '.pileup_target') as f:
        for line in f:
            F = line.rstrip('\n').split('\t')
            pos2pileup_target[F[0] + '\t' + F[1]] = '\t'.join(F[3:])

    # control
    for k in range(controlFileNum):
        with open(outputPath + '.pileup_' + str(k), 'r') as f:
            for line in f:
                F = line.rstrip('\n').split('\t')
                key = F[0] + '\t' + F[1]
                if key in pos2pileup_control:
                    pos2pileup_control[key] += '\t' + '\t'.join(F[3:])
                else:
                    pos2pileup_control[key] = '\t'.join(F[3:])
            
    for key, value in pos2pileup_control.items():
        n_savedrefs = len(value.split('\t')) / 4
        if n_savedrefs < controlFileNum:
            pos2pileup_control[key] += '\t0\t*\t*\t ' * (controlFileNum - n_savedrefs)
            
    ##########

    ##########
    # get restricted region if not None
    if is_loption == True and region != "":
        region_match = region_exp.match(region)
        reg_chr = region_match.group(1)
        reg_start = int(region_match.group(2))
        reg_end = int(region_match.group(3))
    ##########

    hIN = open(targetMutationFile, 'r')
    hOUT = open(outputPath, 'w')
    
    for k, line in enumerate(hIN):

        F = line.rstrip('\n').split('\t')
        chr, pos, pos2, ref, alt = F[0], F[1], F[2], F[3], F[4]
        if alt == "-": pos = str(int(pos) - 1)

        if is_loption == True and region != "":
            if reg_chr != chr: continue
            if int(pos) < reg_start or int(pos) > reg_end: continue

        key = chr + '\t' + pos
        F_target  = pos2pileup_target[key].split('\t')  if key in pos2pileup_target  else []
        F_control = pos2pileup_control[key].split('\t') if key in pos2pileup_control else [] 

        var = ""
        if ref != "-" and alt != "-":
            var = alt
        else:
            if ref == "-":
                var = "+" + alt
            elif alt == "-":
                var = "-" + ref

        EB_score = "." # if the variant is complex, we ignore that
        maxCount_var_control = "---"
        maxRate_var_control = "---"
        if not var == "" and\
           len(F_control) > 0 and\
           max([int(x) for x in F_control[::4]]) > 0:
            EB_score, varCounts_control_all, depthCounts_control_all = \
                                get_eb_score.get_eb_score(var, F_target, F_control, base_qual_thres, controlFileNum)
                                
            maxCount_var_control = max(varCounts_control_all)
            maxRate_var_control = round( max([float(v) / d if d != 0 else 0 for v, d in zip(varCounts_control_all, depthCounts_control_all)]), 3)
            
        # add the score and write the vcf record
        print >> hOUT, '\t'.join(F + [str(EB_score), str(maxCount_var_control), str(maxRate_var_control)])

    hIN.close()
    hOUT.close()

    # delete intermediate files
    if debug_mode == False:    
        os.remove(outputPath + '.pileup_target')
        
        for k in range(controlFileNum):
            os.remove(outputPath + '.pileup_' + str(k))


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
    is_loption = args.loption
    region = args.region
    debug_mode = args.debug

    # region format check
    if region != "":
        region_match = region_exp.match(region)
        if region_match is None:
            print >> sys.stderr, "Wrong format for --region ({chr}:{start}-{end}): " + region
            sys.exit(1)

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

    if thread_num == 1:
        # non multi-threading mode
        if is_anno == True:
            EBFilter_worker_anno(targetMutationFile, targetBamPath, controlBamPathList, outputPath, mapping_qual_thres, base_qual_thres, filter_flags, is_loption, region, debug_mode)
        else: 
            print >> sys.stderr, "This version of EBfilter does not support vcf file."
            sys.exit(1)
    else:
        # multi-threading mode
        ##########

        if is_anno == True:
            # partition anno files
            process_anno.partition_anno(targetMutationFile, outputPath + ".tmp.input.anno.", thread_num)

            jobs = []
            for i in range(thread_num):
                process = multiprocessing.Process(target = EBFilter_worker_anno, args = \
                    (outputPath + ".tmp.input.anno." + str(i), targetBamPath, controlBamPathList, outputPath + "." + str(i), mapping_qual_thres, base_qual_thres, filter_flags, is_loption, region, debug_mode))
                jobs.append(process)
                process.start()
        
            # wait all the jobs to be done
            for i in range(thread_num):
                jobs[i].join()
        
            # merge the individual results
            process_anno.merge_anno(outputPath + ".", outputPath, thread_num)
        
            # delete intermediate files
            if debug_mode == False:
                for i in range(thread_num):
                    subprocess.check_call(["rm", outputPath + ".tmp.input.anno." + str(i)])
                    subprocess.check_call(["rm", outputPath + "." + str(i)])

        else:
            print >> sys.stderr, "This version of EBfilter does not support vcf file."
            sys.exit(1)
