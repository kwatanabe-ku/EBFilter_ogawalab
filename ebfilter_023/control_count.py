#! /usr/bin/env python

# verbose=True for control samples,
# in which indel is counted even when the length of indel is not exactly matched.
def varcount(chr, pos, ref, alt, h_bamfile, mapping_qual_thres, base_qual_thres, filter_flags, verbose):
#pos: 1-indexed = genomon output format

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
            
    #deletion
    if alt == '-':
        pos_0ind = pos - 2
    else:
        pos_0ind = pos - 1
    
    #flag_filter cannot remove SUPPLEMENTARY
    pileups = [x.pileups for x in h_bamfile.pileup(
                                    chr, pos_0ind, pos_0ind+1,
                                    truncate=True,
                                    ignore_overlaps=False,
                                    max_depth=100000,
                                    flag_filter=exclude_flags,
                                    flag_require=2,
                                    min_base_quality=base_qual_thres,
                                    min_mapping_quality=mapping_qual_thres)]
                                    
    if len(pileups) == 0:
        return (0,0,0,0,0,0)
    else:
        pileups = pileups[0]
    
    # Reads with deletion over the base are excluded, because x.query_position is None in deletion.
    
    #SNV
    if ref != '-' and alt != '-':
        queries = [{'base':x.alignment.query_sequence[x.query_position],
                    'strand': '+' if not x.alignment.is_reverse else '-',
                    'qname':x.alignment.qname}
                    for x in pileups
                    if x.query_position is not None and 
                       (x.alignment.flag & 2) > 0 and 
                       (x.alignment.flag & exclude_flags) == 0 and 
                       x.alignment.query_qualities[x.query_position] >= base_qual_thres]
                       
        varread_p = sum([ (x['strand']=='+') and (x['base'] == alt) for x in queries])
        varread_n = sum([ (x['strand']=='-') and (x['base'] == alt) for x in queries])
        varread_all =len(set([ x['qname'] for x in queries if x['base'] == alt])) 
                
    #indel
    else:
                    
        #insertion
        if ref == '-':
            queries = [{'indel':x.indel,
                        'strand': '+' if not x.alignment.is_reverse else '-',
                        'qname':x.alignment.qname,
                        'seq':x.alignment.query_sequence,
                        'query_pos':x.query_position,
                        'is_same': False}
                        for x in pileups
                        if x.query_position is not None and
                           (x.alignment.flag & 2) > 0 and
                           (x.alignment.flag & exclude_flags) == 0]# and 
                            #x.alignment.query_qualities[x.query_position] >= base_qual_thres]
                            
                            #quality is incorporated for compatibility
                        
                        
            if verbose:
                varread_p = sum([ (x['strand']=='+') and (x['indel'] > 0) for x in queries])
                varread_n = sum([ (x['strand']=='-') and (x['indel'] > 0) for x in queries])
                varread_all =len(set([ x['qname'] for x in queries if x['indel'] > 0])) 
            else:
                for k, query in enumerate(queries):
                    if query['indel'] == len(alt):
                        ins_bases = query['seq'][ query['query_pos']+1 : query['query_pos']+query['indel']+1]
                        if ins_bases == alt:
                            queries[k]['is_same'] = True
            
                varread_p = sum([ (x['strand']=='+') and x['is_same'] for x in queries])
                varread_n = sum([ (x['strand']=='-') and x['is_same'] for x in queries])
                varread_all =len(set([ x['qname'] for x in queries if x['is_same']])) 
        
        #deletion
        else:
            queries = [{'indel':x.indel,
                        'strand': '+' if not x.alignment.is_reverse else '-',
                        'qname':x.alignment.qname}
                        for x in pileups
                        if x.query_position is not None and
                           (x.alignment.flag & 2) > 0 and
                           (x.alignment.flag & exclude_flags) == 0 ]#and 
                            #x.alignment.query_qualities[x.query_position] >= base_qual_thres]
                            
                            #quality is incorporated for compatibility
                        
            if verbose:
                varread_p = sum([ (x['strand']=='+') and (x['indel'] < 0) for x in queries])
                varread_n = sum([ (x['strand']=='-') and (x['indel'] < 0) for x in queries])
                varread_all =len(set([ x['qname'] for x in queries if x['indel'] < 0])) 
            else:
                varread_p = sum([ (x['strand']=='+') and (x['indel'] == -len(ref)) for x in queries])
                varread_n = sum([ (x['strand']=='-') and (x['indel'] == -len(ref)) for x in queries])
                varread_all =len(set([ x['qname'] for x in queries if x['indel'] == -len(ref)])) 
                
    depth_p = sum([ x['strand']=='+' for x in queries])
    depth_n = sum([ x['strand']=='-' for x in queries])
    
    depth_all = len(set([ x['qname'] for x in queries ]))
    
    # this is compatible with old, but wrong!
    # depth_all = len(set([ x['qname'] for x in queries ] + 
                        # [ x.alignment.qname for x in pileups
                        # if x.is_del and 
                       # (x.alignment.flag & 2) > 0 and 
                       # (x.alignment.flag & exclude_flags) == 0]))
        
    return (varread_p, depth_p, varread_n, depth_n, varread_all, depth_all)