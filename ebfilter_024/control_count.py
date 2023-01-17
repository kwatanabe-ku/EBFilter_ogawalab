#! /usr/bin/env python

import re, sys

ReIndel = re.compile('([\+\-])([0-9]+)([ACGTNacgtn]+)')
ReStart = re.compile('\^.')
ReEnd = re.compile('\$')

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
    
    

# verbose=True for control samples,
# in which indel is counted even when the length of indel is not exactly matched.
def varCount_samtools(ref, alt, 
                      depth, baseBar, qual_list, qnames,
                      base_qual_thres, verbose):
        
    var = ""
    if ref != "-" and alt != "-":
        var = alt
    else:
        if ref == "-":
            var = "+" + alt
        elif alt == "-":
            var = "-" + ref
            
    if depth == 0: return [0,0,0,0,0,0]

    results = [0,0,0,0,0,0]
    
    baseBar = ReStart.sub( '', baseBar )
    baseBar = baseBar.replace('$','')
    
    isindel = (ref == '-') | (alt == '-')
    
    qname_list = qnames.split(',')
    qnames_alt = [[] for x in range(4)]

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

        if isindel and var[0] == indeltype:
            if indeltype == '+' and \
             ( verbose or var[1:] == varChar.upper() ):
                if varChar.isupper():
                    qnames_alt[0].append(baseqname)
                else:
                    qnames_alt[2].append(baseqname)
            if indeltype == '-' and \
             ( verbose or len(var[1:]) == len(varChar) ):
                if varChar.isupper():
                    qnames_alt[0].append(baseqname)
                else:
                    qnames_alt[2].append(baseqname)
            
        baseBar = baseBar[ 0:site - deleted ] + baseBar[ site + int(num) + len( num ) + 1 - deleted: ]
        deleted += 1 + len( num ) + int( num )
        
    # error check
    if len(baseBar) != len(qual_list) or len( baseBar ) != len(qname_list):
        print >> sys.stderr, baseBar + '\n' + qual_list
        print >> sys.stderr, "lengths of bases and qualities are different!"
        sys.exit(1)
        
    #
    # Count mismatch
    #

    isplus  = [x.isupper() for x in baseBar]
    isminus = [x.islower() for x in baseBar]
    isnotdel = [(x != '#') & (x != '*') for x in baseBar]
    # exclude # and *
    
    isqual  = [33 + base_qual_thres <= ord(q) for q in qual_list]
    
    if isindel:
        depth_p = sum( isplus  )
        depth_m = sum( isminus )
        depth_all = len(set([qname for qname, q in zip(qname_list, isnotdel) if q]))
        results[0] = len(qnames_alt[0])
        results[2] = len(qnames_alt[2])
        results[4] = len(set(qnames_alt[0] + qnames_alt[2]))
    else:
        depth_p   = sum([x & y for x, y in zip(isqual,  isplus )])
        depth_m   = sum([x & y for x, y in zip(isqual,  isminus)])
        depth_all = len(set([qname for qname, q1, q2 in zip(qname_list, isqual, isnotdel) if q1 and q2]))
        results[0] = sum([q & (base == var)         for base, q in zip(baseBar, isqual)])
        results[2] = sum([q & (base == var.lower()) for base, q in zip(baseBar, isqual)])
        results[4] = len(set([qname for base, q, qname in zip(baseBar, isqual, qname_list) if q and (base.upper() == var)]))
        
    results[1] = depth_p
    results[3] = depth_m
    results[5] = depth_all
    
    return results