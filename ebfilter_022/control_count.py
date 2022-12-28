#! /usr/bin/env python

import re, sys

ReIndel = re.compile('([\+\-])([0-9]+)([ACGTNacgtn]+)')
ReStart = re.compile('\^.')
ReEnd = re.compile('\$')


# verbose=True for control samples,
# in which indel is counted even when the length of indel is not exactly matched.
def varCountCheck(var, depth, baseBar, qual_list, qnames, base_qual_thres, verbose):
            
    if depth == '0': return [0,0,0,0,0,0]

    results = [0,0,0,0,0,0]
    
    baseBar = ReStart.sub( '', baseBar )
    baseBar = baseBar.replace('$','')
    
    isindel = var[0] in ('+', '-')
    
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
    # exclude # and *
    
    isqual  = [33 + base_qual_thres <= ord(q) for q in qual_list]
    
    if isindel:
        depth_p = sum( isplus  )
        depth_m = sum( isminus )
        depth_all = len(set(qname_list))
        results[0] = len(qnames_alt[0])
        results[2] = len(qnames_alt[2])
        results[4] = len(set(qnames_alt[0] + qnames_alt[2]))
    else:
        depth_p   = sum([x & y for x, y in zip(isqual,  isplus )])
        depth_m   = sum([x & y for x, y in zip(isqual,  isminus)])
        depth_all = len(set([qname for qname, q in zip(qname_list, isqual) if q]))
        results[0] = sum([q & (base == var)         for base, q in zip(baseBar, isqual)])
        results[2] = sum([q & (base == var.lower()) for base, q in zip(baseBar, isqual)])
        results[4] = len(set([qname for base, q, qname in zip(baseBar, isqual, qname_list) if q and (base.upper() == var)]))
        
    results[1] = depth_p
    results[3] = depth_m
    results[5] = depth_all
    
    return results