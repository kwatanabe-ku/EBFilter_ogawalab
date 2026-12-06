#! /usr/bin/env python3

import math
from decimal import Decimal, ROUND_HALF_UP

import scipy.stats

def fisher_combination(pvalues):

    if 0 in pvalues:
        return 0
    else:
        # Compute the upper tail directly when the CDF rounds to one.
        statistic = sum(-2 * math.log(p) for p in pvalues)
        return scipy.stats.chi2.sf(statistic, 2 * len(pvalues))


def py2_round(x, n):
    """round(x, n) of Python 2: half away from zero on the exact binary value, always a float.

    Python 3 rounds half to even and keeps an int argument an int. The sign of a zero result is kept,
    as in Python 2 (round(-0.0004, 3) is -0.0).
    """
    return float(Decimal(x).quantize(Decimal(1).scaleb(-n), rounding=ROUND_HALF_UP))
