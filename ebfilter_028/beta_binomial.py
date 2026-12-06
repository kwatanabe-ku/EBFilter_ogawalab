#! /usr/bin/env python3

import math
from functools import reduce
from operator import add

import numpy as np
import scipy.optimize
from scipy.special import betaln, digamma


PARAMETER_BOUNDS = ((0.1, 10000000), (1.0, 10000000))
LOG_BOUNDS = tuple(tuple(math.log(bound) for bound in pair)
                   for pair in PARAMETER_BOUNDS)
INITIAL_VALUES = ((20.0, 20.0), (0.1, 1000.0))

def beta_binomial_density(params, n, k):

    alpha = params[0]
    beta = params[1]

    tempD = math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)
    tempD = tempD - math.lgamma(n + alpha + beta) + math.lgamma(k + alpha) + math.lgamma(n - k + beta)
    tempD = tempD + math.lgamma(alpha + beta) - math.lgamma(alpha) - math.lgamma(beta) 

    return math.exp(tempD)

def beta_binom_pvalue(params, n, k):
    """P(X >= k) for X ~ BetaBinomial(n, alpha, beta): the densities of k..n summed in order.

    0.2.8.4: P(X >= 0) is 1. For k > 0 the terms are those of beta_binomial_density with the same lgamma
    values, the same order of the additions and subtractions, math.exp and a left-to-right sum; the
    lgamma terms that do not depend on the count are computed once.
    """
    if k <= 0:
        return 1.0

    alpha = params[0]
    beta = params[1]
    ks = range(k, n + 1)
    rest = range(n - k + 1, 0, -1)          # n - kk for kk in ks

    temp = math.lgamma(n + 1) - np.fromiter(map(math.lgamma, range(k + 1, n + 2)), float, len(ks))
    temp = temp - np.fromiter(map(math.lgamma, rest), float, len(ks))
    temp = temp - math.lgamma(n + alpha + beta)
    temp = temp + np.fromiter(map(math.lgamma, (kk + alpha for kk in ks)), float, len(ks))
    temp = temp + np.fromiter(map(math.lgamma, (r - 1 + beta for r in rest)), float, len(ks))
    temp = temp + math.lgamma(alpha + beta)
    temp = temp - math.lgamma(alpha)
    temp = temp - math.lgamma(beta)

    return reduce(add, map(math.exp, temp.tolist()), 0.0)


def beta_binomial_loglikelihood(params, Ns, Ks):

    """Calculating log-likelihood of beta-binomial distribution

    Args:
        params (List[float]): the parameter of beta distribution ([alpha, beta])
    
        Ks (list([int])): the counts for success
        
        Ns (list([int])): the counts of trials

    """

    alpha = params[0]    
    beta = params[1]

    ML = 0
    
    ML = ML + sum([math.lgamma(n + 1)       for n   in Ns           ])
    ML = ML - sum([math.lgamma(k + 1)       for k   in Ks           ])
    ML = ML - sum([math.lgamma(n - k + 1)   for n,k in zip(Ns,Ks)   ])
    
    ML = ML - sum([math.lgamma(n + alpha + beta)    for n   in Ns           ])
    ML = ML + sum([math.lgamma(k + alpha)           for k   in Ks           ])
    ML = ML + sum([math.lgamma(n - k + beta)        for n,k in zip(Ns,Ks)   ])
    
    ML = ML + len(Ns) * (math.lgamma(alpha + beta) - math.lgamma(alpha) - math.lgamma(beta))


    # Here, we set the penalty term of alpha and beta (0.5 is slightly arbitray...)
    ML = ML - 0.5 * math.log(alpha + beta)
    return -ML

 

def fit_beta_binomial(As, Bs, epsilon):

    """Obtaining maximum likelihood estimator of beta-binomial distribution

    Args:
        As (numpy.array([int])): the counts for success
        
        Bs (numpy.array([int])): the counts of trials

    """

    if not any(As):
        # No control covers this strand: the penalised negative log-likelihood is 0.5 * log(alpha + beta), smallest
        # at the lower bounds (0.2.8.4: returned directly; the finite-difference fit of 0.2.8.3 stopped there).
        return np.array([PARAMETER_BOUNDS[0][0], PARAMETER_BOUNDS[1][0]])

    depths = np.asarray(As)
    alt_counts = np.asarray(Bs)
    has_coverage = depths > 0
    depths = depths[has_coverage]
    alt_counts = alt_counts[has_coverage]
    ref_counts = depths - alt_counts
    # Keep the binomial term in the value used by L-BFGS-B's relative stopping test.
    log_choose = math.fsum(
        math.fsum((math.lgamma(n + 1), -math.lgamma(k + 1), -math.lgamma(r + 1)))
        for n, k, r in zip(depths, alt_counts, ref_counts))

    def objective(log_params):
        alpha, beta = params = np.exp(log_params)
        total = alpha + beta
        nll = (np.sum(betaln(alpha, beta) - betaln(alpha + alt_counts, beta + ref_counts))
               - log_choose + 0.5 * math.log(total))
        shared = digamma(total + depths) - digamma(total)
        gradient = np.array([
            np.sum(shared - (digamma(alpha + alt_counts) - digamma(alpha))),
            np.sum(shared - (digamma(beta + ref_counts) - digamma(beta))),
        ]) + 0.5 / total
        return nll, params * gradient

    if not any(alt_counts):
        # At fixed beta the objective increases with alpha when every count is zero.
        def beta_objective(log_beta):
            nll, gradient = objective((LOG_BOUNDS[0][0], log_beta[0]))
            return nll, gradient[1:]

        log_beta, _, _ = scipy.optimize.fmin_l_bfgs_b(
            beta_objective, [math.log(INITIAL_VALUES[0][1])], bounds=LOG_BOUNDS[1:])
        beta = np.clip(np.exp(log_beta[0]), *PARAMETER_BOUNDS[1])
        return np.array([PARAMETER_BOUNDS[0][0], beta])

    # Use SciPy's existing stopping defaults with the analytic log-space gradient.
    results = [scipy.optimize.fmin_l_bfgs_b(objective, np.log(start), bounds=LOG_BOUNDS)
               for start in INITIAL_VALUES]
    best = min(results, key=lambda result: result[1])
    lower, upper = zip(*PARAMETER_BOUNDS)
    return np.clip(np.exp(best[0]), lower, upper)
