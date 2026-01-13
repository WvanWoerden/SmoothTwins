#!/usr/bin/env python3

import time
import sys
import numpy as np
from mpmath import mp
import math
import random

# Set mpmath precision
mp.prec = 500

# Add g6k to path
sys.path.append('./g6k')
from fpylll import FPLLL, GSO, IntegerMatrix, LLL
from g6k import Siever, SieverParams
from g6k.algorithms.workout import workout
from g6k.utils.util import gaussian_heuristic
from g6k.utils.stats import dummy_tracer, SieveTreeTracer

def get_primes(B):
    primes = [2]
    sieve = [False] * 2 + [True] * (B - 1)
    for i in range(4, B + 1, 2):
        sieve[i] = False
    for p in range(3, B + 1, 2):
        if sieve[p]:
            primes.append(p)
            for i in range(p * p, B + 1, p):
                sieve[i] = False
    return primes

def keep_positive(x):
    return max(x, 0)

def val2(r):
    return (r & -r).bit_length() - 1

kp_vec = np.vectorize(keep_positive)

def get_pseudoinverse_np(matrix_list):
    A = mp.matrix(matrix_list)
    At = A.T
    AAt_inv = (A * At)**-1
    pinv = At * AAt_inv
    return np.array(pinv.tolist(), dtype=float)

def formatted_spaces(n,k):
    return ''.join([" " for _ in range(n-k)])

def run_instance(factor_base, log2alpha, l=0, e=1, eta=1, threads=4):
    """
    Run a single instance of the lattice sieve to find close smooth integers.

    :param factor_base: List of prime (powers) in the factor basis.
    :param log2alpha: The log2 of the alpha parameter to try.
    :param l: Number of dimensions for free used (lifting dimensions).
    :param e: Exponent of log(p_i) on the diagonal.
    :param eta: Extra downscaling factor for prime 2.
    :param threads: Number of CPU threads used for sieving.
    :return: A list of found solutions r stuch that (r,r+1) is a smooth twin.
    """

    format_total = "--------------------------------------------------------------"
    start_time = time.time()
    primes_all = factor_base
    n = len(primes_all)

    scale = mp.mpf(2)**20
    logpp_all = [mp.log(p) for p in primes_all]
    logalpha = log2alpha * math.log(2.)
    alpha = mp.exp(logalpha)
    print(
        "# primes in factor base  = ", n,
        "\n# lifting dimensions" + formatted_spaces(5,0) + "= ", l, 
        "\nsieving dimension" + formatted_spaces(8,0) + "= ", n-l,
        "\nTrying log{}(alpha)".format('\u2082') + formatted_spaces(7,0) + "= ", float(log2alpha)
    )

    print("Constructing basis matrix")
    C_start_list = [[0] * (n + 1) for _ in range(n)]
    for i in range(n):
        downscaling = eta if i==0 else 1
        C_start_list[i][i] = int(mp.nint(scale*logpp_all[i]**e / downscaling))
        C_start_list[i][n] = int(mp.nint(alpha * scale * logpp_all[i]))

    C_g6k = IntegerMatrix(n, n + 1)
    for i in range(n):
        for j in range(n + 1):
            C_g6k[i, j] = C_start_list[i][j]
    C_g6k = LLL.reduction(C_g6k)

    FPLLL.set_precision(500)
    gso = GSO.Mat(C_g6k, float_type="mpfr",
                 U=IntegerMatrix.identity(C_g6k.nrows, int_type=C_g6k.int_type),
                 UinvT=IntegerMatrix.identity(C_g6k.nrows, int_type=C_g6k.int_type))
    gso.update_gso()

    params = SieverParams()
    params = params.new(threads=threads, reserved_n=n, otf_lift=False)
    g6k = Siever(gso, params)
    tracer = SieveTreeTracer(g6k, root_label=("full-sieve", n), start_clocks=True)

    print("Start pre-workout on lattice of dimension ", n)
    workout(
        g6k,
        tracer,
        0,
        n,
        dim4free_min=l+10,
        dim4free_dec=15,
        verbose=True,
    )

    print("Start final SVP call")
    g6k.shrink_db(0)
    g6k.lll(0, n)
    g6k.initialize_local(0, max(n-40, 0), n)
    g6k(alg="gauss", tracer=tracer)
    while g6k.l > l:
        g6k.extend_left(1)
        print("\r %3d: ↑%3d      " % (n-l, g6k.r-g6k.l), end=' ')
        g6k()
    print()
    if l > 0:
        print("Lifting")
        while(g6k.l > 0):
            g6k.extend_left(1)
            print("\r %3d: ↑%3d      " % (n, g6k.r-g6k.l), end=' ')
        print()
    
    middle_time = time.time()

    print("Process", g6k.db_size(), "vectors")
    db = np.array(list(g6k.itervalues()))
    basis_fpy = g6k.M.B
    basis = np.array([[int(basis_fpy[i, j]) for j in range(basis_fpy.ncols)] for i in range(basis_fpy.nrows)])
    T = np.round(np.matmul(basis, get_pseudoinverse_np(C_start_list)))
    X = np.round(np.matmul(db, T))
    X = np.array(X, dtype="int")
    X_pos = kp_vec(X)
    logs = np.array([float(l) for l in logpp_all], dtype="double")
    logs_r = np.dot(X_pos, logs)
    logs_c = np.log(np.abs(np.dot(db, basis[:, n]))) - np.log(float(scale))
    diffs = logs_c + logs_r - float(logalpha)
    locs = np.where(diffs < 0.1)[0]
    plural = "" if int(len(locs)) == 1 else "s"
    print("Found", len(locs), "solution" + plural)

    sols = []
    if int(len(locs)):
        gh = gaussian_heuristic(gso.r())

        # Formatted strings
        maxlocs_str = len(str(max(locs)))
        alpha_str = len(str(int(mp.ceil(alpha)))) + 6
        five_spaces = formatted_spaces(5,0)
        total = 2*alpha_str + maxlocs_str + 58
        format_total = ''.join(["-" for _ in range(total)])

        print(format_total)
        print(
            "  index",  formatted_spaces(maxlocs_str,1),
            "r", formatted_spaces(alpha_str,1),
            "s", formatted_spaces(alpha_str,1),
            "s - r   ",
            "B", five_spaces,
            "2^f    ",
            "log{}(r)  ".format('\u2082'),
            "nrm/gh",
        )
        print(format_total)
        for s in locs:
            x = X[s]
            r1 = 1
            r2 = 1
            for i in range(n):
                if x[i] > 0:
                    r1 *= int(primes_all[i])**int(x[i])
                if x[i] < 0:
                    r2 *= int(primes_all[i])**int(-x[i])
            # print(s, min(r1,r2), max(r1,r2), abs(r1 - r2), "2^"+str(val2(r1*r2)), float(mp.log(r1, 2)))
            B = max([primes_all[i] for i in range(n) if x[i] and i])
            pow_two = val2(r1*r2)
            sqnorm = sum(C_start_list[i][n] * int(x[i]) for i in range(n))**2 + sum([(int(x[i])*C_start_list[i][i])**2 for i in range(n)])
            print(
                " ",  s,  formatted_spaces(maxlocs_str+4,len(str(s))), 
                min(r1,r2),  formatted_spaces(alpha_str,len(str(min(r1,r2)))), 
                max(r1,r2),  formatted_spaces(alpha_str,len(str(max(r1,r2)))), 
                abs(r1 - r2),  formatted_spaces(7,len(str(abs(r1 - r2)))),
                B,  formatted_spaces(6,len(str(B))), 
                "2^"+str(pow_two),  formatted_spaces(4,len(str(pow_two))), 
                "%.2f" % float(mp.log(r1, 2)), formatted_spaces(8,len("%.2f" % float(mp.log(r1, 2)))),
                "%.3f" % float(mp.sqrt(sqnorm / gh))
            )
            if(abs(r1-r2) == 1):
                sols.append(min(r1,r2))
    
    stop_time = time.time()
    sieving_time = middle_time - start_time
    pp_time = stop_time - middle_time
    completed_time = stop_time - start_time
    sieving_time_str = len(str(sieving_time))
    pp_time_str = len(str(pp_time))
    completed_time_str = len(str(completed_time))
    max_time_str = max(sieving_time_str,pp_time_str,completed_time_str)+1
    print(format_total)
    print(
        "  SIEVING TIME:         ",
        sieving_time, formatted_spaces(max_time_str,sieving_time_str),
        "seconds\n  POST-PROCESSING TIME: ",
        pp_time, formatted_spaces(max_time_str,pp_time_str),
        "seconds\n  TOTAL TIME:           ",
        completed_time, formatted_spaces(max_time_str,completed_time_str),
        "seconds"
    )
    print(format_total)
    return sols

if __name__ == '__main__':
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("B", type=int, default=400,
                        help="Smoothness bound for the lattice sieve -- this is default to 400 unless changed")
    parser.add_argument("-a", "--log2a", type=float, default=128.,
                        help="list of log{}(alpha) to try -- this is default to 128 unless changed".format('\u2082'))
    parser.add_argument("-k", "--remove", type=int, default=0,
                        help="number of primes to remove from P_B = { p < B } -- this is default to 0 unless changed")
    parser.add_argument("-Q", "--leaveout", type=int, nargs="+", default=[],
                        help="explicit primes to remove from P_B = { p < B } -- don't use together with k")
    parser.add_argument("-eta", "--downscaling", type=int, default=1,
                        help="extra downscaling factors for prime 2 -- this is default to 1 unless changed")
    parser.add_argument("-f", "--firstexp", type=int, default=1,
                        help="exponents of first primes in factor basis -- this is default to 1 unless changed")
    parser.add_argument("-l", "--liftdims", type=int, default=0,
                        help="Number of dimensions for free used")
    parser.add_argument("-e", "--diagexp", type=float, default=1.0,
                        help="Exponent of log(p_i) on diagonal")
    parser.add_argument("-r", "--repeat", type=int, default=1,
                        help="Number of repetitions of run_instance -- this is default to 1 unless changed")
    parser.add_argument("-t", "--threads", type=int, default=4,
                        help="Number of cpu threads used for sieving -- this is default to 4 unless changed")
    args = parser.parse_args()

    B = args.B              # smoothness bound
    log2alpha = args.log2a  # log₂(alpha)
    l = args.liftdims       # lifting dimensions
    k = args.remove         # guessing dimensions
    Q = args.leaveout       # primes to leave out
    eta = args.downscaling  # pow2 diagonal scaling
    f = args.firstexp       # 2^f in factor base
    e = args.diagexp        # w_i = log(p_i)^e
    repeat = args.repeat
    if k == 0 and len(Q) == 0:
        repeat = 1
    threads = args.threads
    all_primes = get_primes(B)

    for _ in range(repeat):
        # guessing
        leaving_out = []
        if k > 0:
            if len(Q) > 0: raise RuntimeError('the -k and -Q flags cannot both be set - remove one of these')
            keep_first = min(20, len(all_primes)-k-5) # keep more likely small primes
            factor_base = all_primes[:keep_first] + random.sample(all_primes[keep_first:], len(all_primes)-k-keep_first)
            leaving_out = [p for p in all_primes if p not in factor_base]
        elif len(Q) > 0:
            if k > 0: raise RuntimeError('the -k and -Q flags cannot both be set - remove one of these')
            factor_base = [p for p in all_primes if p not in Q]
            leaving_out = [p for p in all_primes if p not in factor_base]
        else:
            factor_base = all_primes
        factor_base.sort()
        factor_base[0] = 2**f
        
        print("Factor base:", factor_base)
        print("Leaving out:", leaving_out)
        run_instance(factor_base, log2alpha, l, e, eta, threads)
