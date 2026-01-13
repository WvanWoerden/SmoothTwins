def formatted_dashes(n,k):
    return ''.join(["-" for _ in range(n-k)])

def largest_B_smooth_twin(B,decimal_prec=10,gap_expo=1):
    """Finds a numerical approximation of the largest B-smooth twin
    Arguments: 
        B:            smoothness bound,
        decimal_prec: decimal precision of the approximation
        gap_expo:     logarithm base 10 of gap (default to 1)
    
    Returns:
        Logarithm base 2 of the largest B-smooth twin to 
        decimal_prec decimal places
    """
    RR = RealField(prec=ZZ(ceil(log(10,2)*decimal_prec))+32)
    logB = log(RR(B),2)
    if B < 250:
        start = 1
        gap = 1
    else:
        gap = 10**gap_expo
        start = max(0,floor(2*e*sqrt(B))) #*log(e,2)-25
    pow10 = [10**k for k in range(1,decimal_prec+1)]
    for logr in range(start,2*B,gap):
        if 2*log(dickman_rho(RR(logr)/logB),2) + logr < 0:
            logR = logr
            for logr in range(logR-gap+1,logR+1):
                if 2*log(dickman_rho(RR(logr)/logB),2) + logr < 0:
                    logR = logr
                    for k in range(len(pow10)):
                        pow10k = pow10[k]
                        logr1 = int(pow10k*logR)
                        for logr10 in range(logr1-9,logr1+1):
                            logR = RR(logr10)/pow10k
                            if 2*log(dickman_rho(logR/logB),2) + logR < 0:
                               break
                    return logR




if __name__ == '__main__':
    import argparse
    import time
    
    parser = argparse.ArgumentParser()
    parser.add_argument("B", type=int,
                        help="Smoothness bound")
    parser.add_argument("-d", "--dec_prec", type=int, default=10,
                        help="decimal precision of the approximation -- this is default to 10 unless changed")
    parser.add_argument("-b", "--bupp", type=int, default=0,
                        help="upper smoothness bound if its non-zero: will try all primes between B and this --bupp flag -- this is default to 0 unless changed")
    args = parser.parse_args()

    B = args.B # smoothness bound
    dec_prec = args.dec_prec # decimal precision
    Bupp = args.bupp # upper smoothness bound

    if Bupp:
        if B > Bupp: raise RuntimeError('B must be small than the --bupp flag if it is set')
        inputs = list(prime_range(B,Bupp))
    else:
        inputs = [B]

    plural = "" if len(inputs) == 1 else "s"
    print("Trying",len(inputs),"input"+plural)
    time.sleep(1)
    for s in inputs:
        print(formatted_dashes(30,(len(str(s))-1)//2)+"  B =", s, " "+formatted_dashes(30,len(str(s))//2))
        
        log_largest = largest_B_smooth_twin(s,decimal_prec=dec_prec)
        len_floor = len(str(floor(log_largest)))
        print("log{}(largest B-smooth twin) =".format('\u2082'), str(log_largest)[:1+len_floor+dec_prec])
    
