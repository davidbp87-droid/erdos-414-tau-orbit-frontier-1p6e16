#!/usr/bin/env python3
"""Max tau(n) for n < LIMIT, by exponent-pattern enumeration.
For fixed multiset of exponents, prod p_i^{e_i} is minimised by assigning
larger exponents to smaller primes (exchange argument), so an extremal n
has nonincreasing exponents over increasing primes. Enumerate those."""
import sys
LIMIT = int(sys.argv[1]) if len(sys.argv) > 1 else 10**17
primes = []
def sieve(n=200):
    comp = [False]*(n+1)
    for i in range(2, n+1):
        if not comp[i]:
            primes.append(i)
            for j in range(i*i, n+1, i): comp[j] = True
sieve()
best = (0, None, None)
def rec(idx, max_e, value, tau, exps):
    global best
    if tau > best[0]:
        best = (tau, value, tuple(exps))
    if idx >= len(primes): return
    p = primes[idx]
    v, t = value, tau
    for e in range(1, max_e+1):
        v *= p
        if v >= LIMIT: break
        rec(idx+1, e, v, tau*(e+1), exps+[e])
rec(0, 60, 1, 1, [])
print(f"LIMIT={LIMIT} max_tau={best[0]} at n={best[1]} exponents={best[2]}")
