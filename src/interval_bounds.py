"""Section 3. Verify the fixed prime sets on all intervals in data/intervals.tsv."""
from array import array
from bisect import bisect_left
from decimal import Decimal
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
import math

from .local_volumes import ARITH, decimal_bound, outward, volume as local_volume

LOG_SCALE = 10**9
ALPHA_SCALE = 10**10
VOL_SCALE = 10**4
END = 29_048_849_665_248
SPECIAL = (17, 29, 31, 37, 41, 43, 47, 53)
WITNESSES = Path(__file__).resolve().parents[1] / 'data' / 'intervals.tsv'


def ceil_div(a, b):
    return -(-a // b)


@lru_cache(maxsize=2048)
def log_scaled(n):
    if n == 1:
        return 0, 0
    # Positive integer input. Multiplying by 10^9 shifts the exponent exactly.
    t = ARITH.multiply(ARITH.ln(Decimal(n)), Decimal(LOG_SCALE))
    return int(ARITH.next_minus(t)), int(ARITH.next_plus(t))+1


def primes_to(n):
    sieve = bytearray(b'\x01') * (n + 1)
    sieve[0:2] = b'\x00\x00'
    for p in range(2, math.isqrt(n) + 1):
        if sieve[p]:
            sieve[p*p:n+1:p] = b'\x00' * ((n-p*p)//p+1)
    return array('I', (p for p, flag in enumerate(sieve) if flag))


def medium_volumes(primes, selected):
    """Rounded-up volume bounds times VOL_SCALE for auxiliary primes below 200,000.

    The three prefix sums of prime logs and the small-prime log sum have
    directions chosen from their signs in f1. Conditions on primes are integer.
    """
    high = 0
    small = 0
    theta_hi = weighted_lo = harmonic_hi = small_logs_lo = 0
    for l in selected:
        if l >= 200_000:
            break
        if l <= 113:
            yield math.ceil(VOL_SCALE*local_volume(l, False)[0][1])
            continue
        n = 3*l
        while primes[high] <= n:
            q = primes[high]
            lo, hi = log_scaled(q)
            theta_hi += hi
            weighted_lo += q*lo
            harmonic_hi += ceil_div(hi,q-1)
            high += 1
        while (primes[small]-1)**2 < n:
            small_logs_lo += log_scaled(primes[small]-1)[0]
            small += 1
        f1_scaled = harmonic_hi + ceil_div((n+1)*theta_hi-weighted_lo,n)
        f1_scaled += small*log_scaled(n)[1]-small_logs_lo
        bracket_scaled = 3*f1_scaled + 10*log_scaled(l)[1] + 30*LOG_SCALE
        yield ceil_div(VOL_SCALE*(l*l+5*l)*bracket_scaled, 3*LOG_SCALE*(l*l+l-12))


def prime_prefixes():
    primes = primes_to(25_000_000)
    selected = array('I', (p for p in primes if p >= 11 and p != 13))
    medium = medium_volumes(primes, selected)
    # sums hold floors of alpha*ALPHA_SCALE. Adding one unit per summand
    # gives an upper bound. The second sum holds ceilings of volume*VOL_SCALE.
    alpha = array('q', [0])
    volume = array('q', [0])
    assert outward(200_000,'ln',False) > 12
    for l in selected:
        alpha.append(alpha[-1] + (20*l+28)*ALPHA_SCALE//(l*l+l-12))
        if l < 200_000:
            v = next(medium)
        else:
            # 3l/2 + 0.06*l/log(l) < 301*l/200 using log(200000)>12.
            v = ceil_div(VOL_SCALE*301*l,200)
        volume.append(volume[-1]+v)
    return selected, alpha, volume


def sums(alpha, volume, i, n, special):
    if i < 0:
        return (sum(alpha[j+1]-alpha[j] for j in special),
                sum(volume[j+1]-volume[j] for j in special))
    return alpha[i+n]-alpha[i], volume[i+n]-volume[i]


def interval_rows():
    """Read the four columns L, U, i, n in their published order."""
    with WITNESSES.open(encoding='ascii') as stream:
        for line in stream:
            L, U, i, n = map(int, line.split())
            yield L, U, i, n


def verify(include_epsilon=True):
    primes, alpha, volume = prime_prefixes()
    special = tuple(bisect_left(primes, p) for p in SPECIAL)
    assert tuple(primes[j] for j in special) == SPECIAL
    assert END > outward(31, 'exp', True)
    ln2_lo = outward(2, 'ln', False)
    ln16_hi = outward(16, 'ln', True)
    worst_K = (Q(0), 0, 0)
    worst_eps = None
    rows = eps_count = 0
    previous = 325

    for L, U, i, n in interval_rows():
        assert L == previous and L < U <= END, (L, U, previous)
        if i == -1:
            p0, p1 = SPECIAL[:2]
            assert n == len(special)
        else:
            assert i >= 0 and n >= 2 and i + n <= len(primes), (i, n)
            p0, p1 = primes[i], primes[i + 1]
        assert p0 * p1 * ln2_lo > U, (L, U, p0, p1)

        # Enclose a_1 on both sides; use its lower endpoint in denominators.
        alpha_sum, volume_sum = sums(alpha, volume, i, n, special)
        a1_lo = Q(alpha_sum, n * ALPHA_SCALE)
        a1_hi = Q(alpha_sum + n, n * ALPHA_SCALE)
        a2_hi = Q(3 * volume_sum, n * VOL_SCALE)
        A = (a1_hi + Q(6, n)) / (3 + a1_lo)
        B = 3 * a2_hi / (3 + a1_lo)
        f = outward(Q(U) / outward(U, 'ln', False), 'sqrt', True)
        g = outward(Q(L) * outward(L, 'ln', False), 'sqrt', False)
        K = A * f + (B + ln16_hi) / g
        assert K < Q(15, 2), (L, U, str(K))
        if K > worst_K[0]:
            worst_K = (K, L, U)

        if include_epsilon and U > 680:
            root_lo = outward(Q(L) / outward(L, 'ln', True), 'sqrt', False)
            x = max(Q(10), root_lo / K - 1)
            ratio = 220 * x * x * outward(x, 'ln', False) / U
            assert ratio > 1, (L, U, str(ratio))
            if worst_eps is None or ratio < worst_eps[0]:
                worst_eps = (ratio, L, U)
            eps_count += 1
        previous = U
        rows += 1

    assert previous == END
    cover = dict(domain=[325,END], intervals=rows, sieve_through=25_000_000,
                 worst_interval=list(worst_K[1:]), K_upper=decimal_bound(worst_K[0], 9, True))
    if not include_epsilon:
        return cover, None
    assert worst_eps is not None
    epsilon = dict(domain=[680,END], intervals=eps_count, worst_interval=list(worst_eps[1:]),
                   ratio_lower=decimal_bound(worst_eps[0], 9, False))
    return cover, epsilon
