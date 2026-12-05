"""Corollary 1.13 and Proposition 2.7. All interval endpoints are rational."""
from decimal import Context, Decimal, ROUND_HALF_EVEN
from fractions import Fraction as Q
from functools import cache
from math import ceil, floor, isqrt

if not __debug__:
    raise RuntimeError("Use Python without -O or -OO so all proof checks execute.")

ARITH = Context(prec=48, rounding=ROUND_HALF_EVEN)


def outward(x, function, upper):
    """Bound a monotone function: enclose the input conversion and the output."""
    x = Q(x)
    step = ARITH.next_plus if upper else ARITH.next_minus
    arg = step(ARITH.divide(Decimal(x.numerator), Decimal(x.denominator)))
    return Q(step(getattr(ARITH, function)(arg)))


@cache
def ln(x):
    return outward(x, 'ln', False), outward(x, 'ln', True)


def scale(c, interval):
    a, b = (c * x for x in interval)
    return min(a, b), max(a, b)


def add(*intervals):
    return tuple(sum((i[j] for i in intervals), Q(0)) for j in (0, 1))


def decimal_bound(x, digits, upper):
    """Print one endpoint, rounded outwards with integer arithmetic."""
    unit = 10**digits
    numerator = (ceil if upper else floor)(x * unit)
    whole, frac = divmod(abs(numerator), unit)
    return f"{'-' if numerator < 0 else ''}{whole}.{frac:0{digits}d}"


def printed(interval, digits=12):
    return [decimal_bound(interval[0], digits, False),
            decimal_bound(interval[1], digits, True)]


def arctan_reciprocal(q):
    # Adjacent partial sums of the alternating series bracket arctan(1/q).
    x = Q(1, q)
    a = sum((-1)**j * x**(2*j+1) / (2*j+1) for j in range(39))
    b = a - x**79 / 79
    return b, a


PI = add(scale(16, arctan_reciprocal(5)), scale(-4, arctan_reciprocal(239)))
LOG_PI = ln(PI[0])[0], ln(PI[1])[1]


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n)+1))


def states(ell, p, restricted):
    """Pairs (e,delta) in the dataset; delta=1 indicates multiplicative reduction."""
    if p == 2:
        good = [2] if restricted else [e for e in range(2, 49, 2) if 48 % e == 0]
        bad = [2, 6, 2*ell, 6*ell]
    elif p == 3:
        good, bad = [2, 6, 8], [2, 6, 2*ell, 6*ell]
    elif p == ell:
        good = [ell-1, ell*(ell-1), ell*ell-1]
        bad = [ell-1, ell*(ell-1)]
        if ell % 3 == 2:
            bad.extend([3*(ell-1), 3*ell*(ell-1)])
    else:
        good, bad = [1], [1, 3, ell, 3*ell]
    return [(e, 0) for e in good] + [(e, 1) for e in bad]


def local_coefficient(ell, p, e, delta):
    """B1 of Corollary 1.13. The three numerators a,b,d below have denominator e."""
    half = (ell-1)//2
    rem, vp = e, 0
    while rem % p == 0:
        vp += 1
        rem //= p
    a = ceil(Q(e+1, p-1))
    d = e-1+e*vp
    n, pn = 0, 1
    while (p-1)*pn < e:        # successive differences of n - p^n/e
        n += 1
        pn *= p
    b = n*e-pn
    total = 0
    for j in range(1, half+1):
        first = -(-(j*d+(j+1)*a)//e)
        second = (j+1)*(2 if p == 2 else 1)
        total += e*max(first, second)+(j+1)*b
    ell0 = ell if e % ell == 0 else 1
    return Q(4*total, e*(ell+5)*half)-delta*(1-Q(1, 3*ell0))


def alpha(ell):
    return Q(20*ell+28, ell*ell+ell-12)


@cache
def volume(ell, restricted):
    if not prime(ell) or ell < 11:
        raise ValueError(f'inadmissible auxiliary prime {ell}')
    terms = [LOG_PI]
    count = 0
    for p in range(2, 3*ell+2):
        if prime(p):
            pairs = states(ell, p, restricted)
            coefficient = max(local_coefficient(ell, p, e, delta) for e, delta in pairs)
            terms.append(scale(coefficient, ln(p)))
            count += len(pairs)
    bounds = scale(Q(ell*ell+5*ell, ell*ell+ell-12), add(*terms))
    return tuple(max(Q(0), x) for x in bounds), count


def table():
    result = []
    for ell in filter(prime, range(11, 114)):
        general, count = volume(ell, False)
        restricted, count_r = volume(ell, True)
        result.append(dict(ell=ell, general=printed(general), restricted=printed(restricted),
                           general_states=count, restricted_states=count_r))
    return result
