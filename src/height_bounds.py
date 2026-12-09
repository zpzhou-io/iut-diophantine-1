"""Theorem 4.2. Rows follow Tables 1 and 2, in their printed order."""
from fractions import Fraction as Q
from math import floor
from .local_volumes import add, alpha, ln, prime, printed, scale, volume

# Each row contains k, n, T, gamma0, the auxiliary primes and weights, and a strict target.
# In the cubic rows n bounds the other two exponents from below. Elsewhere n = k.
ROWS = [
    (3, 4, 60000, 219579,
     (83, 89, 97), (359100, 359100, 918853), '8356.399'),
    (3, 5, 15000, 194506,
     (59, 61, 67, 71), (278445, 279290, 279290, 40997), '3335.226'),
    (4, 4, 10000, 0,
     (43, 47, 53), (139320, 422689, 139320), '2115'),
    (5, 5, 3500, 0,
     (23, 29, 31), (128605, 137302, 135723), '850'),
    (6, 6, 2500, 0,
     (17, 19, 23, 29, 31), (32248, 74238, 80197, 80331, 21819), '565'),
    (7, 7, 2500, 0,
     (11, 13, 17, 19, 23, 29), (39193, 49745, 54622, 54622, 50739, 13482), '445'),
    (8, 8, 2500, 0,
     (11, 13, 17, 19, 23, 29, 31), (19865, 28015, 35518, 35518, 35518, 35518, 18405), '390'),
    (9, 9, 1100, 0,
     (11, 13, 17, 19, 23, 29, 31), (13175, 19374, 27395, 29662, 34196, 29662, 29662), '363.722'),
]

TABLE_LIMITS = (8360, 3340, 2115, 850, 565, 445, 390, 364)


def valuation_limit(p, T):
    """Largest integer v satisfying 2v log(p) < T; certify both neighbors."""
    lo, hi = ln(p)
    vmax = floor(Q(T, 2)/lo)
    assert 2*vmax*hi < T < 2*(vmax+1)*lo, (p, T)
    return vmax


def row(number, data):
    k, n, T, gamma0, primes, weights, target = data
    assert len(primes) == len(weights) == len(set(primes))
    assert all(prime(ell) and ell >= 11 for ell in primes)
    assert gamma0 >= 0 and all(weight > 0 for weight in weights)
    if k == 3:
        assert n in (4, 5) and 13 not in primes
        radical_ratio = (Q(1, 3) + Q(1, n)) / 2
    else:
        assert n == k and gamma0 == 0 and k >= 4
        radical_ratio = Q(1, k)
    assert T > 3 and (1 - 3*radical_ratio)**2*T > Q(225, 4)*ln(T)[1]

    weighted_primes = tuple(zip(primes, weights))
    penalty = sum(weight*(3 + alpha(ell)) for ell, weight in weighted_primes)

    def positive_valuations(vmax):
        if k == 3 and vmax >= 3:
            yield 3
        yield from range(n, vmax + 1)

    def coefficient(p, v):
        """Coefficient of log(p) in W, including the cubic correction."""
        w = max(0, v - 4) if p == 2 else v
        retained = sum(weight for ell, weight in weighted_primes if ell != p and w % ell)
        correction = 3*gamma0 if v == 3 else -v*gamma0
        return w*retained - (penalty if w else 0) + correction

    # For ordinary odd primes this ratio depends only on v. At p = 3
    # the valuation range contains the ranges of all such primes.
    ordinary_vmax = valuation_limit(3, T)
    M = min(Q(coefficient(3, v), v) for v in positive_valuations(ordinary_vmax))
    assert M > 0, (number, M)

    terms = []
    for ell, weight in weighted_primes:
        bounds, _ = volume(ell, restricted=(k >= 4))
        terms.append(scale(3*weight/M, bounds))

    exceptional = {}
    for p in (2, *primes):
        vmax = valuation_limit(p, T)
        eta, witness = Q(0), 0  # v = 0 contributes zero.
        for v in positive_valuations(vmax):
            deficit = v - coefficient(p, v)/M
            if deficit > eta:
                eta, witness = deficit, v
        exceptional[str(p)] = dict(vmax=vmax, gap=str(eta), attained_at=witness)
        terms.append(scale(eta, ln(p)))
    final = add(*terms)
    assert final[1] < Q(target) <= TABLE_LIMITS[number-1], (number, final, target)
    return dict(row=number, k=k, initial_T=T, ordinary_vmax=ordinary_vmax,
                q=str(1/M), exceptional=exceptional, final_interval=printed(final),
                proof_target=target, table_upper=TABLE_LIMITS[number-1])


def verify():
    return [row(i, data) for i, data in enumerate(ROWS, 1)]
