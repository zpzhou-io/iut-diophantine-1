"""Theorem 4.2. Rows follow Tables 1 and 2, in their printed order."""
from fractions import Fraction as Q
from math import floor
from .local_volumes import add, alpha, ln, prime, printed, scale, volume

# k = minimum exponent, u = first retained valuation above 3.
# Each row contains k, u, the independent cutoff, D, primes, weights and target.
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
    k, u, T, D, primes, weights, target = data
    assert len(primes) == len(weights) == len(set(primes))
    assert u < min(primes) and all(prime(ell) and ell >= 11 for ell in primes)
    assert D >= 0 and all(weight >= 0 for weight in weights)
    if k == 3:
        assert u in (4, 5) and 13 not in primes
        radical_ratio = (Q(1, 3) + Q(1, u)) / 2
    else:
        assert u == k and D == 0 and k >= 4
        radical_ratio = Q(1, k)
    assert T > 3 and (1 - 3*radical_ratio)**2*T > Q(225, 4)*ln(T)[1]

    # At an odd ordinary prime, A_p(u) = (1+d)u fixes the scale.
    penalty = sum(weight*(3 + alpha(ell)) for ell, weight in zip(primes, weights))
    reciprocal = sum(weights) - D - penalty/u
    assert reciprocal > 0
    q = 1/reciprocal
    d = q*D

    exceptional = {}
    terms = []
    for ell, a in zip(primes, weights):
        bounds, _ = volume(ell, restricted=(k >= 4))
        terms.append(scale(3*q*a, bounds))
    for p in (3, 2, *primes):
        vmax = valuation_limit(p, T)
        # The zero valuation gives A_p(0)=tau(0)=0.
        gap, witness = Q(0), 0
        for v in range(k, vmax+1):
            if 3 < v < u:
                continue
            w = max(0, v-4) if p == 2 else v
            weight = sum(a for ell, a in zip(primes, weights) if p != ell and w % ell)
            coeff = q*(w*weight - (penalty if w else 0))
            tau = 3*(1-d) if v == 3 else v*(1+d)
            deficit = tau-coeff
            if deficit > gap:
                gap, witness = deficit, v
        if p == 3:
            # Worst allowed valuation range for every odd prime outside the auxiliary set.
            assert gap == 0, (number, p, witness, gap)
            ordinary_vmax = vmax
        else:
            exceptional[str(p)] = dict(vmax=vmax, gap=str(gap), attained_at=witness)
            terms.append(scale(gap, ln(p)))
    final = add(*terms)
    assert final[1] < Q(target) <= TABLE_LIMITS[number-1], (number, final, target)
    return dict(row=number, k=k, initial_T=T, ordinary_vmax=ordinary_vmax,
                q=str(q), exceptional=exceptional, final_interval=printed(final),
                proof_target=target, table_upper=TABLE_LIMITS[number-1])


def verify():
    return [row(i, data) for i, data in enumerate(ROWS, 1)]
