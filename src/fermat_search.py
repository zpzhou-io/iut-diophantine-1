"""Corollary 4.4. Check all band endpoints, counts, and exact solution witnesses."""
from bisect import bisect_left
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from contextlib import ExitStack
from functools import lru_cache
from math import gcd, isqrt
import json
import subprocess
from time import monotonic

from .local_volumes import ln

COUNTERS = ('c_values', 'pairs', 'parity', 'residue1', 'residue2', 'exact', 'primitive')


@lru_cache(maxsize=100_000)
def iroot(n, d):
    low, high = 0, 1 << ((n.bit_length()+d-1)//d)
    while low+1 < high:
        mid = (low+high)//2
        if mid**d <= n:
            low = mid
        else:
            high = mid
    return high if high**d <= n else low


@lru_cache(maxsize=100_000)
def primitive_bases(n):
    # Unique maximal exponent decomposition n = a^d with a not a perfect power.
    if n < 2:
        return 0
    return n-1-sum(primitive_bases(iroot(n,d)) for d in range(2, n.bit_length()))


def count_powers(n, m):
    return sum(primitive_bases(iroot(n,d)) for d in range(m, n.bit_length()))


def band_order(bands, h):
    """Start a sample across the range, then prioritize the two costly regions."""
    first, last = bands[0], bands[-1]
    # Pair enumeration peaks near c^3 = 2^h. The highest bands contain
    # many c-values even when there are few admissible pairs.
    peak = min(last, max(first, h // 3))
    sample_step = max(1, len(bands) // 12)
    sample = dict.fromkeys([peak, max(first, last-1), *bands[::sample_step], last])
    yield from sample
    remaining = (j for j in bands if j not in sample)
    yield from sorted(remaining, key=lambda j: min(abs(j-peak), last-j))


def remaining_time(bands, durations, started, workers, now):
    """Estimate remaining wall time by interpolating measured band times."""
    def interpolate(j, times, indices):
        i = bisect_left(indices, j)
        left = indices[max(0, i-1)]
        right = indices[min(i, len(indices)-1)]
        if left == right:
            return times[left]
        return times[left] + (times[right]-times[left]) * (j-left) / (right-left)

    measured = sorted(durations)
    # An unfinished heavy band has already consumed at least its elapsed time.
    # Include that lower bound when estimating the cost of nearby bands.
    samples = durations.copy()
    for j, start in started.items():
        samples[j] = max(now-start, interpolate(j, durations, measured))
    indices = sorted(samples)
    remaining = []
    for j in bands:
        if j not in durations:
            spent = now-started[j] if j in started else 0
            estimate = interpolate(j, samples, indices)
            remaining.append(max(0, estimate-spent))
    if not remaining:
        return 0
    return max(max(remaining), sum(remaining)/workers)


def read_band(process, band):
    process.stdin.write(f'{band}\n')
    process.stdin.flush()
    line = process.stdout.readline()
    if not line:
        raise RuntimeError(f'search worker stopped in band {band}')
    record = json.loads(line)
    if record['band'] != band:
        raise ValueError(f'unexpected band {record["band"]}, expected {band}')
    return record


def stop_worker(process):
    if process.poll() is None:
        process.kill()


def run_bands(exe, m, h, bands, workers, progress):
    order = list(band_order(bands, h))
    pending = iter(order)
    durations, started, active = {}, {}, {}
    records = []
    begin = monotonic()
    last_update = begin
    if progress:
        progress(f'Fermat | {workers} workers | 0/{len(bands)} bands | elapsed 0s | ETA estimating')
    with ThreadPoolExecutor(workers) as pool, ExitStack() as stack:
        processes = []
        for _ in range(workers):
            process = stack.enter_context(subprocess.Popen(
                [str(exe), str(m), str(h)], stdin=subprocess.PIPE,
                stdout=subprocess.PIPE, text=True))
            stack.callback(stop_worker, process)
            processes.append(process)

        def assign(process):
            band = next(pending, None)
            if band is not None:
                started[band] = monotonic()
                active[pool.submit(read_band, process, band)] = (process, band)

        for process in processes:
            assign(process)
        while active:
            done, _ = wait(active, timeout=1, return_when=FIRST_COMPLETED)
            for future in done:
                process, band = active.pop(future)
                records.append(future.result())
                durations[band] = monotonic() - started.pop(band)
                assign(process)
            now = monotonic()
            if progress and (not active or now-last_update >= 1):
                eta = 'estimating'
                if not active:
                    eta = '0s'
                elif len(durations) >= min(8, len(bands)) and now-begin >= 5:
                    seconds = remaining_time(bands, durations, started, workers, now)
                    eta = f'~{max(1, round(seconds))}s'
                count = len(records)
                filled = 10*count // len(bands)
                bar = '#' * filled + '-' * (10-filled)
                progress(f'Fermat | {workers} workers | [{bar}] {count}/{len(bands)} bands '
                         f'({100*count//len(bands)}%) | elapsed {now-begin:.0f}s | ETA {eta}',
                         final=not active)
                last_update = now
        for process in processes:
            process.stdin.close()
            if process.wait():
                raise RuntimeError(f'search worker exited with status {process.returncode}')
    return sorted(records, key=lambda r: r['band'])


def scan(exe, m, h, jobs, progress=None):
    D, limit = 2**m, 2**h-1
    last = isqrt(limit//(D//2))
    bands = list(range((2*D).bit_length()-1, last.bit_length()))
    records = run_bands(exe, m, h, bands, min(jobs, len(bands)), progress)
    assert [r['band'] for r in records] == bands
    for j, r in zip(bands, records):
        lo, hi = max(2*D, 2**j), min(last, 2**(j+1)-1)
        assert (r['first'], r['last']) == (lo, hi)
        assert r['c_values'] == count_powers(hi,m)-count_powers(lo-1,m), j
        chain = [r[key] for key in COUNTERS[1:]]
        assert all(type(v) is int and v >= 0 for v in chain)
        assert chain == sorted(chain, reverse=True) and r['exact'] == len(r['witnesses'])
        primitive = 0
        distinct = set()
        for x,r0,y,s,z,t in r['witnesses']:
            A, B, C = x**r0, y**s, z**t
            assert min(x,y,z) >= 2 and min(r0,s,t) >= m
            assert A <= B and A+B == C and lo <= C <= hi and A*B*C <= limit
            assert (B,C) not in distinct
            distinct.add((B,C))
            primitive += gcd(B,C) == 1
        assert r['primitive'] == primitive
    return records


def small_control(exe):
    """Same executable, compared with base-first Python exhaustion including solutions."""
    m, h = 2, 18
    D, limit = 2**m, 2**h-1
    last = isqrt(limit//(D//2))
    powers = set()
    for base in range(2, isqrt(last)+1):
        value = base**m
        while value <= last:
            powers.add(value)
            value *= base
    pairs, hits = 0, set()
    for c in powers:
        for b in powers:
            a = c-b
            if D <= a <= b and a*b*c <= limit:
                pairs += 1
                if a in powers and gcd(b,c) == 1:
                    hits.add((a,b,c))
    records = scan(exe,m,h,1)
    found = {(x**r,y**s,z**t) for row in records for x,r,y,s,z,t in row['witnesses'] if gcd(y,z) == 1}
    assert (9,16,25) in found and found == hits
    assert sum(r['primitive'] for r in records) == len(hits)
    assert sum(r['pairs'] for r in records) == pairs
    return dict(min_exponent=m, height_bits=h, pairs=pairs, primitive=sorted(map(list,hits)))


def verify(exe, jobs, progress=None):
    assert 364 < 527*ln(2)[0]  # e^364 < 2^527
    control = small_control(exe)
    records = scan(exe,9,527,jobs,progress)
    totals = {name:sum(r[name] for r in records) for name in COUNTERS}
    if totals['primitive']:
        raise ValueError(f"Primitive triple in band(s) {[r['band'] for r in records if r['primitive']]}")
    witnesses = [dict(band=r['band'], x=x, r=d, y=y, s=s, z=z, t=t, gcd_BC=gcd(y**s,z**t))
                 for r in records for x,d,y,s,z,t in r['witnesses']]
    summary = dict(min_exponent=9, height_bits=527, product_max=2**527-1,
                   bands=len(records), counts=totals, exact_witnesses=witnesses, small_control=control)
    return summary, records
