"""Recompute the paper's finite checks and compare them with the files in results/."""
import argparse
import csv
import io
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from src import fermat_search, height_bounds, interval_bounds, local_volumes

ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / 'results'
TASKS = ('local_volumes', 'prime_sums', 'abc_cover', 'epsilon', 'heights', 'fermat_search')


def default_jobs():
    if hasattr(os, 'process_cpu_count'):
        available = os.process_cpu_count()
    elif hasattr(os, 'sched_getaffinity'):
        try:
            available = len(os.sched_getaffinity(0))
        except OSError:
            available = os.cpu_count()
    else:
        available = os.cpu_count()
    return min(24, available or 1)


def terminal_progress(message, final=False):
    if sys.stderr.isatty():
        # Padding clears the end of the preceding line when the ETA shrinks.
        print(f'\r{message:<76}', end='\n' if final else '', file=sys.stderr, flush=True)
    elif final or '| 0/' in message:
        print(message, file=sys.stderr, flush=True)



def compile_cpp(filename, directory, libraries=()):
    executable = Path(directory) / ('verify.exe' if os.name == 'nt' else 'verify')
    compiler = os.environ.get('CXX', 'g++')
    subprocess.run([compiler, '-O3', '-std=c++17', str(ROOT / 'src' / filename),
                    *libraries, '-o', str(executable)], check=True)
    return executable


def prime_sum_check():
    with TemporaryDirectory() as tmp:
        executable = compile_cpp('prime_sums.cpp', tmp)
        result = json.loads(subprocess.check_output([str(executable)], text=True))
    assert (result['first'], result['last']) == (200_000, 20_000_000)
    assert result['integers'] == 19_800_001 and result['gap_lower_numerator'] > 0
    return result


def band_table(records):
    out = io.StringIO()
    columns = ('band', 'first', 'last', *fermat_search.COUNTERS)
    writer = csv.writer(out, delimiter='\t', lineterminator='\n')
    writer.writerow(columns)
    writer.writerows([record[key] for key in columns] for record in records)
    return out.getvalue()


def calculate(task, jobs, progress=None):
    if task == 'local_volumes':
        yield 'local_volumes.json', local_volumes.table()
    elif task == 'prime_sums':
        yield 'prime_sums.json', prime_sum_check()
    elif task in ('abc_cover', 'epsilon', 'both_abc'):
        cover, epsilon = interval_bounds.verify(include_epsilon=task != 'abc_cover')
        if task != 'epsilon':
            yield 'abc_cover.json', cover
        if task != 'abc_cover':
            yield 'epsilon.json', epsilon
    elif task == 'heights':
        yield 'heights.json', height_bounds.verify()
    elif task == 'fermat_search':
        with TemporaryDirectory() as tmp:
            executable = compile_cpp('fermat_search.cpp', tmp, ('-lgmpxx', '-lgmp'))
            summary, records = fermat_search.verify(executable, jobs, progress)
        yield 'bands.tsv', band_table(records)
        yield 'fermat_search.json', summary
    else:
        raise ValueError(f'unknown task {task}')


def verify(task, jobs=None, verbose=True, progress=None):
    """Return the freshly calculated JSON after checking all outputs for this task."""
    if jobs is None:
        jobs = default_jobs()
    if jobs < 1:
        raise ValueError('jobs must be positive')
    summary = None
    for filename, data in calculate(task, jobs, progress):
        serialized = data if isinstance(data, str) else json.dumps(data, indent=2) + '\n'
        if (RESULTS / filename).read_text(encoding='utf-8') != serialized:
            raise ValueError(f'fresh computation differs from results/{filename}')
        if verbose:
            print(f'PASS  results/{filename}', flush=True)
        if filename.endswith('.json'):
            summary = data
    return summary


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('task', nargs='?', choices=('all', *TASKS), default='all')
    parser.add_argument('--jobs', type=int, default=None,
                        help='Fermat workers (default: available logical CPUs, up to 24)')
    args = parser.parse_args()
    # The two Section 3 checks can share the same prime sieve and interval bounds.
    tasks = ('local_volumes', 'prime_sums', 'both_abc', 'heights', 'fermat_search')
    for name in tasks if args.task == 'all' else (args.task,):
        verify(name, args.jobs, progress=terminal_progress)
