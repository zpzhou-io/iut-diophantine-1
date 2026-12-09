# iut-diophantine-1

Computational supplement to Zhong-Peng Zhou, *Inter-universal Teichmüller theory and explicit Diophantine results over the rational numbers. I*.

Open the file corresponding to the result you want to check. Each notebook works through a numerical example, then runs the full check against the published output.

| Paper | File | Computation |
|---|---|---|
| Proposition 2.7 and Remark 2.7.1 | [2.7_local_volumes.ipynb](2.7_local_volumes.ipynb) | Enclose the volumes of both ramification datasets for each auxiliary prime from 11 to 113. |
| Lemma 2.8(i) | [2.8_prime_sums.ipynb](2.8_prime_sums.ipynb) | Check the prime-sum inequality for every integer from 200,000 to 20,000,000. |
| Theorem 3.2(i) | [3.2_interval_cover.ipynb](3.2_interval_cover.ipynb) | Verify the cover of the middle height range and the strict bound 15/2 on each interval. |
| Theorem 4.2, Tables 1 and 2 | [4.2_height_bounds.ipynb](4.2_height_bounds.ipynb) | Apply the published weights to the allowed valuations and reproduce all eight height bounds. |
| Corollary 4.4 | [4.4_fermat_search.ipynb](4.4_fermat_search.ipynb) | Search for primitive triples with all three exponents at least 9. |

Corollary 3.3 follows analytically from Theorem 3.2(i).

## Numerical error bounds

The Python estimates use rational weights and interval endpoints.
For logarithms, square roots and exponentials, the decimal operations use 48 significant digits.
When a rational input must be converted, `outward` moves the rounded input to the adjacent decimal in the required direction, evaluates the increasing function, and moves the result one decimal step outwards before converting it back to a rational number.
The code encloses π using adjacent partial sums of the alternating arctangent series in Machin’s formula. See [the interval routines](src/local_volumes.py) and [Python’s decimal documentation](https://docs.python.org/3/library/decimal.html).

The C++ prime-sum check uses integer endpoints with common denominator `2^40`.
After reducing each logarithm argument to the range from 1 to 2, it bounds the series remainder by one unit in this scale.
For each block it subtracts an upper bound for the prime sum from a lower bound for the right-hand side and checks that the difference is positive. See [the prime-sum calculation](src/prime_sums.cpp).

For the last row of Theorem 4.2, the code compares the upper endpoint of the height estimate with the exact rational threshold 363.722 before formatting the output.
Rounding that endpoint upwards to twelve decimal places gives 363.721612278767, which is still below 364. See [the height calculation](src/height_bounds.py).
In [heights.json](results/heights.json), `q` is the reciprocal of the minimum ratio M for the row, and `gap` is the maximum deficit at the indicated prime.
The perfect-power search uses integer roots, exact powers and greatest common divisors. See [the search](src/fermat_search.cpp).

## Recompute

From this directory, run

```sh
python run.py all
```

The command recomputes the results and compares them with the six files in [results/](results/).
Each matching file gives a `PASS` line. A failed mathematical check or file comparison stops the run.

For a single calculation, replace `all` with `local_volumes`, `prime_sums`, `abc_cover`, `heights`, or `fermat_search`.
The Fermat search automatically uses the available logical CPUs, up to 24 workers.
Run `python run.py fermat_search` on its own, or set a different worker count with `--jobs N`.
The terminal and the notebook show the worker count, completed bands, elapsed time and an estimated time remaining.
Bands vary in cost. The percentage counts completed bands, while the ETA uses measured times for nearby bands.
On one Linux machine the Fermat notebook took about 43 seconds with nine workers.
When output is redirected to a log, the search prints its starting and final progress messages.

Use Python 3.9 or later with assertions enabled. The Python calculations use the standard library.
The prime-sum check needs a C++17 compiler with 128-bit integer support. The Fermat search also needs the GMP development headers and its C++ bindings.
On Debian or Ubuntu, including under WSL, the packages are `python3`, `g++`, and `libgmp-dev`. Use `python3` if that is the installed command.
To run cells interactively, open the corresponding file in Jupyter with a Python 3 kernel and run all cells in order.

## Files

- [src/](src/) contains the Python calculations and the two C++ programs. Both ways of running a check use these files.
- [data/intervals.tsv](data/intervals.tsv) supplies the interval endpoints and the choice of auxiliary primes for Theorem 3.2(i). The remaining inputs are defined in the source.
- [results/](results/) contains the published outputs. The five JSON files give numerical bounds or search summaries. [bands.tsv](results/bands.tsv) gives the counts for the 250 search bands.

[MIT License](LICENSE)
