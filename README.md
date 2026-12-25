# mixmax-py
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25440952.svg)](https://doi.org/10.5281/zenodo.25440952)

The MIXMAX pseudorandom number generator in exact integer arithmetic modulo $2^{61}-1$, in
Python and Cython, written from the papers [1, 7]; and the construction and spectral analysis of
the MIXMAX C-system matrices $A(N,s,m)$.

> **Status:** release 2.0.0 adds MIXMAX in exact integer arithmetic. Release 1.0.0 has only the
> matrices, their spectra and an experimental floating-point generator.

## Contents
* **A report on version 2.0** ([`report/mixmax-report.pdf`](report/mixmax-report.pdf)): the
  generator, the choices of this implementation, the period of each parameter set, skipping ahead
  and the statistical tests, with the results below in one document.
* **The MIXMAX generator** (`src/integer_code/`, new in 2.0): exact arithmetic modulo the prime
  $p = 2^{61}-1$, an $O(N)$ update, skipping ahead by any number of steps, all parameter sets of
  the papers with checks of their periods, a pure Python version and a Cython version that gives
  the same numbers about 50 times faster.
* **The matrices $A(N,s)$ and $A(N,s,m)$ and their spectra** (`src/python_code/`,
  `src/cython_code/`): eigenvalues, Kolmogorov (Anosov) entropy, condition numbers and
  determinants, with plots of the eigenvalues (`images/`).
* **A study of parameters where the floating-point computation fails**
  ([`Report_on_failing_values.pdf`](Report_on_failing_values.pdf)).
* **The floating-point generator of release 1.0.0** (`src/mixmax.py`), kept as a documented
  negative result: it is not MIXMAX and fails Dieharder, for reasons explained below.

## The MIXMAX generator in integer arithmetic

### Algorithm
MIXMAX [1, 7] iterates the linear automorphism of the torus defined by the matrix $A(N,s,m)$ on
the rational sublattice $u_i = a_i / p$. The state is a vector $a$ of $N$ integers in $[0, p)$ and
one step is

$$a' = A(N,s,m)\thinspace  a \bmod p, \qquad p = 2^{61}-1,$$

with the matrix of [1] eq. 3.12 (for $m = 1$ it is $A(N,s)$ of [7] eq. 2):

$$
A(N,s,m) = \begin{pmatrix}
1 & 1 & 1 & 1 & \cdots & 1 & 1 \\
1 & 2 & 1 & 1 & \cdots & 1 & 1 \\
1 & m+2+s & 2 & 1 & \cdots & 1 & 1 \\
1 & 2m+2 & m+2 & 2 & \cdots & 1 & 1 \\
\vdots & & & & \ddots & & \vdots \\
1 & (N-2)m+2 & (N-3)m+2 & (N-4)m+2 & \cdots & m+2 & 2
\end{pmatrix}.
$$

Its determinant is 1. The product $A\thinspace a$ costs $O(N)$ operations instead of $O(N^2)$. As in
the papers, the components of $a$ are numbered $a_1, \dots, a_N$. With the partial sums of [7]
eq. 8, $b_1 = 0$ and $b_i = b_{i-1} + a_i$, that is $b_i = a_2 + \dots + a_i$, subtracting row
$i-1$ from row $i$ leaves $m\thinspace b_{i-1} + a_i$, so

$$
a'_1 = a_1 + b_N, \qquad
a'_i = a'_{i-1} + m\thinspace  b_{i-1} + a_i \quad (i = 2, \dots, N), \qquad
a'_3 \leftarrow a'_3 + s\thinspace  a_2,
$$

all modulo $p$, with the last assignment made after the others. For $m = 1$,
$`m\thinspace b_{i-1} + a_i = b_i`$, and these are eqs. 8–9 of [7]. Eq. 9 of [7] is printed as
$`a'_i \leftarrow a_{i-1} + b_i`$; read literally it does not give the matrix of eq. 2, and it must
be read as $`a'_i \leftarrow a'_{i-1} + b_i`$.

Because $p = 2^{61}-1$ is a Mersenne prime, $2^{61} \equiv 1 \pmod p$, and a number is reduced
modulo $p$ by adding its bits above position 61 to its lower 61 bits. The Cython version uses this
with 64-bit integers, and 128-bit products for the multiplications by $m$ and $s$.

### Parameters
`PARAMETERS` in `src/integer_code/mixmax_int.py` has the parameter sets of the papers. The
entropy $h$ and the period $q = (p^N - 1)/(p - 1)$ are the values given in the papers:

| Name | $N$ | $s$ | $m$ | Entropy $h$ | $\log_{10} q$ | Source |
|---|---|---|---|---|---|---|
| `N8` | 8 | 0 | $2^{53}+1$ | 220.4 | 129 | [1] Table 3 |
| `N17` | 17 | 0 | $2^{36}+1$ | 374.3 | 294 | [1] Table 3 |
| `N40` | 40 | 0 | $2^{42}+1$ | 1106.3 | 716 | [1] Table 3 |
| `N60` | 60 | 0 | $2^{52}+1$ | 2090.5 | 1083 | [1] Table 3 |
| `N96` | 96 | 0 | $2^{55}+1$ | 3583.6 | 1745 | [1] Table 3 |
| `N120` | 120 | 1 | $2^{51}+1$ | 4171.4 | 2185 | [1] Table 3 |
| `N240` | 240 | 487013230256099140 | $2^{51}+1$ | 8679.2 | 4389 | [1] Table 3 |
| `N256` | 256 | $-1$ | 1 | 164.5 | 4682 | [1] Table 1 |
| `N256-large-s` | 256 | 487013230256099064 | 1 | 193.6 | 4682 | [1] Table 1 |

[1] describes $N = 240$ as the best of the three-parameter family. The set `N256` is the original MIXMAX,
and the parameters used by the floating-point generator of release 1.0.0. The papers call $q$ the
period; [Period](#period) checks how much of it each set reaches.

### Choices of this implementation
The papers define the matrix, the modulus and the recursion, but not how to seed the state or which
numbers to output. These choices were made for this implementation (see [AI assistance](#ai-assistance)):

* **Seeding:** an integer seed is expanded to $N$ state components with SHA-256. A state vector of
  $N$ integers, not all zero modulo $p$, can also be given directly.
* **First output:** the state is multiplied by $A$ once before the first output, so the seed itself
  is never output.
* **Outputs:** each step outputs components $2, \dots, N$ of the new state vector, in order;
  component 1 is not output. Rows 1 and 2 of $A$ differ only in column 2, so $`a'_2 = a'_1 + a_2`$:
  if $`a'_1`$ were output too, the output would satisfy $x_t = x_{t-1} + x_{t-N}$, the relation of a
  lagged Fibonacci generator with lags 1 and $N$. Our first version did output all $N$ components,
  and TestU01 Crush caught it (see below). The code numbers the state from 0, as Python lists do:
  component $i$ here is `a[i-1]` there, and the output is `a[1]`, …, `a[N-1]`.
* **Formats:** `next_int()` gives the 61-bit component $a_i \in [0, p-1]$; `next_float()` gives its
  53 most significant bits as a double in $[0, 1)$, $\lfloor a_i / 2^8 \rfloor \cdot 2^{-53}$, which
  is exact and never rounds up to 1; `next_uint32()` gives the 32 most significant bits,
  $\lfloor a_i / 2^{29} \rfloor$.

### How it is checked
The tests in `tests/` (584 tests, run with `pytest`) check the implementation against the
definitions in the papers, with exact integer arithmetic:

* the $O(N)$ update equals the dense product $A\thinspace a \bmod p$ for every parameter set of the papers
  and 180 other cases, including unit vectors and the largest values $a_i = p - 1$;
* $\det A(N,s,m) = 1$;
* the characteristic polynomial given by the recursion of [7] eqs. 10–11 equals
  $\det(xI - A(N,s))$, for $N$ from 4 to 15;
* the Cython and the pure Python versions give identical sequences;
* the output has no relation $x_t = x_{t-1} + x_{t-L}$ for lags $L$ near $N$;
* the matrix agrees with the floating-point construction in `src/python_code/`;
* the period checks below: for small primes $p$, the irreducibility test agrees with a search
  for divisors and the computed period equals the period found by iterating the recursion; the
  characteristic polynomial agrees with [7] eqs. 10–11 up to $N = 256$ and with
  $\det(xI - A)$ for $m \neq 1$; and the results agree with the rows of [7] Table 1 that use
  $A(N, s)$ (see below);
* skipping $S$ steps equals $S$ iterations, the dense matrix power $A^S \bmod p$, and the sum of
  two smaller skips; skipping by the periods found below returns to the same state.

### Period
`src/integer_code/period.py` checks the conditions of [7] section 3. Since $\det A = 1$, the
longest possible period is $q = (p^N - 1)/(p - 1)$, and the period equals $q$ if and only if the
characteristic polynomial $P(x) = \det(xI - A)$ is irreducible modulo $p$ and $A^{q/r} \neq I$ for
every prime $r$ dividing $q$. If $P$ is irreducible, every nonzero seed has the same period: the
order of $x$ modulo $P(x)$. The steps, all exact:

1. $P(x)$ by the Berlekamp–Massey algorithm on a sequence $w \cdot A^t a$;
2. Rabin's irreducibility test, with $x^{p^i} \bmod P(x)$ computed by the Frobenius map;
3. prime factors of $`q = \prod_{d \mid N,\thinspace d \neq 1} \Phi_d(p)`$, with $\Phi_d$ the
   cyclotomic polynomials, by trial division with the primes $kd + 1$ up to $10^6 d$ (the only
   possible ones); a remaining cofactor is proved prime by Pocklington's theorem when possible;
4. the exact power of each prime found that divides the period, and $x^{q/c} \neq 1$ for each
   unfactored cofactor $c$.

All nine characteristic polynomials are irreducible. The results:

| Name | $\log_{10} q$ | $q$ / period | Where the period falls short of $q$ |
|---|---|---|---|
| `N8` | 128.54 | 4 | $2^{63}$ divides $q$, $2^{61}$ the period |
| `N17` | 293.81 | 1 | |
| `N40` | 716.15 | 1 | |
| `N60` | 1083.41 | 1 | |
| `N96` | 1744.47 | 3 | 3 divides $q$, not the period |
| `N120` | 2185.18 | 64 | $2^{63}$ divides $q$, $2^{57}$ the period |
| `N240` | 4388.72 | 2 | $2^{64}$ divides $q$, $2^{63}$ the period |
| `N256` | 4682.52 | 1 | |
| `N256-large-s` | 4682.52 | 1 | |

The maximal period $q$ is not fully factored for any set, so each value in the third column is
proved only up to primes not found: $q$ / period is the number given, or that number times a
product of primes above the trial bound (at least $5 \cdot 10^6$). By the argument of [7] after eq. 7, the chance of
this is of order one over the bound. Two cases are at the limits of the method:

* for `N8`, $q$ is factored except for one prime factor of 235 bits that passes the Baillie–PSW
  test but could not be proved prime: if it is prime, $q$ / period is exactly 4;
* for `N17`, $q = \Phi_{17}(p)$ has no prime factor below $1.7 \cdot 10^7$, and nothing more is
  known about the period than that it divides $q$ and is above $1.7 \cdot 10^7$.

So the period of `N8`, `N96`, `N120` and `N240` is at most $q/4$, $q/3$, $q/64$ and $q/2$, where
[1] gives $q$. These reductions remove at most two of the digits of $q$. The same code gives the
values of $q$ / period in [7] Table 1 for the seven rows with $N \le 256$ that use $A(N, s)$ (4, 32,
4, 4, 8, 2 and 1 for $N = 10$, 16, 40, 44, 64, 88 and 256). The full output is in
`results/period/period_report.txt`. The remaining row, the fifth of the table, $N = 60$ with $s = 4$, uses a doubly special
matrix with $a_{32} = a_{54} = 3 + s$ ([7] Table 1), which the code does not build. That matrix was
checked with PARI/GP version 2.15.2 [8], with the scripts in `results/period/pari/` (output in
`results/period/pari_N60_report.txt`): its characteristic polynomial is irreducible modulo $p$, as
[7] states, and $q$ / period $= 1$ up to the prime factors of a 140-digit part of $\Phi_{20}(p)$
that PARI/GP did not factor in ten minutes ([7] reports $q$ fully factored for this $N$). With $s$
added to $a_{32}$ alone, the characteristic polynomial for $N = 60$ and $s = 4$ is reducible.

### Skipping ahead
The method `rng.skip(S)` advances the state by $S$ steps, with the same effect as $S$ calls to
`rng.iterate()`, without computing the steps in between ([7] eqs. 5, 6 and 12). By the
Cayley–Hamilton theorem $A^S = E(A)$, with $E(x) = x^S \bmod P(x)$ of degree below $N$, so

$$a(t+S) = A^S a(t) = \sum_{i=0}^{N-1} e_i\thinspace a(t+i).$$

Computing $E$ costs $O(N^2 \log S)$ operations and applying it $O(N^2)$; $A^S$ is never formed.
Each step gives $N-1$ outputs, so from a new generator `skip(S)` skips the first $S(N-1)$ numbers.
Time for one skip (`src/integer_code/skip.py`, pure Python polynomial arithmetic, one core):

| | $S = 2^{64}$ | $S = 2^{256}$ | $S = 2^{1024}$ |
|---|---|---|---|
| `N8` | 2 ms | 5 ms | 21 ms |
| `N17` | 3 ms | 11 ms | 47 ms |
| `N240` | 0.14 s | 0.48 s | 1.8 s |
| `N256` | 0.16 s | 0.64 s | 2.8 s |

This gives non-overlapping streams for parallel runs: stream $k$ starts with `skip(k * 2**200)`.
Streams of up to $2^{200}$ steps each do not overlap as long as the number of streams times
$2^{200}$ stays below the period; for `N240` the period is proved to exceed $10^{292}$ (see
[Period](#period)), which allows more than $2^{700}$ streams.

### Statistical tests
All results use seed 1 (unless stated otherwise) and the 32 most significant bits of each output, fed to the test suites
through stdin. The full reports are in `results/TestU01/` and `results/Dieharder/integer/`.

| Name | SmallCrush | Crush | BigCrush | Dieharder |
|---|---|---|---|---|
| `N8` | passed | passed | passed | passed |
| `N17` | passed | passed | passed | passed |
| `N40` | passed | passed | passed | passed |
| `N60` | passed | passed | passed | passed |
| `N96` | passed | passed | passed | passed, except `diehard_sums` (see below) |
| `N120` | passed | passed | passed | passed |
| `N240` | passed | passed | passed | passed |
| `N256` | passed | passed | passed | passed |
| `N256-large-s` | passed | passed | passed | passed |

As a check of the test setup, a plain counter $0, 1, 2, \dots$ fails all 15 SmallCrush statistics.

Crush computes 144 statistics for each set and lists every p-value outside $[0.001, 0.999]$. Two
of the 1296 values were listed: MaxOft (Anderson–Darling, $t = 10$) on $N = 8$ with $p = 0.9991$,
and WeightDistrib ($r = 8$) on $N = 96$ with $p = 1.1 \times 10^{-6}$. Each test was run again on
its own with seeds 2 to 5 (`results/TestU01/recheck/`): MaxOft gave 0.32, 0.48, 0.89 and 0.22, and
WeightDistrib gave 0.91, 0.52, 0.37 and 0.9924. Neither value came back, so both are counted as
chance. A weakness of the generator would give small p-values again, as the Gap test below did for
the first version, both inside Crush and run on its own.

BigCrush computes 160 statistics for each set; each run took between 3 hours 7 minutes and 3 hours
21 minutes of CPU time. Six of the 1440 values were listed, where chance alone gives about 3:
on $N = 8$, CollisionOver ($t = 2$) with $p = 0.9994$, CollisionOver ($t = 14$) with
$p = 0.9991$ and RandomWalk1 (statistic C, $L = 50$) with $p = 0.9993$; on $N = 120$, Savir2 with
$p = 0.9992$; on $N = 240$, HammingWeight2 with $p = 1.5 \times 10^{-5}$; on $N = 256$, Gap
($\beta = 1/128$) with $p = 6.7 \times 10^{-4}$. The same six tests were run on their own with seeds
2 to 5. All 24 runs gave p-values inside $[0.001, 0.999]$, so all six values are counted as chance:

| Test | Set | Seed 1 (in BigCrush) | Seeds 2 to 5 |
|---|---|---|---|
| CollisionOver, $t = 2$ | `N8` | 0.9994 | 0.94, 0.82, 0.20, 0.87 |
| CollisionOver, $t = 14$ | `N8` | 0.9991 | 0.76, 0.05, 0.80, 0.76 |
| Gap, $\beta = 1/128$ | `N256` | $6.7 \times 10^{-4}$ | 0.18, 0.64, 0.13, 0.78 |
| Savir2 ($\chi^2$ sum) | `N120` | 0.9992 | 0.38, 0.13, 0.38, 0.60 |
| RandomWalk1 C, $L = 50$ | `N8` | 0.9993 | 0.81, 0.95, 0.10, 0.23 |
| HammingWeight2 | `N240` | $1.5 \times 10^{-5}$ | 0.15, 0.39, 0.85, 0.33 |

Dieharder was run on all nine sets with all its tests (`dieharder -a`, 114 results) and `-Y 1`,
which reruns a test with more samples when its result is WEAK (outside about $[0.005, 0.995]$),
until the result passes or fails. Every WEAK result passed when rerun, and all 114 tests passed on
eight of the nine sets. The exception is `diehard_sums` on $N = 96$: WEAK at the default 100
samples ($p = 0.003$), it was rerun with more samples until it failed at 1100
($p = 4.2 \times 10^{-7}$). This is a fault of the test, not of the generator:

- Dieharder itself lists `diehard_sums` as "Do Not Use" (`dieharder -l`); it is the only test so
  marked.
- With 1100 samples, Dieharder's own Mersenne Twister (`mt19937`) fails it, and its AES generator
  (`AES_OFB`) is WEAK or fails. As more samples are added, the test detects its own deviation from
  uniform p-values, whatever the generator.
- On $N = 96$ with seeds 2 to 5 and the default 100 samples it passes ($p = 0.059$, 0.52, 0.024 and
  0.025).

These checks are in `results/Dieharder/integer/diehard_sums_check.txt`.

In the first pass over the nine sets, 25 of the 1026 Dieharder results were WEAK, 22 of them with
p-values close to 1, where about 10 would be expected if every p-value were exactly uniform. Three
runs of the same command on Dieharder's AES generator, as a baseline, gave 6 WEAK in 342 results,
and 8 p-values above 0.99 where 3.4 are expected; MIXMAX does not differ significantly from it
(Fisher's exact test: $p = 0.54$ for the WEAK rate, $p = 0.38$ for p-values above 0.99). So the
excess comes from Dieharder's p-values, not from the generator. The baseline runs are in
`results/Dieharder/baseline/`.

**Why component 1 is not output.** The first version output all $N$ components. All nine parameter
sets passed SmallCrush. In Crush, which was run on the first six sets, $N = 8$ failed 15 of the 144
statistics (among them the Gap test, with $\chi^2 = 18267$ for 106 degrees of freedom) and $N = 17$
failed 3, while $N = 40$, 60, 96 and 120 passed all of them. The cause is the relation
$x_t = x_{t-1} + x_{t-N}$ described above, which the Gap test detects when the lag $N$ is small.
Run on its own, the same Gap test on $N = 8$ gives $\chi^2 = 18283$ with component 1 in the output
and $\chi^2 = 125$ ($p = 0.10$) without it. The results of the first version are kept in
`results/TestU01/all-components/`.

### Usage
Build the Cython module (optional; needs a C compiler with 128-bit integers, such as gcc or clang):

```bash
cd src/integer_code
python3 setup.py build_ext --inplace
```

From `src/`:

```python
from integer_code.mixmax_int_fast import MixMaxFast   # or: from integer_code.mixmax_int import MixMax

rng = MixMaxFast.from_name("N240", seed=12345)
x = rng.next_float()          # a double in [0, 1)
k = rng.next_int()            # an integer in [0, 2^61 - 2]
xs = rng.floats(1_000_000)    # numpy arrays (the pure Python version returns lists)
rng.skip(2**200)              # jump ahead 2^200 steps (see Skipping ahead)
```

Speed on one core of a desktop computer: about 100 million numbers per second with the Cython
version, and about 2 million with the pure Python version.

Raw 32-bit output for the test suites, from `src/`:

```bash
python3 -m integer_code.stream N240 1 | dieharder -g 200 -a -Y 1
python3 -m integer_code.stream N240 1 | ../results/scripts/testu01_stdin smallcrush "MIXMAX N240"
```

The script `results/scripts/compile_testu01_stdin.sh` builds `testu01_stdin` against TestU01
installed in `~/TestU01` (`results/scripts/prepare_install_build_TestU01.sh` installs it there), and
`results/scripts/run_integer_mixmax_tests.sh` runs Crush, BigCrush and Dieharder. The runner `testu01_stdin`
also runs single tests of Crush (`maxoft10`, `weightdistrib8`) and of BigCrush (`collisionover2`,
`collisionover14`, `gap128`, `savir2`, `randomwalk50`, `hammingweight2`) with the parameters the battery
uses, to recheck a suspect p-value with other seeds.

The period checks, from `src/`, take about 7 minutes on one core; `--paper` adds the rows of [7]
Table 1 that use $A(N, s)$:

```bash
python3 -m integer_code.period --paper > ../results/period/period_report.txt
```

The PARI/GP check of the row $N = 60$, $s = 4$ of [7] Table 1, from anywhere (needs `gp`; about 10
minutes, three `gp` processes at the lowest priority):

```bash
results/period/pari/run_pari_check.sh
```

Run the tests from the repository root:

```bash
python3 -m pytest tests
```

## The matrices and their spectra

### Results
The eigenvalue distributions agree with the results of [1]: for the two-parameter family they
follow the curve of a cardioid, as expected. Other values of $N$ and $s$ give other shapes; see
`images/` (file names are `N_s_m.png`; `images/512/` has $N = 512$ with $s$ from $10^{13}$ to
$10^{14}$). The three-parameter matrices $A(N,s,m)$ are constructed too, but they do not reproduce
all the results of [1] for that family.

The report [`Report_on_failing_values.pdf`](Report_on_failing_values.pdf) lists parameter values
where the computation fails in floating point: for very large $s$ (around $10^{16}$) or $m$ (from
$10^3$ for $N = 8$) the determinant of $A$, which is 1, is computed as zero or negative.

### Usage
Build the Cython module (optional):

```bash
cd src/cython_code
python3 setup.py build_ext --inplace
```

Then, for the eigenvalues, entropy and plots:

```bash
cd src/cython_code          # needs the Cython module; or: cd src/python_code
python3 results_and_plots.py 128 1 1     # N s m
```

The Cython version saves the plot as `N_s_m.png` and writes the eigenvalues, entropy, condition
numbers and determinants to `runinfo_N_s_m.txt`, `real_parts_N_s_m.txt` and `imag_parts_N_s_m.txt`.
The Python version shows the plot and prints the results. The script `src/cython_code/run_tests.py` runs a
series of large values of $s$ for $N = 512$.

## The floating-point generator of release 1.0.0
`src/mixmax.py` applies $A(N,s,m)$ to a state vector on the unit torus in float64 arithmetic, with a
dense $O(N^2)$ product per step, and outputs only the first component. **It is not MIXMAX and not a
good random number generator**; use the integer generator above instead.

With $(N, s, m) = (256, -1, 1)$ and 100 million 64-bit outputs, its Dieharder run recorded 23
results: 14 failed, 1 was weak and 8 passed ([details](results/Dieharder/Dieharder_results.md)).
The script `src/check_float_generator.py` shows two causes:

1. **The low bits of every output are zero.** Each float $x \in [0, 1)$ is written as the 64-bit
   integer $\lfloor x \cdot 2^{64} \rfloor$. A float64 has only 53 significant bits, and the
   reduction modulo 1 after a dot product of size about $10^4$ loses more: in 5000 outputs, every
   value ended in at least 18 zero bits.
2. **Rounding errors take over within a few steps.** The operator is hyperbolic, so it amplifies
   errors exponentially: a difference of 1 ulp in one component of the seed grows to 0.5 after 5
   steps. The computed sequence follows the rounding errors, not the true orbit on the torus.

In addition, 100 million numbers were too few for the full Dieharder suite: the input file was
rewound 120 times.

```bash
cd src
python3 check_float_generator.py          # default: 256 -1 1
python3 main.py                           # writes 100 million 64-bit numbers (slow)
dieharder -g 201 -f Dieharder_64bit_N256_s-1_m1.bin -a
```

## Dependencies
* python 3.6+
* numpy>=1.19.5
* matplotlib>=3.3.4 (for the plots)
* cython>=0.29.26 and setuptools (only to build the Cython modules)
* pytest>=6.2.5 (only to run the tests)
* sympy>=1.11 (for the period checks: primality tests and proofs; without it, the period checks
  use Miller–Rabin and leave large factors as probable primes, and `test_prove_prime` is skipped)
* TestU01 and Dieharder (only for the statistical tests)

## How to cite
See [`CITATION.cff`](CITATION.cff), or use "Cite this repository" on GitHub.

The project is archived on Zenodo:
- all versions (resolves to the latest): [10.5281/zenodo.25440952](https://doi.org/10.5281/zenodo.25440952)
- version 1.0.0: [10.5281/zenodo.25440953](https://doi.org/10.5281/zenodo.25440953)
- version 2.0.0: [10.5281/zenodo.25627307](https://doi.org/10.5281/zenodo.25627307)

## License
The code is licensed under the GNU General Public License v3.0 or later
(see [`LICENSE`](LICENSE)). The reports
[`report/mixmax-report.pdf`](report/mixmax-report.pdf) (with its LaTeX source) and
[`Report_on_failing_values.pdf`](Report_on_failing_values.pdf) and the eigenvalue plots in
`images/` are licensed under the Creative Commons Attribution 4.0 International licence
(CC BY 4.0, see [`LICENSE-CC-BY-4.0`](LICENSE-CC-BY-4.0)).

## AI assistance
The original code, written by the author alone in 2020, constructs the matrices $A(N,s)$ and
$A(N,s,m)$ and computes their spectra in Python and Cython (`src/python_code/`, `src/cython_code/`);
the eigenvalue plots in `images/` and the report on failing values come from it. The
floating-point generator `src/mixmax.py` and the code that writes its output (`src/main.py`,
`src/utils/save_data.py`) were written in July 2025 with the help of AI; the commits of that month
record GitHub Copilot. In October 2025 Claude (Anthropic) helped with the refactoring and the
docstrings of the Python code, the functions that write the output for Dieharder, and the scripts in
`results/scripts/` that build TestU01 and run Dieharder (`prepare_install_build_TestU01.sh`,
`compile_TestU01.sh`, `test_mixmax_smallcrush.c`, `run_dieharder.sh`); the author ran the first
Dieharder tests and wrote `results/Dieharder/Dieharder_results.md`. The 2026 additions to release 1.0.0 (the diagnostic script
`check_float_generator.py`, the fixes to the Cython build and the fixed seed) were written by Claude
(Anthropic) at the author's request; the README of release 1.0.0, CITATION.cff and the notes on the
Dieharder results were written with the help of Claude and reviewed by the author.

The integer generator of version 2.0 (`src/integer_code/`), its tests (`tests/`), the period
checks, the skipping, the TestU01 runner and the PARI/GP scripts (`results/period/pari/`) were
written by Claude from the papers [1, 7], at the author's request and under the
author's direction. The author decided what to build and how to check it: the papers as the only
source, the features, the statistical tests and their rechecks, leaving out component 1 of the
output, and the PARI/GP check of the row $N = 60$ of [7] Table 1. The implementation choices (see
[Choices of this implementation](#choices-of-this-implementation)) and the algorithms of the period
checks were proposed and made by Claude. The author reviewed the results, this README and the
report `report/mixmax-report.pdf`, which were written with the help of Claude. The first version of
the generator output all $N$ components of the state vector; it was changed to leave out component 1
after TestU01 Crush found the failures described in [Statistical tests](#statistical-tests).

## Thanks
To my friend rembesques.

## References
- [1] Konstantin Savvidy, George Savvidy, Spectrum and entropy of C-systems MIXMAX random number
generator, Chaos, Solitons & Fractals (2016), [(DOI)](https://doi.org/10.1016/j.chaos.2016.05.003), [(arxiv)](https://arxiv.org/abs/1510.06274).
- [2] [Cython documentation](https://cython.readthedocs.io/en/latest/src/tutorial/cython_tutorial.html)
- [3] [How to run TestU01 to test a random number generator (StackOverflow)](https://stackoverflow.com/questions/65403695/how-to-run-testu01-to-test-a-random-number-generator)
- [4] [How to Test with TestU01](https://www.pcg-random.org/posts/how-to-test-with-testu01.html)
- [5] [TestU01 docs](https://simul.iro.umontreal.ca/testu01/tu01.html)
- [6] [Dieharder test suite](https://webhome.phy.duke.edu/~rgb/General/dieharder.php)
- [7] Konstantin Savvidy, The MIXMAX random number generator, Computer Physics Communications (2015), [(DOI)](https://doi.org/10.1016/j.cpc.2015.06.003), [(arxiv)](https://arxiv.org/abs/1403.5355). Equation numbers in this README follow the journal version; the arXiv version numbers eqs. 8–12 as 11–15.
- [8] The PARI Group, PARI/GP version 2.15.2, Univ. Bordeaux, 2022, [http://pari.math.u-bordeaux.fr/](http://pari.math.u-bordeaux.fr/).
