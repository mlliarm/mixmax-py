________________________________________________________________________
mixmax-py: a python implemented PRNG based on uniformly hyperbolic Anosov C-systems defined on a torus.

Copyright (C) 2019-2026  Michail Liarmakopoulos <mlliarm@yandex.com>

This program is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with this program.  If not, see <https://www.gnu.org/licenses/>.
________________________________________________________________________

# mixmax-py
Construction and spectral analysis of the MIXMAX C-system matrices $A(N,s,m)$ in Python and
Cython, with an experimental floating-point generator.

## What this is, and what it is not
MIXMAX is a family of pseudorandom number generators based on uniformly hyperbolic Anosov
C-systems on the torus, introduced by Savvidy and Savvidy [1]. Its operator is an $N \times N$
integer matrix $A(N,s)$, or $A(N,s,m)$ in the three-parameter family.

This project contains:
* **The matrices $A(N,s)$ and $A(N,s,m)$**, in pure Python (`src/python_code/create_matrix1.py`) and
  in Cython (`src/cython_code/create_matrix_fast3.pyx`). With $m = 1$, $A(N,s,1) = A(N,s)$.
* **Their spectra**: eigenvalues, Kolmogorov (Anosov) entropy, condition numbers and
  determinants, with plots of the eigenvalues in the complex plane (`images/`).
* **A study of parameters where the computation fails**
  ([`Report_on_failing_values.pdf`](Report_on_failing_values.pdf)): for very large $s$
  (around $10^{16}$) or $m$ (from $10^3$ for $N = 8$) the determinant computed in floating
  point becomes zero or negative.
* **An experimental generator** (`src/mixmax.py`) that applies $A(N,s,m)$ to a state vector on
  the unit torus in float64 arithmetic, and scripts to test its output with Dieharder and
  TestU01.

**The generator is not an implementation of MIXMAX, and it is not a good random number
generator.** MIXMAX uses exact integer arithmetic modulo the prime $2^{61} - 1$, updates the
state in $O(N)$ operations using the structure of the matrix, and outputs all $N$ components.
`mixmax.py` uses floating-point arithmetic, a dense $O(N^2)$ matrix product per step, and
outputs only the first component. It fails most Dieharder tests (see below). Use the
reference MIXMAX implementation described in [7] if you need the generator itself.

## Results

### Spectra
The eigenvalue distributions agree with the results of [1]: for the two-parameter family
they follow the curve of a cardioid, as expected. Other values of $N$ and $s$ give other shapes;
see `images/` (file names are `N_s_m.png`; `images/512/` has $N = 512$ with $s$ from $10^{13}$ to
$10^{14}$). The three-parameter matrices $A(N,s,m)$ are constructed too, but they do not reproduce
all the results of [1] for that family.

### Failing values
The report [`Report_on_failing_values.pdf`](Report_on_failing_values.pdf) lists parameter
values $(N, s, m)$ where the computation fails in floating point, for example a zero or
negative determinant of $A$, which is unimodular ($\det A = 1$) by construction.

### The floating-point generator
With $(N, s, m) = (256, -1, 1)$ and 100 million 64-bit outputs, the Dieharder run recorded 23
results: 14 failed, 1 was weak and 8 passed. The results of the later tests were not recorded
([details](results/Dieharder/Dieharder_results.md)). The failures are explained by the
implementation, not by the C-system itself. `src/check_float_generator.py` shows two causes:

1. **The low bits of every output are zero.** Each float $x \in [0, 1)$ is written as the 64-bit
   integer $\lfloor x \cdot 2^{64} \rfloor$. A float64 has only 53 significant bits, and the reduction modulo 1
   after a dot product of size about $10^4$ loses more: in 5000 outputs, every value ended in at
   least 18 zero bits. Bit-level tests (monobit, rank, bitstream, OPSO, count-the-1s) cannot
   pass on such numbers.
2. **Rounding errors take over within a few steps.** The operator is hyperbolic, so it
   amplifies errors exponentially. A difference of 1 ulp (one unit in the last place) in one
   component of the seed grows to a difference of 0.5 in the state after 5 steps. The computed
   sequence follows the rounding errors, not the true orbit on the torus, so none of the
   properties proven for MIXMAX (period, mixing) apply to it.

In addition, 100 million numbers (800 MB) are too few for the full Dieharder suite: the input
file was rewound 120 times, and reused input makes tests fail too.

A correct implementation in integer arithmetic modulo $2^{61} - 1$, tested against the reference
implementation, is left for a future version.

## How to use
All scripts are run from the folder they are in. Install the dependencies first:

```bash
pip install -r requirements.txt
```

### Build the Cython module (optional)

```bash
cd src/cython_code
python3 setup.py build_ext --inplace
```

This builds `create_matrix_fast3` in `src/cython_code/`. Without it, `src/mixmax.py` falls back
to the pure Python version, which gives the same matrices but is slower for large $N$.

### Eigenvalues, entropy and plots

```bash
cd src/cython_code          # needs the Cython module; or: cd src/python_code
python3 results_and_plots.py 128 1 1     # N s m
```

The Cython version saves the plot as `N_s_m.png` and writes the eigenvalues, entropy,
condition numbers and determinants to `runinfo_N_s_m.txt`, `real_parts_N_s_m.txt` and
`imag_parts_N_s_m.txt`. The Python version shows the plot and prints the results.
`src/cython_code/run_tests.py` runs a series of large values of $s$ for $N = 512$.

### Check the floating-point generator

```bash
cd src
python3 check_float_generator.py          # default: 256 -1 1
python3 check_float_generator.py 512 0 1  # N s m
```

### Generate numbers and run Dieharder
`src/main.py` writes 100 million 64-bit numbers (about 800 MB) with $(N, s, m) = (256, -1, 1)$ and
a fixed seed. It is slow: each number costs a $256 \times 256$ matrix product. Edit `main.py` to change
the parameters, the count or the output format (`src/utils/save_data.py` also writes text files
of floats for TestU01 and bit files for NIST).

```bash
cd src
python3 main.py
dieharder -g 201 -f Dieharder_64bit_N256_s-1_m1.bin -a
```

Here `-g 201` reads raw binary input from the file given with `-f`, and `-a` runs all tests.
`results/scripts/` has scripts to run Dieharder and to build and run TestU01 SmallCrush.

## Results of statistical tests
- [Dieharder results](./results/Dieharder/Dieharder_results.md)
- TestU01 and NIST: not run

## Dependencies
* python 3.6+
* cython>=0.29.26 (only to build the Cython module)
* numpy>=1.19.5
* matplotlib>=3.3.4
* setuptools (only to build the Cython module)

## How to cite
See [`CITATION.cff`](CITATION.cff), or use "Cite this repository" on GitHub.

## License
The code is licensed under the GNU General Public License v3.0 or later
(see [`LICENSE`](LICENSE)). The report
[`Report_on_failing_values.pdf`](Report_on_failing_values.pdf) and the eigenvalue plots in
`images/` are licensed under the Creative Commons Attribution 4.0 International licence
(CC BY 4.0, see [`LICENSE-CC-BY-4.0`](LICENSE-CC-BY-4.0)).

## AI assistance
The 2026 material for release 1.0.0 (the diagnostic script `check_float_generator.py`, the
fixes to the Cython build, the fixed seed, and this README, CITATION.cff and the notes on the
Dieharder results) was prepared with the help of Claude (Anthropic) and reviewed by the author.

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
- [7] Konstantin Savvidy, The MIXMAX random number generator, Computer Physics Communications (2015), [(DOI)](https://doi.org/10.1016/j.cpc.2015.06.003), [(arxiv)](https://arxiv.org/abs/1403.5355).
