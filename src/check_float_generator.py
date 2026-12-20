###########################################################################################
#
# mixmax-py - construction and spectral analysis of the MIXMAX C-system matrices A(N,s,m).
#
# Copyright (C) 2019-2026  Michail Liarmakopoulos <mlliarm@yandex.com>
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.
#
###########################################################################################

"""
Two checks that show why the floating-point generator in mixmax.py is not MIXMAX
and why it fails the Dieharder tests.

1. Low bits: save_data.save_uint64_for_dieharder() turns each float output x in [0, 1)
   into int(x * 2**64). A float64 has 53 significant bits, and the reduction modulo 1
   after a dot product of size ~10**4 loses more. So the low bits of every 64-bit
   output are zero, and bit-level tests fail whatever the dynamics are.

2. Rounding: the operator A(N,s,m) is hyperbolic, so it amplifies a difference of one
   unit in the last place (1 ulp) of the state exponentially. After a few steps the
   computed sequence follows the rounding errors, not the true orbit on the torus.

Run from src/:  python3 check_float_generator.py [N s m]   (default: 256 -1 1)
"""

import sys
import numpy as np
from mixmax import MixMaxPRNG

SEED = 12345
SAMPLES = 5000


def trailing_zero_bits(value: int) -> int:
    return (value & -value).bit_length() - 1 if value else 64


def check_low_bits(N: int, s: int, m: int) -> None:
    rng = np.random.default_rng(SEED)
    prng = MixMaxPRNG(N, s, m, seed=rng.random(N))
    zeros = []
    for _ in range(SAMPLES):
        value = int(prng.next() * 2**64) & 0xFFFFFFFFFFFFFFFF
        zeros.append(trailing_zero_bits(value))
    A = prng.A
    print(f"Matrix A({N},{s},{m}): largest entry {A.max():.0f}, largest row sum {A.sum(axis=1).max():.0f}")
    print(f"Trailing zero bits in {SAMPLES} uint64 outputs: "
          f"minimum {min(zeros)}, median {int(np.median(zeros))}")
    print(f"  -> at most {64 - min(zeros)} of the 64 bits of each output can vary")


def check_rounding(N: int, s: int, m: int, max_steps: int = 100) -> None:
    rng = np.random.default_rng(SEED + 1)
    a = MixMaxPRNG(N, s, m, seed=rng.random(N))
    b = MixMaxPRNG(N, s, m, seed=a.state.copy())
    b.state[N // 2] = np.nextafter(b.state[N // 2], 1.0)   # change one component by 1 ulp
    for step in range(1, max_steps + 1):
        a.next()
        b.next()
        diff = np.abs(a.state - b.state)
        diff = np.minimum(diff, 1.0 - diff).max()            # distance on the torus
        if diff > 0.1:
            print(f"A difference of 1 ulp in the seed grows to {diff:.2f} after {step} steps")
            return
    print(f"A difference of 1 ulp in the seed stays below 0.1 for {max_steps} steps")


if __name__ == "__main__":
    if len(sys.argv) == 4:
        N, s, m = (int(x) for x in sys.argv[1:])
    else:
        N, s, m = 256, -1, 1
    check_low_bits(N, s, m)
    check_rounding(N, s, m)
