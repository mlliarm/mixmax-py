###########################################################################################
#
# mixmax-py - construction and spectral analysis of the MIXMAX C-system matrices A(N,s,m).
#
# Copyright (C) 2026  Michail Liarmakopoulos <mlliarm@yandex.com>
# Written with Claude (Anthropic) under the author's direction; see "AI assistance" in README.md.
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
Skipping ahead in the MIXMAX sequence, from [1] eqs. 5, 6 and 12 (see mixmax_int.py for
the references).

The characteristic polynomial P(x) of A satisfies P(A) = 0 (Cayley-Hamilton), so for any
number of steps S >= 0

    A^S = E(A),   E(x) = x^S mod P(x) = e_0 + e_1 x + ... + e_(N-1) x^(N-1)    ([1] eqs. 5-6)

and therefore

    a(t + S) = A^S a(t) = sum_i e_i A^i a(t) = sum_i e_i a(t + i)               ([1] eq. 12).

Computing E(x) by exponentiation modulo P(x) costs O(N^2 log S) operations; applying it
costs O(N^2): the N states a(t), ..., a(t + N - 1) by the O(N) multiplication, and their
linear combination. A^S itself is never formed. [1] precomputes E(x) for S = 2^j and
adds skips; here E(x) is computed directly for each S, which is of the same order.

P(x) is computed as in period.py. Skipping needs all of P(x); it is used only when the
Berlekamp-Massey algorithm returns degree N, which holds for every parameter set of the
papers (their characteristic polynomials are irreducible).
"""

import functools

from .mixmax_int import P, multiply
from .period import PolyRing, characteristic_polynomial_mod


@functools.lru_cache(maxsize=32)
def _ring(N: int, s: int, m: int) -> PolyRing:
    f = characteristic_polynomial_mod(N, s, m)
    if len(f) != N + 1:
        raise ValueError("the characteristic polynomial could not be determined "
                         "(it is reducible for these parameters)")
    return PolyRing(f, P)


def skip_polynomial(N: int, s: int, m: int, S: int) -> list:
    """The coefficients e_0 ... e_(N-1) of E(x) = x^S mod P(x)."""
    if S < 0:
        raise ValueError("the number of steps must not be negative")
    R = _ring(N, s, m)
    return R.pow(R.x, S)


def apply_polynomial(e: list, a: list, s: int, m: int) -> list:
    """E(A) a = sum_i e_i A^i a mod p, by the O(N) multiplication."""
    N = len(a)
    out = [0] * N
    v = list(a)
    for i, ei in enumerate(e):
        if ei:
            out = [o + ei * x for o, x in zip(out, v)]
        if i < N - 1:
            v = multiply(v, s, m)
    return [o % P for o in out]


def skip_state(a: list, s: int, m: int, S: int) -> list:
    """A^S a mod p for a state vector a of N integers, in O(N^2 log S) operations."""
    return apply_polynomial(skip_polynomial(len(a), s, m, S), a, s, m)
