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
The MIXMAX generator in exact integer arithmetic modulo the prime p = 2^61 - 1.

Written from the two papers only:

[1] K. Savvidy, The MIXMAX random number generator, Comput. Phys. Commun. (2015),
    doi:10.1016/j.cpc.2015.06.003, arXiv:1403.5355 (equation numbers here follow the
    journal version; the arXiv version numbers eqs. 8-12 as 11-15)
[2] K. Savvidy, G. Savvidy, Spectrum and entropy of C-systems. MIXMAX random number
    generator, Chaos, Solitons & Fractals (2016), doi:10.1016/j.chaos.2016.05.003,
    arXiv:1510.06274

The state is a vector a of N integers in [0, p). One step of the generator is the
multiplication a' = A(N,s,m) a mod p ([1] eq. 4, [2] eq. 4.14), where A(N,s,m) is the
matrix of [2] eq. 3.12 (with m = 1 it is the matrix A(N,s) of [1] eq. 2). Indices are
0-based here; the papers count from 1, so their entry A_32 = m + 2 + s is A[2][1] here.

O(N) multiplication. Subtracting row i-1 of A(N,s,m) from row i (i >= 1, ignoring s for
now), the coefficients of a_1 ... a_{i-1} each grow by m, the coefficient of a_i grows
from 1 to 2, and all others cancel. So, with the partial sums b_{i-1} = a_1 + ... + a_{i-1},

    a'_0 = a_0 + a_1 + ... + a_{N-1}
    a'_i = a'_{i-1} + m b_{i-1} + a_i            for i = 1 ... N-1
    a'_2 = a'_2 + s a_1                          (the "magic" entry, applied last)

all modulo p. With m = 1 this is [1] eqs. 8-9, whose indices are one higher: their a_i
and b_i are a_{i-1} and b_{i-1} here, and their eq. 9 must be read with a'_{i-1}, not a_{i-1}.
The tests check it against the dense matrix product.

The following are choices of this implementation, not prescribed by the papers:
  * Seeding: an integer seed is expanded to N state components with SHA-256; a state
    vector (N integers, not all zero modulo p) can also be given directly.
  * The state is multiplied by A once before the first output, so the seed vector itself
    is never output.
  * Every iteration outputs components 1 ... N-1 of the new state vector, in order;
    component 0 (component 1 in the numbering of the papers and of the report) is not
    output. Rows 0 and 1 of A differ only in column 1, so
    a'_1 = a'_0 + a_1: if a'_0 were output too, the output sequence would satisfy the
    three-term relation x_t = x_{t-1} + x_{t-N}, the structure of a lagged Fibonacci
    generator with lags 1 and N. With all N components output, N = 8 failed 15 of the 144
    statistics of TestU01 Crush (Gap: chi-square 18267 for 106 degrees of freedom). Run on
    its own, the same Gap test gives chi-square 18283 with component 0 in the output and
    125 (p = 0.10) without it.
  * next_float() returns the 53 most significant of the 61 bits of a_i as a double in
    [0, 1): (a_i >> 8) * 2^-53, which is exact; next_uint32() returns the 32 most
    significant bits, a_i >> 29. (Dividing by p in floating point instead could round
    a_i = p - 1 up to exactly 1.0.)
"""

import hashlib

P = (1 << 61) - 1
"""The modulus, the Mersenne prime 2^61 - 1 ([1] section 3, [2] section 4)."""

PARAMETERS = {
    # name: (N, s, m)
    # [2] Table 3: the three-parameter family A(N, s, m), with m = 2^k + 1
    "N8": (8, 0, 2**53 + 1),
    "N17": (17, 0, 2**36 + 1),
    "N40": (40, 0, 2**42 + 1),
    "N60": (60, 0, 2**52 + 1),
    "N96": (96, 0, 2**55 + 1),
    "N120": (120, 1, 2**51 + 1),
    "N240": (240, 487013230256099140, 2**51 + 1),
    # [1] Table 1 and [2] Table 1: the two-parameter family A(N, s), m = 1
    "N256": (256, -1, 1),
    "N256-large-s": (256, 487013230256099064, 1),
}
"""Parameter sets (N, s, m) given in the papers. [2] calls N = 240 the best of Table 3."""


def exact_matrix(N: int, s: int, m: int) -> list:
    """
    The matrix A(N, s, m) of [2] eq. 3.12 as a list of lists of Python integers (not
    reduced modulo p). With m = 1 this is A(N, s) of [1] eq. 2.
    """
    if N < 3:
        raise ValueError("N must be at least 3")
    A = [[1] * N for _ in range(N)]
    for i in range(1, N):
        A[i][i] = 2
        for j in range(1, i):
            A[i][j] = (i - j) * m + 2
    A[2][1] += s
    return A


def dense_multiply(A: list, a: list) -> list:
    """A a mod p with exact integers, O(N^2): the reference for the O(N) multiplication."""
    return [sum(Aij * aj for Aij, aj in zip(row, a)) % P for row in A]


def multiply(a: list, s: int, m: int, p: int = P) -> list:
    """
    A(N, s, m) a mod p in O(N) operations, for a list a of N integers in [0, p).
    See the module docstring for the derivation. The modulus is p = 2^61 - 1 unless
    another prime is given (the period checks use small primes in their tests).
    """
    N = len(a)
    if N < 3:
        raise ValueError("N must be at least 3")
    s %= p
    m %= p
    new = [0] * N
    prev = sum(a) % p
    new[0] = prev
    b = 0                                   # b = a_1 + ... + a_{i-1}
    for i in range(1, N):
        ai = a[i]
        prev = (prev + m * b + ai) % p
        new[i] = prev
        b = (b + ai) % p
    if s:
        new[2] = (new[2] + s * a[1]) % p
    return new


def _poly_add(f: list, g: list) -> list:
    n = max(len(f), len(g))
    return [(f[i] if i < len(f) else 0) + (g[i] if i < len(g) else 0) for i in range(n)]


def _poly_mul(f: list, g: list) -> list:
    out = [0] * (len(f) + len(g) - 1)
    for i, fi in enumerate(f):
        for j, gj in enumerate(g):
            out[i + j] += fi * gj
    return out


def characteristic_polynomial(N: int, s: int) -> list:
    """
    The characteristic polynomial P_N(x) = det(x I - A(N, s)) of the two-parameter matrix
    (m = 1), from the recursion of [1] eqs. 10-11, for N >= 4:

        M_0 = 1,  M_1 = 2x,  M_2 = 3x^2 + x,  M_j = 2x M_{j-1} + (1 - x) x M_{j-2}
        P_N(x) = -x [ (2x + s) M_{N-3} + (1 - x)(x + s) M_{N-4} ] + (x - 1)^N

    Returns the integer coefficients [c_0, c_1, ..., c_N] of c_0 + c_1 x + ... + c_N x^N.
    """
    if N < 4:
        raise ValueError("the recursion of [1] eq. 11 needs N >= 4")
    M = [[1], [0, 2], [0, 1, 3]]
    for _ in range(3, N - 2):
        M.append(_poly_add(_poly_mul([0, 2], M[-1]), _poly_mul([0, 1, -1], M[-2])))
    bracket = _poly_add(_poly_mul([s, 2], M[N - 3]), _poly_mul(_poly_mul([1, -1], [s, 1]), M[N - 4]))
    x_minus_1_to_N = [1]
    for _ in range(N):
        x_minus_1_to_N = _poly_mul(x_minus_1_to_N, [-1, 1])
    return _poly_add([-c for c in _poly_mul([0, 1], bracket)], x_minus_1_to_N)


def seed_vector(seed: int, N: int) -> list:
    """
    Expand an integer seed to a state vector of N integers in [0, p) with SHA-256.
    This is a choice of this implementation; the papers only require a nonzero vector.
    """
    vector = []
    for i in range(N):
        digest = hashlib.sha256(f"mixmax-py/seed/{seed}/{i}".encode()).digest()
        vector.append(int.from_bytes(digest[:8], "little") % P)
    if not any(vector):                     # probability about p^-N
        raise ValueError("seed gave the zero vector, choose another seed")
    return vector


class MixMax:
    """
    The MIXMAX generator A(N, s, m) in exact integer arithmetic modulo p = 2^61 - 1.

    Parameters:
        N, s, m (int): the parameters of the matrix A(N, s, m). See PARAMETERS for the
            values given in the papers; MixMax.from_name("N240", seed) uses them.
        seed (int or list of int): an integer, expanded with SHA-256, or a state vector
            of N integers that are not all zero modulo p.

    Usage example:
        >>> rng = MixMax.from_name("N240", seed=12345)
        >>> x = rng.next_float()          # in [0, 1), 53 random bits
        >>> k = rng.next_int()            # in [0, 2^61 - 2]
    """

    def __init__(self, N: int, s: int, m: int, seed=1):
        if N < 3:
            raise ValueError("N must be at least 3")
        self.N, self.s, self.m = N, s, m
        if isinstance(seed, int):
            state = seed_vector(seed, N)
        else:
            state = [int(x) % P for x in seed]
            if len(state) != N:
                raise ValueError(f"the seed vector must have N = {N} components")
            if not any(state):
                raise ValueError("the seed vector must not be zero modulo p")
        self._state = state
        self._index = N                     # all components used: iterate before output

    @classmethod
    def from_name(cls, name: str, seed=1) -> "MixMax":
        N, s, m = PARAMETERS[name]
        return cls(N, s, m, seed)

    @property
    def state(self) -> list:
        """A copy of the current state vector."""
        return list(self._state)

    def iterate(self) -> None:
        """Apply the matrix once: a <- A a mod p. The next output is the new a_1."""
        self._state = multiply(self._state, self.s, self.m)
        self._index = 1                     # component 0 is not output

    def skip(self, S: int) -> None:
        """
        Advance the state by S steps, with the same effect as S calls to iterate(), in
        O(N^2 log S) operations ([1] eq. 12; see skip.py). Each step gives N - 1 outputs,
        so from a fresh generator, skip(S) skips the first S (N - 1) outputs.
        """
        if S < 0:
            raise ValueError("the number of steps must not be negative")
        if S == 0:
            return
        from .skip import skip_state
        self._state = skip_state(self._state, self.s, self.m, S)
        self._index = 1                     # as after iterate()

    def next_int(self) -> int:
        """The next state component, an integer in [0, p - 1]."""
        if self._index == self.N:
            self.iterate()
        value = self._state[self._index]
        self._index += 1
        return value

    def next_float(self) -> float:
        """The 53 most significant bits of the next component, as a double in [0, 1)."""
        return (self.next_int() >> 8) * 2.0**-53

    def next_uint32(self) -> int:
        """The 32 most significant of the 61 bits of the next component."""
        return self.next_int() >> 29

    def ints(self, n: int) -> list:
        return [self.next_int() for _ in range(n)]

    def floats(self, n: int) -> list:
        return [self.next_float() for _ in range(n)]
