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

# cython: language_level=3, boundscheck=False, wraparound=False, cdivision=True

"""
Fast version of mixmax_int.MixMax: the same generator, the same seeding and the same
outputs, in 64-bit C arithmetic. See mixmax_int.py for the algorithm and its sources.
The tests check that both versions give identical sequences.
"""

import numpy as np
from libc.stdint cimport uint64_t, uint32_t
from libc.stdlib cimport malloc, free

from .mixmax_int import P as _P, PARAMETERS, seed_vector

cdef extern from *:
    """
    #include <stdint.h>
    #define MIXMAX_P ((((uint64_t)1) << 61) - 1)

    /* x mod p for x < 2^64, with p = 2^61 - 1 the Mersenne prime: 2^61 = 1 mod p. */
    static inline uint64_t mixmax_reduce(uint64_t x) {
        x = (x & MIXMAX_P) + (x >> 61);          /* < 2^61 + 8 */
        return x >= MIXMAX_P ? x - MIXMAX_P : x;
    }

    /* (a + b) mod p for a, b < p */
    static inline uint64_t mixmax_addmod(uint64_t a, uint64_t b) {
        return mixmax_reduce(a + b);
    }

    /* (a * b) mod p for a, b < p, with a 128-bit product (gcc, clang) */
    static inline uint64_t mixmax_mulmod(uint64_t a, uint64_t b) {
        unsigned __int128 t = (unsigned __int128)a * b;          /* < 2^122 */
        uint64_t lo = (uint64_t)t & MIXMAX_P;                     /* < 2^61 */
        uint64_t hi = (uint64_t)(t >> 61);                         /* < 2^61 */
        return mixmax_reduce(lo + hi);
    }
    """
    uint64_t mixmax_reduce(uint64_t x) nogil
    uint64_t mixmax_addmod(uint64_t a, uint64_t b) nogil
    uint64_t mixmax_mulmod(uint64_t a, uint64_t b) nogil

P = _P


cdef class MixMaxFast:
    """
    The MIXMAX generator A(N, s, m) modulo p = 2^61 - 1, in C. Same interface and the
    same sequence as mixmax_int.MixMax; ints(), floats() and uint32s() return numpy arrays.
    """
    cdef readonly int N
    cdef readonly object s, m
    cdef uint64_t s_mod, m_mod
    cdef uint64_t* a
    cdef int index

    def __cinit__(self, int N, s, m, seed=1):
        if N < 3:
            raise ValueError("N must be at least 3")
        self.a = <uint64_t*> malloc(N * sizeof(uint64_t))
        if self.a == NULL:
            raise MemoryError()

    def __init__(self, int N, s, m, seed=1):
        self.N, self.s, self.m = N, s, m
        self.s_mod = s % _P
        self.m_mod = m % _P
        if isinstance(seed, int):
            state = seed_vector(seed, N)
        else:
            state = [int(x) % _P for x in seed]
            if len(state) != N:
                raise ValueError(f"the seed vector must have N = {N} components")
            if not any(state):
                raise ValueError("the seed vector must not be zero modulo p")
        cdef int i
        for i in range(N):
            self.a[i] = state[i]
        self.index = N                      # iterate before the first output

    def __dealloc__(self):
        free(self.a)

    @classmethod
    def from_name(cls, name, seed=1):
        N, s, m = PARAMETERS[name]
        return cls(N, s, m, seed)

    @property
    def state(self):
        return [self.a[i] for i in range(self.N)]

    cdef inline void _iterate(self) noexcept nogil:
        cdef int i
        cdef uint64_t total = 0, prev, b = 0, ai
        cdef uint64_t a1 = self.a[1]
        for i in range(self.N):
            total = mixmax_addmod(total, self.a[i])
        prev = total
        self.a[0] = total
        for i in range(1, self.N):
            ai = self.a[i]
            prev = mixmax_addmod(mixmax_addmod(prev, mixmax_mulmod(self.m_mod, b)), ai)
            self.a[i] = prev
            b = mixmax_addmod(b, ai)
        if self.s_mod != 0:
            self.a[2] = mixmax_addmod(self.a[2], mixmax_mulmod(self.s_mod, a1))
        self.index = 1                      # component 0 is not output

    def iterate(self):
        self._iterate()

    def skip(self, S):
        """Advance the state by S steps, with the same effect as S calls to iterate()
        (see MixMax.skip and skip.py)."""
        if S < 0:
            raise ValueError("the number of steps must not be negative")
        if S == 0:
            return
        from .skip import skip_state
        new = skip_state(self.state, self.s, self.m, S)
        cdef int i
        for i in range(self.N):
            self.a[i] = new[i]
        self.index = 1                      # as after iterate()

    cdef inline uint64_t _next(self) noexcept nogil:
        if self.index == self.N:
            self._iterate()
        self.index += 1
        return self.a[self.index - 1]

    def next_int(self):
        return self._next()

    def next_float(self):
        return <double>(self._next() >> 8) * (1.0 / 9007199254740992.0)    # 2^-53

    def next_uint32(self):
        return <uint32_t>(self._next() >> 29)

    def ints(self, Py_ssize_t n):
        out = np.empty(n, dtype=np.uint64)
        cdef uint64_t[::1] view = out
        cdef Py_ssize_t k
        with nogil:
            for k in range(n):
                view[k] = self._next()
        return out

    def floats(self, Py_ssize_t n):
        out = np.empty(n, dtype=np.float64)
        cdef double[::1] view = out
        cdef Py_ssize_t k
        with nogil:
            for k in range(n):
                view[k] = <double>(self._next() >> 8) * (1.0 / 9007199254740992.0)
        return out

    def uint32s(self, Py_ssize_t n):
        out = np.empty(n, dtype=np.uint32)
        cdef uint32_t[::1] view = out
        cdef Py_ssize_t k
        with nogil:
            for k in range(n):
                view[k] = <uint32_t>(self._next() >> 29)
        return out
