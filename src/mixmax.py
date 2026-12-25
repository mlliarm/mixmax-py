###########################################################################################
#
# mixmax-py - construction and spectral analysis of the MIXMAX C-system matrices A(N,s,m).
#
# Copyright (C) 2019-2026  Michail Liarmakopoulos <mlliarm@yandex.com>
# Written in 2025 with the help of AI (the commits record GitHub Copilot), edited with Claude
# (Anthropic) in 2026; see "AI assistance" in README.md.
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

import numpy as np
from python_code.create_matrix1 import create_matrix_three_params as create_matrix
try:
    from cython_code.create_matrix_fast3 import create_matrix_three_params as create_matrix_fast
except ImportError:
    # The Cython module is not built: fall back to the (slower) pure Python version.
    create_matrix_fast = create_matrix

class MixMaxPRNG:
    """
    An experimental floating-point generator built on the MIXMAX matrix A(N,s,m).

    Each call to next() applies the C-system operator A(N,s,m) to the state vector on
    the N-dimensional unit torus, in float64 arithmetic, and returns the first component.

    This is NOT the MIXMAX generator of Savvidy & Savvidy. MIXMAX uses exact integer
    arithmetic modulo the prime 2**61 - 1, updates the state in O(N) operations and
    outputs all N components. This class uses floating-point arithmetic, so rounding errors
    are amplified by the hyperbolic dynamics within a few steps, and the sequence it
    produces follows the rounding, not the true orbit on the torus. It fails statistical
    test suites and must not be used where good random numbers matter.
    See check_float_generator.py and the README.

    Parameters:
        N (int): The size of the state vector and matrix dimensions.
        s (int): The "magic" parameter of A(N,s,m) (for example 0 or -1).
        m (int): The third parameter of A(N,s,m). With m = 1, A(N,s,1) = A(N,s).
        seed (list[float], optional): Initial state vector. If None, a random state is generated.

    Usage example:
        >>> prng = MixMaxPRNG(N=5, s=3, m=7, seed=[0.1, 0.2, 0.3, 0.4, 0.5])
        >>> random_number = prng.next()
        >>> print(random_number)
    """
    def __init__(self, N, s, m, seed=None):
        self.N = N
        self.s = s
        self.m = m
        #self.A = create_matrix(N,s,m)
        self.A = np.asarray(create_matrix_fast(N,s,m))
        self.state = np.random.rand(N) if seed is None else np.array(seed) % 1.0

    def next(self):
        self.state = np.dot(self.A, self.state) % 1.0
        return self.state[0]
