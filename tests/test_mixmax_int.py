"""
Tests of the exact integer MIXMAX in src/integer_code/mixmax_int.py.

The O(N) multiplication is checked against the dense matrix of the papers, and the
properties stated in the papers (det A = 1, the characteristic polynomial) are checked
against the matrix itself, with exact integer arithmetic.
"""

import random

import pytest

from integer_code.mixmax_int import (
    P, PARAMETERS, MixMax, characteristic_polynomial, dense_multiply, exact_matrix,
    multiply, seed_vector,
)

SMALL_CASES = [(N, s, m) for N in (3, 4, 5, 7, 10, 16)
               for s in (0, -1, 1, 6, -3, 10**16)
               for m in (1, 2, 3, 2**36 + 1, 2**53 + 1)]


def determinant(M):
    """Exact integer determinant (Bareiss fraction-free elimination)."""
    M = [row[:] for row in M]
    n, prev, sign = len(M), 1, 1
    for k in range(n - 1):
        if M[k][k] == 0:
            for r in range(k + 1, n):
                if M[r][k]:
                    M[k], M[r] = M[r], M[k]
                    sign = -sign
                    break
            else:
                return 0
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                M[i][j] = (M[i][j] * M[k][k] - M[i][k] * M[k][j]) // prev
        prev = M[k][k]
    return sign * M[-1][-1]


def evaluate(coefficients, x):
    return sum(c * x**k for k, c in enumerate(coefficients))


@pytest.mark.parametrize("N,s,m", list(PARAMETERS.values()) + SMALL_CASES)
def test_fast_multiplication_equals_dense_matrix(N, s, m):
    A = exact_matrix(N, s, m)
    rng = random.Random(N * 1000 + m % 997)
    vectors = [[rng.randrange(P) for _ in range(N)] for _ in range(3)]
    vectors += [[P - 1] * N]                                   # largest values
    vectors += [[int(i == k) for i in range(N)] for k in range(min(N, 4))]  # unit vectors
    for a in vectors:
        assert multiply(a, s, m) == dense_multiply(A, a)


def test_matrix_for_m_1_is_the_two_parameter_matrix():
    # [1] eq. 2: row i (from 1) is 1, i, i-1, ..., 3, 2, 1, ..., 1 and A_32 = 3 + s
    A = exact_matrix(6, -1, 1)
    assert A[0] == [1, 1, 1, 1, 1, 1]
    assert A[1] == [1, 2, 1, 1, 1, 1]
    assert A[2] == [1, 2, 2, 1, 1, 1]          # 3 + s with s = -1
    assert A[5] == [1, 6, 5, 4, 3, 2]


def test_matrix_agrees_with_the_floating_point_builder():
    from python_code.create_matrix1 import create_matrix_three_params
    for N, s, m in [(5, 0, 1), (8, -1, 1), (10, 6, 3), (12, 1, 7)]:
        assert create_matrix_three_params(N, s, m).tolist() == exact_matrix(N, s, m)


@pytest.mark.parametrize("N", range(3, 14))
def test_determinant_is_one(N):
    for s in (0, -1, 1, 6, 487013230256099140):
        for m in (1, 2, 5, 2**51 + 1):
            assert determinant(exact_matrix(N, s, m)) == 1


@pytest.mark.parametrize("N", range(4, 16))
@pytest.mark.parametrize("s", [0, -1, 1, 3, -7, 10**16])
def test_characteristic_polynomial_formula(N, s):
    # P_N(x) = det(x I - A(N, s)): two polynomials of degree N that agree at more than
    # N points are equal.
    coefficients = characteristic_polynomial(N, s)
    assert len(coefficients) == N + 1 and coefficients[-1] == 1
    A = exact_matrix(N, s, 1)
    for x in range(-2, N + 2):
        xI_minus_A = [[(x if i == j else 0) - A[i][j] for j in range(N)] for i in range(N)]
        assert evaluate(coefficients, x) == determinant(xI_minus_A)


def test_characteristic_polynomial_free_term_is_det():
    # [1]: P(0) = (-1)^N det A = (-1)^N
    for N in (4, 9, 256):
        assert characteristic_polynomial(N, -1)[0] == (-1) ** N


def test_outputs_are_components_1_to_N_minus_1_of_the_iterated_state():
    N, s, m = PARAMETERS["N17"]
    rng = MixMax(N, s, m, seed=42)
    a = seed_vector(42, N)
    outputs = rng.ints(3 * (N - 1))
    for k in range(3):
        a = multiply(a, s, m)
        assert outputs[k * (N - 1):(k + 1) * (N - 1)] == a[1:]


def test_no_lagged_fibonacci_relation_in_the_output():
    # With component 0 in the output, x_t = x_{t-1} + x_{t-N} would hold once per
    # iteration (a'_1 = a'_0 + a_1). Without it, the relation x_t = x_{t-1} + x_{t-L}
    # must not hold for any lag L near N.
    N, s, m = PARAMETERS["N8"]
    x = MixMax(N, s, m, seed=5).ints(200 * (N - 1))
    for lag in range(N - 2, N + 2):
        hits = sum((x[t - 1] + x[t - lag]) % P == x[t] for t in range(lag, len(x)))
        assert hits == 0


def test_same_seed_same_sequence_and_different_seeds_differ():
    assert MixMax.from_name("N240", 7).ints(500) == MixMax.from_name("N240", 7).ints(500)
    assert MixMax.from_name("N240", 7).ints(10) != MixMax.from_name("N240", 8).ints(10)


def test_seed_vector_is_accepted_and_reduced():
    rng = MixMax(8, 0, 2**53 + 1, seed=[1, 0, 0, 0, 0, 0, 0, P])   # P = 0 mod p
    assert rng.state == [1, 0, 0, 0, 0, 0, 0, 0]
    with pytest.raises(ValueError):
        MixMax(8, 0, 2**53 + 1, seed=[0] * 7 + [P])
    with pytest.raises(ValueError):
        MixMax(8, 0, 2**53 + 1, seed=[1] * 7)


def test_output_ranges():
    rng = MixMax.from_name("N8", 3)
    for _ in range(2000):
        assert 0 <= rng.next_int() < P
        assert 0.0 <= rng.next_float() < 1.0
        assert 0 <= rng.next_uint32() < 2**32


# The Cython version must give exactly the same sequences. Skipped if it is not built.
try:
    from integer_code.mixmax_int_fast import MixMaxFast
except ImportError:                                         # pragma: no cover
    MixMaxFast = None

needs_fast = pytest.mark.skipif(MixMaxFast is None, reason="Cython module not built")


@needs_fast
@pytest.mark.parametrize("name", list(PARAMETERS))
def test_fast_version_gives_the_same_sequence(name):
    slow, fast = MixMax.from_name(name, 2026), MixMaxFast.from_name(name, 2026)
    n = 5 * PARAMETERS[name][0] + 3
    assert fast.ints(n).tolist() == slow.ints(n)
    assert fast.floats(n).tolist() == slow.floats(n)
    assert fast.uint32s(n).tolist() == [slow.next_uint32() for _ in range(n)]
    assert [fast.next_int() for _ in range(7)] == slow.ints(7)
    assert fast.state == slow.state


@needs_fast
@pytest.mark.parametrize("N,s,m", SMALL_CASES)
def test_fast_version_small_cases(N, s, m):
    rng = random.Random(N + s % 1000 + m % 1000)
    seed = [rng.randrange(P) for _ in range(N)]
    assert MixMaxFast(N, s, m, seed).ints(10 * N).tolist() == MixMax(N, s, m, seed).ints(10 * N)


@needs_fast
def test_fast_version_extreme_states():
    # all components p - 1: the largest sums and products
    for name in ("N8", "N240", "N256"):
        N, s, m = PARAMETERS[name]
        seed = [P - 1] * N
        assert MixMaxFast(N, s, m, seed).ints(20 * N).tolist() == MixMax(N, s, m, seed).ints(20 * N)
