"""
Tests of skipping ahead (src/integer_code/skip.py, [1] eq. 12): against plain iteration,
against the dense matrix power A^S mod p, and against the periods found by period.py.
"""

import random

import pytest

from integer_code.mixmax_int import P, PARAMETERS, MixMax, exact_matrix, multiply, seed_vector
from integer_code.period import q_value
from integer_code.skip import skip_polynomial, skip_state

try:
    from integer_code.mixmax_int_fast import MixMaxFast
except ImportError:                       # the Cython module is not built
    MixMaxFast = None


def iterate(a, s, m, S):
    for _ in range(S):
        a = multiply(a, s, m)
    return a


def mat_mul(A, B):
    n = len(A)
    Bt = list(zip(*B))
    return [[sum(x * y for x, y in zip(row, col)) % P for col in Bt] for row in A]


def mat_pow(A, e):
    n = len(A)
    R = [[int(i == j) for j in range(n)] for i in range(n)]
    A = [[x % P for x in row] for row in A]
    while e:
        if e & 1:
            R = mat_mul(R, A)
        A = mat_mul(A, A)
        e >>= 1
    return R


@pytest.mark.parametrize("name", list(PARAMETERS))
def test_skip_equals_iteration(name):
    N, s, m = PARAMETERS[name]
    a = seed_vector(7, N)
    for S in (0, 1, 2, 3, N - 1, N, N + 1, 2 * N + 3, 500):
        assert skip_state(a, s, m, S) == iterate(a, s, m, S), S


@pytest.mark.parametrize("name", ["N8", "N17", "N40"])
def test_skip_equals_the_dense_matrix_power(name):
    N, s, m = PARAMETERS[name]
    A = exact_matrix(N, s, m)
    a = seed_vector(3, N)
    for S in (10 ** 30 + 7, 2 ** 200 - 1):
        As = mat_pow(A, S)
        expected = [sum(x * y for x, y in zip(row, a)) % P for row in As]
        assert skip_state(a, s, m, S) == expected


@pytest.mark.parametrize("name", ["N8", "N60", "N256"])
def test_skips_add(name):
    N, s, m = PARAMETERS[name]
    rng = random.Random(name)
    a = seed_vector(5, N)
    S1, S2 = rng.getrandbits(300), rng.getrandbits(1000)
    assert skip_state(skip_state(a, s, m, S1), s, m, S2) == skip_state(a, s, m, S1 + S2)


def test_skip_polynomial_of_small_steps_is_x_to_the_S():
    N, s, m = PARAMETERS["N17"]
    for S in range(N):
        e = skip_polynomial(N, s, m, S)
        assert e == [int(i == S) for i in range(N)]


# The periods of results/period/period_report.txt: skipping by q and by q / (q / period)
# returns to the same state; skipping by half of that does not, because the power of 2 in
# the period is known exactly for these sets.
@pytest.mark.parametrize("name,q_over_period", [
    ("N8", 4), ("N17", 1), ("N40", 1), ("N60", 1), ("N96", 3), ("N120", 64)])
def test_skipping_by_the_period(name, q_over_period):
    N, s, m = PARAMETERS[name]
    q = q_value(N)
    a = seed_vector(11, N)
    assert skip_state(a, s, m, q) == a
    assert skip_state(a, s, m, q // q_over_period) == a
    assert skip_state(a, s, m, q // (2 * q_over_period)) != a


def test_generator_skip_equals_repeated_iterate():
    for name in ("N8", "N240"):
        for S in (0, 1, 2, 5, 37):
            g1 = MixMax.from_name(name, seed=9)
            g2 = MixMax.from_name(name, seed=9)
            g1.next_int()                       # also from the middle of a state vector
            g2.next_int()
            g1.skip(S)
            for _ in range(S):
                g2.iterate()
            assert g1.state == g2.state
            assert g1.ints(3 * g1.N) == g2.ints(3 * g2.N)


def test_skip_of_a_fresh_generator_skips_outputs():
    N = PARAMETERS["N17"][0]
    g1 = MixMax.from_name("N17", seed=4)
    g2 = MixMax.from_name("N17", seed=4)
    g1.skip(6)
    g2.ints(5 * (N - 1))                        # 5 states used up; the 6th is iterated by skip
    g2.iterate()
    assert g1.ints(50) == g2.ints(50)


def test_negative_skip_is_refused():
    g = MixMax.from_name("N8")
    with pytest.raises(ValueError):
        g.skip(-1)


@pytest.mark.skipif(MixMaxFast is None, reason="the Cython module is not built")
def test_fast_generator_skip_equals_slow():
    for name in ("N8", "N256"):
        for S in (1, 3, 2 ** 100 + 1):
            slow = MixMax.from_name(name, seed=2)
            fast = MixMaxFast.from_name(name, seed=2)
            slow.skip(S)
            fast.skip(S)
            assert fast.state == slow.state
            assert list(fast.ints(1000)) == slow.ints(1000)
