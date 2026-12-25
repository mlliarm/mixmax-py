"""
Tests of the period checks (src/integer_code/period.py): each step is compared with a
brute-force computation for small primes p, and the results with the values published in
K. Savvidy, Comput. Phys. Commun. (2015), Table 1, and K. Savvidy, G. Savvidy, Chaos,
Solitons & Fractals (2016), Table 3.
"""

import itertools
import math
import random

import pytest

from integer_code.mixmax_int import P, PARAMETERS, characteristic_polynomial, exact_matrix, multiply
from integer_code.period import (PolyRing, berlekamp_massey, characteristic_polynomial_mod,
                                 cyclotomic, divisors, evaluate, factor_cyclotomic_value,
                                 is_irreducible, is_probable_prime, period, poly_gcd,
                                 prove_prime, q_value, PAPER_TABLE_1)

SMALL_PRIMES = (3, 5, 7, 11, 13)


def det_mod(M, p):
    """Determinant modulo p by Gaussian elimination."""
    M = [[x % p for x in row] for row in M]
    n, det = len(M), 1
    for c in range(n):
        piv = next((r for r in range(c, n) if M[r][c]), None)
        if piv is None:
            return 0
        if piv != c:
            M[c], M[piv] = M[piv], M[c]
            det = -det
        det = det * M[c][c] % p
        inv = pow(M[c][c], p - 2, p)
        for r in range(c + 1, n):
            f = M[r][c] * inv % p
            if f:
                M[r] = [(a - f * b) % p for a, b in zip(M[r], M[c])]
    return det % p


def naive_mulmod(a, b, f, p):
    N = len(f) - 1
    c = [0] * (2 * N - 1)
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            c[i + j] += ai * bj
    for i in range(2 * N - 2, N - 1, -1):
        t = c[i] % p
        c[i] = 0
        for j in range(N + 1):
            c[i - N + j] -= t * f[j]
    return [x % p for x in c[:N]]


def poly_rem(f, g, p):
    f = list(f)
    inv = pow(g[-1], p - 2, p)
    while len(f) >= len(g):
        c = f[-1] * inv % p
        k = len(f) - len(g)
        for j, gj in enumerate(g):
            f[k + j] = (f[k + j] - c * gj) % p
        while f and f[-1] == 0:
            f.pop()
    return f


def brute_force_irreducible(f, p):
    """No monic divisor of degree 1 ... deg(f)/2."""
    N = len(f) - 1
    for k in range(1, N // 2 + 1):
        for low in itertools.product(range(p), repeat=k):
            if not poly_rem(f, list(low) + [1], p):
                return False
    return True


def brute_force_period(N, s, m, p, a):
    start, t = list(a), 0
    while True:
        a = multiply(a, s, m, p)
        t += 1
        if a == start:
            return t


# Integers and polynomials


def test_cyclotomic_polynomials():
    assert cyclotomic(1) == (-1, 1)
    assert cyclotomic(2) == (1, 1)
    assert cyclotomic(4) == (1, 0, 1)
    assert cyclotomic(6) == (1, -1, 1)
    assert cyclotomic(12) == (1, 0, -1, 0, 1)
    for n in range(1, 61):
        for t in (2, 3, 10):
            assert math.prod(evaluate(cyclotomic(d), t) for d in divisors(n)) == t ** n - 1


@pytest.mark.parametrize("name", list(PARAMETERS))
def test_q_is_the_product_of_cyclotomic_values(name):
    N = PARAMETERS[name][0]
    q = q_value(N)
    assert q == sum(P ** i for i in range(N))
    assert q == math.prod(evaluate(cyclotomic(d), P) for d in divisors(N) if d > 1)


def test_berlekamp_massey_finds_fibonacci():
    for p in (7, 101, P):
        u = [0, 1]
        for _ in range(20):
            u.append((u[-1] + u[-2]) % p)
        assert berlekamp_massey(u, p) == [p - 1, p - 1, 1]        # x^2 - x - 1


@pytest.mark.parametrize("N", list(range(4, 41)) + [64, 120, 256])
def test_characteristic_polynomial_agrees_with_the_paper_recursion(N):
    """m = 1: Berlekamp-Massey against [1] eqs. 10-11."""
    for s in (0, 1, -1, 6, 487013230256099064):
        expected = [c % P for c in characteristic_polynomial(N, s)]
        assert characteristic_polynomial_mod(N, s, 1) == expected


@pytest.mark.parametrize("p", (P, 101, 7))
def test_characteristic_polynomial_agrees_with_determinants(p):
    """det(x I - A) at N + 1 points determines the polynomial of degree N."""
    rng = random.Random(p)
    for N in range(3, 11):
        for s, m in ((0, 1), (rng.randrange(p), rng.randrange(p)), (-1, 2 ** 53 + 1)):
            f = characteristic_polynomial_mod(N, s, m, p)
            if len(f) - 1 < N:                    # possible only if P(x) is reducible
                assert p != P
                continue
            A = exact_matrix(N, s, m)
            for x0 in range(min(N + 1, p)):
                M = [[(x0 if i == j else 0) - A[i][j] for j in range(N)] for i in range(N)]
                assert evaluate(f, x0) % p == det_mod(M, p)


@pytest.mark.parametrize("p", (P, 13, 5))
def test_ring_operations(p):
    rng = random.Random(p)
    for N in (1, 2, 3, 8, 17, 40):
        f = [rng.randrange(p) for _ in range(N)] + [1]
        if f[0] == 0:
            f[0] = 1
        R = PolyRing(f, p)
        a = [rng.randrange(p) for _ in range(N)]
        b = [rng.randrange(p) for _ in range(N)]
        assert R.mul(a, b) == naive_mulmod(a, b, f, p)
        assert R.sqr(a) == naive_mulmod(a, a, f, p)
        e = rng.randrange(1, 10 ** 6)
        expected = R.one
        for bit in bin(e)[2:]:
            expected = naive_mulmod(expected, expected, f, p)
            if bit == "1":
                expected = naive_mulmod(expected, a, f, p)
        assert R.pow(a, e) == expected
        assert R.frobenius(a) == R.pow(a, p)
        assert R.mul(R.inverse_of_x(), R.x) == R.one


def test_gcd():
    p = 13
    f = [1, 2, 1]                     # (x + 1)^2
    g = [1, 1]                        # x + 1
    assert poly_gcd(f, g, p) == [1, 1]
    assert poly_gcd([1, 0, 1], [p - 1, 1], p) == [1]


@pytest.mark.parametrize("p", (3, 5, 7))
def test_irreducibility_against_brute_force(p):
    for N in (2, 3, 4):
        for low in itertools.product(range(p), repeat=N):
            if low[0] == 0:
                continue
            f = list(low) + [1]
            assert is_irreducible(f, p) == brute_force_irreducible(f, p), f


def test_prove_prime():
    # above 3.3e24 the proof factors n - 1 with sympy; without it prove_prime returns None
    pytest.importorskip("sympy")
    assert prove_prime(2 ** 61 - 1) is True
    assert prove_prime(2 ** 89 - 1) is True
    assert prove_prime(2 ** 127 - 1) is True
    assert prove_prime((2 ** 89 - 1) * (2 ** 61 - 1)) is False
    # composite, but a strong pseudoprime to the 13 smallest prime bases
    psi13 = 3317044064679887385961981
    assert psi13 == 1287836182261 * 2575672364521
    assert prove_prime(psi13) is False
    assert prove_prime(psi13 - 2) is is_probable_prime(psi13 - 2)


# Period


@pytest.mark.parametrize("p", SMALL_PRIMES)
def test_period_against_brute_force(p):
    """For every irreducible case, the computed period is exact (q is fully factored for a
    small p) and equals the period found by iterating the recursion from three seeds."""
    rng = random.Random(p)
    checked = 0
    for N in (3, 4):
        if p ** N > 3000:
            continue
        for s in range(p):
            for m in range(1, p):
                res = period(N, s, m, p)
                if not res["irreducible"]:
                    continue
                assert res["x_to_q_is_one"]
                assert "period" in res
                assert res["period"] * res["q_over_period"] == q_value(N, p)
                for _ in range(3):
                    a = [rng.randrange(p) for _ in range(N)]
                    if not any(a):
                        a[0] = 1
                    assert brute_force_period(N, s, m, p, a) == res["period"]
                checked += 1
    assert checked > 0


def test_no_period_is_reported_for_a_reducible_characteristic_polynomial():
    reducible = 0
    for s, m in itertools.product(range(5), range(1, 5)):
        res = period(3, s, m, 5)
        if not res["irreducible"]:
            assert "period" not in res
            reducible += 1
    assert reducible > 0


@pytest.mark.parametrize("d", (2, 3, 4, 5, 8, 10, 17))
def test_factors_of_cyclotomic_values(d):
    factors, cof, status, bound = factor_cyclotomic_value(d, P, 10 ** 5, 2)
    n = evaluate(cyclotomic(d), P)
    assert math.prod(r ** e for r, e in factors) * cof == n
    for r, e in factors:
        assert is_probable_prime(r)
        assert r % d == 1 or d % r == 0
    if cof > 1:
        assert all(cof % l for l in range(d + 1, min(bound, 10 ** 4), d))


# Published values

@pytest.mark.parametrize("N,s,ratio", [row for row in PAPER_TABLE_1 if row[0] <= 44])
def test_period_fractions_of_the_2015_paper(N, s, ratio):
    res = period(N, s, 1, trial_k=10 ** 5, prove_seconds=2)
    assert res["irreducible"]
    assert res["q_over_period_known"] == ratio
    assert all(res["cofactor_divides_period"].values())


# [2] Table 3 and [1] Table 1: log10 q
PAPER_LOG10_Q = {"N8": 129, "N17": 294, "N40": 716, "N60": 1083, "N96": 1745,
                 "N120": 2185, "N240": 4389, "N256": 4682, "N256-large-s": 4682}


@pytest.mark.parametrize("name", list(PAPER_LOG10_Q))
def test_log10_q_matches_the_papers(name):
    # The papers round inconsistently (N96: 1744.47 is given as 1745; N256: 4682.52 as 4682).
    assert abs(math.log10(q_value(PARAMETERS[name][0])) - PAPER_LOG10_Q[name]) < 1
