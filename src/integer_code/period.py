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
The period of the MIXMAX recursion a(t+1) = A(N,s,m) a(t) mod p, from the conditions of
[1] section 3 and [2] section 4 (see mixmax_int.py for the references).

Since det A = 1, the period of every trajectory divides q = (p^N - 1)/(p - 1) when the
characteristic polynomial P(x) = det(x I - A) is irreducible modulo p, and then

    period = q   if and only if   A^(q/r) != I for every prime r dividing q.

If P is irreducible, GF(p)[A] is a field with p^N elements, so A^k - I is either zero or
invertible: every nonzero seed then has the same period, the multiplicative order of A,
which is also the order of x modulo P(x). The steps below are all exact.

1. P(x): the Berlekamp-Massey algorithm finds the shortest linear recurrence of the
   sequence u_t = w . A^t a (2N terms, computed with the O(N) multiplication). It
   divides P; if it has degree N it is P. If its degree is below N, P is reducible
   (an irreducible P is the recurrence of every such sequence with a, w nonzero).
2. Irreducibility (Rabin's test): P of degree N is irreducible modulo p if and only if
   x^(p^N) = x mod P and gcd(x^(p^(N/r)) - x, P) = 1 for every prime r dividing N.
   The powers x^(p^i) are computed with the Frobenius map g(x) -> g(x)^p = g(x^p).
3. q = prod over d | N, d > 1 of Phi_d(p), with Phi_d the cyclotomic polynomials.
   Prime factors of Phi_d(p) are found by trial division: a prime l that divides
   Phi_d(p) and not d satisfies l = 1 (mod d), so only l = k d + 1 are tried, and the
   first l of this form that divides what is left is prime. What remains after the
   trial division (the cofactor) is proved prime if it is below the square of the
   trial bound or by Pocklington's theorem (when enough of c - 1 can be factored),
   and otherwise tested for compositeness.
4. For each prime r found, with r^a the exact power of r in q, the r-part of the
   period is r^k for the smallest k with (x^(q / r^a))^(r^k) = 1. For each cofactor c
   of Phi_d(p), x^(q/c) != 1 shows that c and the period share a prime factor, which
   is larger than the trial bound. x^(q/Phi_d(p)) is computed from the coefficients of
   the integer polynomial (t^N - 1)/((t - 1) Phi_d(t)) and the powers x^(p^i).

The period is then known exactly if q is fully factored, and otherwise bounded below
as in [1] eq. 7.
"""

import functools
import math
import sys
import time

from .mixmax_int import P, PARAMETERS, multiply, seed_vector


# Integers and integer polynomials ##########################################################

def prime_factors(n: int) -> list:
    """The distinct prime factors of a small positive integer, by trial division."""
    out, d = [], 2
    while d * d <= n:
        if n % d == 0:
            out.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        out.append(n)
    return out


def divisors(n: int) -> list:
    return [d for d in range(1, n + 1) if n % d == 0]


def _int_poly_mul(f: list, g: list) -> list:
    out = [0] * (len(f) + len(g) - 1)
    for i, fi in enumerate(f):
        if fi:
            for j, gj in enumerate(g):
                out[i + j] += fi * gj
    return out


def _int_poly_divexact(f: list, g: list) -> list:
    """f / g for integer polynomials, g monic, the division being exact."""
    f = list(f)
    n, k = len(f) - 1, len(g) - 1
    out = [0] * (n - k + 1)
    for i in range(n - k, -1, -1):
        c = f[i + k]
        out[i] = c
        if c:
            for j in range(k + 1):
                f[i + j] -= c * g[j]
    if any(f[:k]):
        raise ArithmeticError("division is not exact")
    return out


@functools.lru_cache(maxsize=None)
def cyclotomic(n: int) -> tuple:
    """Coefficients (constant term first) of the cyclotomic polynomial Phi_n(t)."""
    f = [-1] + [0] * (n - 1) + [1]                      # t^n - 1 = prod_{d | n} Phi_d(t)
    for d in divisors(n)[:-1]:
        f = _int_poly_divexact(f, list(cyclotomic(d)))
    return tuple(f)


def evaluate(f, t: int) -> int:
    out = 0
    for c in reversed(f):
        out = out * t + c
    return out


def q_value(N: int, p: int = P) -> int:
    """q = (p^N - 1)/(p - 1) = 1 + p + ... + p^(N-1)."""
    return (p ** N - 1) // (p - 1)


_MR_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41)
_MR_EXACT_BELOW = 3317044064679887385961981      # Sorenson and Webster (2017)


def _miller_rabin(n: int) -> bool:
    """Miller-Rabin to the first 13 prime bases: a proof of primality for n below
    3.3e24, and a probable-prime test above."""
    if n < 2:
        return False
    for b in _MR_BASES:
        if n % b == 0:
            return n == b
    d, r = n - 1, 0
    while d % 2 == 0:
        d //= 2
        r += 1
    for b in _MR_BASES:
        x = pow(b, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def is_probable_prime(n: int) -> bool:
    """Baillie-PSW (sympy's isprime) when sympy is available, else Miller-Rabin."""
    if n < _MR_EXACT_BELOW:
        return _miller_rabin(n)
    try:
        from sympy import isprime
        return bool(isprime(n))
    except ImportError:
        return _miller_rabin(n)


def _factor_with_timeout(n: int, seconds: int):
    """sympy's factorint(n), or None if sympy is missing or it takes too long."""
    try:
        from sympy import factorint
    except ImportError:
        return None
    import signal
    import threading
    if threading.current_thread() is not threading.main_thread():
        return factorint(n)

    def stop(signum, frame):
        raise TimeoutError
    old = signal.signal(signal.SIGALRM, stop)
    signal.alarm(seconds)
    try:
        return factorint(n)
    except TimeoutError:
        return None
    finally:
        signal.alarm(0)
        signal.signal(signal.SIGALRM, old)


def prove_prime(n: int, seconds: int = 60):
    """
    Pocklington's theorem, applied recursively: n is prime if n - 1 = F R with F > sqrt(n),
    every prime factor r of F proved prime, and for each r some a with a^(n-1) = 1 (mod n)
    and gcd(a^((n-1)/r) - 1, n) = 1. Below 3.3e24, Miller-Rabin with the first 13 prime
    bases is itself a proof. Returns True (proved prime), False (proved composite) or None
    (undecided: n - 1 could not be factored far enough in the time given).
    """
    if n < _MR_EXACT_BELOW:
        return _miller_rabin(n)
    if not _miller_rabin(n):
        return False
    factors = _factor_with_timeout(n - 1, seconds)
    if factors is None:
        return None
    F, proved = 1, []
    for r, e in sorted(factors.items()):
        if prove_prime(r, seconds):
            F *= r ** e
            proved.append(r)
    if F * F <= n:
        return None
    for r in proved:
        for a in range(2, 1000):
            if pow(a, n - 1, n) != 1:
                return False
            if math.gcd(pow(a, (n - 1) // r, n) - 1, n) == 1:
                break
        else:
            return None
    return True


# The characteristic polynomial ##############################################################

def berlekamp_massey(u: list, p: int) -> list:
    """The monic minimal polynomial (constant term first) of the shortest linear recurrence
    satisfied by the sequence u modulo the prime p."""
    C, B = [1], [1]
    L, shift, b = 0, 1, 1
    for n in range(len(u)):
        d = u[n]
        for i in range(1, L + 1):
            d += C[i] * u[n - i]
        d %= p
        if d == 0:
            shift += 1
            continue
        coef = d * pow(b, p - 2, p) % p
        T = C[:]
        if len(C) < len(B) + shift:
            C += [0] * (len(B) + shift - len(C))
        for i, Bi in enumerate(B):
            C[i + shift] = (C[i + shift] - coef * Bi) % p
        if 2 * L <= n:
            L, B, b, shift = n + 1 - L, T, d, 1
        else:
            shift += 1
    C = (C + [0] * (L + 1))[:L + 1]
    return C[::-1]                    # x^L + c_1 x^(L-1) + ... + c_L, constant term first


def characteristic_polynomial_mod(N: int, s: int, m: int, p: int = P) -> list:
    """
    P(x) = det(x I - A(N,s,m)) modulo p, constant term first, by Berlekamp-Massey on
    u_t = w . A^t a. Returns a polynomial of degree below N if P is reducible and the
    sequence happens to satisfy a shorter recurrence (see step 1 of the module docstring).
    """
    a = [x % p for x in seed_vector(1, N)]
    w = [x % p for x in seed_vector(2, N)]
    if not any(a):
        a[0] = 1
    if not any(w):
        w[0] = 1
    u = []
    for _ in range(2 * N):
        u.append(sum(wi * ai for wi, ai in zip(w, a)) % p)
        a = multiply(a, s, m, p)
    return berlekamp_massey(u, p)


# Arithmetic modulo a monic polynomial ######################################################

def poly_trim(f: list) -> list:
    f = list(f)
    while f and f[-1] == 0:
        f.pop()
    return f


def poly_gcd(f: list, g: list, p: int) -> list:
    """The monic gcd of two polynomials modulo p (constant term first)."""
    f, g = poly_trim([c % p for c in f]), poly_trim([c % p for c in g])
    while g:
        inv = pow(g[-1], p - 2, p)
        while len(f) >= len(g):
            c = f[-1] * inv % p
            k = len(f) - len(g)
            for j, gj in enumerate(g):
                f[k + j] = (f[k + j] - c * gj) % p
            f = poly_trim(f)
        f, g = g, f
    inv = pow(f[-1], p - 2, p)
    return [c * inv % p for c in f]


class PolyRing:
    """
    Polynomials modulo a monic polynomial f of degree N and a prime p, stored as lists of
    N coefficients in [0, p), constant term first. Products use Kronecker substitution:
    the coefficients are packed into one Python integer, with slots wide enough for the
    exact coefficient sums, and the integers are multiplied.
    """

    def __init__(self, f: list, p: int):
        if f[-1] != 1:
            raise ValueError("f must be monic")
        self.p, self.f, self.N = p, list(f), len(f) - 1
        N = self.N
        self.slot = ((N * (p - 1) ** 2 + p).bit_length() + 7) // 8
        # T[k] = x^(N+k) mod f for k = 0 ... N-2, packed
        t = [(-c) % p for c in f[:N]]
        self.T = []
        for _ in range(N - 1):
            self.T.append(self._pack(t))
            top = t[-1]
            t = [0] + t[:-1]
            t = [(t[i] - top * f[i]) % p for i in range(N)]
        self.one = [1] + [0] * (N - 1)
        self.x = ([0, 1] + [0] * (N - 2)) if N >= 2 else [(-f[0]) % p]
        self._frob_rows = None

    def _pack(self, c: list) -> int:
        k = self.slot
        return int.from_bytes(b"".join(v.to_bytes(k, "little") for v in c), "little")

    def _unpack(self, z: int, n: int) -> list:
        k, p = self.slot, self.p
        b = z.to_bytes(k * n, "little")
        return [int.from_bytes(b[k * i:k * i + k], "little") % p for i in range(n)]

    def _reduce(self, c: list) -> list:
        N = self.N
        z = self._pack(c[:N])
        for k, ck in enumerate(c[N:]):
            if ck:
                z += ck * self.T[k]
        return self._unpack(z, N)

    def mul(self, a: list, b: list) -> list:
        return self._reduce(self._unpack(self._pack(a) * self._pack(b), 2 * self.N - 1))

    def sqr(self, a: list) -> list:
        z = self._pack(a)
        return self._reduce(self._unpack(z * z, 2 * self.N - 1))

    def pow(self, a: list, e: int) -> list:
        """a^e for e >= 0, by left-to-right exponentiation with a 4-bit window."""
        if e == 0:
            return list(self.one)
        table = [list(self.one), list(a)]
        for _ in range(14):
            table.append(self.mul(table[-1], a))
        result = None
        bits = e.bit_length()
        top = (bits + 3) // 4 * 4
        for shift in range(top - 4, -1, -4):
            digit = (e >> shift) & 15
            if result is not None:
                for _ in range(4):
                    result = self.sqr(result)
                if digit:
                    result = self.mul(result, table[digit])
            elif digit:
                result = list(table[digit])
        return result

    def frobenius(self, g: list) -> list:
        """g(x)^p = g(x^p) mod f, as a linear map: sum_i g_i x^(i p)."""
        if self._frob_rows is None:
            xp = self.pow(self.x, self.p)
            rows, r = [], list(self.one)
            for _ in range(self.N):
                rows.append(self._pack(r))
                r = self.mul(r, xp)
            self._frob_rows = rows
        z = 0
        for gi, row in zip(g, self._frob_rows):
            if gi:
                z += gi * row
        return self._unpack(z, self.N)

    def inverse_of_x(self) -> list:
        """x^-1 mod f: f = x h(x) + f_0 with f_0 != 0 gives x^-1 = -h(x) / f_0."""
        p, f0 = self.p, self.f[0] % self.p
        if f0 == 0:
            raise ZeroDivisionError("x is not invertible: f(0) = 0")
        c = (-pow(f0, p - 2, p)) % p
        return [h * c % p for h in self.f[1:]]


# Irreducibility and period #################################################################

def frobenius_powers(R: PolyRing, g: list, count: int) -> list:
    """[g, g^p, g^(p^2), ..., g^(p^(count-1))] modulo f."""
    out = [list(g)]
    for _ in range(count - 1):
        out.append(R.frobenius(out[-1]))
    return out


def is_irreducible(f: list, p: int, R: PolyRing = None, X: list = None) -> bool:
    """Rabin's test for a monic f of degree N; X may be given as [x^(p^i), i = 0 ... N]."""
    R = R or PolyRing(f, p)
    N = R.N
    X = X or frobenius_powers(R, R.x, N + 1)
    if X[N] != R.x:
        return False
    for r in prime_factors(N):
        h = list(X[N // r])
        h[1] = (h[1] - 1) % p
        if len(poly_gcd(f, h, p)) > 1:
            return False
    return True


@functools.lru_cache(maxsize=None)
def factor_cyclotomic_value(d: int, p: int = P, trial_k: int = 10 ** 6,
                            prove_seconds: int = 20) -> tuple:
    """
    Prime factors of Phi_d(p) by trial division with l = k d + 1, k <= trial_k (and the
    primes dividing d). Returns (factors, cofactor, status, bound) with factors a tuple
    of (prime, exponent), the unfactored part 'cofactor', and status one of
    'one', 'prime' (proved: cofactor < bound^2), 'probable prime' or 'composite'.
    """
    n = evaluate(cyclotomic(d), p)
    factors = []
    for r in prime_factors(d):
        e = 0
        while n % r == 0:
            n //= r
            e += 1
        if e:
            factors.append((r, e))
    bound = trial_k * d + 1
    l = d + 1
    while l <= bound and l * l <= n:
        if n % l == 0:
            e = 0
            while n % l == 0:
                n //= l
                e += 1
            factors.append((l, e))
        l += d
    if n == 1:
        status = "one"
    elif n < (l if l * l > n else bound + 1) ** 2:
        status = "prime"
    elif is_probable_prime(n):
        status = "prime" if prove_prime(n, prove_seconds) else "probable prime"
    else:
        status = "composite"
    if status == "prime" and n > 1:
        factors.append((n, 1))
        n, status = 1, "one"
    return tuple(sorted(factors)), n, status, bound


def _x_to_poly_in_p(R: PolyRing, coeffs: list, X: list, Xinv: list) -> list:
    """x^(sum_i c_i p^i) = prod_i (x^(p^i))^(c_i), for small integers c_i."""
    out = list(R.one)
    for i, c in enumerate(coeffs):
        if c > 0:
            out = R.mul(out, R.pow(X[i], c))
        elif c < 0:
            out = R.mul(out, R.pow(Xinv[i], -c))
    return out


def _powers_by_product_tree(R: PolyRing, h: list, parts: list) -> list:
    """For parts = [e_1, ..., e_n] returns [h^(E/e_1), ..., h^(E/e_n)], E = e_1 ... e_n."""
    if len(parts) == 1:
        return [h]
    half = len(parts) // 2
    left, right = parts[:half], parts[half:]
    h_left = R.pow(h, math.prod(right))
    h_right = R.pow(h, math.prod(left))
    return _powers_by_product_tree(R, h_left, left) + _powers_by_product_tree(R, h_right, right)


def period(N: int, s: int, m: int, p: int = P, trial_k: int = 10 ** 6, prove_seconds: int = 20,
           log=None) -> dict:
    """
    The period of the MIXMAX recursion with A(N,s,m) modulo p. Returns a dict with the
    characteristic polynomial, irreducibility, q, the factors found, and the period:
    exact ('period', with 'q_over_period') if q is fully factored, and otherwise the
    known part ('known_period_part', 'q_over_period_known') and the cofactor checks.
    """
    def note(msg):
        if log:
            log(msg)

    t0 = time.time()
    out = {"N": N, "s": s, "m": m, "p": p}
    f = characteristic_polynomial_mod(N, s, m, p)
    out["charpoly"] = f
    if len(f) - 1 < N:
        out["irreducible"] = False
        out["note"] = f"the sequence satisfies a recurrence of degree {len(f) - 1} < N"
        return out
    R = PolyRing(f, p)
    X = frobenius_powers(R, R.x, N + 1)
    out["irreducible"] = irreducible = is_irreducible(f, p, R, X)
    note(f"  characteristic polynomial and irreducibility: {time.time() - t0:.1f} s")
    q = q_value(N, p)
    out["q"] = q
    if not irreducible:
        return out

    # x^q = prod_i x^(p^i) must be 1 (the norm of x is det A = 1)
    xq = list(R.one)
    for i in range(N):
        xq = R.mul(xq, X[i])
    out["x_to_q_is_one"] = xq == R.one

    # factors of q, by cyclotomic factor
    ds = [d for d in divisors(N) if d > 1]
    cyclo = {}
    for d in ds:
        cyclo[d] = factor_cyclotomic_value(d, p, trial_k, prove_seconds)
    note(f"  trial division: {time.time() - t0:.1f} s")
    primes = sorted({r for d in ds for r, _ in cyclo[d][0]})
    v = {}
    for r in primes:
        e, qq = 0, q
        while qq % r == 0:
            qq //= r
            e += 1
        v[r] = e
    known = math.prod(r ** v[r] for r in primes)
    cofactors = {d: cyclo[d][1] for d in ds if cyclo[d][1] > 1}
    assert known * math.prod(cofactors.values()) == q

    # exact r-part of the period for each prime r found
    r_part = {}
    if primes:
        h = R.pow(R.x, q // known)
        note(f"  x^(q / known part): {time.time() - t0:.1f} s")
        ys = _powers_by_product_tree(R, h, [r ** v[r] for r in primes])
        for r, y in zip(primes, ys):
            k = 0
            while y != R.one:
                y = R.pow(y, r)
                k += 1
            r_part[r] = k

    # cofactors: x^(q/c) != 1 for c = unfactored part of Phi_d(p)
    cof_check = {}
    if cofactors:
        Xinv = frobenius_powers(R, R.inverse_of_x(), N)
        base = [-1] + [0] * (N - 1) + [1]                     # t^N - 1
        for d, c in cofactors.items():
            g = _int_poly_divexact(_int_poly_divexact(base, [-1, 1]), list(cyclotomic(d)))
            y_d = _x_to_poly_in_p(R, g, X, Xinv)               # x^(q / Phi_d(p))
            cof_check[d] = R.pow(y_d, evaluate(cyclotomic(d), p) // c) != R.one
        note(f"  cofactor checks: {time.time() - t0:.1f} s")

    out.update(cyclotomic_factors=cyclo, prime_exponents=v, r_part=r_part,
               cofactors=cofactors, cofactor_divides_period=cof_check)
    deficit = math.prod(r ** (v[r] - r_part[r]) for r in primes)
    out["q_over_period_known"] = deficit
    out["known_period_part"] = known // deficit
    if not cofactors:
        out["period"] = q // deficit
        out["q_over_period"] = deficit
    out["seconds"] = time.time() - t0
    return out


# Report ####################################################################################

def _short(n: int) -> str:
    s = str(n)
    return s if len(s) <= 24 else f"{s[:6]}...{s[-6:]} ({len(s)} digits)"


def format_report(name: str, res: dict) -> str:
    N, s, m = res["N"], res["s"], res["m"]
    lines = [f"{name}: N = {N}, s = {s}, m = {m}"]
    if not res["irreducible"]:
        lines.append("  characteristic polynomial: REDUCIBLE modulo p " + res.get("note", ""))
        return "\n".join(lines)
    q = res["q"]
    lines.append("  characteristic polynomial: irreducible modulo p"
                 + ("" if res["x_to_q_is_one"] else "; ERROR: x^q != 1"))
    lines.append(f"  q = (p^N - 1)/(p - 1), log10 q = {math.log10(q):.2f}; q = product of Phi_d(p):")
    for d, (factors, cof, status, bound) in res["cyclotomic_factors"].items():
        fs = " * ".join(_short(r) + (f"^{e}" if e > 1 else "") for r, e in factors)
        if cof > 1:
            fs += (" * " if fs else "") + f"c{d}"
            fs += f"   (c{d}: {cof.bit_length()} bits, {status}, no prime factor below {bound})"
        lines.append(f"    Phi_{d}(p) = {fs}")
    reduced = [(r, e, res["r_part"][r]) for r, e in res["prime_exponents"].items()
               if res["r_part"][r] < e]
    for r, e, k in reduced:
        lines.append(f"  {r}^{e} divides q, but only {r}^{k} divides the period")
    if not reduced:
        lines.append("  every prime factor found divides the period to its full power in q")
    bad = [d for d, ok in res["cofactor_divides_period"].items() if not ok]
    if res["cofactors"]:
        lines.append("  x^(q/c) != 1 for every cofactor c: each shares a prime factor with the period"
                     if not bad else f"  x^(q/c) = 1 for the cofactors of Phi_d(p), d = {bad}")
    k = res.get("q_over_period", res["q_over_period_known"])
    if "period" in res:
        lines.append(f"  RESULT: q is fully factored, period = q / {k}" if k > 1 else
                     "  RESULT: q is fully factored, period = q")
    else:
        cof = res["cyclotomic_factors"]
        low = min(b for (_, c, _, b) in cof.values() if c > 1)
        prp = [d for d, (_, c, st, _) in cof.items() if c > 1 and st == "probable prime"]
        times = f"{k} times a product" if k > 1 else "a product"
        lines.append(f"  RESULT: q / period = {k}, or {times} of primes above {low}")
        if prp and len(prp) == len(res["cofactors"]) and not bad:
            which = ", ".join(f"c{d}" for d in prp)
            lines.append(f"          (= {k} exactly if the probable prime{'s' if len(prp) > 1 else ''}"
                         f" {which} {'are' if len(prp) > 1 else 'is'} prime)")
        known = res["known_period_part"]
        c_count = len(res["cofactors"])
        if not bad:
            head = f"{_short(known)} * " if known > 1 else ""
            lines.append(f"          period > {head}{low}^{c_count}, i.e. log10(period) >"
                         f" {math.log10(known) + c_count * math.log10(low):.1f} (proved)")
    lines.append(f"  ({res['seconds']:.0f} s)")
    return "\n".join(lines)


# [1] Table 1: (N, s, q / period) for the two-parameter matrices A(N, s) = A(N, s, 1), N <= 256.
# The row N = 60, s = 4 is left out: it uses a doubly special matrix, a32 = a54 = 3 + s.
PAPER_TABLE_1 = [(10, -1, 4), (16, 6, 32), (40, 1, 4), (44, 0, 4), (64, 6, 8), (88, 1, 2),
                 (256, -1, 1)]


def main(argv=None) -> None:
    """python3 -m integer_code.period [NAME ...] [--paper]: the period checks for the named
    parameter sets (all nine by default); with --paper, first the rows of [1] Table 1 that
    use A(N, s)."""
    args = list(argv if argv is not None else sys.argv[1:])
    paper = "--paper" in args
    names = [a for a in args if a != "--paper"] or list(PARAMETERS)
    log = lambda msg: print(msg, file=sys.stderr, flush=True)
    print("Period checks for the MIXMAX matrices A(N,s,m) modulo p = 2^61 - 1")
    print("(src/integer_code/period.py; see its docstring for the method)\n")
    if paper:
        print("Validation: the rows of [1] Table 1 with N <= 256 that use A(N, s) = A(N, s, 1)\n"
              "(all but N = 60, s = 4, which uses a doubly special matrix)\n")
        for N, s, ratio in PAPER_TABLE_1:
            res = period(N, s, 1, log=log)
            print(format_report(f"[1] Table 1, q / period = {ratio}", res) + "\n", flush=True)
        print("The parameter sets of this implementation\n")
    for name in names:
        N, s, m = PARAMETERS[name]
        res = period(N, s, m, log=log)
        print(format_report(name, res) + "\n", flush=True)


if __name__ == "__main__":
    main()
