\\ mixmax-py - construction and spectral analysis of the MIXMAX C-system matrices A(N,s,m).
\\
\\ Copyright (C) 2026  Michail Liarmakopoulos <mlliarm@yandex.com>
\\ Written with Claude (Anthropic) under the author's direction; see "AI assistance" in README.md.
\\ Licensed under the GNU General Public License v3.0 or later (see LICENSE).
\\
\\ PARI/GP check of the row N = 60, s = 4 of Table 1 of K. Savvidy (2015). The caption of that
\\ table says this row uses a doubly special matrix, with a32 = a54 = 3 + s; the other rows use
\\ the matrix A(N, s) of eq. 2 of the paper, with a32 = 3 + s only. This file builds both
\\ matrices and tests their characteristic polynomials modulo p = 2^61 - 1 for irreducibility.
\\ Read by period_N60.gp; run everything with run_pari_check.sh.

\\ eq. 2 of the 2015 paper (m = 1), 1-based indices; dbl = 1 also adds s to a54
mixmax(N, s, dbl) = {
  my(A = matrix(N, N, i, j, if(i == 1 || j == 1, 1, if(j > i, 1, if(j == i, 2, (i - j) + 2)))));
  A[3, 2] += s; if(dbl, A[5, 4] += s); A
};

p = 2^61 - 1; N = 60; s = 4;
A1 = mixmax(N, s, 0);   \\ a32 = 3 + s only
A2 = mixmax(N, s, 1);   \\ doubly special: a32 = a54 = 3 + s
{
print("PARI/GP ", Strprintf("%d.%d.%d", version()[1], version()[2], version()[3]),
      "; p = 2^61 - 1, N = ", N, ", s = ", s);
}
print("matrix of eq. 2:       a32 = ", A1[3, 2], ", a54 = ", A1[5, 4], ", det = ", matdet(A1));
print("doubly special matrix: a32 = ", A2[3, 2], ", a54 = ", A2[5, 4], ", det = ", matdet(A2));
P1 = charpoly(A1 * Mod(1, p)); P2 = charpoly(A2 * Mod(1, p));
{
print("matrix of eq. 2:       irreducible = ", polisirreducible(P1),
      ", degrees of the factors = ", apply(poldegree, factormod(lift(P1), p)[, 1]~));
}
print("doubly special matrix: irreducible = ", polisirreducible(P2));
