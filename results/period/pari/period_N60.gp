\\ mixmax-py - construction and spectral analysis of the MIXMAX C-system matrices A(N,s,m).
\\
\\ Copyright (C) 2026  Michail Liarmakopoulos <mlliarm@yandex.com>
\\ Written with Claude (Anthropic) under the author's direction; see "AI assistance" in README.md.
\\ Licensed under the GNU General Public License v3.0 or later (see LICENSE).
\\
\\ The period of the doubly special matrix for N = 60, s = 4, from the factors of
\\ q = (p^N - 1)/(p - 1) = prod Phi_d(p), d | N, d > 1, written by factor_phi.gp.
\\ The period equals q if x^(q/r) != 1 modulo the characteristic polynomial for every prime r
\\ dividing q (K. Savvidy 2015, section 3). For a part c of q that could not be factored,
\\ x^(q/c) != 1 shows that at least one prime factor of c divides the period.
read("matrix_N60.gp");
q = (p^N - 1) / (p - 1); X = Mod(Mod(1, p) * x, P2);
PHI = vector(N); foreach(divisors(N), d, if(d > 1, read(Str("factors/phi_", d, ".gp"))));
plist = List(); unproved = List(); leftover = List();
{
foreach(divisors(N), d, if(d == 1, next); my(F = PHI[d][1]);
  for(i = 1, #F~, my(r = F[i, 1]);
    if(ispseudoprime(r), listput(plist, r); if(!isprime(r), listput(unproved, [d, #digits(r)])),
       listput(leftover, [d, r])));
  printf("Phi_%d(p): %d digits, %d factors, %d s%s\n", d, #digits(polcyclo(d, p)), #F~, PHI[d][3],
         if(PHI[d][2], ", full factoring timed out: trial division to 10^8 only", "")));
}
print("x^q = 1 (the period divides q): ", X^q == 1);
print("prime factors of q found: ", #plist, " (all proved prime by isprime: ", #unproved == 0, ")");
print("parts of q left unfactored [d, digits]: ", apply(v -> [v[1], #digits(v[2])], Vec(leftover)));
bad = [r | r <- Vec(plist), X^(q / r) == 1];
print("primes r with x^(q/r) = 1: ", bad);
cbad = [v[1] | v <- Vec(leftover), X^(q / v[2]) == 1];
print("unfactored parts c with x^(q/c) = 1: ", cbad);
{
print("=> ", if(#bad, "period < q", if(#leftover == 0, "q / period = 1 (q fully factored)",
       if(#cbad, "inconclusive", "q / period = 1 up to the prime factors of the unfactored parts"))));
}
