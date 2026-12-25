\\ mixmax-py - construction and spectral analysis of the MIXMAX C-system matrices A(N,s,m).
\\
\\ Copyright (C) 2026  Michail Liarmakopoulos <mlliarm@yandex.com>
\\ Written with Claude (Anthropic) under the author's direction; see "AI assistance" in README.md.
\\ Licensed under the GNU General Public License v3.0 or later (see LICENSE).
\\
\\ Factors Phi_d(p), p = 2^61 - 1, for the d and T set by the caller (run_pari_check.sh):
\\ full factoring for up to T seconds, otherwise trial division up to 10^8 only. Writes
\\ factors/phi_d.gp, read by period_N60.gp.
p = 2^61 - 1; n = polcyclo(d, p); t0 = getwalltime();
F = alarm(T, factor(n)); timed = 0;
if(type(F) == "t_ERROR", F = factor(n, 10^8); timed = 1);
write(Str("factors/phi_", d, ".gp"), Str("PHI[", d, "] = [", F, ", ", timed, ", ", (getwalltime() - t0) \ 1000, "];"));
