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
Write the integer MIXMAX output to stdout as raw 32-bit words (little-endian), the 32 most
significant bits of each 61-bit output, for statistical test suites that read stdin:

    python3 -m integer_code.stream N240 12345 | dieharder -g 200 -a
    python3 -m integer_code.stream N240 12345 | ./testu01_stdin smallcrush

Run from src/. Arguments: a parameter set from mixmax_int.PARAMETERS (default N240), a seed
(default 1) and optionally a count of words (default: without end). Uses the Cython module
if it is built, else the pure Python one (about 50 times slower).
"""

import sys

try:
    from integer_code.mixmax_int_fast import MixMaxFast as Generator
except ImportError:
    from integer_code.mixmax_int import MixMax as Generator

CHUNK = 1 << 20


def main(argv):
    name = argv[1] if len(argv) > 1 else "N240"
    seed = int(argv[2]) if len(argv) > 2 else 1
    count = int(argv[3]) if len(argv) > 3 else None
    rng = Generator.from_name(name, seed)
    out = sys.stdout.buffer
    written = 0
    try:
        while count is None or written < count:
            n = CHUNK if count is None else min(CHUNK, count - written)
            words = rng.uint32s(n) if hasattr(rng, "uint32s") else \
                [rng.next_uint32() for _ in range(n)]
            if isinstance(words, list):
                out.write(b"".join(w.to_bytes(4, "little") for w in words))
            else:
                out.write(words.astype("<u4").tobytes())
            written += n
    except BrokenPipeError:          # the test suite stopped reading: normal end
        sys.stderr.close()


if __name__ == "__main__":
    main(sys.argv)
