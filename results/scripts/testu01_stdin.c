/*
 * mixmax-py - construction and spectral analysis of the MIXMAX C-system matrices A(N,s,m).
 *
 * Copyright (C) 2026  Michail Liarmakopoulos <mlliarm@yandex.com>
 * Written with Claude (Anthropic) under the author's direction; see "AI assistance" in README.md.
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <https://www.gnu.org/licenses/>.
 *
 * Runs a TestU01 battery on raw 32-bit words (little-endian) read from stdin:
 *
 *   python3 -m integer_code.stream N240 1 | ./testu01_stdin smallcrush "MIXMAX N240 seed 1"
 *
 * Batteries: smallcrush, crush, bigcrush. Build with compile_testu01_stdin.sh.
 *
 * Single tests of Crush, with the parameters Crush uses, to recheck a suspect p-value:
 *   maxoft10        sknuth_MaxOft,        N = 5, n = 10^7, r = 0, d = 10^5, t = 10 (Crush test 42)
 *   weightdistrib8  svaria_WeightDistrib, N = 1, n = 2*10^6, r = 8, k = 256,
 *                   alpha = 0, beta = 0.125 (Crush test 52)
 *
 * Single tests of BigCrush, with the parameters BigCrush uses:
 *   collisionover2   smarsa_CollisionOver,  N = 30, n = 2*10^7, r = 9, d = 2^21, t = 2
 *                    (BigCrush test 4)
 *   collisionover14  smarsa_CollisionOver,  N = 30, n = 2*10^7, r = 27, d = 8, t = 14
 *                    (BigCrush test 10)
 *   gap128           sknuth_Gap,            N = 1, n = 10^8, r = 0, alpha = 0, beta = 1/128
 *                    (BigCrush test 36)
 *   randomwalk50     swalk_RandomWalk1,     N = 1, n = 10^8, r = 25, s = 5, L0 = L1 = 50
 *                    (BigCrush test 75, statistic C)
 *   savir2           smarsa_Savir2,         N = 10, n = 10^7, r = 10, m = 2^20, t = 30
 *                    (BigCrush test 72)
 *   hammingweight2   sstring_HammingWeight2, N = 10, n = 10^9, r = 0, s = 3, L = 10^6
 *                    (BigCrush test 90)
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

#include "unif01.h"
#include "bbattery.h"
#include "sknuth.h"
#include "svaria.h"
#include "smarsa.h"
#include "swalk.h"
#include "sstring.h"

#define BUFFER_WORDS (1 << 16)

static uint32_t buffer[BUFFER_WORDS];
static size_t buffer_len = 0, buffer_pos = 0;

static unsigned int next_word(void)
{
    if (buffer_pos == buffer_len) {
        buffer_len = fread(buffer, sizeof(uint32_t), BUFFER_WORDS, stdin);
        buffer_pos = 0;
        if (buffer_len == 0) {
            fprintf(stderr, "testu01_stdin: end of input\n");
            exit(EXIT_FAILURE);
        }
    }
    return buffer[buffer_pos++];
}

int main(int argc, char *argv[])
{
    if (argc < 2) {
        fprintf(stderr, "usage: %s smallcrush|crush|bigcrush|<single test> [name]\n", argv[0]);
        return EXIT_FAILURE;
    }
    char *name = argc > 2 ? argv[2] : "stdin";
    unif01_Gen *gen = unif01_CreateExternGenBits(name, next_word);

    if (strcmp(argv[1], "smallcrush") == 0)
        bbattery_SmallCrush(gen);
    else if (strcmp(argv[1], "crush") == 0)
        bbattery_Crush(gen);
    else if (strcmp(argv[1], "bigcrush") == 0)
        bbattery_BigCrush(gen);
    else if (strcmp(argv[1], "maxoft10") == 0)
        sknuth_MaxOft(gen, NULL, 5, 10000000, 0, 100000, 10);
    else if (strcmp(argv[1], "weightdistrib8") == 0)
        svaria_WeightDistrib(gen, NULL, 1, 2000000, 8, 256, 0.0, 0.125);
    else if (strcmp(argv[1], "collisionover2") == 0)
        smarsa_CollisionOver(gen, NULL, 30, 20000000, 9, 2097152, 2);
    else if (strcmp(argv[1], "collisionover14") == 0)
        smarsa_CollisionOver(gen, NULL, 30, 20000000, 27, 8, 14);
    else if (strcmp(argv[1], "gap128") == 0)
        sknuth_Gap(gen, NULL, 1, 100000000, 0, 0.0, 1.0 / 128.0);
    else if (strcmp(argv[1], "randomwalk50") == 0)
        swalk_RandomWalk1(gen, NULL, 1, 100000000, 25, 5, 50, 50);
    else if (strcmp(argv[1], "savir2") == 0)
        smarsa_Savir2(gen, NULL, 10, 10000000, 10, 1048576, 30);
    else if (strcmp(argv[1], "hammingweight2") == 0)
        sstring_HammingWeight2(gen, NULL, 10, 1000000000, 0, 3, 1000000);
    else {
        fprintf(stderr, "unknown battery: %s\n", argv[1]);
        return EXIT_FAILURE;
    }
    unif01_DeleteExternGenBits(gen);
    return EXIT_SUCCESS;
}
