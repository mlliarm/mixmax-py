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
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

#include "unif01.h"
#include "bbattery.h"
#include "sknuth.h"
#include "svaria.h"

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
        fprintf(stderr, "usage: %s smallcrush|crush|bigcrush|maxoft10|weightdistrib8 [name]\n", argv[0]);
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
    else {
        fprintf(stderr, "unknown battery: %s\n", argv[1]);
        return EXIT_FAILURE;
    }
    unif01_DeleteExternGenBits(gen);
    return EXIT_SUCCESS;
}
