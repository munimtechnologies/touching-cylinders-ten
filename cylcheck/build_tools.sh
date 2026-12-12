#!/bin/bash
# Copyright 2026 Munim, Inc. Licensed under the Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
# Builds the CaDiCaL SAT solver and the drat-trim proof checker from their public
# sources (CaDiCaL: MIT, Armin Biere et al.; drat-trim: MIT, Marijn Heule et al.).
# Never fails: cylcheck.py records what is missing and falls back.
T=${1:-/tmp/mv2tools}
mkdir -p "$T"
cd "$T" || exit 0
if [ ! -x "$T/cadical-bin" ]; then
  rm -rf cadical
  ( git clone --depth 1 https://github.com/arminbiere/cadical.git cadical \
    && cd cadical && ./configure > "$T/cadical-build.log" 2>&1 && make -j2 >> "$T/cadical-build.log" 2>&1 \
    && cp build/cadical "$T/cadical-bin" && git log -1 --format='%H %cI' > "$T/cadical-commit.txt" ) \
    || echo "cadical build failed" >> "$T/build-status.txt"
fi
cd "$T" || exit 0
if [ ! -x "$T/drat-trim-bin" ]; then
  rm -rf drat-trim
  ( git clone --depth 1 https://github.com/marijnheule/drat-trim.git drat-trim \
    && cd drat-trim && ( make > "$T/drat-build.log" 2>&1 || gcc -O2 -o drat-trim drat-trim.c >> "$T/drat-build.log" 2>&1 ) \
    && cp drat-trim "$T/drat-trim-bin" && git log -1 --format='%H %cI' > "$T/drat-commit.txt" ) \
    || echo "drat-trim build failed" >> "$T/build-status.txt"
fi
ls -la "$T"
exit 0
