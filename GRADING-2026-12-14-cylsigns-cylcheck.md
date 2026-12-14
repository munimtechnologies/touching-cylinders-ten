# Grading 2026-12-14: cylsigns and cylcheck (Inspiron runs of 2026-12-12)

Graded by MV2 (Munim, Inc.) with AI agents, strictly by `cylsigns/PREREGISTRATION.md` (frozen 2026-12-09) and
`cylcheck/PREREGISTRATION.md` (frozen 2026-12-12). No human expert has checked this. Raw outputs, unchanged, are in
`results/cyl10-signs-inspiron/` and `results/cyl10-check-inspiron/` (copied from the Inspiron on 2026-12-12; file
counts and checksums matched).

## Verdicts

| study | code commit | verdict | failed gate(s) |
|---|---|---|---|
| cylsigns | 07149c2 | **UNVALIDATED** | `part1_n11` must be UNSAT: TIMEOUT after 3605 s |
| cylcheck | 36596c7 | **CHECK_UNVALIDATED** | `part1_n11` must be UNSAT: TIMEOUT after 7200 s; six-cylinder geometry families: 0 found in 53 tries (gate: at least 20) |

Both programs computed these verdicts themselves; we checked them against the frozen rules and agree. By those
rules **nothing is said about ten** from either study, and we say nothing here.

## What ran (facts, not claims about ten)

cylsigns (pysat): nine-configuration gate passed (touch residual 1.1e-119 at 150 digits; P1, P2, P3*, P3' true);
`part1_n10` SAT (1.6 s); `p3prime_n9` SAT; `p3star_n9` SAT (16.7 s); `p3prime_n10` SAT (18 s); `p3star_n10` SAT
(223 s; 727,155 variables, 3,788,799 clauses); `part2_n7` SAT; `part1_n11` and `part2_n8` TIMEOUT.

cylcheck (independent encoding, CaDiCaL e4d9bd9 built from source, drat-trim 2e3b2dc): unit tests 9 passed, 1
skipped (no six-cylinder family within 120 s). Geometry: 185 five-cylinder families from 2,530 tries, 0 violations
of P1, P2, P3*; 0 six-cylinder families from 53 tries. Nine control passed (residual 2.7e-110). `part1_n10` SAT,
`p3star_n9` SAT (97 s), `p3star_n10` SAT (4,443 s; 1,939,305 variables, 5,416,959 clauses), every model passing the
checker; `part1_n11` TIMEOUT at 7,200 s.

## Why the control failed, and what we do instead

The paper's own verifier (cyl7, about 500 lines of C++) proves `part1_n11` empty in about a minute by fixing σ
first, searching χ depth-first, and keeping one σ per relabelling/reorientation class (it keeps 4 classes on ten
points). Our flat SAT encodings have no symmetry breaking, so the eleven-point control is much harder for them.
The frozen rules say a failed gate means re-filing with a larger budget, not looser gates. Rather than spend days
of CPU on the same encodings, the next study (`cylclass/`, pre-registered 2026-12-14) uses the authors' verifier
to list the four ten-point classes, re-checks them with our own encoding, maps the cylsigns and cylcheck models into
them, and searches each class for real touching cylinders.

## Lesson

A control that reproduces someone else's UNSAT result should be budgeted from their method, not ours: the paper
says one minute with symmetry breaking; our flat encodings had no reason to finish in one or two hours.
