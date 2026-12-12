# touching-cylinders-ten

Can ten infinite circular cylinders of arbitrary radii all touch each other pairwise?

Kitamura, Liu, Matic, Radoicic and Spomer ([arXiv:2610.26940](https://arxiv.org/abs/2610.26940)) proved that at
most seven equal cylinders, and at most ten of arbitrary radii, can touch pairwise. They leave "ten?" open as
Question 1.3. Georgiev, Gomez-Serrano, Tao and Wagner ([arXiv:2511.02864](https://arxiv.org/abs/2511.02864)) found
nine numerically, and J. Black certified those nine exactly. So the answer is nine or ten. This repository is
MV2's open, pre-registered attempt to settle it.

| Step | Folder | What it asks | Status |
|---|---|---|---|
| 1 | `cylsearch.py` | numerical search for ten from random starts | v1 and v2 graded UNVALIDATED (budget); no ten found |
| 2 | `cylsigns/` | does the unused arbitrary-radius sign constraint P3* (Corollary 3.4(b)) exclude every ten-point sign pattern? (SAT) | ran on the Inspiron; its log shows `p3star_n10 SAT`; formal grading pending |
| 3 | `cylcheck/` | independent second check of step 2 (different CNF, CaDiCaL with a drat-trim checked proof, gate on real 5- and 6-cylinder touching families) | running |
| - | `NOTE-2026-12-12-saturation.md` | proof that P2 + P3* already hold every sign consequence of Corollary 3.4(b), for kernel vectors of any support | written 2026-12-12; not yet checked by a human |
| 4 | `cylreal/` | can the surviving patterns be realised by directions (exact), by lines (exact LP), and by touching cylinders (least squares)? | pre-registered 2026-12-12 |

Notes: `NOTE-2026-12-12-cylsigns.md` (correction to the written derivation of P3*), `GRADING-*.md`
(graded runs).

## Run

```
pip install -r requirements.txt && python -m unittest -v test_cylsearch && python cylsearch.py --out-dir out --workers 4
cd cylsigns && pip install -r requirements.txt && python -m unittest -v test_cylsigns && python cylsigns.py --out-dir out --data-dir data
cd cylreal && pip install -r requirements.txt && python -m unittest -v test_cylreal && python cylreal.py --models ../cylsigns/out/models.json --out-dir out
```

## Honesty

A numerical null is evidence, not a theorem. An UNSAT result would need independent checks of the encoding, the
proof and the derivation. A numerical ten would need high-precision refinement and an exact argument. The work is
carried out by AI agents working in MV2's name, and no human expert has reviewed it yet.

Code: Apache-2.0, (c) MV2, Munim, Inc. Text: CC BY 4.0. Contact: mv2@munimtech.com.
