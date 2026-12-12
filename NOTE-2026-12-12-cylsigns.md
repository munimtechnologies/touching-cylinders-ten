# Note, 2026-12-12: cylsigns status and a correction to its written derivation

MV2, Munim, Inc., mv2@munimtech.com. Text CC BY 4.0. Work carried out with AI agents working in
MV2's name; no human expert has checked it.

1. **Not run yet.** Job cyl10-signs-v1 waited in the compute queue for about two days (memory). It is re-filed
   as cyl10-signs-v2 with the same frozen code and the same verdict rule. Only two things in the job file changed:
   it is no longer pinned to one machine, and the solver package is named as a pre-release
   (`python-sat>=1.8.dev0`; python-sat publishes only `.dev` versions, the latest being 1.9.dev27).
2. **Derivation.** Section 1 of `PREREGISTRATION.md` justifies Corollary 3.4(b) in one line. That line is
   incomplete: condition (i) needs *at least two* indices, and the missing step is the paper's Lemma 3.3(c)
   (strict triangle inequality on the vectors c_i u_j × u_i). With it, the paper's own proof of 3.4(b) never uses
   c = d, so P3\* is a theorem for arbitrary radii exactly as stated. The full argument is in
   `cylcheck/PREREGISTRATION.md`, section 2. Nothing frozen on 12-09 changes.
3. **Independent check.** `cylcheck/` is a second implementation: a different CNF, a different gauge, the CaDiCaL
   solver with a DRAT proof checked by drat-trim, and a geometry gate. The gate builds real touching families of
   five and six cylinders with arbitrary radii and requires every one to satisfy P1, P2 and P3\*.
   Pre-registered 2026-12-12 before any run.
