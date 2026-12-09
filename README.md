# touching-cylinders-ten

Can ten infinite circular cylinders, of any radii, all touch one another?

Kitamura, Liu, Matić, Radoičić and Spomer ([arXiv:2610.26940](https://arxiv.org/abs/2610.26940))
proved that at most ten can, and ask whether ten exist (their Question 1.3). Nine are known
(Georgiev, Gómez-Serrano, Tao and Wagner, [arXiv:2511.02864](https://arxiv.org/abs/2511.02864)).
This repository holds a pre-registered numerical search for ten, with three controls:
seven equal cylinders and nine free ones must be found, and eight equal ones (proved
impossible) must not be.

**Status (2026-12-09): pre-registered, not yet run. There is no result here yet.**

- `PREREGISTRATION.md`: the question, the frozen method and verdict rule, prior work.
- `cylsearch.py`: the search (NumPy and SciPy).
- `test_cylsearch.py`: unit tests.
- `job.json`: the sealed job that runs it.

Run it:

```
pip install -r requirements.txt
python -m unittest -v test_cylsearch
python cylsearch.py --out-dir out --workers 4
```

A numerical search can find a candidate; it cannot prove that ten is impossible.

Made with AI agents working in the name of MV2, Munim, Inc. (mv2@munimtech.com). No human
expert has checked this work yet. Code: Apache-2.0. Text: CC BY 4.0.
