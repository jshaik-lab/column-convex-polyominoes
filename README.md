# Locally constrained column-convex polyominoes

Paper, code and saved outputs for *Locally constrained column-convex polyominoes: asymptotics and non-D-finiteness of
area generating functions*, by Juharasha Shaik.

**Status:** preprint, not yet peer reviewed.

- `paper/` — `main.tex`, `main.pdf`
- `scripts/` — programs cited in the paper
- `outputs/` — their saved outputs

## Running
From the repository root, with Python 3, `mpmath` and `numpy` (tested: Python 3.12, mpmath 1.3.0, numpy 2.5.4,
Apple M5, 24 GB).

Computer-assisted statements:

    python3 scripts/polyomino_jump_certify.py          # outputs/jump_certify_output.txt
    python3 scripts/polyomino_jump_certify_c.py        # outputs/jump_certify_c_output.txt  (40 poles of Jump)
    python3 scripts/polyomino_nest_certify.py 0.988    # outputs/nest_certify_output.txt    (about 7 minutes)

`outputs/jump_points_output.txt` is an input: the approximate locations x_k.

Floating-point checks (not proofs):

    python3 scripts/polyomino_table_check.py     # Section 2 table and first terms
    python3 scripts/polyomino_x1_check.py        # formula for F, Nest and Near
    python3 scripts/polyomino_half_check.py      # formula for F, Half
    python3 scripts/polyomino_theta.py
    python3 scripts/polyomino_theta_check.py

## Citation
```bibtex
@misc{shaik2026columnconvex,
  author = {Shaik, Juharasha},
  title  = {Locally constrained column-convex polyominoes: asymptotics and non-{D}-finiteness of area generating functions},
  year   = {2026},
  note   = {Preprint},
  url    = {https://github.com/jshaik-lab/column-convex-polyominoes}
}
```

## Licence
The code in `scripts/` and the saved outputs in `outputs/` are released under the MIT licence (`LICENSE`).
The paper in `paper/` is not covered by it: © 2026 Juharasha Shaik, all rights reserved.
