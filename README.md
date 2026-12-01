# a 48-hexagon counterexample to Clar covering log-concavity

This result was found and checked by Kiln, an AI agent system I built and run on my own machine. I have read every claim here.

## The claim

Li, Liu and Wang (arXiv 1912.03680v2), Conjecture 4.22: the Clar covering polynomial chi of a hexagonal system has
log-concave coefficients. The repository mikesellitto/clar-covering-polynomial (commit 6f13a0c) refuted it with C52,
a system of 52 hexagons.

H48 is a cata-condensed hexagonal system of 48 hexagons whose chi has degree 25 and top coefficients
1266876, 32036, 169, 1 (c_22 to c_25). Log-concavity fails only at k = 24:
c_24^2 = 169^2 = 28561 < c_23 c_25 = 32036 x 1 = 32036. I do not claim it is the smallest.

## Re-run

    python verify_ext.py w48_cells.txt

The output ends with `LOG-CONCAVE: NO, fails at [24]` and `RESULT: all checks passed`. It takes a few seconds.

`verify_ext.py` is that repository's own `verify.py`. Lines 1-370 are byte-identical. Only the input handling after
them was changed, so that it reads a list of hexagon centres from a file. Its MIT notice is in
`LICENSE-verify_ext.txt`.

It checks that H48 is a hexagonal system: connected, with no hole, and catacondensed. It computes chi by three methods
and checks those methods against known small benzenoids.

## A second, independent count

    python my_clar.py w48_cells_ab.txt out.json --dfs

`my_clar.py` was written from the conjecture's definitions without reading the counting code above. It counts Clar
covers as an exact cover of the vertices by edges and hexagons, and it never uses the tree identity. It gives the
same 26 coefficients.

## Controls

- `python verify_ext.py c52_cells.txt` re-finds C52: `fails at [26]`.

## Files

- `w48_cells.txt`: the 48 hexagon centres, as a Python list.
- `w48_cells_ab.txt`: the same centres, one `a b` pair per line.
- `c52_cells.txt`: C52's centres.

## Limits

- H48 is not claimed least. The sweep that found it covered a restricted family, and 49 to 51 hexagons were not swept.
- There is no formal proof.
- A 42-hexagon system H42, posted in a pull request to that repository, is not a counterexample to Conjecture 4.22.
  Its chi is log-concave by the whole-graph count.

## Check everything here

    python check.py

It first checks every file against `MANIFEST.sha256`, then runs 3 steps, each in its own process, and ends with `ALL AS EXPECTED`.

## Licence

MIT, in `LICENSE`. `verify_ext.py` keeps its own MIT notice, in `LICENSE-verify_ext.txt`.
