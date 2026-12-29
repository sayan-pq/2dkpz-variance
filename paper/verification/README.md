# Finite inequalities for the 3/25 variance bound

Run the following from this directory with Python 3.9 or later. The program uses only the standard library and reads all inputs beside the script. Use the optional flag `--jobs 1` for a serial run.

```sh
python3 verify.py
```

Expected output

```text
Checking delta 3/4 ell 19/2 r 8/11
340 strict tests passed. Minimum powered slack in parts per billion 3955
Variance power 3/25
```

[Sections 19–22 of the paper](../2dkpz-variance.pdf) describe the proposed counting argument. The certificate checks finite inequalities for the listed parameters. Section 22 explains why the strict margin suffices for a slightly larger value of delta. The probabilistic and induction arguments require separate review.

## What is verified

All row numbers start at zero. Each row checks the input profiles, admissible prices, final allocations and strict comparison of powered costs. Prices are interpolated using exact fractions. Integer roots and directed rounding enclose the costs.

| Target rows | Comparisons | Additional checks |
| --- | --- | --- |
| 0–41 | One | Endpoint pairs and the starting price on row zero |
| 42–121 | Two | Deferred payments and eight terminal plans |
| 122–249 | Three | Matching, recovery on all 24 second levels, and seven plans |
| 250–339 | Three | Matching and fixed shares on nested intervals |

The input tests include the unbounded interval. The continuation test covers the intervals between slope grid points and both exterior rays. The program checks that the workers cover every index exactly once.

## Provenance

This calculation makes heavy use of [FPP-3d](https://github.com/scottnarmstrong/FPP-3d). The [source note, checker and coefficient table](https://github.com/scottnarmstrong/FPP-3d/tree/40e556045d7657eb22010506d5fc80dfac443ea7/research/gaussian-bounds) are from revision `40e556045d7657eb22010506d5fc80dfac443ea7`. The local `verify.py` adapts that checker. It verifies the SHA-256 digest of the original `coefficients.txt` table before starting.

## Input files

Scalar entries use units of 10 to the power −14 unless otherwise specified. The target is the grid index being checked. Its source is the index from which the parameters are read before applying the target adjustments.

* `coefficients.txt` has 340 source rows. Each starts with the grid price, original weight, row type, terminal and matching parameters, path parameters and initial pair data. The type and last flag determine the lengths of the remaining lists. Each list of level caps is followed by its norm weights. The joint tests use norm weights and intermediate ordinates in units of 10 to the power −17. The separate tests use unscaled norm weights. The 28 by 24 table of deferred prefix lengths uses units of 10 to the power −5. The certificate supplies the new price weights.
* `certificate.txt` contains 340 rows with 417 integers per row. In order they specify the source index, price weight, final budget, 46 endpoint ratios, 46 relative speeds, 276 matching fractions and 46 factors for the second deduction. The unit after the index is 10 to the power −14. For type 5 the speeds enter directly with no constraint on their sum. For type 3 they are normalized within each original piece.
* `tangents.txt` has one line per source. Consecutive pairs give the intercept and slope parameter in units of 10 to the power −14. A zero marks an unused source.
* `single.txt` has 41 lines for target indices 1 through 41. In units of 10 to the power −14 each gives the terminal price, 24 multipliers in decreasing level order and 27 intermediate suffix prices in the order read by the program. These replace the entries with zero-based offsets 3, 13 through 36 and 41 through 67.
* `double.txt` specifies the two-comparison data in units of 10 to the power −14. In order each row lists 52 price factors, 28 path multiplier ratios, five absolute excesses, one initial budget ratio, one residual coefficient, eight triples (s, u, y) and the pairs (a, e) of the input profile.
* `triple.txt` has 128 rows for targets 122 through 249. Each row gives 76 integers in units of 10 to the power −14. The first 72 entries rescale the 24 second prices and the two lists of 24 third prices in decreasing level order. Then come divisors for D2 and D3 and multipliers for chi and the third share. The second share is chosen to keep the alternative matching scale fixed, as in Section 21.
* `plans.txt` has 128 rows. Each contains the allocation parameter b followed by five groups of 24 price factors in the order of Section 21, all in units of 10 to the power −14.
* `recover.txt` gives recovery fractions in millionths by source.
