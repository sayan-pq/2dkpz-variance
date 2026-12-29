# Checking the finite inequalities

Section 26 of the [paper](../2dkpz-variance.pdf) describes the comparison certified by this calculation. The check covers 340 rows of scalar inequalities. It does not verify the pathwise induction or the probabilistic argument.

## Run the check

Use Python 3.9 or later. The program uses only the standard library. From the repository root, run

```sh
python3 paper/verification/verify.py --download
```

The inputs are [check.py](https://github.com/scottnarmstrong/FPP-3d/blob/40e556045d7657eb22010506d5fc80dfac443ea7/research/gaussian-bounds/check.py) and [coefficients.txt](https://github.com/scottnarmstrong/FPP-3d/blob/40e556045d7657eb22010506d5fc80dfac443ea7/research/gaussian-bounds/coefficients.txt) from [FPP-3d](https://github.com/scottnarmstrong/FPP-3d) at revision `40e556045d7657eb22010506d5fc80dfac443ea7`. To run offline, place both files in one directory and supply its path.

```sh
python3 paper/verification/verify.py --local /path/to/gaussian-bounds
```

Both commands verify the SHA-256 digests in [verify.py](verify.py). The script applies the edits listed in `EDITS` to the pinned checker in memory, checks the resulting digest, and runs the modified Python code in a temporary directory. The input files are left unchanged. By default four processes check disjoint sets of rows. Add `--jobs 1` for a single process.

## Expected output

```text
SHA-256 digests verified. delta 3/4 ell 48047/5000
340 strict tests passed. Minimum powered slack in parts per billion 2179
Variance power 7500/63047
```

The slack is the floor of $10^9$ times one minus the largest ratio of the rounded upper bound to the rounded lower bound in the final powered comparison. A successful run also checks that the processes covered every row exactly once.

## Data files

Each line of [certificate.txt](certificate.txt) corresponds to one target price in increasing order. The columns below are numbered from one. The source index stored in the first column starts at zero.

| Columns | Quantity | Units |
| --- | --- | --- |
| 1 | Source row | Integer index |
| 2 | Weight at the target price | $10^{-14}$ |
| 3 | Final budget | $10^{-14}$ |
| 4–49 | Endpoint ratios | $10^{-14}$ |
| 50–95 | Relative weights for the speeds | Positive integers |
| 96–371 | Matching fractions | $10^{-14}$ |

Columns 3–371 are used for the three-comparison rows. The fourth and fifth pieces in increasing input order are divided into ten parts each. The other 26 pieces have one part each. Normalize the relative weights within each original piece to have mean one. Each of the 46 parts has six matching fractions in increasing input order.

[recover.txt](recover.txt) contains one integer per **source** row. Dividing by a million gives the fraction of unmatched mass credited in Proposition 24.1. A zero retains the original loss.
