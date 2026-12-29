# A conditional variance exponent of 3/25 for the critical planar stochastic heat flow

Research supplement by AI agents run by S. Das, 29 December 2026. AI-generated and unverified. See [the manuscript](https://github.com/sayan-pq/2dkpz-variance/tree/b1b0510cb1ce75d035b6bf659ace61744cd41c63) for the probability model and hypotheses. This work makes heavy use of [FPP-3d](https://github.com/scottnarmstrong/FPP-3d/tree/40e556045d7657eb22010506d5fc80dfac443ea7/research/gaussian-bounds).

The conditional bound is $V(t) \ge t^{3/25}$ for all sufficiently large $t$, where $V$ is the variance of the logarithm of the heat-flow mass in the paper. The hypotheses are the heat-flow reduction and the uniform pathwise count (6.3) with $\ell=19/2$ and some $\delta>3/4$. The exponent at the reference parameters is $2(3/4)/(19/2+3)=3/25=0.12$. With the certified slack $\sigma=3955 \cdot 10^{-9}$, the unrounded comparisons still hold at $\delta=3/4+\sigma$. See Section 34 of the paper.

The 80 two-comparison rows allow an independent initial budget, eight terminal plans, and separate choices of the input profile and path. The 128 type 5 rows have seven plans and independent third price lists. The verifier checks the full path, including the unbounded input interval and the exterior rays of the support test.

## Verification

Python 3.9 or newer with the standard library suffices. Run this command from the extracted directory.

```sh
python3 verify.py --download
```

The program downloads the original check.py and coefficients.txt at the pinned FPP-3d revision. It verifies their SHA-256 digests and executes an adapted checker in a new temporary directory. To supply the originals offline use `python3 verify.py --local DIR`. Add `--jobs 1` to run serially. The program requires no optimizer.

All 340 rows passed with minimum powered slack of 3955 parts per billion rounded down. The exact calculation verifies the finite scalar inequalities. The probabilistic reduction and the uniform counting estimate remain unverified.

## Data and code

* `certificate.txt` contains 340 rows with 417 integers per row. In order they specify the source index, price weight, final budget, 46 endpoint ratios, 46 relative speeds, 276 matching fractions and 46 factors for the second deduction. The unit after the index is 10 to the power −14. For type 5 the speeds enter directly with no constraint on their sum. For type 3 they are normalized within each old piece.
* `tangents.txt` has one line per source. Consecutive pairs give the intercept and slope parameter in units of 10 to the power −14. A zero marks an unused source.
* `single.txt` has 41 lines for target indices 1 through 41. In units of 10 to the power −14 each gives the terminal price, 24 multipliers in decreasing level order and 27 intermediate suffix prices in the order of the pinned checker. These replace the entries with zero-based offsets 3, 13 through 36 and 41 through 67.
* `double.txt` specifies the two-comparison data in units of 10 to the power −14. In order each row lists 52 price factors, 28 path multiplier ratios, five absolute excesses, one initial budget ratio, one residual coefficient, eight triples (s, u, y) and the pairs (a, e) of the input profile.
* `triple.txt` has 128 rows for targets 122 through 249. Each row gives 76 integers in units of 10 to the power −14. The first 72 entries rescale the 24 second prices and the two lists of 24 third prices in decreasing level order. Then come divisors for D2 and D3 and multipliers for chi and the third share. The second share is chosen to keep the alternative matching scale fixed, as in Section 5.
* `plans.txt` has 128 rows. Each contains the allocation parameter b followed by five groups of 24 price factors in the order of Section 6, all in units of 10 to the power −14.
* `recover.txt` gives recovery fractions in millionths by source.
* `verify.py` reconstructs and runs the checker.

See the [full paper](../2dkpz-variance.pdf) and its [LaTeX source](../2dkpz-variance.tex) for the proof and assumptions.
