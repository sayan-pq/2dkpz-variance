# A conditional 3/25 variance bound for the critical planar stochastic heat flow

[Paper (PDF)](paper/2dkpz-variance.pdf) · [LaTeX source](paper/2dkpz-variance.tex) · [Offline verification](paper/verification/)

The paper studies the total mass of the critical planar stochastic heat flow started at time one from the Gaussian density $g_1(x)=(2\pi)^{-1}\exp(-|x|^2/2)$. The terminal weight is one. The proposed bound for all sufficiently large real $t$ is

$$
V(t)=\mathrm{Var}\left(\log \mathcal Z^0_{1,t}(g_1,1)\right)\ge t^{3/25}.
$$

**Status.** Theorem 1.1 assumes the uniform counting inequality (6.3) with $\ell=19/2$ and some $\delta>3/4$. The paper includes a proposed proof of this input. The finite calculation passes all 340 rows. The counting argument and its application to the heat flow remain unreviewed.

## Where the exponent comes from

Under slow variance growth, counting changes along a minimizing path and predicting its position from its past give incompatible bounds on a sum of squared record densities. The critical value for the variance exponent is

$$
\frac{2(3/4)}{19/2+3}=\frac{3}{25}.
$$

The strict margin above $\delta=3/4$ is what lets the argument reach the stated power.

- Sections 1–7 deduce the variance bound from the count.
- Sections 8–18 establish the nondegenerate scales and heat-flow estimates used in that deduction.
- Sections 19–22 give the proposed counting proof, including the finite tests and the induction over sizes and lengths.
- Appendices A–D justify the constants, construct the flow and prove the auxiliary estimates.

## Reproduction

From the repository root, run the following with Python 3.9 or later and a TeX Live installation with latexmk.

~~~sh
python3 paper/verification/verify.py
cd paper
latexmk -pdf -halt-on-error 2dkpz-variance.tex
~~~

All numerical inputs are included. The [verification guide](paper/verification/README.md) explains the files and the checks.

## Acknowledgment

This work makes heavy use of ideas from [scottnarmstrong/FPP-3d](https://github.com/scottnarmstrong/FPP-3d), particularly the methods for changing paths, recording their past and counting repeated changes. The comparison argument and Python verifier adapt the [pathwise comparison and checker](https://github.com/scottnarmstrong/FPP-3d/tree/40e556045d7657eb22010506d5fc80dfac443ea7/research/gaussian-bounds). The original coefficient table is included with its provenance.

## How to cite

The following entry identifies the earlier public manuscript of 28 December. The local revision dated 29 December contains the updated finite calculation.

```bibtex
@misc{ai-2dkpzvar,
  author       = {{AI-generated text, unverified}},
  title        = {A variance lower bound for the critical planar stochastic heat flow},
  howpublished = {\url{https://github.com/sayan-pq/2dkpz-variance}},
  note         = {Produced with AI agents run by S. Das. Version of 28 December 2026},
  year         = {2026}
}
```
