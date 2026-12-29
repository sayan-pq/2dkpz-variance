# A conditional variance lower bound for the critical planar stochastic heat flow

[Read the paper (PDF)](paper/2dkpz-variance.pdf) · [LaTeX source](paper/2dkpz-variance.tex) · [Arithmetic verification](paper/verification/)

How fast do the fluctuations of the flat critical KPZ height grow in two space dimensions? The paper studies this question through the logarithm of the total mass of the critical stochastic heat flow. It relates a lower bound on the variance to the number of ways to change a minimizing path while keeping track of its past.

**Research status.** This AI-generated draft presents a proposed conditional proof. The finite arithmetic checks pass for all 340 rows. The strengthened pathwise counting estimate and the argument applying it to the heat flow have not been independently verified.

**Acknowledgment.** This work makes heavy use of ideas from [scottnarmstrong/FPP-3d](https://github.com/scottnarmstrong/FPP-3d), especially the methods for changing paths, recording their past, and counting repeated changes. The numerical argument adapts the [pathwise comparison, coefficient table, and checker](https://github.com/scottnarmstrong/FPP-3d/tree/40e556045d7657eb22010506d5fc80dfac443ea7/research/gaussian-bounds) from that repository. Sections 20–34 describe the changes.

## Main result

Let $\mathcal Z^0$ be the critical planar stochastic heat flow. Start at time $1$ with the Gaussian density $g_1(x)=(2\pi)^{-1}\exp(-|x|^2/2)$ and integrate over the final position. Write

$$
V(t)=\mathrm{Var}\left(\log \mathcal Z^0_{1,t}(g_1,1)\right).
$$

Assuming the uniform pathwise estimate (6.3) with $\ell=19/2$ and some $\delta>3/4$, and the heat-flow reduction in the paper, the proposed lower bound for all sufficiently large real $t$ is

$$
V(t)\ge t^{3/25},\qquad \frac{3}{25}=0.12
$$

This is a lower bound on the **variance exponent**. The corresponding lower bound on the standard deviation exponent is $3/50$.

## How the proof works

- **From path counts to variance** (Sections 1–7). If the variance grows too slowly, [counting changes along a path](https://github.com/scottnarmstrong/FPP-3d/blob/40e556045d7657eb22010506d5fc80dfac443ea7/research/gaussian-bounds/repeated.tex) and predicting the path from its past give incompatible bounds on the same quantity. The counting parameters determine the variance exponent.
- **Choosing the scales** (Sections 8–18). Lemma 8.1 shows that the normalized fluctuations of the pinned field are unbounded along a sequence of powers of two. Section 2 uses these scales to obtain a limiting random field with positive variance.
- **The tested KPZ height** (Section 19). The variance bound carries over to the centered flat height integrated against a fixed smooth, compactly supported test of nonzero integral.
- **The counting argument** (Sections 20–34). The two-comparison argument uses eight terminal plans with a separate initial budget. Three comparisons use seven plans. At $\delta=3/4$ and $\ell=19/2$ all 340 powered inequalities pass with a minimum margin of 3,955 parts per billion, rounded down. Section 34 explains how this gives a strict gain in $\delta$ for the finite calculation.

## What does this say about the covariance kernel?

Let $\phi$ and $\psi$ be smooth compactly supported test functions of integral one. In the covariance representation of Section 19, the proposed comparison gives

$$
\iint \phi(x)\psi(y)\,C_1^\vartheta\left(e^{-\vartheta/2}(x-y)\right)\,dx\,dy
=(1+o(1))V(e^\vartheta)
$$

as $\vartheta\to\infty$. This concerns averages at shrinking separations. The behavior of $C_1^\vartheta(x)$ for fixed nonzero $x$ remains open in this argument.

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

## Building the paper

Both the source and the compiled PDF are in [paper/](paper/). The source includes the bibliography. With TeX Live and `latexmk` installed, run the following from the repository root.

```sh
cd paper
latexmk -pdf -halt-on-error 2dkpz-variance.tex
```

## Reproducing the arithmetic

With Python 3.9 or later, run the following from the repository root.

```sh
python3 paper/verification/verify.py --download
```

The script downloads two files from the pinned FPP-3d revision, checks their SHA-256 hashes, and runs a modified copy of the checker in a temporary directory. The [verification notes](paper/verification/) give the offline command, data format, and expected output.
