# Prevalent Super-Logarithmic Weyl Remainder Bounds in Negative Curvature

[Qian Peng](https://orcid.org/0009-0009-2486-2485) and [Peiwei Wu](https://orcid.org/0009-0008-3096-1669)  
December 28, 2026 · Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Paper](main.pdf) · [LaTeX source](main.tex) · [Finite checks](verify.py) · [Citation metadata](CITATION.cff)

## Theorem 1

Let $M$ be a closed smooth manifold of dimension $d\ge 2$. For a smooth metric $g$ of strictly negative sectional curvature, let $N_g(\lambda)$ count the eigenvalues of $\sqrt{-\Delta_g}$ at most $\lambda$, including zero and all multiplicities. Put $c_d=(2\pi)^{-d}\operatorname{vol}(B^d)$.

Outside a single Haar-null Borel set of these metrics, for all sufficiently large real $\lambda$,

$$
\left|N_g(\lambda)-c_d\operatorname{vol}_g(M)\lambda^d\right|
\le C_g\lambda^{d-1}\exp\left(-(\log\lambda)^{1/4}\right).
$$

The same exceptional set works for every $A>0$ in the bound $O_{g,A}(\lambda^{d-1}/(\log\lambda)^A)$. The paper constructs a compactly supported random smooth symmetric tensor $F$. For every fixed smooth symmetric tensor $g_0$ and fixed $c>0$, the probability that $g_0+cF$ belongs to the exceptional set is zero. This leaves the case of a prescribed metric open. The theorem gives no fixed power saving in $\lambda$.

## Reading the proof

Sections 2 and 3 bound the weighted number of pairs of geodesic lists whose projected images nearly agree. Section 4 separates the other pairs by varying one coordinate of the metric. Sections 5 and 6 estimate fourth moments of the wave packet and its forcing. Section 7 recovers the sharp count, including jumps. Section 8 passes from the band approximations to one smooth metric and one Borel exceptional set.

## Reproducing the finite checks

Run the following command in this directory with Python 3.8 or later. The script uses only the standard library, takes no input files and fixes the random seed.

~~~sh
OMP_NUM_THREADS=1 python3 -I -B verify.py
~~~

A successful run reports 70,040 checks in 30 groups. The script uses integer or rational arithmetic for 67,142 checks. Its remaining 2,898 comparisons use finite cyclic Fourier transforms with absolute tolerance $2\times10^{-12}$.

| Part of the paper | What the script tests |
| --- | --- |
| (4)–(5) | Mixed Hessian elimination, hyperbolic Jacobi gluing and constant-curvature weights |
| (7)–(9) | Finite graphs of source and target intervals, binary words with shared or reversed copies, and the two-sided degree bound in a word model |
| (17), (33)–(34) | Fourier signs, the reflected packet and insertion of a mass-one packet for finite spectra with multiplicities |
| (19)–(22) | Radial Taylor coefficients through order nine, including a wrong-sign control |
| (24)–(26) | Composition counts and repeated integration by parts through twelve steps against Taylor division |
| (27)–(36) | Selected scale inequalities and exponent margins, including dimensions 2 through 64 |

These finite models do not verify the geometric counting lemma, uniform analytic continuation, the wave estimates, the probability-one conclusion or Theorem 1.

## File integrity and typesetting

Check the supplied files before rebuilding. The manifest covers every other file in this directory, including the hidden Zenodo metadata file.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
~~~

To typeset the paper, run the following command with Tectonic. The bibliography is included in the source. Rebuilding can change PDF timestamps and therefore the PDF checksum.

~~~sh
tectonic main.tex
~~~
