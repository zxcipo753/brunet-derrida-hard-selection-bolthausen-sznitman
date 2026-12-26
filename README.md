# The Bolthausen–Sznitman coalescent in exact-size Brunet–Derrida systems

Qian Peng and Peiwei Wu

[Paper](main.pdf) · [LaTeX source](main.tex) · [Finite checks](verify.py) · [Lean 4 companion](brunet-derrida-v200-lean4-l103.tar.xz) · [Citation](CITATION.cff) · [License](LICENSE) · [Checksums](SHA256SUMS.txt)

[Repository](https://github.com/zxcipo753/brunet-derrida-hard-selection-bolthausen-sznitman) · [All versions on Zenodo](https://doi.org/10.5281/zenodo.25663444) · [Original article for this update, v2.0.0](https://doi.org/10.5281/zenodo.25665843)

**Version 2.1.0** updates the Lean 4 companion and the description of its scope in Section 13. The mathematical statements and proofs are unchanged.

Starting with $N$ particles at a common point, we follow one ordered uniform sample without replacement through finitely many ancestral cuts. Put $L=\log N$, $D=L+3\log L$ and $n_0=\lceil 2D^2\rceil$. The oldest cut may be $n_0$.

| Model | Physical time per standard coalescent unit |
| --- | --- |
| Branching random walk with independent Galton–Watson families and selection of the rightmost $N$ children | $L^3/(\pi^2\theta^2\kappa''(\theta))$ |
| Standard Brownian motion with rate-one binary splits and leftmost deletion at each split | $L^3/(2\pi^2)$ |

**Theorems A and B.** The walk has mean family size $m=\mathbb E\xi>1$ and $\mathbb E\xi^p<\infty$ for some $p>1$. Displacements are iid and independent of the counts. The function $\kappa(u)=\log(m\,\mathbb E e^{uX})$ is finite near the positive critical tilt $\theta$, with $\theta\kappa'(\theta)=\kappa(\theta)$ and $\kappa''(\theta)>0$. The law may be singular or lattice. Use fresh independent continuous tie keys and resample a generation on shortage. Off all affine lattices, any nonanticipating tie rule independent of the test marks suffices. The Brownian result allows real deterministic terminal times and cuts.

**Theorem C.** One fixed offspring law with $\xi\ge2$ and $\mathbb E[\xi(\log\xi)^q]<\infty$ for every $0\le q<2$ gives two different subsequential pair merger probabilities at age $\lfloor L^3\rfloor$ even with standard Gaussian steps. Thus a bare $L\log L$ hypothesis is insufficient. The case of a finite logarithmic second moment remains open here.

## Reading the proof

- Sections 1–6 derive the rate from the principal eigenfunction. Proposition 1 treats a scale-dependent law that adds rare large families.
- Sections 7–8 pass from inherited colours to one joint ancestral sample. The count comparison (31) requires inheritance without reassignment from $r$ to $t$ and $(t-r)/D^2\to\infty$.
- Sections 9–10 construct the fixed-law counterexample and examine genealogy-dependent tie rules on a lattice.
- Sections 11–13 give the short-window consequences, examples, finite checks and formalization scope.

## What the Lean 4 companion proves

The formalization is partial. Theorems A–C and Proposition 1 have analytic proofs in the paper. The table distinguishes the main reductions in Lean from the assumptions needed to apply them.

| Declaration | Conclusion | Required inputs |
| --- | --- | --- |
| `localized_count_limit` | The localized count comparison (31) for an inherited colour | The compact-test estimates (30) and bounds on both count tails on the same event |
| `uniform_sampling_bound`, `forest_sampling_bound` | The error from replacing one uniform sample without replacement by independent draws is at most $\binom{k}{2}/N$ | A finite parent-map law and $k\le N$, with $N>0$ |
| `physical_joint_law` | Joint convergence of the ancestral partitions for the same sample at all cuts | Convergence of the empirical word-frequency log transforms and the marked-history identities for the limit |
| `theoremC_from_log` | One fixed offspring law gives two distinct subsequential pair merger probabilities for Gaussian steps with child-index tie breaking | The density and strip data for (4), continuity of $\alpha_U$ and both fair-colour one-gap log limits for every bounded base law $\xi_0\ge2$ |

The derivation of the log limits from the selected systems remains analytic. The archive retains the original reference to the v2.0.0 manuscript and its source digest. The file `LEAN_BUNDLE/SCOPE.md` gives the detailed hypotheses and explains the equation numbering used in the Lean sources.

## Reproduction

Check the downloaded files before rebuilding. Run the following in the package directory with Python 3.8 or newer, assertions enabled, and Tectonic.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
OMP_NUM_THREADS=1 python3 verify.py
tectonic -X compile main.tex
~~~

The bibliography is embedded. The Python companion uses only the standard library. Its integer and rational checks cover finite sampling, selection, thresholds and merger identities. Its floating-point calculations illustrate the periodic correction, saturation integral and spectral derivatives.

To inspect the formalization and check its internal manifest, run

~~~sh
tar -xJf brunet-derrida-v200-lean4-l103.tar.xz
(cd LEAN_BUNDLE && shasum -a 256 -c SHA256SUMS)
~~~

The archive contains 53 Lean modules, including the root, and 340 public theorem declarations. The recorded Nanoda replay covers 54,285 declarations including dependencies. See `LEAN_BUNDLE/verification.json` for the recorded checks and `LEAN_BUNDLE/README.md` for the pinned Linux environment needed to repeat them.
