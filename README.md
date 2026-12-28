# The Bolthausen–Sznitman coalescent in exact-size Brunet–Derrida systems

Qian Peng and Peiwei Wu

Sole corresponding author: Qian Peng <qianpeng@student.unimelb.edu.au>

[Paper](main.pdf) · [LaTeX source](main.tex) · [Finite checks](verify.py) · [Lean 4 companion](https://github.com/zxcipo753/brunet-derrida-hard-selection-bolthausen-sznitman/releases/download/v2.4.0/brunet-derrida-lean4-2.4.0.tar.xz) · [Citation](CITATION.cff) · [License](LICENSE) · [Source checksums](SHA256SUMS.txt)

[Repository](https://github.com/zxcipo753/brunet-derrida-hard-selection-bolthausen-sznitman) · [All versions on Zenodo](https://doi.org/10.5281/zenodo.25663444)

Starting with $N$ particles at a common point, we follow one ordered uniform sample without replacement through finitely many ancestral cuts. Put $L=\log N$, $D=L+3\log L$ and $n_0=\lceil 2D^2\rceil$. The oldest cut may be $n_0$.

| Model | Physical time per standard coalescent unit |
| --- | --- |
| Branching random walk with independent Galton–Watson families and selection of the rightmost $N$ children | $L^3/(\pi^2\theta^2\kappa''(\theta))$ |
| Standard Brownian motion with rate-one binary splits and leftmost deletion at each split | $L^3/(2\pi^2)$ |

**Theorems A and B.** The walk has mean family size $m=\mathbb E\xi>1$ and $\mathbb E\xi^p<\infty$ for some $p>1$. Displacements are iid and independent of the counts. The function $\kappa(u)=\log(m\,\mathbb E e^{uX})$ is finite near the positive critical tilt $\theta$, with $\theta\kappa'(\theta)=\kappa(\theta)$ and $\kappa''(\theta)>0$. The law may be singular or lattice. Use fresh iid continuous tie keys and resample a generation on shortage. Off all affine lattices, any nonanticipating tie rule independent of the test marks suffices. The Brownian result allows real deterministic terminal times and cuts.

**Theorem C.** One fixed offspring law with $\xi\ge2$ and $\mathbb E[\xi(\log\xi)^q]<\infty$ for every $0\le q<2$ gives two different subsequential pair merger probabilities at age $\lfloor L^3\rfloor$ even with standard Gaussian steps. Thus a bare $L\log L$ hypothesis is insufficient. The case of a finite logarithmic second moment remains open here.

**Theorem D.** Fix a nonnegative function $g(n)=o((\log n)^2)$. There exists one count law with the moment properties of Theorem C and $\mathbb E[\xi g(\xi)]<\infty$ such that every finite speed $c\ge 2\pi^2\log\mathbb E\xi$ occurs along a subsequence for standard Gaussian steps. For each speed the same subsequence works for all fixed sample sizes and all finite lists of deterministic cuts as in Theorem A. The law may depend on $g$. Section 9 also gives a necessary lower bound for convex moment conditions guaranteeing convergence. The stochastic estimates remain analytic.

## Reading the proof

- Sections 1–6 derive the rate from the principal eigenfunction. Proposition 1 treats a scale-dependent law that adds rare large families.
- Sections 7–8 pass from inherited colours to one joint ancestral sample. The count comparison (31) requires inheritance without reassignment from $r$ to $t$ and $(t-r)/D^2\to\infty$.
- Sections 9–10 construct the fixed-law counterexamples, vary the subsequential speed and examine genealogy-dependent tie rules on a lattice.
- Sections 11–13 give the short-window consequences, examples, finite checks and formalization scope.

## What the Lean 4 companion proves

The Stage-1 formalization is partial. The 97 modules, including the import root, contain 568 public theorems and 343 definitions or abbreviations. Weak convergence of the selected systems and the infinite-population limits used in Theorems A–D and Proposition 1 remain analytic.

### The moment boundary and Theorem C

`pure_log_law` unconditionally constructs an offspring law supported on the integers $\xi\ge2$ with

$$
\mathbb E[\xi(\log \xi)^r]<\infty \quad (0\le r<2),\qquad
\mathbb E[\xi(\log \xi)^2]=\infty .
$$

It also proves $\mathbb E[\xi^p]=\infty$ for every $p>1$. This result makes no claim about the genealogy of this law.

The conditional theorem `theoremC_all_orders` constructs its own law on the same moment boundary. For this one law and standard Gaussian steps, the pair merger probability has two distinct subsequential limits, $1-e^{-\pi^2a}$ and $1-e^{-\alpha_U(a)}$, where $a=2\log\mathbb E\xi$. These limits hold for every reordering of the children that preserves their parentage. The theorem assumes all of the following.

- The batch parameter law `parameterLaw w` is a probability measure supported on $[4/5,9/10]$.
- For every $a>0$ the strip solutions and rate representation in (4) are given for the same $w$, and $\alpha_U$ is continuous on $(0,\infty)$.
- For each bounded base law $\xi_0\ge2$, both the fixed and the scale-dependent experiments satisfy `gridLog`. For the terminal red fraction $X_N$ obtained by independent fair marking at preparation, this requires

$$
\mathbb E\log(1+xX_N)\longrightarrow
\frac{1}{\beta}\log\!\left(\frac{1+(1+x)^\beta}{2}\right).
$$

Here $x$ is any sum of two elements of $\{0,1,1/2,1/3,\ldots\}$. With $a_0=2\log\mathbb E\xi_0$, the two experiments use $\beta=e^{-\pi^2a_0}$ and $\beta=e^{-\alpha_U(a_0)}$, respectively.

### Finite partitions, the tilted walk and sampling

| Lean declarations | Scope |
| --- | --- |
| `bsGenerator`, `bs_holding`, `bs_transition`, `bs_no_other` | The full Bolthausen–Sznitman generator on finite partitions. With $b\ge1$ blocks the diagonal is $-(b-1)$. Each specified merger has rate (R) and every other off-diagonal entry is zero. |
| `compact_spine_gap` | Under the critical walk and nonlattice hypotheses, $\mathbb E\cos(tW_0-c)$ is uniformly below one on each compact set of frequency and phase pairs $(t,c)$ avoiding $t=0$. The gap may depend on the set. |
| `renewal_potential` | Let $A$ and $R$ average over the original and tilted steps of the critical walk. For continuous $h$ taking values in $[0,1]$ and $F(s)=e^sh(s)$, the finite renewal identity is $\sum_{j=0}^{n-1}R^j(RF-F)(s)=e^s[m^n A^n h(s)-h(s)]$. |
| `forest_sampling_bound`, `physical_joint_law` | For finite parent-map laws and $k\le N$ with $N>0$, one sample without replacement serves all cuts. For each specified joint word, the error from replacing it by independent draws is at most $\binom{k}{2}/N$. Joint convergence as $N\to\infty$ assumes the empirical word-frequency log limits and a target law satisfying both the transform and marked-history moment identities. |

For an inherited colour, `localized_count_limit` compares its count fraction $C$ and reproductive fraction $p$. Given the compact-test, integrability, positivity and two count-tail hypotheses on the same event $G$, Lean derives $\mathbb E[\mathbf 1_G |C-p|] \to 0$; for measurable process data this is the restricted $L^1$ estimate in (31).

### Prescribed moments and Theorem D

`theoremD_moments` establishes the moment construction. `convex_moment_boundary` characterizes when the logarithmic boundary is compatible with a finite convex moment. Neither result requires convergence.

`theoremD_boundary` assumes supported profiles, spectral wall data and the changing-row Gaussian joint limits for every bounded base on counts at least two at each fixed profile and positive intensity. It derives one law for all finite speeds in the stated range and one subsequence per speed for all integer-cut tests and child orders preserving parentage. The pair probability can also approach one. `convex_necessity` uses the same analytic inputs and a universal pair-convergence guarantee to deduce the lower bound. Sufficiency remains open.

See `LEAN_BUNDLE/SCOPE.md` for the hypotheses and `LEAN_BUNDLE/reference/main.tex` for the exact source. The clocks for the selected processes still require the analytic estimates.

## Reproduction

Check the downloaded sources before rebuilding. For a full release also run `shasum -a 256 -c RELEASE-SHA256SUMS.txt` in the directory containing the published PDF and companion. Run the following in the package directory with Python 3.8 or newer, assertions enabled, and Tectonic.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
OMP_NUM_THREADS=1 python3 -IB verify.py
tectonic main.tex
~~~

The bibliography is embedded. The Python companion uses only the standard library. Its integer and rational checks cover finite sampling, selection, thresholds and merger identities. Its floating-point calculations illustrate the periodic correction, saturation integral and spectral derivatives.

To check the companion in a fresh directory, place the archive there and run

~~~sh
tar -xJf brunet-derrida-lean4-2.4.0.tar.xz
(cd LEAN_BUNDLE && python3 -IB check_bundle.py)
~~~

This file check verifies the internal hashes, the decompressed export and the recorded verification data. It starts no proof checker. `LEAN_BUNDLE/verification.json` records the four remote checks, including the Nanoda replay. `LEAN_BUNDLE/README.md` describes the pinned Linux environment.

## Author contributions and use of AI

Qian Peng and Peiwei Wu conceived the research program, shaped the mathematical framework and proof strategy, reviewed the manuscript, and take full responsibility for its content. AI assistants (Antigravity and Codex) contributed to proof exploration, verification scripting, Lean 4 formalization, and manuscript preparation and editing.
