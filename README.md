# The Bolthausen–Sznitman coalescent in exact-size Brunet–Derrida systems

Qian Peng and Peiwei Wu

Sole corresponding author: Qian Peng <qianpeng@student.unimelb.edu.au>

[Revised manuscript source](main.tex) · [Finite checks](verify.py) · [Citation](CITATION.cff) · [License](LICENSE) · [Checksums](SHA256SUMS.txt)

**Unreleased source revision.** The external metadata mark this candidate as 2.5.0. The original manuscript date is December 26, 2026. The [included PDF](main.pdf) is the archived edition of [Peng and Wu, Zenodo, 10.5281/zenodo.25701110](https://doi.org/10.5281/zenodo.25701110). It predates the new results. The source requires a fresh build. The [archived Lean 4 companion](https://github.com/zxcipo753/brunet-derrida-hard-selection-bolthausen-sznitman/releases/download/v2.4.0/brunet-derrida-lean4-2.4.0.tar.xz) refers to that same earlier edition.

[Repository](https://github.com/zxcipo753/brunet-derrida-hard-selection-bolthausen-sznitman) · [All published versions on Zenodo](https://doi.org/10.5281/zenodo.25663444)

Start with $N$ particles at a common point and take one ordered uniform sample of fixed size without replacement. Put $L=\log N$. For deterministic terminal times $\tau_N/L^3\to T\in(0,\infty)$, the joint partition law at any fixed finite list of deterministic cuts with convergent scaled ages tends to that of the Bolthausen–Sznitman coalescent. Cuts may reach time zero.

| Model | Physical time per standard coalescent unit |
| --- | --- |
| Branching random walk retaining the rightmost $N$ children | $L^3/(\pi^2\theta^2\kappa''(\theta))$ |
| Standard Brownian motion with rate-one binary splits and leftmost deletion at each split | $L^3/(2\pi^2)$ |

**Theorems A, B and E.** In the discrete model, parents produce independent copies of a finite random list of displacements. Empty lists and dependence within a list are allowed. We require $\mathbb E\xi>1$ and a positive interior critical tilt $\theta$ of $\kappa(u)=\log\mathbb E\sum_j e^{uX_j}$ with $\theta\kappa'(\theta)=\kappa(\theta)$ and $\kappa''(\theta)>0$. Write $V_j=\theta X_j-\kappa(\theta)$ and $Y_*=\sum_j(1+(-V_j)_+)e^{V_j}$. Theorem A uses a power moment above one of $\sum_j e^{V_j}$. Theorem E replaces it by

$$
\mathbb E[Y_*(1+\log^+Y_*)^3]<\infty .
$$

More generally, (T) requires a third logarithmic moment of $Y_1=\sum_j e^{V_j}$ together with $u^3\mathbb E[Y_*\mathbf 1_{\{Y_*>e^u\}}]\to0$. Section 13 exhibits a law satisfying (T) for which the stronger displayed condition fails. Lemma 4 characterizes moments of the nonlinear wave source. Its converse concerns that source alone.

With iid steps independent of the count either sufficient condition amounts to $\mathbb E[\xi(\log^+\xi)^3]<\infty$. With dependent families even an infinite mean count is possible. At ties use fresh iid continuous keys. Resample a generation on shortage. Off all affine lattices any nonanticipating tie rule independent of the test marks suffices. The walk uses integer observations. Theorem B allows real deterministic terminal times and cuts in the Brownian model.

**Theorem C.** One fixed offspring law with $\xi\ge2$ and $\mathbb E[\xi(\log\xi)^q]<\infty$ for every $0\le q<2$ gives two different subsequential pair merger probabilities at age $\lfloor L^3\rfloor$ even with standard Gaussian steps. Thus a bare $L\log L$ hypothesis is insufficient. Whether a finite logarithmic second moment suffices remains open here.

**Theorem D.** Fix a nonnegative function $g(n)=o((\log n)^2)$. There exists one count law with the moment properties of Theorem C and $\mathbb E[\xi g(\xi)]<\infty$ such that every finite speed $c\ge 2\pi^2\log\mathbb E\xi$ occurs along a subsequence for standard Gaussian steps. For each speed the same subsequence works for all fixed sample sizes and all finite lists of deterministic cuts as in Theorem A. The law may depend on $g$. The same law has a subsequence with a standard coalescent limit on scales $b$ satisfying $L^2=o(b)$ and $b=o(L^3)$. Section 9 also gives a necessary lower bound for convex moment conditions guaranteeing convergence. Proposition 2 bounds the speed increase in terms of the batch profile, with a sharp leading coefficient. In the separated construction, finite second logarithmic moment would force the stage speeds back to the ordinary rate. The stochastic estimates remain analytic.

## Reading the proof

- Sections 1–6 derive the rate from the principal eigenfunction. Proposition 1 treats a scale-dependent law that adds rare large families.
- Sections 7–8 pass from inherited colours to one joint ancestral sample. The count comparison (31) requires inheritance without reassignment from $r$ to $t$ and $(t-r)/D^2\to\infty$.
- Sections 9–10 construct the fixed-law counterexamples, vary the subsequential speed and examine genealogy-dependent tie rules on a lattice.
- Section 11 derives short-window consequences. Section 12 proves Theorem E by controlling all terminal tests of each family together and matching the critical wave over a growing interval.
- Sections 13 and 14 give examples and specify the scope of the finite checks and archived formalization.

## What the archived Lean 4 companion proves

The Stage-1 formalization is partial. Its genealogy reductions concern the previous independent-step setting and integer cuts at or after $n_0=\lceil2(L+3\log L)^2\rceil$. The extension to dependent lists, the comparison with time zero, strict monotonicity of the rate, the shorter scale in Theorem D, Theorem E and Proposition 2 are analytic. The 97 modules, including the import root, contain 568 public theorems and 343 definitions or abbreviations. Weak convergence of the selected systems and the infinite-population limits used in Theorems A–E and Proposition 1 remain analytic.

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

`theoremD_boundary` assumes supported profiles, spectral wall data and the changing-row Gaussian joint limits for every bounded base on counts at least two at each fixed profile and positive intensity. It derives one law for all finite speeds in the stated range and one subsequence per speed for all integer-cut tests in the archived range and child orders preserving parentage. The pair probability can also approach one. `convex_necessity` uses the same analytic inputs and a universal pair-convergence guarantee to deduce the lower bound. Sufficiency remains open.

Within the archived companion, `LEAN_BUNDLE/SCOPE.md` gives the hypotheses and `LEAN_BUNDLE/reference/main.tex` identifies the corresponding historical source. The clocks for the selected processes still require the analytic estimates.

## Reproduction

The checksums cover the files as distributed, including the archived PDF. Use a separate output directory for a fresh typeset copy of the source. The bibliography is embedded.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
OMP_NUM_THREADS=1 python3 -IB verify.py
~~~

The Python companion uses the standard library and requires Python 3.8 or newer with assertions enabled. Its integer and rational checks cover finite sampling, selection, thresholds and merger identities. Its floating-point calculations illustrate the periodic correction, saturation integral and spectral derivatives. The script does not certify the asymptotic theorems.

## Author contributions and use of AI

Qian Peng and Peiwei Wu conceived the research program, shaped the mathematical framework and proof strategy, reviewed the manuscript, and take full responsibility for its content. AI assistants (Antigravity and Codex) contributed to proof exploration, verification scripting, Lean 4 formalization, and manuscript preparation and editing.
