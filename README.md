# The Bolthausen–Sznitman coalescent in exact-size Brunet–Derrida systems

Qian Peng and Peiwei Wu

[Paper](main.pdf) · [LaTeX source](main.tex) · [Finite checks](verify.py) · [Lean 4 companion](BrunetDerrida_L87_4K_verified.tar.gz) · [License](LICENSE)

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

## Reproduction

Run from this directory with Tectonic and Python 3.8 or newer, with assertions enabled.

~~~sh
tectonic -X compile main.tex
OMP_NUM_THREADS=1 python3 verify.py
~~~

The bibliography is embedded. The single-process Python companion uses the standard library. Its integer and rational checks cover finite sampling, selection, thresholds and merger identities. Its floating-point calculations illustrate the periodic correction, saturation integral and spectral derivatives.

The archive contains the original Lean sources, dependency pins, statement and axiom records, compressed proof export, verification logs and checksums. Section 13 maps the companion’s declaration names to this paper. The drift identity is on the positive half-line after removing the cutoffs. The interval comparison assumes a global interval error bound, and the diagonal argument transfers scalar moment estimates. The joint-law transfer takes convergence of all joint marked words as a hypothesis. The selected-process limits and counterexamples are analytic. Replaying the archive requires the pinned toolchain and dependencies.
