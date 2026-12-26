# The Bolthausen–Sznitman coalescent in exact-size Brunet–Derrida systems

Qian Peng and Peiwei Wu

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Finite checks](verify.py) · [MIT license](LICENSE)

The paper follows one ordered uniform sample without replacement through
a finite list of ancestral cuts. All particles start at a common point.
With $L=\log N$ and $D=L+3\log L$, the preparation time is
$\lceil 2D^2\rceil$. The limiting partitions follow the standard
Bolthausen–Sznitman coalescent.

| Selection rule | Physical time per coalescent unit |
| --- | --- |
| Standard Brownian motion with rate-one binary splits and deletion of a leftmost particle at each split | $L^3/(2\pi^2)$ |
| Binary branching random walk retaining the rightmost $N$ of all $2N$ children | $L^3/(\pi^2 u_*^2\kappa''(u_*))$ |

The walk uses independent displacements with a bounded continuous density.
For $\kappa(u)=\log(2\mathbb E e^{uX})$, the quotient $\kappa(u)/u$ has a
unique positive interior minimizer $u_*$. The assumptions include finiteness
of $\kappa$ on a neighbourhood of $u_*$ and $\kappa''(u_*)>0$.

Theorem A treats integer terminal times. Theorem B allows arbitrary
deterministic Brownian terminal times and cuts. The conclusions concern
finite-dimensional distributions after preparation. Stationary starts,
spatial pioneer processes and rates on every mesoscopic mesh are outside
their scope.

## Build and check

Run these commands in this directory with a current TeX Live installation
and Python 3.8 or newer.

~~~sh
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
OMP_NUM_THREADS=1 python3 verify.py
~~~

The bibliography is embedded. The verifier uses one process, the Python
standard library and exact integer and rational arithmetic. Run with
assertions enabled. It checks the rates, small parent maps, stable
partition probabilities, fixed-window moments, finite threshold examples,
selected expansion coefficients and a heavy-left-tail example. The
probability estimates and convergence arguments are proved in the paper.
