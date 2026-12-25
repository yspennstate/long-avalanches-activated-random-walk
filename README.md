# Long avalanches and Gaussian fluctuations in activated random walk

Zenodo: [doi:10.5281/zenodo.25627169](https://doi.org/10.5281/zenodo.25627169) (all versions).

**Yitzchak Shmalo** · Preprint · December 2026

[Read the paper](paper/paper.pdf) · [LaTeX source](paper/paper.tex) · [Finite checks](code/check_graphs.py) · [Recorded output](code/check_graphs.txt)

One addition to an activated random walk can fall asleep immediately or trigger a long avalanche. If it is long, does the final configuration tell us where the particles started? How much can we infer about the next avalanche from the work and the departure counts we just observed?

## Results

On a connected simple graph with $N$ vertices, suppose some all-active placement at a given mass has expected stabilization work at least $\exp(aN)$ for fixed $a>0$. Work counts jumps. The maximum expectation among all-active starts at mass $j$ is denoted by $B_j$.

* **Section 1** gives exponential and Gaussian approximations. After a long run, scaling the centered departure counts by the square root of the observed work per vertex produces a Gaussian approximation whose covariance depends only on the graph. For a sequence of additions in the slow regime, the long-run indicators are close to independent Bernoulli variables with parameters $1-B_{j-1}/B_j$, jointly with a fresh endpoint.
* **Section 2** treats feedback. The site of the next addition and the decision to stop can depend on comparisons of previous work and spatial fluctuations. A complete graph and a complete bipartite graph show two ways that information about a vacancy can change the answer.
* **Section 3** identifies ranges on cycles and higher-dimensional tori where the work hypothesis follows from prior results. The extension to every density strictly above the infinite-volume critical density in higher dimensions assumes a separate upper-tail estimate on wired cubes. The paper spells out the required hypothesis.

Section 4 gives open problems. The proofs are in Appendices A–G. A notation table links back to the definitions. Estimates for starts with sleepers are additive on the event of a long run.

## Reproduce the checks

Run `python code/check_graphs.py` from the repository root with Python 3.10 or later. Only the standard library is needed. Use the ordinary interpreter with assertions enabled.

The program uses rational arithmetic to check the covariance calculation on all connected labeled simple graphs of orders two through five. It solves the finite absorbing chains on five graphs at sleep rate 1/8, checks 1,098 lists of drives and verifies the signed balance on the four-vertex complete bipartite graph. The proofs of the asymptotic results are analytic.

## Build

Compile `paper/paper.tex` in its directory with Tectonic or a current LaTeX installation, repeating until references resolve. All diagrams are drawn in the source, and the bibliography is included. The paper describes funding, competing interests and the role of AI in the research and finite checks.
