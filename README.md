# A sharp mass dichotomy for multispecies Keller–Segel systems

Peiwei Wu and Qian Peng · December 26, 2026  
Correspondence to [Qian Peng](mailto:zxcipo753@gmail.com)

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Exact calculations](verify.py) · [Citation](CITATION.cff)

## Result

For finitely many populations on $\mathbb R^d$, $d\ge 3$, consider parabolic–elliptic Newtonian attraction with common diffusion power $m=2-2/d$. The positive diffusivities $D_i$ and nonnegative sensitivities $\chi_{ij}$ admit positive weights $w_i$ with $a_{ij}=w_i\chi_{ij}=w_j\chi_{ji}$. Set $k_i=w_i D_i$ and normalize the Newtonian kernel by $-\Delta N=\delta_0$. The matrix $A$ is symmetric and entrywise nonnegative. Self-attraction is allowed.

At prescribed species masses $M_i$, define

$$
S(M)=\sup_{\int f_i=M_i}
\frac{\tfrac12\sum_{i,j}a_{ij}\int f_i(N*f_j)}
{\sum_i \tfrac{k_i}{m-1}\int f_i^m},
\qquad 0\le f_i\in L^1\cap L^m.
$$

For **every** nonnegative bounded integrable datum of finite second moment, Theorem 1 gives a unique maximal bounded weak solution.

| Mass regime | Conclusion |
| --- | --- |
| $S(M)<1$ | Global existence by coercivity. |
| $S(M)=1$ | Global existence, including unequal masses in the two-species cross-attraction system. |
| $S(M)>1$ | The sum of spatial essential suprema tends to infinity at a finite maximal time, including for nonradial data with positive initial free energy. |

Delete zero-mass species before forming components. The largest component ratio determines the threshold. Each solution is continuous in time into $L^1$ and bounded in space-time on every compact lifespan interval, with $u_i^m,u_i^{m-1/2}\in L^2_tH^1_x$ there.

## Relation to earlier results

[Carrillo and Lin](https://doi.org/10.1016/j.jfa.2026.111783) identified the exact two-species curve in equations (1.10)–(1.11). Their Theorem 1.4 gives global existence below it for their admissible data, which include an initial $H^1$ assumption, and constructs negative-energy blow-up data above it. [Figure 2 and the text on p. 11](https://ora.ox.ac.uk/objects/uuid:38cdff93-dbbb-4f29-8661-52dad88e8db4/files/r2v23vx299#page=11) leave equality and the conclusion for every supercritical datum undecided. The paper appeared online December 1, 2026 in *Journal of Functional Analysis* **292**(6), 111783 (2027).

[Blanchet, Carrillo and Laurençot](https://doi.org/10.1007/s00526-008-0200-7) proved the scalar endpoint and negative-energy blow-up above it, with $\nabla (u^0)^m\in L^2$ among their assumptions. They [left open](https://arxiv.org/pdf/0801.2310#page=5) whether positive-energy supercritical solutions could be global. [Bedrossian and Kim](https://doi.org/10.1137/120882731) proved blow-up in the homogeneous scalar problem for continuous radial supercritical data of finite second moment with $u^0(0)>0$, including examples of arbitrarily large positive energy. See [Theorem 9](https://arxiv.org/pdf/1108.5301#page=9). [Yao, Lemma 3.1](https://www.numdam.org/article/AIHPC_2014__31_1_81_0.pdf#page=7) gives a uniform-in-time scalar bound at critical mass for bounded continuous data of finite second moment. [Elbar, Fernández-Jiménez and Santambrogio](https://arxiv.org/pdf/2512.17772#page=4) identify the remaining supercritical question for general data. Their [Theorem 1.7(iii)](https://arxiv.org/pdf/2512.17772#page=9) has a finite-horizon constant for critical scalar $L^m$ data.

The advances here are global existence on the full critical surface for the stated systems and finite-time breakdown for every supercritical datum in the class.

## Reading the proof

- Sections 2–3 restore coercivity on small cubes at a putative finite terminal time. A tail estimate preserves variance, and a mass deficit gives a strict loss in the variational quotient.
- Sections 4–6 study arbitrary profiles with small confined dissipation. Bounds on the second moment preserve mass on the expansion scale. Smaller scales may lose mass. A quantitative interval estimate and a radial comparison control what can remain. The scalar precedents are [Carrillo, Hittmeir, Volzone and Yao](https://doi.org/10.1007/s00222-019-00898-x) and [Calvez, Carrillo and Hoffmann](https://doi.org/10.1016/j.na.2020.112222).
- Section 7 rules out mass spread across many annuli. On each connected supercritical component the confined dissipation has positive infimum under a fixed upper bound on the second moment, without a common density or energy bound. Corollary 6 gives an implicit variational lifespan estimate.
- Section 8 proves the local theory, energy identities, uniqueness and continuation. Section 9 explains the scope.

The result does not establish uniform bounds at infinite time for coupled critical populations, identify which species diverge or describe continuation after collapse. It gives no closed formula for the unequal-mass threshold. Different powers, irreversible interactions, time-dependent or non-Newtonian signals, bounded domains, arbitrary initial measures and infinite variance fall outside the theorem.

## Reproduction

From this directory run

~~~sh
python3 -I -B verify.py
tectonic --keep-logs main.tex
~~~

The script runs with Python 3.8 or newer. It uses SymPy when available. Otherwise it uses exact sparse polynomials over rational numbers and explicit elementary differentiation rules. It requires no data files or network access. Tectonic may download its TeX packages on first use.

| Calculation | Scope |
| --- | --- |
| 43 identities | Scaling, energy and moment algebra, interpolation, the radial supporting plane and iteration exponents |
| 18 signs | Positive constants and nonnegative coefficients in numerator and denominator after $d=3+x$ and, where relevant, $p=8+y$, with $p=4$ checked separately |
| 612 interval tests | Exact piecewise integration of the paired first moment for $6\times6\times17$ rational triples |
| 625 shell comparisons | Selection under possible changes of order for $5^4$ label pairs, averaging ties that are null in the analytic argument |

The script takes the differential identities and radial equation as inputs. It does not simulate the system or certify the analytic estimates, compactness arguments, limiting operations, or the PDE theorem.

The package is distributed under the [MIT License](LICENSE).
