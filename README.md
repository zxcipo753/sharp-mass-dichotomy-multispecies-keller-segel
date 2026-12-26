# A sharp mass dichotomy for multispecies Keller–Segel systems

Peiwei Wu and Qian Peng · December 26, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Paper](main.pdf) · [LaTeX source](main.tex) · [Exact calculations](verify.py) · [Citation](CITATION.cff) · [All releases on Zenodo](https://doi.org/10.5281/zenodo.25648489)

## What the masses determine

We study a finite parabolic–elliptic system on $\mathbb R^d$, $d\ge 3$, with $m=2-2/d$,

$$
\partial_t u_i=D_i\Delta u_i^m-\nabla\cdot(u_i\nabla V_i),\qquad
V_i=\sum_j\chi_{ij}N*u_j,\qquad -\Delta N=\delta_0.
$$

Diffusivities are positive and sensitivities are nonnegative. An arrow $j\to i$ means $\chi_{ij}>0$. Self-attraction is allowed. Delete zero-mass species before forming the graph.

Every nonnegative integrable density vector admits a maximal solution. No spatial moment is required. The solutions have a strong $L^1$ trace and are bounded on compact positive-time intervals, with $u_i^m,u_i^{m-1/2}\in L^2_tH^1_x$ there. For bounded data these bounds extend to time zero. For $L^1\cap L^m$ data uniqueness and strong $L^m$ continuity at zero hold. Uniqueness at a general $L^1$ trace remains open here.

Write $B(t)=\max_i\|u_i(t)\|_\infty$. Collapse means that the maximal time $T_*$ is finite and $B(t)$ tends to infinity as $t$ increases to $T_*$. A single species can cause breakdown.

### Theorem A under detailed balance

Suppose $a_{ij}=w_i\chi_{ij}=w_j\chi_{ji}$ for some $w_i>0$. At the prescribed masses $M_i$ form

$$
S(M)=\sup_{\int f_i=M_i}
\frac{\tfrac12\sum_{i,j}a_{ij}\int f_i(N*f_j)}
{\sum_i \tfrac{w_iD_i}{m-1}\int f_i^m},
\qquad 0\le f_i\in L^1\cap L^m.
$$

| Mass regime | Conclusion for every maximal solution |
| --- | --- |
| $S<1$ | Global with $B(t)\le C/t$ for every $t>0$, independently of the initial shapes. |
| $S=1$ | Global and uniformly bounded after every positive waiting time. Bounded data satisfy $\sup_{t\ge0} B(t)\le C B(0)$. |
| $S>1$ | **Every trajectory collapses in finite time**, including nonradial data and traces with undefined initial energy. |

At equality, $L^1\cap L^m$ data satisfy $B(t)\le C(K_0)(1+t^{-a})$ with $a=1/(1+\theta(1-\theta))$ and $\theta=m-1$. The constant uses the dimension, coefficients, masses and a bound $K_0$ on the initial $m$-power integrals. This short-time power is optimal uniformly over such families. The result includes unequal masses on the [Carrillo–Lin cross-attraction curve](https://doi.org/10.1016/j.jfa.2026.111783).

### Theorem B for a general directed graph

Keep only the internal arrows of each strongly connected component $C$. On a component with an edge, there is a unique multiplier $\lambda_C>0$ of the internal sensitivities admitting a continuous decreasing radial equilibrium with the prescribed masses and compact support. This equilibrium is unique in the stated class up to common dilation. Set $\lambda_C=\infty$ for a singleton without a loop and $S_{\rm dir}=\max_C 1/\lambda_C$. Under detailed balance this equals $S$.

- **All data are global** exactly when $S_{\rm dir}\le1$. Each maximal solution is then global. Strict inequality gives $B(t)\le C/t$.
- Above one, **every bounded datum radial about one common center** collapses in finite time. The profiles may have central holes. Whether a nonradial global trajectory can coexist with such collapse in an unbalanced system remains open.
- At equality, all bounded data stay uniformly bounded exactly when every critical component ($\lambda_C=1$) has no incoming arrow from another component. Under this condition the all-time estimate $C B(0)$ holds for bounded data, and every solution from an integrable trace is bounded after each positive wait.

In dimension three, take the unit cycle $3\to1\to2\to3$, diffusivities $(27,1/2,8/3)$ and masses $\rho(1,8,27)M_c$ for $\rho>0$, where $M_c$ is the unit scalar critical mass. Its multiplier is $\rho^{-2/3}$. At $\rho=1$ adding a pure diffuser with just one arrow $4\to1$ leaves global existence intact. Some bounded compactly supported data now produce growth at least $c(1+t)^b$ in physical time, for some $b>0$. In a separate construction with common input to every critical row, choosing the input strength realizes matching bounds of order $(1+t)^p$ for any prescribed $p>0$ along one trajectory.

## Reading the proof

| Sections | Argument |
| --- | --- |
| 1–3 | The solution class, two thresholds, comparison of positive-part integrals at all heights, and the stationary multiplier. A radial supporting plane identifies the balanced quotient. |
| 4–5 | Comparison of enclosed masses, radial collapse and propagation of an incoming signal across a critical component. |
| 6 | Local construction, continuation, smoothing, strong initial traces, uniqueness for finite initial diffusion energy and sharpness over families. |
| 7–9 | Paired virial estimates, recovery of tightness with bounded interval tests, exclusion of concentration across many scales and moment-free collapse. Corollary 9.1 gives a separate implicit lifespan bound for bounded data with finite second moment. |
| 10 | Limitations, including time-dependent signals and continuation past collapse. |

## Reproduction

Run from this directory with Python 3.8 or newer and Tectonic. The verifier uses only the Python standard library. Check the supplied files before regenerating the PDF, since build timestamps may change the binary digest. Tectonic may fetch TeX resources on first use.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
python3 -I -B -W error verify.py
tectonic --keep-logs main.tex
~~~

The verifier checks 24 rational identities and 25 positivity certificates for all real $d\ge3$, using polynomial coefficients after $d=3+x$ and checking the denominators. The remaining checks are finite.

| Calculation | Cases |
| --- | --- |
| Concentration on four-entry lists and contact-square identities | 1,280 and 490 |
| First variations of the reduced deformation and exterior signs | 648 and 405 |
| Cycle equations, threshold orientations and growth comparisons | 9, 3 and 648 |
| Rooted graph inequalities with sample constants and enumeration counts | 6,481 and 4 |
| Clipped interval averages, pair and confinement signs, energy square completions | 5,236, 2,835 and 3,087 |

The graph enumeration covers the singleton loop and all loop-free strongly connected labelled graphs on two to four vertices. The first variations use exact dual numbers at sample inputs. The script takes the analytic formulas as inputs. It does not prove the uniform remainder at moving edges, the comparison principles, compactness or either PDE theorem.

Distributed under the [MIT License](LICENSE).
