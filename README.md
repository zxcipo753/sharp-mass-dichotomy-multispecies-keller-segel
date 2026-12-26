# A sharp mass dichotomy for multispecies Keller–Segel systems

Peiwei Wu and Qian Peng · December 26, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Paper](main.pdf) · [LaTeX source](main.tex) · [Exact calculations](verify.py) · [Citation](CITATION.cff) · [Zenodo series](https://doi.org/10.5281/zenodo.25648489)

## What the masses determine

On $\mathbb R^d$, $d\ge3$, let $m=2-2/d$ and $-\Delta N=\delta_0$ with $N$ the Newtonian kernel. The populations satisfy

$$
\partial_t u_i=D_i\Delta u_i^m-\nabla\cdot(u_i\nabla v_i),\qquad
D_i>0,\quad\chi_{ij}\ge0.
$$

- **Instantaneous signals** satisfy $v_i=V_i[u]=\sum_j\chi_{ij}N*u_j$.
- **Diffusing signals** satisfy $\tau_i\partial_t v_i=\Delta v_i+\sum_j\chi_{ij}u_j$ with $\tau_i>0$ and no degradation.

An arrow $j\to i$ means $\chi_{ij}>0$. Delete zero-mass populations. Keep only the internal arrows of each strongly connected component $C$. If it has an edge, there is a unique multiplier $\lambda_C>0$ of the internal sensitivities admitting a continuous, decreasing, compactly supported radial equilibrium of the prescribed masses, unique in this class up to a common dilation. A singleton without a loop has $\lambda_C=\infty$. Write $S_C=1/\lambda_C$ and $S_{\rm dir}=\max_C S_C$.

For diffusing signals each component must have a common relaxation time and positive weights for which $(w_i\chi_{ij})_{i,j\in C}$ is symmetric positive semidefinite. Singular matrices are allowed. Times can differ between components and intercomponent arrows are arbitrary. A pair with only cross-attraction satisfies the instantaneous balance condition but fails the parabolic matrix condition.

| At the prescribed masses | Instantaneous signals | Diffusing signals under the block assumptions |
| --- | --- | --- |
| $S_{\rm dir}\le1$ | Every maximal solution from nonnegative integrable data is global. Strict inequality gives $B(t)\le C/t$. | Every solution from bounded integrable populations and allowed signals is global. |
| $S_{\rm dir}>1$ | Every bounded common-center radial datum collapses, even with central holes. Under detailed balance every trajectory collapses. | Some common-center radial data collapse. On an isolated supercritical block every such datum with compatible radial signals about the same center collapses. |
| Uniform linear bound on the global side | $\sup_t B(t)\le C B(0)$ for bounded data exactly when every critical component has no external input. | The same graph condition is necessary and sufficient for $\sup_t B(t)\le C B_*$. |

Here $B(t)=\max_i\|u_i(t)\|_\infty$. Collapse means a finite maximal time $T_*$ with $B(t)\to\infty$ as $t\uparrow T_*$. No moment assumption is used.

**Initial data.** For instantaneous signals the populations have strong $L^1$ traces, are bounded on compact positive-time intervals and satisfy $u_i^m,u_i^{m-1/2}\in L^2_tH^1_x$ there. The bounds extend to zero for bounded traces. Uniqueness at zero and strong $L^m$ continuity hold for $L^1\cap L^m$ data. Uniqueness at general $L^1$ traces remains open here.

For diffusing signals these population bounds hold down to zero. The initial signals are $v_i^0=N*g_i^0$ for possibly signed $g_i^0\in L^1\cap L^\infty$. Set $B_*=\max_i(\|u_i^0\|_\infty+\|g_i^0\|_\infty)$. The constant may depend on dimension, coefficients, masses and upper bounds for $\|g_i^0\|_1$. On an isolated block write $w_i\chi_{ij}=r_i\cdot r_j$. Compatibility means $w_i v_i^0=r_i\cdot(N*g)$ for one integrable bounded vector source $g$. It is automatic for positive definite blocks.

Both global existence and the uniform bound criteria hold separately for **zero initialization** and **instantaneous initialization** $v_i^0=V_i[u^0]$. In either case the bound is $C B(0)$ and the signals evolve for positive times.

## How to read the results

**Theorem A.** Under detailed balance $a_{ij}=w_i\chi_{ij}=w_j\chi_{ji}$ the threshold equals the sharp quotient

$$
S(M)=\sup_{\int f_i=M_i}
\frac{\tfrac12\sum_{i,j}a_{ij}\int f_i(N*f_j)}
{\sum_i\tfrac{w_iD_i}{m-1}\int f_i^m},
\qquad 0\le f_i\in L^1\cap L^m.
$$

At equality every integrable trace gives a bounded peak after every positive wait. For a bound $K_0$ on the initial diffusion integrals the estimate $C(K_0)(1+t^{-a})$, with $a=1/(1+\theta(1-\theta))$ and $\theta=m-1$, has the optimal short-time power uniformly over families. This includes unequal masses on the [Carrillo–Lin curve](https://doi.org/10.1016/j.jfa.2026.111783).

**Theorems B and C.** For instantaneous signals one external arrow to a critical component can force growth on one trajectory. A pure diffuser feeding all its rows realizes matching powers $(1+t)^p$ for any prescribed $p>0$ by varying the input strength. Above threshold, adjoining independent critical sources to any prescribed supercritical component gives an enlarged graph on which a nonradial stationary state and radial collapse coexist at exactly the same masses. Section 10 gives a five-population example, using the directed three-cycle with diffusivities $(27,1/2,8/3)$ and two scalar sources. For an isolated unbalanced supercritical component, global motion by translations and dilations alone is excluded. The changing-shape question remains open.

**Theorems D and E.** With diffusing signals the general failure of a uniform linear bound means arbitrarily large amplification across data. Proposition 20.1 gives divergence on a single trajectory for instantaneous initialization on a network consisting of one critical block and one self-attracting critical scalar source, with just one arrow from the source to a block row. The source has no external inputs. With $F_*$ the unit scalar equilibrium of peak one, the source starts at $(D_s/\chi_{ss})^{d/2}F_*$ at its corresponding critical mass.

| Sections | Main argument |
| --- | --- |
| 1–5 | Thresholds, comparison at all heights, equilibrium multipliers, radial comparison and critical growth |
| 6–9 | Strong initial traces, localized virial estimates, tightness and collapse without moments under balance |
| 10 | Separated equilibria, the five-population example and rigidity |
| 11–14 | Bounded solutions with a heat signal, block energy, vector stability and scale control at equality |
| 15–16 | Radial heat history, dissipation gap and collapse in dimensions three and four |
| 17–19 | Compactness of radial signals, distinct dilation rates and the removal of the energy sign in higher dimensions |
| 20–21 | Forced blocks, the two prescribed initializations, divergence along one solution and scope |

## Reproduction

Use Python 3.8 or newer with the standard library and Tectonic. Check the supplied digests before regenerating the PDF, since binary timestamps can change. Tectonic may fetch TeX resources on first use.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
python3 -I -B -W error verify.py
tectonic main.tex
~~~

The verifier performs 42,982 checks in 49 groups. Its polynomial tests clear denominators with certified signs. Coefficient signs on $d=3+x$, $d=5+x$ or $U=2+x$ for $x\ge0$ cover the specified half-lines. The other tests use finite exact inputs. The counts include identities repeated in the two parts.

| Calculations | Checks |
| --- | ---: |
| Instantaneous exponents, concentration, contact squares, first variations, cycle, growth, rooted graphs, interval tests and virial signs | 21,175 |
| Further dimension identities and signs | 81 |
| Separated sources, radius bound, five-row parameters and offset brackets | 962 |
| Harmonic kernels and graph squares | 2,428 |
| Free heat energy, radial lag, scale correction and expanding virial | 5,834 |
| Two time variables, rescaling, dissipation and two dilation rates | 8,264 |
| Fixed-length normalization and endpoint cancellation | 2,520 |
| Directed interval forces, forced time scales, annular comparison and strict supporting plane | 1,718 |

The graph tests include the singleton loop and all loop-free strongly connected labelled graphs on two through four vertices. The endpoint tests assume prescribed orthogonal dilation paths. The annular test checks the spatial sign only. The continuum minimizers, comparison principles, time derivatives, spectral coercivity, compactness, limit passages and PDE theorems are analytic. The script does not verify them.

Distributed under the [MIT License](LICENSE).
