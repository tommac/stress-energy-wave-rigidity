# Stress–energy rigidity of the one-dimensional wave equation among general second-order evolution equations

**Tom Maciejewski** · Preprint, 2026 · [Read the paper (PDF)](paper.pdf) · [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25182673.svg)](https://doi.org/10.5281/zenodo.25182673)

## Abstract

We prove an inverse constitutive rigidity theorem singling out the homogeneous one-dimensional linear wave equation $u_{tt} = c^2 u_{xx}$ inside the unrestricted continuous seven-variable class $u_{tt} = F(x, t, u, u_x, u_t, u_{xx}, u_{xt})$ ($F \in C^0(\mathbb{R}^7)$). Assuming no linearity, translation invariance, Lorentz invariance, variational Lagrangian, quadratic kinetic energy, or current-scale normalization a priori, suppose the equation admits globally defined first-order currents $\mathcal{E}, \mathcal{J}, \mathcal{P}, \mathcal{S} \in C^2(\mathbb{R}^5)$ satisfying local conservation $\partial_t \mathcal{E} + \partial_x \mathcal{J} = 0$ and $\partial_t \mathcal{P} + \partial_x \mathcal{S} = 0$ across all reduced two-jets on $\mathbb{R}^7$ such that: (i) $\mathcal{E} = K(u_t) + W(x, t, u, u_x)$ with $K \in C^3(\mathbb{R})$ satisfying $K'(0) = 0$ and $K”(u_t) > 0$ everywhere, and non-trivial $W \in C^2(\mathbb{R}^4)$ satisfying $W \ge 0$ and $W(x, t, 0, 0) = 0$; (ii) $\mathcal{J} = \alpha \mathcal{P}$ for a constant $\alpha \neq 0$; and (iii) $\mathcal{S} = \mathcal{E}$. Eliminating $F$ via a division-free polynomial syzygy yields $(K'(u_t) + \mathcal{P}_{u_x})((K'(u_t))^2 - \alpha \mathcal{P}_{u_t}^2) = 0$, and the continuous ratio $\mathcal{P}_{u_x u_t}/K”(u_t) \in C^0(\mathbb{R}^5)$ eliminates the chiral factor globally, forcing $\alpha = c^2 > 0$, $F \equiv c^2 u_{xx}$, and—up to overall mass scale $\kappa_0 = K”(0) > 0$ and rest constants $k_0, p_0 \in \mathbb{R}$—$K(u_t) = \frac{1}{2}\kappa_0 u_t^2 + k_0$, $W = \frac{1}{2}\kappa_0 c^2 u_x^2$, and $\mathcal{P} = -\kappa_0 u_x u_t + p_0$. Seven closed-form PDE witnesses separate the structural hypotheses and individual conservation laws.

## What was done

- Seven-variable PDE rigidity of u_tt = c^2 u_xx without current-scale normalization (Theorem 2.1 & Corollary 2.2): for F in C^0(R^7) (requiring no linearity, translation invariance, Lorentz invariance, Lagrangian structure, quadratic kinetic energy, or unit mass-scale normalization K''(0) = 1), first-order local energy and momentum conservation on all reduced 2-jets subject to E = K(u_t) + W(x, t, u, u_x) (K'(0) = 0, K'' > 0 everywhere, W >= 0 non-trivial vanishing at (u, u_x) = (0, 0)), J = alpha P (alpha != 0), and S = E uniquely force alpha = c^2 > 0, F = c^2 u_xx, and K(u_t) = (kappa_0 / 2) u_t^2 + k_0, W = (kappa_0 / 2) c^2 u_x^2, P = -kappa_0 u_x u_t + p_0 (kappa_0 = K''(0) > 0).
- Division-free two-branch syzygy and continuous-ratio chiral elimination (Sections 3-4): eliminating F on 2-jet space yields the polynomial syzygy k C_q + P_v C_r = (k + P_p)(k^2 - alpha P_v^2) (k = K'(u_t)); the continuous ratio R = P_{u_x u_t} / K''(u_t) in C^0(R^5) takes values 0 on {Phi != 0} and -1 on int{Phi = 0} (whose union is dense in connected R^5), eliminating the chiral branch in ten lines and forcing K'''(u_t) = 0.
- Targeted hypothesis-drop witnesses and Duhamel local C^2 solvability (Proposition 2.3 & Table 1): exhibits seven closed-form single-hypothesis witnesses separating (H3), (H2), W != 0, separability E = K + W, W >= 0, and each individual conservation law in (H4) (plus a quasilinear hyperelastic reference), with explicit Duhamel Banach-contraction local C^2 solvability for semilinear Klein-Gordon.

## Contents

| File | What it is |
|---|---|
| [`paper.pdf`](paper.pdf) | The paper (7 pages) |
| [`paper.tex`](paper.tex) | Its LaTeX source |
| [`anc/verify.py`](anc/verify.py) | Standalone Python 3 verification suite (standard library only; RuntimeError guards) performing exact symbolic multivariate polynomial-ring verification over Q of the 16-variable jet elimination and division-free syzygy, unnormalized Branch 1 reduction, and all seven hypothesis-drop PDEs. |
| [`anc/verification-output.txt`](anc/verification-output.txt) | What the scripts printed when this version was built |

## Checking the computations

```bash
python3 anc/verify.py
```

## Citing this paper

```bibtex
@misc{maciejewski2026stressenergywave,
  author = {Maciejewski, Tom},
  title  = {Stress–energy rigidity of the one-dimensional wave equation among general second-order evolution equations},
  year   = {2026},
  note   = {Preprint},
  doi    = {10.5281/zenodo.25182673},
}
```

## Status

This is a preprint and has not been peer reviewed. If you find an error, please open an issue.

## License

The paper is licensed under [CC BY 4.0](LICENSE). The code in `anc/` is under the [MIT License](LICENSE-CODE).
