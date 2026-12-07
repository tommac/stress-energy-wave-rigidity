# Stress–energy rigidity of the one-dimensional wave equation among general second-order evolution equations

**Tom Maciejewski** · Preprint, 2026 · [Read the paper (PDF)](paper.pdf) · [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24943545.svg)](https://doi.org/10.5281/zenodo.24943545)

## Abstract

We prove an algebraic-analytic rigidity theorem that uniquely singles out the homogeneous one-dimensional linear wave equation $u_{tt} = c^2 u_{xx}$ (with Newtonian kinetic energy $K(u_t) = \frac{1}{2} u_t^2$ and Hookean potential $W = \frac{1}{2} c^2 u_x^2$) inside the unrestricted seven-variable class of second-order equations $u_{tt} = F(x, t, u, u_x, u_t, u_{xx}, u_{xt})$. Without assuming linearity, translation invariance, Lorentz invariance, a variational Lagrangian, or quadratic energies a priori, suppose the equation admits local conservation of energy $\partial_t \mathcal{E} + \partial_x \mathcal{J} = 0$ and momentum $\partial_t \mathcal{P} + \partial_x \mathcal{S} = 0$ such that: (i) $\mathcal{E} = K(u_t) + W(x, t, u, u_x)$ splits into a strictly convex kinetic function $K(u_t)$ and a non-trivial potential $W(x, t, u, u_x) \ge 0$ vanishing at rest; (ii) energy flux is proportional to momentum density, $\mathcal{J} = \alpha \mathcal{P}$, for a constant $\alpha \neq 0$; and (iii) momentum flux equals energy density, $\mathcal{S} = \mathcal{E}$. Eliminating $F$ on two-jet space yields the factorized identity $(K'(u_t) + \mathcal{P}_{u_x}) \cdot ((K'(u_t))^2 - \alpha \mathcal{P}_{u_t}^2) = 0$; a connected-interval monotonicity and $C^2$-gluing argument rules out the chiral factor globally, forcing $\alpha = c^2 > 0$, $K”'(u_t) \equiv 0$, $W \equiv \frac{1}{2} c^2 u_x^2$, and $F \equiv c^2 u_{xx}$. Five closed-form PDE counterexamples, including a skewed hyperbolic equation $u_{tt} = c^2 u_{xx} + 2 b u_{xt}$ conserving energy and modified momentum with $\mathcal{S} = \mathcal{E}$, prove that every hypothesis is sharp.

## What was done

- Unrestricted seven-variable PDE rigidity of u_tt = c^2 u_xx (Theorem 2.1 & Corollary 2.2): without assuming linearity, translation invariance, Lorentz invariance, a variational Lagrangian, or quadratic kinetic energy a priori, local energy and momentum conservation subject to E = K(u_t) + W(x, t, u, u_x) (K'' > 0, W >= 0 non-trivial vanishing at rest), flux-momentum proportionality J = alpha P (alpha != 0), and radiation pressure balance S = E uniquely force alpha = c^2 > 0, K(u_t) = (1/2) u_t^2, W = (1/2) c^2 u_x^2, P = -u_x u_t, and F = c^2 u_xx.
- Two-branch jet factorization and connected-interval C^2-gluing elimination (Sections 3-4): eliminating F on 2-jet space yields (K'(u_t) + P_{u_x})((K'(u_t))^2 - alpha P_{u_t}^2) = 0; a connected-interval monotonicity and mixed-partial argument eliminates the chiral factor globally and deduces K'''(u_t) = 0.
- Complete sharpness atlas (Proposition 2.3): constructs five explicit closed-form PDEs—nonlinear Klein-Gordon, skewed hyperbolic u_tt = c^2 u_xx + 2 b u_xt (which preserves S = E), chiral transport-wave u_tt = -c u_xt, point-transformed nonlinear wave u_tt = c^2 u_xx + c^2 u_x^2 - u_t^2, and elliptic Laplace u_tt = -c^2 u_xx—proving every hypothesis is indispensable.

## Contents

| File | What it is |
|---|---|
| [`paper.pdf`](paper.pdf) | The paper (8 pages) |
| [`paper.tex`](paper.tex) | Its LaTeX source |
| [`anc/verify.py`](anc/verify.py) | Standalone Python 3 verification suite (standard library only; under a second) checking the universal two-branch jet factorization, Branch 1 polynomial reduction, and all closed-form conservation-law counterexamples over Q. |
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
  doi    = {10.5281/zenodo.24943545},
}
```

## Status

This is a preprint and has not been peer reviewed. If you find an error, please open an issue.

## License

The paper is licensed under [CC BY 4.0](LICENSE). The code in `anc/` is under the [MIT License](LICENSE-CODE).
