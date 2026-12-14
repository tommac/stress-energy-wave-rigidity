#!/usr/bin/env python3
"""Standalone symbolic differential-polynomial verification suite for:
Stress-energy rigidity of the one-dimensional wave equation among general
second-order evolution equations.

Uses only the Python 3 standard library (fractions) to perform exact symbolic
multivariate polynomial-ring computations over Q (no sampled numerical tuples
and no division by K'(v)), with explicit RuntimeError checks.
"""
from fractions import Fraction


def require(cond, msg):
    if not cond:
        raise RuntimeError(f"Verification failed: {msg}")


def poly_clean(p):
    return {e: c for e, c in p.items() if c != 0}


def poly_const(c, nvars):
    cf = Fraction(c)
    return {} if cf == 0 else {(0,) * nvars: cf}


def poly_var(idx, nvars):
    e = [0] * nvars
    e[idx] = 1
    return {tuple(e): Fraction(1, 1)}


def poly_add(a, b):
    out = dict(a)
    for e, c in b.items():
        out[e] = out.get(e, Fraction(0, 1)) + c
    return poly_clean(out)


def poly_sub(a, b):
    out = dict(a)
    for e, c in b.items():
        out[e] = out.get(e, Fraction(0, 1)) - c
    return poly_clean(out)


def poly_neg(a):
    return {e: -c for e, c in a.items()}


def poly_mul(a, b):
    out = {}
    for ea, ca in a.items():
        for eb, cb in b.items():
            ec = tuple(x + y for x, y in zip(ea, eb))
            out[ec] = out.get(ec, Fraction(0, 1)) + ca * cb
    return poly_clean(out)


def poly_coeff_linear(p, idx):
    """Extract coefficient of var(idx)^1 assuming degree <= 1 in var(idx)."""
    out = {}
    for e, c in p.items():
        deg = e[idx]
        require(deg in (0, 1), f"Unexpected degree {deg} in variable {idx}")
        if deg == 1:
            ne = list(e)
            ne[idx] = 0
            out[tuple(ne)] = out.get(tuple(ne), Fraction(0, 1)) + c
    return poly_clean(out)


def poly_has_var(p, idx):
    return any(e[idx] != 0 for e in p)


def check_universal_jet_syzygy():
    # 16-variable polynomial ring over Q:
    # 0:k (=K'(v)), 1:Wt, 2:Wx, 3:Wu, 4:Wp, 5:Pt, 6:Px, 7:Pu, 8:Pp, 9:Pv,
    # 10:alpha, 11:p, 12:v, 13:r, 14:q, 15:F
    nv = 16
    (
        k,
        wt,
        wx,
        wu,
        wp,
        pt,
        px,
        pu,
        pp,
        pv,
        alpha,
        p,
        v,
        r,
        q,
        f_var,
    ) = [poly_var(i, nv) for i in range(nv)]

    # eq1 = k*F + Wt + v*Wu + q*Wp + alpha*(Px + p*Pu + r*Pp + q*Pv)
    p_sum = poly_add(
        poly_add(px, poly_mul(p, pu)),
        poly_add(poly_mul(r, pp), poly_mul(q, pv)),
    )
    eq1 = poly_add(
        poly_add(poly_mul(k, f_var), wt),
        poly_add(poly_add(poly_mul(v, wu), poly_mul(q, wp)), poly_mul(alpha, p_sum)),
    )

    # eq2 = Pt + v*Pu + q*Pp + F*Pv + k*q + Wx + p*Wu + r*Wp
    eq2 = poly_add(
        poly_add(poly_add(pt, poly_mul(v, pu)), poly_add(poly_mul(q, pp), poly_mul(f_var, pv))),
        poly_add(poly_add(poly_mul(k, q), wx), poly_add(poly_mul(p, wu), poly_mul(r, wp))),
    )

    # Eliminate F without division: comb = k * eq2 - Pv * eq1
    comb = poly_sub(poly_mul(k, eq2), poly_mul(pv, eq1))
    require(not poly_has_var(comb, 15), "F did not cancel identically in k*eq2 - Pv*eq1")

    cr = poly_coeff_linear(comb, 13)  # coefficient of r
    cq = poly_coeff_linear(comb, 14)  # coefficient of q

    expected_cr = poly_sub(poly_mul(k, wp), poly_mul(alpha, poly_mul(pv, pp)))
    require(poly_sub(cr, expected_cr) == {}, "Symbolic r-coefficient Cr mismatch")

    expected_cq = poly_sub(
        poly_mul(k, poly_add(k, pp)),
        poly_mul(pv, poly_add(wp, poly_mul(alpha, pv))),
    )
    require(poly_sub(cq, expected_cq) == {}, "Symbolic q-coefficient Cq mismatch")

    # Division-free universal polynomial syzygy in Q[k, Wp, Pp, Pv, alpha]:
    # k * Cq + Pv * Cr == (k + Pp) * (k^2 - alpha * Pv^2)
    syz_lhs = poly_add(poly_mul(k, cq), poly_mul(pv, cr))
    syz_rhs = poly_mul(
        poly_add(k, pp),
        poly_sub(poly_mul(k, k), poly_mul(alpha, poly_mul(pv, pv))),
    )
    require(
        poly_sub(syz_lhs, syz_rhs) == {},
        "Division-free syzygy k*Cq + Pv*Cr - (k+Pp)*(k^2 - alpha*Pv^2) != 0",
    )


def check_branch1_unnormalized_reduction():
    # 15-variable polynomial ring over Q including arbitrary positive scale kappa0 = K''(0):
    # 0:kap, 1:alpha, 2:A, 3:Ax, 4:Au, 5:B, 6:Bx, 7:Bt, 8:Bu, 9:W0x, 10:W0u, 11:p, 12:v, 13:r, 14:q
    nv = 15
    kap, alpha, a, ax, au, b_var, bx, bt, bu, w0x, w0u, p, v, r, q = [
        poly_var(i, nv) for i in range(nv)
    ]
    two = poly_const(2, nv)
    inv_kap_bu = bu  # write kappa0 * At = Bu to stay purely polynomial without 1/kap!
    # More cleanly, parametrize Bu := kap * At so zero division by kap is needed:
    # Replace variable 8 by At, and define Bu = kap * At, W0u = kap * G0u!
    at = bu
    bu_poly = poly_mul(kap, at)
    g0u = w0u  # W_{0,u} := kap * g0u so F = alpha*r - alpha*Ax - g0u is polynomial!
    w0u_poly = poly_mul(kap, g0u)
    w0t_poly = poly_neg(poly_mul(alpha, bx))

    # K'(v) = kap * v; P = kap*(-p + A)*v + B; W = (1/2)*kap*alpha*p^2 - kap*alpha*A*p + W0
    kv = poly_mul(kap, v)
    pt = poly_add(poly_mul(poly_mul(kap, at), v), bt)
    px = poly_add(poly_mul(poly_mul(kap, ax), v), bx)
    pu = poly_add(poly_mul(poly_mul(kap, au), v), bu_poly)
    pp = poly_neg(poly_mul(kap, v))
    pv = poly_mul(kap, poly_sub(a, p))

    wt = poly_add(poly_neg(poly_mul(poly_mul(kap, alpha), poly_mul(at, p))), w0t_poly)
    wx = poly_add(poly_neg(poly_mul(poly_mul(kap, alpha), poly_mul(ax, p))), w0x)
    wu = poly_add(poly_neg(poly_mul(poly_mul(kap, alpha), poly_mul(au, p))), w0u_poly)
    wp = poly_mul(poly_mul(kap, alpha), poly_sub(p, a))

    # F = alpha * r - alpha * Ax - W_{0,u}/kap = alpha * r - alpha * Ax - g0u
    f1 = poly_sub(poly_sub(poly_mul(alpha, r), poly_mul(alpha, ax)), g0u)

    p_sum = poly_add(
        poly_add(px, poly_mul(p, pu)),
        poly_add(poly_mul(r, pp), poly_mul(q, pv)),
    )
    eq1_b1 = poly_add(
        poly_add(poly_mul(kv, f1), wt),
        poly_add(poly_add(poly_mul(v, wu), poly_mul(q, wp)), poly_mul(alpha, p_sum)),
    )
    require(eq1_b1 == {}, "Branch 1 symbolic energy conservation residual failed to vanish")

    eq2_b1 = poly_add(
        poly_add(poly_add(pt, poly_mul(v, pu)), poly_add(poly_mul(q, pp), poly_mul(f1, pv))),
        poly_add(poly_add(poly_mul(kv, q), wx), poly_add(poly_mul(p, wu), poly_mul(r, wp))),
    )
    expected_eq2 = poly_add(
        poly_add(
            poly_mul(kap, poly_mul(au, poly_mul(v, v))),
            poly_mul(two, poly_mul(bu_poly, v)),
        ),
        poly_add(
            poly_add(
                poly_neg(poly_mul(poly_mul(kap, alpha), poly_mul(au, poly_mul(p, p)))),
                poly_mul(two, poly_mul(w0u_poly, p)),
            ),
            poly_sub(
                poly_add(bt, w0x),
                poly_add(
                    poly_mul(poly_mul(kap, alpha), poly_mul(a, ax)),
                    poly_mul(a, w0u_poly),
                ),
            ),
        ),
    )
    require(poly_sub(eq2_b1, expected_eq2) == {}, "Branch 1 symbolic momentum polynomial mismatch")


def check_sharpness_pdes_symbolically():
    # 10-variable polynomial ring over Q:
    # 0:c, 1:b, 2:p, 3:v, 4:r, 5:q, 6:u, 7:U_val, 8:Up_val, 9:E2u
    nv = 10
    c, b_var, p, v, r, q, u, u_pot, up_pot, e2u = [poly_var(i, nv) for i in range(nv)]
    half = poly_const(Fraction(1, 2), nv)
    two = poly_const(2, nv)
    three = poly_const(3, nv)
    c2 = poly_mul(c, c)

    # (1) Dropping (H3) S = E only: Klein-Gordon u_tt = c^2 u_xx - U'(u)
    f_kg = poly_sub(poly_mul(c2, r), up_pot)
    dt_e_kg = poly_add(poly_add(poly_mul(up_pot, v), poly_mul(c2, poly_mul(p, q))), poly_mul(v, f_kg))
    dx_j_kg = poly_neg(poly_mul(c2, poly_add(poly_mul(r, v), poly_mul(p, q))))
    dt_p_kg = poly_sub(poly_neg(poly_mul(q, v)), poly_mul(p, f_kg))
    dx_s_kg = poly_add(poly_sub(poly_mul(c2, poly_mul(p, r)), poly_mul(up_pot, p)), poly_mul(v, q))
    require(poly_add(dt_e_kg, dx_j_kg) == {}, "Klein-Gordon symbolic energy law failed")
    require(poly_add(dt_p_kg, dx_s_kg) == {}, "Klein-Gordon symbolic momentum law failed")

    # (2) Dropping (H2) J = alpha*P only: skewed wave u_tt = c^2 u_xx + 2 b u_xt
    f_sk = poly_add(poly_mul(c2, r), poly_mul(two, poly_mul(b_var, q)))
    dt_e_sk = poly_add(poly_mul(c2, poly_mul(p, q)), poly_mul(v, f_sk))
    dx_j_sk = poly_sub(
        poly_neg(poly_mul(c2, poly_mul(v, r))),
        poly_mul(poly_add(poly_mul(c2, p), poly_mul(two, poly_mul(b_var, v))), q),
    )
    dt_p_sk = poly_sub(
        poly_mul(poly_sub(poly_mul(two, poly_mul(b_var, p)), v), q),
        poly_mul(p, f_sk),
    )
    dx_s_sk = poly_add(poly_mul(c2, poly_mul(p, r)), poly_mul(v, q))
    require(poly_add(dt_e_sk, dx_j_sk) == {}, "Skewed wave symbolic energy law failed")
    require(poly_add(dt_p_sk, dx_s_sk) == {}, "Skewed wave symbolic momentum law failed")

    # (3) Dropping W != 0 only: chiral u_tt = -c u_xt (multiply momentum check by c to avoid 1/c)
    f_ch = poly_neg(poly_mul(c, q))
    require(
        poly_add(poly_mul(v, f_ch), poly_mul(c, poly_mul(v, q))) == {},
        "Chiral PDE symbolic conservation failed",
    )

    # (4) Dropping E = K + W separability only: u_tt = c^2 u_xx + c^2 u_x^2 - u_t^2
    f_pt = poly_sub(poly_add(poly_mul(c2, r), poly_mul(c2, poly_mul(p, p))), poly_mul(v, v))
    e_u = poly_mul(e2u, poly_add(poly_mul(v, v), poly_mul(c2, poly_mul(p, p))))
    e_p = poly_mul(e2u, poly_mul(c2, p))
    e_v = poly_mul(e2u, v)
    p_u = poly_neg(poly_mul(two, poly_mul(e2u, poly_mul(p, v))))
    p_p = poly_neg(poly_mul(e2u, v))
    p_v = poly_neg(poly_mul(e2u, p))
    dt_e_pt = poly_add(poly_add(poly_mul(e_u, v), poly_mul(e_p, q)), poly_mul(e_v, f_pt))
    dx_j_pt = poly_mul(
        c2, poly_add(poly_add(poly_mul(p_u, p), poly_mul(p_p, r)), poly_mul(p_v, q))
    )
    dt_p_pt = poly_add(poly_add(poly_mul(p_u, v), poly_mul(p_p, q)), poly_mul(p_v, f_pt))
    dx_s_pt = poly_add(poly_add(poly_mul(e_u, p), poly_mul(e_p, r)), poly_mul(e_v, q))
    require(poly_add(dt_e_pt, dx_j_pt) == {}, "Point-transformed symbolic energy law failed")
    require(poly_add(dt_p_pt, dx_s_pt) == {}, "Point-transformed symbolic momentum law failed")

    # (5) Dropping W >= 0 only: elliptic Laplace u_tt = -c^2 u_xx
    f_el = poly_neg(poly_mul(c2, r))
    dt_e_el = poly_add(poly_neg(poly_mul(c2, poly_mul(p, q))), poly_mul(v, f_el))
    dx_j_el = poly_mul(c2, poly_add(poly_mul(v, r), poly_mul(p, q)))
    dt_p_el = poly_sub(poly_neg(poly_mul(v, q)), poly_mul(p, f_el))
    dx_s_el = poly_add(poly_neg(poly_mul(c2, poly_mul(p, r))), poly_mul(v, q))
    require(poly_add(dt_e_el, dx_j_el) == {}, "Elliptic Laplace symbolic energy law failed")
    require(poly_add(dt_p_el, dx_s_el) == {}, "Elliptic Laplace symbolic momentum law failed")

    # (6) Separating the two halves of (H4):
    # (6a) Energy law holds with (H1)-(H3) (setting S := E = 1/2 v^2 + 1/2 c^2 p^2 + 1/2 u^2, P := -pv, J := c^2 P)
    # on u_tt = c^2 u_xx - u, while momentum law fails with residual 2*u*p != 0:
    f_h4a = poly_sub(poly_mul(c2, r), u)
    dt_e_h4a = poly_add(poly_add(poly_mul(u, v), poly_mul(c2, poly_mul(p, q))), poly_mul(v, f_h4a))
    require(poly_add(dt_e_h4a, dx_j_kg) == {}, "(H4a)-only witness failed energy conservation")
    dt_p_h4a = poly_sub(poly_neg(poly_mul(q, v)), poly_mul(p, f_h4a))
    dx_s_h4a = poly_add(poly_add(poly_mul(u, p), poly_mul(c2, poly_mul(p, r))), poly_mul(v, q))
    require(
        poly_sub(poly_add(dt_p_h4a, dx_s_h4a), poly_mul(two, poly_mul(u, p))) == {},
        "(H4a)-only witness momentum residual must equal 2*u*p",
    )

    # (6b) Momentum law holds with (H1)-(H3) (setting E = S = 1/2 v^2 + 1/2 c^2 p^2, P = -pv + b p^2, J := c^2 P)
    # on u_tt = c^2 u_xx + 2 b u_xt, while energy law fails with residual 2*b*(v*q + c^2*p*r) != 0:
    dx_j_h4b = poly_mul(
        c2,
        poly_add(
            poly_neg(poly_add(poly_mul(r, v), poly_mul(p, q))),
            poly_mul(two, poly_mul(b_var, poly_mul(p, r))),
        ),
    )
    require(poly_add(dt_p_sk, dx_s_sk) == {}, "(H4b)-only witness failed momentum conservation")
    expected_res_h4b = poly_mul(
        two, poly_mul(b_var, poly_add(poly_mul(v, q), poly_mul(c2, poly_mul(p, r))))
    )
    require(
        poly_sub(poly_add(dt_e_sk, dx_j_h4b), expected_res_h4b) == {},
        "(H4b)-only witness energy residual mismatch",
    )

    # Hyperelastic reference (drops BOTH (H2) and (H3)): quasilinear string u_tt = 3 u_x^2 u_xx
    f_ql = poly_mul(three, poly_mul(poly_mul(p, p), r))
    p3 = poly_mul(p, poly_mul(p, p))
    dt_e_ql = poly_add(poly_mul(p3, q), poly_mul(v, f_ql))
    dx_j_ql = poly_sub(poly_neg(poly_mul(v, f_ql)), poly_mul(p3, q))
    dt_p_ql = poly_sub(poly_neg(poly_mul(v, q)), poly_mul(p, f_ql))
    dx_s_ql = poly_add(poly_mul(p, f_ql), poly_mul(v, q))
    require(poly_add(dt_e_ql, dx_j_ql) == {}, "Quasilinear reference energy law failed")
    require(poly_add(dt_p_ql, dx_s_ql) == {}, "Quasilinear reference momentum law failed")


def main():
    check_universal_jet_syzygy()
    print("[PASS] 1. Symbolic 16-variable jet elimination and division-free syzygy k*Cq + Pv*Cr == (k+Pp)*(k^2 - alpha*Pv^2) verified over Q.")
    check_branch1_unnormalized_reduction()
    print("[PASS] 2. Symbolic unnormalized Branch 1 polynomial reduction (arbitrary kappa_0 = K''(0) > 0) verified over Q.")
    check_sharpness_pdes_symbolically()
    print("[PASS] 3. Symbolic differential-jet verification of all 7 targeted hypothesis-drop PDEs + hyperelastic reference over Q.")
    print("ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
