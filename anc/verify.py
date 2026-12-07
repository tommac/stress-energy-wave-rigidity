#!/usr/bin/env python3
"""Standalone exact verification suite for:
Stress-energy rigidity of the one-dimensional wave equation among general
second-order evolution equations.

Uses only the Python 3 standard library (fractions) so that offline container replay
runs with zero external dependencies.
"""
from fractions import Fraction


def main():
    # 1. Lemma 3.1: Universal two-branch jet factorization over Q
    for Kv, Wt, Wx, Wu, Pp, Pv in (
        (Fraction(3, 2), Fraction(-1, 3), Fraction(2, 5), Fraction(5, 4), Fraction(-7, 6), Fraction(4, 3)),
        (Fraction(-5, 3), Fraction(2), Fraction(-3, 4), Fraction(1, 2), Fraction(5, 2), Fraction(-3, 5)),
    ):
        for Pt, Px, Pu, alpha in (
            (Fraction(1, 7), Fraction(-2, 3), Fraction(3, 5), Fraction(9, 4)),
            (Fraction(-3, 2), Fraction(4, 5), Fraction(-1, 6), Fraction(-4, 9)),
        ):
            p, v = Fraction(2, 3), Fraction(-5, 4)

            def comb_eval(Wp, r, q, F_sym):
                eq1 = Kv * F_sym + Wt + v * Wu + q * Wp + alpha * (Px + p * Pu + r * Pp + q * Pv)
                eq2 = Pt + v * Pu + q * Pp + F_sym * Pv + Kv * q + Wx + p * Wu + r * Wp
                return Kv * eq2 - Pv * eq1

            # Check F-independence:
            for Wp in (Fraction(-2, 5), Fraction(7, 3)):
                c_f1 = comb_eval(Wp, Fraction(3, 7), Fraction(-5, 2), Fraction(11, 3))
                c_f2 = comb_eval(Wp, Fraction(3, 7), Fraction(-5, 2), Fraction(-19, 5))
                assert c_f1 == c_f2

                # Check r-coefficient == Kv * Wp - alpha * Pv * Pp:
                coeff_r = comb_eval(Wp, Fraction(1), Fraction(0), Fraction(0)) - comb_eval(
                    Wp, Fraction(0), Fraction(0), Fraction(0)
                )
                assert coeff_r == Kv * Wp - alpha * Pv * Pp

            # Substitute Wp = alpha * Pv * Pp / Kv and check Kv * coeff_q == (Kv + Pp)*(Kv^2 - alpha*Pv^2):
            Wp_sub = alpha * Pv * Pp / Kv
            coeff_q = comb_eval(Wp_sub, Fraction(0), Fraction(1), Fraction(0)) - comb_eval(
                Wp_sub, Fraction(0), Fraction(0), Fraction(0)
            )
            assert Kv * coeff_q == (Kv + Pp) * (Kv * Kv - alpha * Pv * Pv)
    print("[PASS] 1. Universal two-branch jet factorization verified over Q.")

    # 2. Section 4: Verify Branch 1 polynomial reduction over Q
    for A, Ax, Au, B, Bx, Bt, Bu in (
        (
            Fraction(3, 5),
            Fraction(-2, 7),
            Fraction(4, 3),
            Fraction(-1, 2),
            Fraction(5, 6),
            Fraction(7, 4),
            Fraction(-3, 8),
        ),
    ):
        for W0, W0x, W0u, alpha in (
            (Fraction(2, 9), Fraction(-5, 3), Fraction(3, 4), Fraction(16, 9)),
            (Fraction(-1, 4), Fraction(3, 7), Fraction(-2, 5), Fraction(-9, 4)),
        ):
            At = Bu
            W0t = -alpha * Bx
            for p in (Fraction(-3, 2), Fraction(0), Fraction(5, 3)):
                for v in (Fraction(-2), Fraction(0), Fraction(7, 4)):
                    for r, q in ((Fraction(5, 2), Fraction(-4, 3)), (Fraction(-1, 5), Fraction(3, 2))):
                        # P1 = (-p + A)*v + B; W1 = 1/2*alpha*p^2 - alpha*A*p + W0
                        P1_t = At * v + Bt
                        P1_x = Ax * v + Bx
                        P1_u = Au * v + Bu
                        P1_p = -v
                        P1_v = -p + A

                        W1_t = -alpha * At * p + W0t
                        W1_x = -alpha * Ax * p + W0x
                        W1_u = -alpha * Au * p + W0u
                        W1_p = alpha * p - alpha * A

                        F1 = alpha * r - alpha * Ax - W0u

                        eq1_b1 = (
                            v * F1
                            + W1_t
                            + v * W1_u
                            + q * W1_p
                            + alpha * (P1_x + p * P1_u + r * P1_p + q * P1_v)
                        )
                        assert eq1_b1 == Fraction(0)

                        eq2_b1 = (
                            P1_t
                            + v * P1_u
                            + q * P1_p
                            + F1 * P1_v
                            + v * q
                            + W1_x
                            + p * W1_u
                            + r * W1_p
                        )
                        expected_poly = (
                            Au * v * v
                            + 2 * Bu * v
                            - alpha * Au * p * p
                            + 2 * W0u * p
                            + Bt
                            + W0x
                            - alpha * A * Ax
                            - A * W0u
                        )
                        assert eq2_b1 == expected_poly
    print("[PASS] 2. Branch 1 on-shell reduction and polynomial identity verified over Q.")

    # 3. Proposition 2.3: Verify all 6 closed-form sharpness counterexamples over Q
    #    D_t Psi = Psi_u * v + Psi_p * q + Psi_v * F, D_x Psi = Psi_u * p + Psi_p * r + Psi_v * q
    for c in (Fraction(1), Fraction(5, 3)):
        for b in (Fraction(-3, 4), Fraction(2, 5)):
            for p, v, r, q in (
                (Fraction(2, 3), Fraction(-5, 4), Fraction(7, 5), Fraction(-3, 7)),
                (Fraction(-3, 2), Fraction(4, 3), Fraction(-1, 6), Fraction(5, 8)),
            ):
                U_val, Up_val, E2u = Fraction(7, 9), Fraction(-4, 5), Fraction(11, 6)

                # (1) Nonlinear Klein-Gordon: E = 1/2 v^2 + 1/2 c^2 p^2 + U(u), J = -c^2 p v, P = -p v,
                #     S = 1/2 v^2 + 1/2 c^2 p^2 - U(u), F = c^2 r - U'(u)
                F_kg = c * c * r - Up_val
                dt_E = Up_val * v + c * c * p * q + v * F_kg
                dx_J = -(c * c) * (r * v + p * q)
                dt_P = -q * v - p * F_kg
                dx_S = -Up_val * p + c * c * p * r + v * q
                assert dt_E + dx_J == 0 and dt_P + dx_S == 0

                # (2a) Skewed hyperbolic u_tt = c^2 u_xx + 2 b u_xt (keeps S == E!)
                F_sk = c * c * r + 2 * b * q
                dt_E_sk = c * c * p * q + v * F_sk
                dx_J_sk = (-(c * c) * v) * r + (-(c * c) * p - 2 * b * v) * q
                dt_P_sk = (-v + 2 * b * p) * q + (-p) * F_sk
                dx_S_sk = c * c * p * r + v * q
                assert dt_E_sk + dx_J_sk == 0 and dt_P_sk + dx_S_sk == 0

                # (2b) Quasilinear string u_tt = 3 u_x^2 u_xx
                F_ql = 3 * p * p * r
                dt_E_ql = p * p * p * q + v * F_ql
                dx_J_ql = (-3 * v * p * p) * r + (-(p * p * p)) * q
                dt_P_ql = -v * q - p * F_ql
                dx_S_ql = (3 * p * p * p) * r + v * q
                assert dt_E_ql + dx_J_ql == 0 and dt_P_ql + dx_S_ql == 0

                # (3) Chiral transport-wave u_tt = -c u_xt
                F_ch = -c * q
                assert v * F_ch + c * v * q == 0
                assert (v / c) * F_ch + v * q == 0

                # (4) Point-transformed nonlinear wave u_tt = c^2 u_xx + c^2 u_x^2 - u_t^2
                #     E = S = 1/2 * E2u * (v^2 + c^2 p^2), P = -E2u * p * v, J = c^2 * P, d(E2u)/du = 2*E2u
                F_pt = c * c * r + c * c * p * p - v * v
                E_u = E2u * (v * v + c * c * p * p)
                E_p = E2u * c * c * p
                E_v = E2u * v
                P_u = -2 * E2u * p * v
                P_p = -E2u * v
                P_v = -E2u * p
                dt_E_pt = E_u * v + E_p * q + E_v * F_pt
                dx_J_pt = c * c * (P_u * p + P_p * r + P_v * q)
                dt_P_pt = P_u * v + P_p * q + P_v * F_pt
                dx_S_pt = E_u * p + E_p * r + E_v * q
                assert dt_E_pt + dx_J_pt == 0 and dt_P_pt + dx_S_pt == 0

                # (5) Elliptic Laplace u_tt = -c^2 u_xx
                F_el = -(c * c) * r
                dt_E_el = -(c * c) * p * q + v * F_el
                dx_J_el = c * c * (v * r + p * q)
                dt_P_el = -v * q - p * F_el
                dx_S_el = -(c * c) * p * r + v * q
                assert dt_E_el + dx_J_el == 0 and dt_P_el + dx_S_el == 0
    print("[PASS] 3. All 6 closed-form PDE conservation-law counterexamples verified over Q.")
    print("ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
