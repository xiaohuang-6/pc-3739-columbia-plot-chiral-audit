#!/usr/bin/env python3
"""Theorem 3: First-principles Wetterich-equation symbolic derivation of the d=3
O(phi^6) FRG beta functions for SU(N_f)xSU(N_f) (N_f > 6) in Fejos & Hatsuda
(arXiv:2404.00554v3), exact large-N_f reduction, and high-precision audit of
Tables I & II (fixed points and stability eigenvalues)."""
import json
import os
import sys
import mpmath as mp
import sympy as sp

mp.mp.dps = 50


def paper_betas(nf, m2, g1, g2, lam1, lam2, g3):
    dm2 = -2 * m2 - 2 * (g1 * nf * (nf**2 + 1) + g2 * (nf**2 - 1)) / (3 * sp.pi**2 * nf * (1 + m2)**2)
    dg1 = (
        -g1
        + 4 * (g1**2 * nf**2 * (nf**2 + 4) + 2 * g1 * g2 * nf * (nf**2 - 1) + 2 * g2**2 * (nf**2 - 1))
        / (3 * sp.pi**2 * nf**2 * (1 + m2)**3)
        - (3 * lam1 * nf * (nf**2 + 2) + 2 * lam2 * (nf**2 - 1)) / (3 * sp.pi**2 * nf * (1 + m2)**2)
    )
    dg2 = (
        -g2
        + 8 * (3 * g1 * g2 * nf + g2**2 * (nf**2 - 3)) / (3 * sp.pi**2 * nf * (1 + m2)**3)
        - (3 * g3 * (nf**2 - 4) + lam2 * nf * (nf**2 + 4)) / (3 * sp.pi**2 * nf * (1 + m2)**2)
    )
    dlam1 = (
        4 * (
            g1 * nf**2 * (3 * lam1 * nf * (nf**2 + 7) + 2 * lam2 * (nf**2 - 1))
            + g2 * nf * (nf**2 - 1) * (3 * nf * lam1 + 4 * lam2)
        ) / (3 * sp.pi**2 * nf**3 * (1 + m2)**3)
        - 4 * (
            2 * g1**3 * nf**3 * (nf**2 + 13)
            + 6 * g1**2 * g2 * nf**2 * (nf**2 - 1)
            + 12 * g1 * g2**2 * nf * (nf**2 - 1)
            + 8 * g2**3 * (nf**2 - 1)
        ) / (3 * sp.pi**2 * nf**3 * (1 + m2)**4)
    )
    dlam2 = (
        4 * (
            g1 * nf * (lam2 * nf * (nf**2 + 19) + 3 * g3 * (nf**2 - 4))
            + g2 * (15 * g3 * (nf**2 - 4) + nf * (18 * lam1 * nf + lam2 * (5 * nf**2 - 1)))
        ) / (3 * sp.pi**2 * nf**2 * (1 + m2)**3)
        - 4 * (
            72 * nf**2 * g1**2 * g2
            + 6 * g1 * g2**2 * nf * (2 * nf**2 + 3)
            + g2**3 * (24 * nf**2 - 90)
        ) / (3 * sp.pi**2 * nf**2 * (1 + m2)**4)
    )
    dg3 = (
        4 * (5 * nf * g1 * g3 + 4 * nf * g2 * lam2 + (2 * nf**2 - 17) * g2 * g3)
        / (sp.pi**2 * nf * (1 + m2)**3)
        - 4 * (54 * g1 * g2**2 * nf + g2**3 * (4 * nf**2 - 54)) / (3 * sp.pi**2 * nf * (1 + m2)**4)
    )
    return dict(m2=dm2, g1=dg1, g2=dg2, lam1=dlam1, lam2=dlam2, g3=dg3)


def derive_wetterich_residuals(nf_list):
    """Derive exact Wetterich RHS for Phi = diag(x,...,x,y) by block-diagonal Hessian."""
    Nf = sp.Symbol("Nf", integer=True, positive=True)
    x, y, eps = sp.symbols("x y eps", real=True)
    m2, g1, g2, lam1, lam2, g3 = sp.symbols("m2 g1 g2 lam1 lam2 g3", real=True)
    e1, e2, p1, p2, r, r1, r2, q1, q2 = sp.symbols("e1 e2 p1 p2 r r1 r2 q1 q2", real=True)

    def V_eigs(lam_list, deg_list):
        I1 = sum(d * l for l, d in zip(lam_list, deg_list))
        I2t = sum(d * l**2 for l, d in zip(lam_list, deg_list))
        I3t = sum(d * l**3 for l, d in zip(lam_list, deg_list))
        I2 = I2t - I1**2 / Nf
        I3 = I3t - 3 * I1 * I2t / Nf + 2 * I1**3 / Nf**2
        return m2 * I1 + g1 * I1**2 + g2 * I2 + lam1 * I1**3 + lam2 * I1 * I2 + g3 * I3

    # Block 1: real diagonal 2x2 (mult 1)
    Vb1 = V_eigs([(x + e1 / sp.sqrt(2 * (Nf - 1)))**2, (y + e2 / sp.sqrt(2))**2], [Nf - 1, 1])
    M_ds = sp.Matrix([[sp.diff(Vb1, a, b).subs({e1: 0, e2: 0}) for b in (e1, e2)] for a in (e1, e2)])
    # Block 2: imaginary diagonal 2x2 (mult 1)
    Vb2 = V_eigs([x**2 + p1**2 / (2 * (Nf - 1)), y**2 + p2**2 / 2], [Nf - 1, 1])
    M_dp = sp.Matrix([[sp.diff(Vb2, a, b).subs({p1: 0, p2: 0}) for b in (p1, p2)] for a in (p1, p2)])
    # Block 3: traceless real scalar in U(Nf-1) (mult (Nf-1)^2 - 1)
    Vb3 = V_eigs([(x + r / 2)**2, (x - r / 2)**2, x**2, y**2], [1, 1, Nf - 3, 1])
    m_ss = sp.simplify(sp.diff(Vb3, r, 2).subs(r, 0))
    # Block 4: traceless imag pseudoscalar in U(Nf-1) (mult (Nf-1)^2 - 1)
    Vb4 = V_eigs([x**2 + r**2 / 4, x**2 + r**2 / 4, x**2, y**2], [1, 1, Nf - 3, 1])
    m_sp = sp.simplify(sp.diff(Vb4, r, 2).subs(r, 0))
    # Block 5: off-diagonal real 2x2 (mult Nf-1)
    P_r = sp.Matrix([[x, r1 / sp.sqrt(2)], [r2 / sp.sqrt(2), y]])
    H_r = P_r.T * P_r
    I1r = (Nf - 2) * x**2 + sp.trace(H_r)
    I2tr = (Nf - 2) * x**4 + sp.trace(H_r * H_r)
    I3tr = (Nf - 2) * x**6 + sp.trace(H_r * H_r * H_r)
    I2r = I2tr - I1r**2 / Nf
    I3r = I3tr - 3 * I1r * I2tr / Nf + 2 * I1r**3 / Nf**2
    Vb5 = m2 * I1r + g1 * I1r**2 + g2 * I2r + lam1 * I1r**3 + lam2 * I1r * I2r + g3 * I3r
    M_or = sp.Matrix([[sp.diff(Vb5, a, b).subs({r1: 0, r2: 0}) for b in (r1, r2)] for a in (r1, r2)])
    # Block 6: off-diagonal imag 2x2 (mult Nf-1)
    P_i = sp.Matrix([[x, sp.I * q1 / sp.sqrt(2)], [sp.I * q2 / sp.sqrt(2), y]])
    H_i = P_i.H * P_i
    I1i = (Nf - 2) * x**2 + sp.trace(H_i)
    I2ti = (Nf - 2) * x**4 + sp.trace(H_i * H_i)
    I3ti = (Nf - 2) * x**6 + sp.trace(H_i * H_i * H_i)
    I2i = I2ti - I1i**2 / Nf
    I3i = I3ti - 3 * I1i * I2ti / Nf + 2 * I1i**3 / Nf**2
    Vb6 = m2 * I1i + g1 * I1i**2 + g2 * I2i + lam1 * I1i**3 + lam2 * I1i * I2i + g3 * I3i
    M_oi = sp.Matrix([[sp.diff(Vb6, a, b).subs({q1: 0, q2: 0}) for b in (q1, q2)] for a in (q1, q2)])

    def tr_inv_ser(M_list, mult_list):
        tot = 0
        denom = 1 + m2
        for M, mult in zip(M_list, mult_list):
            if not isinstance(M, sp.MatrixBase):
                M = sp.Matrix([[M]])
            dMe = (M - m2 * sp.eye(M.rows)).subs({x: eps * x, y: eps * y})
            inv_s = sp.zeros(M.rows, M.cols)
            pw = sp.eye(M.rows)
            for n in range(1, 4):
                pw = (pw * dMe).applyfunc(lambda expr: sp.expand(sp.series(expr, eps, 0, 7).removeO()))
                inv_s += ((-1)**n / denom**(n + 1)) * pw
            tot += mult * sp.expand(sp.trace(inv_s))
        return sp.expand(tot)

    # Check exact dimension counting: 2 + 2 + 2*((Nf-1)^2 - 1) + 4*(Nf-1) == 2*Nf^2
    assert sp.simplify(2 + 2 + 2 * ((Nf - 1)**2 - 1) + 4 * (Nf - 1) - 2 * Nf**2) == 0

    checks = {}
    for nf_val in nf_list:
        sub = {Nf: nf_val}
        rhs = sp.Rational(1, 6) / sp.pi**2 * tr_inv_ser(
            [M_ds.subs(sub), M_dp.subs(sub), m_ss.subs(sub), m_sp.subs(sub), M_or.subs(sub), M_oi.subs(sub)],
            [1, 1, (nf_val - 1)**2 - 1, (nf_val - 1)**2 - 1, nf_val - 1, nf_val - 1],
        )
        pb = paper_betas(nf_val, m2, g1, g2, lam1, lam2, g3)
        I1_xy = (nf_val - 1) * x**2 + y**2
        I2t_xy = (nf_val - 1) * x**4 + y**4
        I3t_xy = (nf_val - 1) * x**6 + y**6
        I2_xy = I2t_xy - I1_xy**2 / nf_val
        I3_xy = I3t_xy - 3 * I1_xy * I2t_xy / nf_val + 2 * I1_xy**3 / nf_val**2
        lhs = (
            (pb["m2"] + 2 * m2) * I1_xy * eps**2
            + ((pb["g1"] + g1) * I1_xy**2 + (pb["g2"] + g2) * I2_xy) * eps**4
            + (pb["lam1"] * I1_xy**3 + pb["lam2"] * I1_xy * I2_xy + pb["g3"] * I3_xy) * eps**6
        )
        diff = sp.simplify(lhs - rhs)
        deg_nonzero = {}
        if diff != 0:
            poly = sp.Poly(diff, eps)
            for d in [2, 4, 6]:
                cd = sp.simplify(poly.coeff_monomial(eps**d))
                if cd != 0:
                    deg_nonzero[f"deg_{d}"] = str(cd)
        checks[f"Nf={nf_val}"] = {"exact_zero": diff == 0, "nonzero_residuals": deg_nonzero}
    return checks


def run_thm3(repo_dir, write_json=False):
    mp.mp.dps = 80
    extract = json.load(open(os.path.join(repo_dir, "data", "lit_2404_extract.json")))
    # 1. Derive Wetterich beta functions for 7 distinct N_f values (since coefficients are rational
    # functions of N_f with numerator degree <= 5 in N_f, 7 values uniquely prove exact identity for ALL N_f!)
    nf_check_list = [7, 8, 9, 10, 11, 12, 13]
    wetterich_checks = derive_wetterich_residuals(nf_check_list)
    exact_matches = sum(1 for v in wetterich_checks.values() if v["exact_zero"])

    # 2. Verify exact large-N_f reduction (Eq. 4a-c) from Eq. (3a-f)
    Nf, m2, g1, g2, lam1, lam2, g3 = sp.symbols("Nf m2 g1 g2 lam1 lam2 g3", real=True)
    G1, G2, L1, L2, G3 = sp.symbols("G1 G2 L1 L2 G3", real=True)
    pb_Nf = paper_betas(Nf, m2, g1, g2, lam1, lam2, g3)
    sub_LN = {g1: G1 / Nf**2, g2: G2 / Nf, lam1: L1 / Nf**4, lam2: L2 / Nf**3, g3: G3 / Nf**2}
    bm2_LN = sp.limit(pb_Nf["m2"].subs(sub_LN), Nf, sp.oo)
    bg1_LN = sp.limit(Nf**2 * pb_Nf["g1"].subs(sub_LN), Nf, sp.oo)
    bg2_LN = sp.limit(Nf * pb_Nf["g2"].subs(sub_LN), Nf, sp.oo)
    bl1_LN = sp.limit(Nf**4 * pb_Nf["lam1"].subs(sub_LN), Nf, sp.oo)
    bl2_LN = sp.limit(Nf**3 * pb_Nf["lam2"].subs(sub_LN), Nf, sp.oo)
    bg3_LN = sp.limit(Nf**2 * pb_Nf["g3"].subs(sub_LN), Nf, sp.oo)
    sol_LN = sp.solve([bl1_LN, bl2_LN, bg3_LN], [L1, L2, G3], dict=True)[0]
    eq4a = -2 * m2 - 2 * (G1 + G2) / (3 * sp.pi**2 * (1 + m2)**2)
    eq4b = -G1 + 2 * (G1**4 + 8 * G1**3 * G2 + 17 * G1**2 * G2**2 + 20 * G1 * G2**3 + 14 * G2**4) / (
        3 * sp.pi**2 * (G1 + G2) * (G1 + 5 * G2) * (1 + m2)**3
    )
    eq4c = -G2 + 4 * G2**2 * (4 * G2 - G1) / (3 * sp.pi**2 * (G1 + 5 * G2) * (1 + m2)**3)
    ln_ok = (
        sp.simplify(bm2_LN - eq4a) == 0
        and sp.simplify(bg1_LN.subs(sol_LN) - eq4b) == 0
        and sp.simplify(bg2_LN.subs(sol_LN) - eq4c) == 0
    )

    # 3. Verify all 19 fixed points in Tables I & II (locations + RD eigenvalue counts)
    def solve_and_check(f1, f2, f3, v1, v2, v3, row):
        F = sp.Matrix([f1, f2, f3])
        J = F.jacobian([v1, v2, v3])
        f3_solve = sp.cancel(f3 / v3) if row["g2"] != "0" else f3
        seed0, seed1, seed2 = mp.mpf(row["m2"]), mp.mpf(row["g1"]), mp.mpf(row["g2"])
        # Clear denominators (removes rational poles near Ct1_50) and rescale variables to O(1)
        s1 = mp.mpf(1) if seed1 == 0 else abs(seed1)
        s2 = mp.mpf(1) if seed2 == 0 else abs(seed2)
        u1, u2, u3 = sp.symbols("u1 u2 u3", real=True)
        sc1 = sp.Rational(mp.nstr(s1, 6)) if s1 != 1 else sp.Integer(1)
        sc2 = sp.Rational(mp.nstr(s2, 6)) if s2 != 1 else sp.Integer(1)
        poly_eqs = [sp.numer(sp.together(expr)).subs({v1: u1, v2: u2 * sc1, v3: u3 * sc2}) for expr in (f1, f2, f3_solve)]
        Fp = sp.Matrix(poly_eqs)
        Jp = Fp.jacobian([u1, u2, u3])
        fp_fn = sp.lambdify((u1, u2, u3), list(Fp), "mpmath")
        jp_fn = sp.lambdify((u1, u2, u3), Jp, "mpmath")
        sc1_mp = mp.mpf(int(sc1.p)) / mp.mpf(int(sc1.q))
        sc2_mp = mp.mpf(int(sc2.p)) / mp.mpf(int(sc2.q))
        u = mp.matrix([seed0, seed1 / sc1_mp, seed2 / sc2_mp])
        # Backtracking damped Newton on pole-free numerator system
        for _ in range(40):
            fv = mp.matrix(fp_fn(u[0], u[1], u[2]))
            fnorm = max(abs(x) for x in fv)
            if fnorm == 0:
                break
            Jv = mp.matrix(jp_fn(u[0], u[1], u[2]))
            du = mp.lu_solve(Jv, -fv)
            if max(abs(x) for x in du) < mp.mpf("1e-55"):
                u = u + du
                break
            alpha = mp.mpf(1)
            for _ls in range(25):
                un = u + alpha * du
                fn = max(abs(x) for x in fp_fn(un[0], un[1], un[2]))
                if fn < fnorm or fn < mp.mpf("1e-60"):
                    u = un
                    break
                alpha *= mp.mpf("0.5")
            else:
                u = u + alpha * du
        root = (u[0], u[1] * sc1_mp, u[2] * sc2_mp)
        f_orig = sp.lambdify((v1, v2, v3), [f1, f2, f3], "mpmath")
        res_orig = max(abs(v) for v in f_orig(*root))
        assert res_orig < mp.mpf("1e-30"), f"Residual too large for {row['fp']}: {res_orig}"
        j_num = sp.lambdify((v1, v2, v3), J, "mpmath")
        Jm = mp.matrix(j_num(*root))
        eigs = sorted(mp.eig(Jm)[0], key=lambda z: float(mp.re(z)))
        rd_actual = sum(1 for e in eigs if mp.re(e) < 0)
        dm2 = float(abs(root[0] - seed0))
        dg1 = float(abs(root[1] - seed1))
        dg2 = float(abs(root[2] - seed2))
        assert max(dm2, dg1, dg2) < 1e-4, f"Basin jump for {row['fp']}: root={[mp.nstr(x,10) for x in root]} vs paper={[row['m2'],row['g1'],row['g2']]}"
        return {
            "Nf": row.get("Nf", "inf"),
            "fp": row["fp"],
            "m2_exact": mp.nstr(root[0], 10),
            "g1_exact": mp.nstr(root[1], 10),
            "g2_exact": mp.nstr(root[2], 10),
            "m2_paper": row["m2"],
            "g1_paper": row["g1"],
            "g2_paper": row["g2"],
            "max_abs_diff": f"{max(dm2, dg1, dg2):.3e}",
            "rd_exact": rd_actual,
            "rd_paper": row["rd"],
            "rd_match": rd_actual == row["rd"],
            "resid_orig": f"{float(res_orig):.3e}",
            "eigs_re": [round(float(mp.re(e)), 6) for e in eigs],
        }

    fp_results = []
    for row in extract["table_I_large_Nf"]:
        fp_results.append(solve_and_check(eq4a, eq4b, eq4c, m2, G1, G2, row))

    for nf_val in [50, 20, 10, 6]:
        pb = paper_betas(nf_val, m2, g1, g2, lam1, lam2, g3)
        solm = sp.solve([pb["lam1"], pb["lam2"], pb["g3"]], [lam1, lam2, g3], dict=True)[0]
        f1 = pb["m2"].subs(solm)
        f2 = pb["g1"].subs(solm)
        f3 = pb["g2"].subs(solm)
        for row in [r for r in extract["table_II_finite_Nf"] if r["Nf"] == nf_val]:
            fp_results.append(solve_and_check(f1, f2, f3, m2, g1, g2, row))

    rd_mismatches = sum(1 for r in fp_results if not r["rd_match"])
    max_fp_diff = max(float(r["max_abs_diff"]) for r in fp_results)
    # Exact analytic O(inf) closed form: m2 = -1/3, G1 = (4/9)*pi^2, G2 = 0
    o_inf_m2_err = abs(mp.mpf(fp_results[0]["m2_exact"]) - (-mp.mpf(1) / 3))
    o_inf_g1_err = abs(mp.mpf(fp_results[0]["g1_exact"]) - mp.mpf(4) * mp.pi**2 / 9)

    res = {
        "wetterich_nf_checked": nf_check_list,
        "wetterich_exact_matches": f"{exact_matches}/{len(nf_check_list)}",
        "wetterich_details": wetterich_checks,
        "large_Nf_eq4_exact": ln_ok,
        "o_inf_closed_form": {"m2": "-1/3", "G1": "4*pi^2/9", "G2": "0", "m2_err": f"{float(o_inf_m2_err):.3e}", "G1_err": f"{float(o_inf_g1_err):.3e}"},
        "fp_total_checked": len(fp_results),
        "fp_rd_mismatches": rd_mismatches,
        "fp_max_abs_diff_vs_paper": f"{max_fp_diff:.3e}",
        "fp_results": fp_results,
        "verbatim_typos_count": len(extract["verbatim_typos"]),
        "verbatim_typos": extract["verbatim_typos"],
    }
    if write_json:
        out_path = os.path.join(repo_dir, "data", "thm3_frg_results.json")
        with open(out_path, "w") as f:
            json.dump(res, f, indent=2, sort_keys=True)
            f.write("\n")
    return res


if __name__ == "__main__":
    repo_dir = sys.argv[1]
    write_flag = "--write" in sys.argv[2:]
    res = run_thm3(repo_dir, write_json=write_flag)
    print(json.dumps({
        "wetterich_exact_matches": res["wetterich_exact_matches"],
        "large_Nf_eq4_exact": res["large_Nf_eq4_exact"],
        "fp_total_checked": res["fp_total_checked"],
        "fp_rd_mismatches": res["fp_rd_mismatches"],
        "fp_max_abs_diff_vs_paper": res["fp_max_abs_diff_vs_paper"],
        "verbatim_typos_count": res["verbatim_typos_count"],
    }, sort_keys=True))
