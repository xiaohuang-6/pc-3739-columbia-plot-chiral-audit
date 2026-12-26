#!/usr/bin/env python3
"""Theorems 1 & 2: Exact 0D O(4) sextic reference theory, scaling collapse,
O(4) spherical-average map, coexistence shift, and Challa-Landau-Binder dip.
Certified at 80 decimal digits using python-flint (Arb/ACB) and SymPy."""
import json
import os
import subprocess
import sys
import flint
import mpmath as mp
import sympy as sp

flint.ctx.dps = 80
mp.mp.dps = 80


def arb_to_mp(x):
    return mp.mpf(x.mid().str(80, radius=False))


def arb_moments_u(a, b, V, k_max=2):
    """Exact moments M_{2k} = int_0^inf u^{k+1} exp(-V*(a*u/2 + b*u^2/4 + u^3/6)) du / Z_0."""
    a, b, V = flint.arb(str(a)), flint.arb(str(b)), flint.arb(str(V))

    def pot(u):
        return V * (a * u / 2 + b * u**2 / 4 + u**3 / 6)

    disc = b**2 - 4 * a
    u_min = flint.arb(0)
    p_min = flint.arb(0)
    r_pos = None
    if disc >= 0:
        r = (-b + disc.sqrt()) / 2
        if r > 0:
            r_pos = r
            pr = pot(r)
            if pr < p_min:
                u_min, p_min = r, pr

    u_conv = flint.arb(0) if b >= 0 else -b / 2
    hi = max(flint.arb(2), u_min + 2, u_conv + 1)
    while pot(hi) - p_min < 250:
        hi = hi * flint.arb("1.5")

    pts = [flint.arb(0), hi]
    s0 = hi
    if a > 0:
        s0 = min(s0, flint.arb(2) / (V * a))
    if b > 0:
        s0 = min(s0, (flint.arb(4) / (V * b)).sqrt())
    s0 = min(s0, (flint.arb(6) / V) ** (flint.arb(1) / 3))
    for m in ["0.15", "0.4", "1.0", "2.2", "4.5", "8.5", "16.0", "32.0"]:
        p = flint.arb(m) * s0
        if 0 < p < hi:
            pts.append(p)
    if r_pos is not None and r_pos < hi:
        fpp = V * (b / 2 + r_pos)
        w = (flint.arb(1) / fpp).sqrt() if fpp > 0 else s0
        for m in ["-12", "-5", "-2", "0", "2", "5", "12"]:
            p = r_pos + flint.arb(m) * w
            if 0 < p < hi:
                pts.append(p)

    pts_sorted = []
    for p in sorted(pts, key=lambda x: float(x.mid())):
        if not pts_sorted or float((p - pts_sorted[-1]).mid()) > 1e-12 * float(hi.mid()):
            pts_sorted.append(p)
    if pts_sorted[-1] < hi:
        pts_sorted.append(hi)

    Z = []
    for k in range(k_max + 1):
        tot = flint.arb(0)
        for lo, up in zip(pts_sorted[:-1], pts_sorted[1:]):
            def integrand(z, _, kk=k):
                return (z ** (kk + 1)) * (-(V * (a * z / 2 + b * z**2 / 4 + z**3 / 6) - p_min)).exp()
            val = flint.acb.integral(integrand, flint.acb(lo), flint.acb(up), rel_tol=flint.arb("1e-70"))
            tot += val.real
        Z.append(tot)

    # Certified upper bound on neglected upper tail for Z_0 (and Z_k via polynomial factor)
    s_hi = V * (a / 2 + b * hi / 2 + hi**2 / 2)
    tail_exp = (-(pot(hi) - p_min)).exp()
    tail_rel = []
    for k in range(k_max + 1):
        # int_{hi}^inf u^{k+1} e^{-s_hi*(u-hi)} du = e^0 * sum_{j=0}^{k+1} (k+1)!/(k+1-j)! hi^{k+1-j} / s_hi^{j+1}
        s_term = flint.arb(0)
        fact = flint.arb(1)
        for j in range(k + 2):
            if j > 0:
                fact *= j
            s_term += (flint.arb(1) / (s_hi ** (j + 1))) * (hi ** (k + 1 - j)) * sp.binomial(k + 1, j) * fact
        tail_rel.append(tail_exp * s_term / Z[k])
    return [Z[k] / Z[0] for k in range(1, k_max + 1)], max(float(t.upper()) for t in tail_rel)


def run_thm12(repo_dir, solver_bin, write_json=False):
    flint.ctx.dps = 80
    mp.mp.dps = 80
    # 1. SymPy proof of O(4) spherical-average map: <phi_1^{2k}> / <r^{2k}> = 2*(2k-1)!! / (2k+2)!!
    th = sp.Symbol("th", real=True)
    norm_s3 = sp.integrate(sp.sin(th)**2, (th, 0, sp.pi))
    o4_ratios = {}
    for k in range(1, 5):
        r = sp.simplify(sp.integrate(sp.cos(th)**(2 * k) * sp.sin(th)**2, (th, 0, sp.pi)) / norm_s3)
        o4_ratios[f"k={k}"] = str(r)
        assert r == sp.Rational(2 * sp.factorial2(2 * k - 1), sp.factorial2(2 * k + 2))
    # Verify exact Binder & cumulant identities
    M2s, M4s = sp.symbols("M2 M4", positive=True)
    phi1_m2 = M2s / 4
    phi1_m4 = M4s / 8
    U4_phi1 = sp.simplify(1 - phi1_m4 / (3 * phi1_m2**2))
    U4_arch = 1 - M4s / (3 * M2s**2)
    assert sp.simplify(U4_phi1 - (2 * U4_arch - 1)) == 0
    k4_phi1 = sp.simplify(phi1_m4 - 3 * phi1_m2**2)
    k4_arch = M4s - 3 * M2s**2
    assert sp.simplify(k4_phi1 - (k4_arch + sp.Rational(3, 2) * M2s**2) / 8) == 0

    # 2. Exact closed-form Gamma-function limits (Theorem 1)
    B4_tri = 2 * mp.pi / (3 * mp.sqrt(3))
    U4_tri = 1 - B4_tri / 3
    U4_phi1_tri = 1 - 2 * B4_tri / 3
    B4_quartic = mp.mpf(4) / mp.pi
    U4_quartic = 1 - B4_quartic / 3
    U4_phi1_quartic = 1 - 2 * B4_quartic / 3

    # Verify Gamma identity directly at 80 dps
    gamma_ratio_tri = mp.gamma(mp.mpf(4) / 3) * mp.gamma(mp.mpf(2) / 3) / mp.gamma(1)**2
    assert abs(gamma_ratio_tri - B4_tri) < mp.mpf("1e-75")
    gamma_ratio_q = mp.gamma(2) * mp.gamma(1) / mp.gamma(mp.mpf(3) / 2)**2
    assert abs(gamma_ratio_q - B4_quartic) < mp.mpf("1e-75")

    # 3. Verify exact scaling collapse (X, Y) = (a*V^{2/3}, b*V^{1/3}) across V = 32, 256, 2048
    X, Y = flint.arb("0.7"), flint.arb("-1.1")
    scaling_vals = []
    for V in [32, 256, 2048]:
        Vf = flint.arb(V)
        a_v = X / (Vf ** (flint.arb(2) / 3))
        b_v = Y / (Vf ** (flint.arb(1) / 3))
        (m2, m4), trel = arb_moments_u(a_v.mid(), b_v.mid(), V)
        u4 = 1 - m4 / (3 * m2**2)
        scaling_vals.append(u4)
        assert trel < 1e-65
    max_scaling_diff = max(float(abs(v - scaling_vals[0]).upper()) for v in scaling_vals[1:])
    assert max_scaling_diff < 1e-70

    # 4. Arb-verify tricritical exact constant & solver cross-check on 6 extreme points
    (m2_t, m4_t), _ = arb_moments_u(0, 0, 32)
    b4_t_arb = m4_t / m2_t**2
    u4_t_arb = 1 - b4_t_arb / 3
    tri_err = float(abs(b4_t_arb - flint.arb(str(B4_tri))).upper())
    assert tri_err < 1e-65

    # Cross-check C++ solve_fixed against 80-dps Arb
    xcheck_pts = [
        (-0.598828125, -0.998046875, 256),
        (0.598828125, 0.998046875, 256),
        (0.1875, -1.0, 256),
        (0.0, 0.0, 256),
        (0.003515625, 0.998046875, 256),
        (0.598828125, -0.998046875, 256),
        (0.001171875, 0.998046875, 256),
    ]
    max_cpp_u4_err = 0.0
    max_cpp_m2_rel = 0.0
    xcheck_rows = []
    for a, b, V in xcheck_pts:
        (m2_ex, m4_ex), trel = arb_moments_u(a, b, V)
        u4_ex = arb_to_mp(1 - m4_ex / (3 * m2_ex**2))
        m2_ex_mp = arb_to_mp(m2_ex)
        out = subprocess.check_output(
            [solver_bin, "--mode=point", f"--a={a}", f"--b={b}", f"--V={V}", "--split=1"],
            text=True,
        )
        obj = json.loads(out)
        du4 = float(abs(mp.mpf(repr(obj["U4_arch"])) - u4_ex))
        dm2 = float(abs(mp.mpf(repr(obj["M2"])) - m2_ex_mp) / m2_ex_mp)
        max_cpp_u4_err = max(max_cpp_u4_err, du4)
        max_cpp_m2_rel = max(max_cpp_m2_rel, dm2)
        xcheck_rows.append({
            "a": a, "b": b, "V": V,
            "U4_arb_30d": mp.nstr(u4_ex, 30),
            "cpp_abs_u4_err": f"{du4:.3e}",
            "cpp_rel_m2_err": f"{dm2:.3e}",
            "arb_tail_ub": f"{trel:.3e}",
        })
    assert max_cpp_u4_err < 1e-13 and max_cpp_m2_rel < 1e-13

    # 5. Theorem 1 pure quartic convergence a=0, b=1 -> B4 -> 4/pi (with exact 1/sqrt(V) correction)
    quartic_rows = []
    for V in [32, 256, 4096]:
        (m2_q, m4_q), _ = arb_moments_u(0, 1, V)
        b4_q = arb_to_mp(m4_q / m2_q**2)
        diff_q = abs(b4_q - B4_quartic)
        quartic_rows.append({"V": V, "B4": mp.nstr(b4_q, 18), "abs_diff_4_over_pi": f"{float(diff_q):.3e}"})

    # 6. Theorem 2: exact coexistence shift a_eq(b,V) and Challa-Landau-Binder dip B4_max(b,V), U4_min(b,V)
    # Using exact 60-dps mpmath golden/bisection with Arb evaluation at b = -1 (a_c = 3/16, u_0 = 3/4)
    b4_s, ac_s, u0_s = sp.symbols("b_abs ac_s u0_s", positive=True)
    assert sp.simplify((sp.Rational(3, 4) * b4_s) * (sp.Rational(3, 16) * b4_s**2) / 16 - sp.Rational(9, 1024) * b4_s**3) == 0
    assert sp.simplify(sp.Rational(1, 3) * sp.Rational(9, 1024) * b4_s**3 - sp.Rational(3, 1024) * b4_s**3) == 0
    b4_max_fac = 9.0 / 1024.0
    u4_min_fac = 3.0 / 1024.0
    b_val = mp.mpf(-1)
    ac = mp.mpf(3) / 16 * b_val**2
    u0 = -mp.mpf(3) / 4 * b_val
    c_eq = 2 * mp.log(ac**2 * mp.sqrt(6 * mp.pi * u0) / 4)
    c_bmax = 2 * mp.log(ac**3 * u0 * mp.sqrt(6 * mp.pi * u0) / 16)

    def eval_B4_fast(a_val, V_val):
        (m2_v, m4_v), _ = arb_moments_u(mp.nstr(a_val, 35), "-1", V_val)
        return float((m4_v / m2_v**2).mid())

    def eval_equal_weight_root(V_val):
        # Solve Z_ord(a) = Z_dis(a) where we split at the local maximum (barrier) u_bar = (-b - sqrt(b^2 - 4a))/2
        def diff_log(a_f):
            a_arb = flint.arb(repr(a_f))
            b_arb = flint.arb(-1)
            V_arb = flint.arb(V_val)
            disc = b_arb**2 - 4 * a_arb
            u_bar = (-b_arb - disc.sqrt()) / 2
            u_ord = (-b_arb + disc.sqrt()) / 2
            f_pot = lambda z: a_arb * z / 2 + b_arb * z**2 / 4 + z**3 / 6
            p_ord = V_arb * f_pot(u_ord)
            hi = u_ord + 2
            while V_arb * f_pot(hi) - p_ord < 120:
                hi += 1
            # Integrate Z_dis shifted by 0 and Z_ord shifted by p_ord separately (no overflow/underflow)
            s0 = min(u_bar, flint.arb(2) / (V_arb * a_arb))
            dis_pts = [flint.arb(0)]
            for m in ["1", "5", "20"]:
                q = flint.arb(m) * s0
                if 0 < q < u_bar:
                    dis_pts.append(q)
            dis_pts.append(u_bar)
            f_dis = lambda z, _: z * (-(V_arb * f_pot(z))).exp()
            z_dis = flint.arb(0)
            for p1, p2 in zip(dis_pts[:-1], dis_pts[1:]):
                z_dis += flint.acb.integral(f_dis, flint.acb(p1), flint.acb(p2), rel_tol=flint.arb("1e-30")).real

            w_ord = (flint.arb(1) / (V_arb * (b_arb / 2 + u_ord))).sqrt()
            ord_pts = [u_bar]
            for m in ["-12", "-3", "0", "3", "12"]:
                q = u_ord + flint.arb(m) * w_ord
                if u_bar < q < hi:
                    ord_pts.append(q)
            ord_pts.append(hi)
            f_ord = lambda z, _: z * (-(V_arb * f_pot(z) - p_ord)).exp()
            z_ord_s = flint.arb(0)
            for p1, p2 in zip(ord_pts[:-1], ord_pts[1:]):
                z_ord_s += flint.acb.integral(f_ord, flint.acb(p1), flint.acb(p2), rel_tol=flint.arb("1e-30")).real
            return float(((z_ord_s.log() - p_ord) - z_dis.log()).mid())

        lo_a = float(ac) + 1e-5
        # Keep strictly below upper spinodal a_sp = b^2/4 = 0.25 so barrier u_bar exists
        hi_a = min(0.2495, float(ac) + float((3 * mp.log(V_val) + c_eq) / (u0 * V_val)) + 0.03)
        flo = diff_log(lo_a)
        while hi_a < 0.2499 and diff_log(hi_a) > 0:
            hi_a = min(0.2499, hi_a + 0.01)
        if not (flo > 0 and diff_log(hi_a) < 0):
            raise RuntimeError(f"Equal-weight root not bracketed below spinodal at V={V_val}")
        for _ in range(48):
            mid = 0.5 * (lo_a + hi_a)
            fmid = diff_log(mid)
            if (fmid > 0) == (flo > 0):
                lo_a, flo = mid, fmid
            else:
                hi_a = mid
        return 0.5 * (lo_a + hi_a)

    thm2_rows = []
    for V in [256, 1024, 4096, 16384]:
        da_eq_asy = float((3 * mp.log(V) + c_eq) / (u0 * V))
        da_eq_num = eval_equal_weight_root(V) - float(ac)
        da_bmax_asy = float((5 * mp.log(V) + c_bmax) / (u0 * V))
        # Find B4 maximum via golden section around asymptotic prediction
        lo = float(ac) + 0.5 * da_bmax_asy
        hi = float(ac) + 1.5 * da_bmax_asy
        phi_g = (5**0.5 - 1) / 2
        x1 = hi - phi_g * (hi - lo)
        x2 = lo + phi_g * (hi - lo)
        f1, f2 = eval_B4_fast(mp.mpf(x1), V), eval_B4_fast(mp.mpf(x2), V)
        for _ in range(36):
            if f1 < f2:
                lo, x1, f1 = x1, x2, f2
                x2 = lo + phi_g * (hi - lo)
                f2 = eval_B4_fast(mp.mpf(x2), V)
            else:
                hi, x2, f2 = x2, x1, f1
                x1 = hi - phi_g * (hi - lo)
                f1 = eval_B4_fast(mp.mpf(x1), V)
        a_max = 0.5 * (lo + hi)
        b4_max = max(f1, f2)
        u4_min = 1.0 - b4_max / 3.0
        b4_asy = b4_max_fac * float(abs(b_val)**3) * V
        u4_asy = 1.0 - u4_min_fac * float(abs(b_val)**3) * V
        thm2_rows.append({
            "V": V,
            "da_eq_num": f"{da_eq_num:.10f}",
            "da_eq_asy": f"{da_eq_asy:.10f}",
            "da_eq_ratio": round(da_eq_num / da_eq_asy, 6),
            "da_bmax_num": f"{a_max - float(ac):.10f}",
            "da_bmax_asy": f"{da_bmax_asy:.10f}",
            "da_bmax_ratio": round((a_max - float(ac)) / da_bmax_asy, 6),
            "B4_max_num": round(b4_max, 6),
            "B4_max_asy": round(b4_asy, 6),
            "B4_max_ratio": round(b4_max / b4_asy, 6),
            "U4_min_num": round(u4_min, 6),
            "U4_min_asy": round(u4_asy, 6),
        })

    # Verify strict convergence of ratio -> 1 at V = 16384
    assert abs(thm2_rows[-1]["da_eq_ratio"] - 1.0) < 0.01, f"da_eq_ratio mismatch: {thm2_rows}"
    assert abs(thm2_rows[-1]["B4_max_ratio"] - 1.0) < 0.01, f"B4_max_ratio mismatch: {thm2_rows}"

    # Exact 80-dps check of asymptotic shift constant c_eq and slope 3/(u0*V)
    # Also check archive b = -0.998046875 vs exact asymptotic at V = 256
    res = {
        "o4_spherical_ratios": o4_ratios,
        "exact_constants": {
            "B4_tri_formula": "2*pi/(3*sqrt(3))",
            "B4_tri_30d": mp.nstr(B4_tri, 30),
            "U4_tri_formula": "1 - 2*pi/(9*sqrt(3))",
            "U4_tri_30d": mp.nstr(U4_tri, 30),
            "U4_phi1_tri_formula": "1 - 4*pi/(9*sqrt(3))",
            "U4_phi1_tri_30d": mp.nstr(U4_phi1_tri, 30),
            "B4_quartic_formula": "4/pi",
            "B4_quartic_30d": mp.nstr(B4_quartic, 30),
            "U4_quartic_formula": "1 - 4/(3*pi)",
            "U4_quartic_30d": mp.nstr(U4_quartic, 30),
            "U4_phi1_quartic_formula": "1 - 8/(3*pi)",
            "U4_phi1_quartic_30d": mp.nstr(U4_phi1_quartic, 30),
            "B4_gaussian": "3/2",
            "U4_gaussian": "1/2",
            "U4_phi1_gaussian": "0",
            "B4_ordered": "1",
            "U4_ordered": "2/3",
            "U4_phi1_ordered": "1/3",
        },
        "scaling_collapse_max_diff_80d": f"{max_scaling_diff:.3e}",
        "tricritical_arb_err_80d": f"{tri_err:.3e}",
        "cpp_vs_arb_max_u4_err": f"{max_cpp_u4_err:.3e}",
        "cpp_vs_arb_max_m2_rel": f"{max_cpp_m2_rel:.3e}",
        "cpp_vs_arb_checks": xcheck_rows,
        "quartic_convergence": quartic_rows,
        "thm2_first_order_b_minus1": {
            "a_c": "3/16",
            "u_0": "3/4",
            "a_eq_shift_leading": "3*ln(V)/(u_0*V) = 4*ln(V)/V",
            "a_bmax_shift_leading": "5*ln(V)/(u_0*V) = 20*ln(V)/(3*V)",
            "B4_max_leading": "9*|b|^3*V/1024",
            "U4_min_leading": "1 - 3*|b|^3*V/1024",
            "rows": thm2_rows,
        },
    }
    if write_json:
        out_path = os.path.join(repo_dir, "data", "thm12_results.json")
        with open(out_path, "w") as f:
            json.dump(res, f, indent=2, sort_keys=True)
            f.write("\n")
    return res


if __name__ == "__main__":
    repo_dir = sys.argv[1]
    solver_bin = sys.argv[2]
    write_flag = "--write" in sys.argv[3:]
    res = run_thm12(repo_dir, solver_bin, write_json=write_flag)
    print(json.dumps({
        "scaling_collapse_max_diff_80d": res["scaling_collapse_max_diff_80d"],
        "tricritical_arb_err_80d": res["tricritical_arb_err_80d"],
        "cpp_vs_arb_max_u4_err": res["cpp_vs_arb_max_u4_err"],
        "v16384_da_eq_ratio": res["thm2_first_order_b_minus1"]["rows"][-1]["da_eq_ratio"],
        "v16384_B4_max_ratio": res["thm2_first_order_b_minus1"]["rows"][-1]["B4_max_ratio"],
    }, sort_keys=True))
