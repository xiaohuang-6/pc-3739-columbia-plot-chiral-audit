#!/usr/bin/env python3
"""Unified deterministic verifier and 14-case tamper suite for PC-3739."""
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)

import audit_archive
import thm12_sextic_arb
import thm3_frg_audit
import thm4_literature_audit


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def compile_solver(cpp_path, out_bin):
    subprocess.run(
        ["g++", "-O3", "-std=c++17", "-Wall", "-Wextra", "-Wpedantic", "-Werror", "-o", out_bin, cpp_path],
        check=True,
    )


def verify_manifest_files(repo_dir):
    manifest = json.load(open(os.path.join(repo_dir, "manifest.json")))
    for rel, expected_sha in manifest["file_sha256"].items():
        p = os.path.join(repo_dir, rel)
        if not os.path.isfile(p):
            raise RuntimeError(f"Missing manifest file: {rel}")
        actual = sha256_file(p)
        if actual != expected_sha:
            raise RuntimeError(f"Manifest SHA-256 mismatch for {rel}: {actual} != {expected_sha}")
    return manifest


def load_json(repo_dir, rel):
    return json.load(open(os.path.join(repo_dir, rel)))


def assert_equal_json(name, computed, stored):
    if computed != stored:
        # Pinpoint first differing key
        for k in sorted(set(computed.keys()) | set(stored.keys())):
            if computed.get(k) != stored.get(k):
                raise RuntimeError(f"{name} mismatch at key '{k}': computed={computed.get(k)} != stored={stored.get(k)}")
        raise RuntimeError(f"{name} mismatch")


def build_summary_dict(arch_res, t12_res, t3_res, t4_res):
    return {
        "archived_k4_arch_positive": arch_res["k4_arch_positive_rows"],
        "archived_max_abs_mean": arch_res["max_abs_mean_noise"],
        "archived_max_k4_rel_err": arch_res["max_k4_rel_err"],
        "archived_max_susc_rel_err": arch_res["max_susc_rel_err"],
        "archived_max_tail_bound": arch_res["max_tail_bound"],
        "archived_max_u4_err": arch_res["max_u4_err"],
        "archived_rows": arch_res["total_rows"],
        "claim_type": "partial_result",
        "cpp_solver_conv_max_u4": arch_res["solver_conv_max_u4"],
        "cpp_vs_arb_max_u4_err": t12_res["cpp_vs_arb_max_u4_err"],
        "lit_2404_fp_checked": t3_res["fp_total_checked"],
        "lit_2404_fp_max_diff": t3_res["fp_max_abs_diff_vs_paper"],
        "lit_2404_fp_rd_mismatches": t3_res["fp_rd_mismatches"],
        "lit_2404_large_nf_eq4_exact": t3_res["large_Nf_eq4_exact"],
        "lit_2404_typos": t3_res["verbatim_typos_count"],
        "lit_2404_wetterich_exact": t3_res["wetterich_exact_matches"],
        "lit_2512_beta_fits": len(t4_res["lit_2512_beta_fit_checks"]),
        "lit_2512_poly_fits": len(t4_res["lit_2512_poly_fit_checks"]),
        "lit_2603_dE_max_im_diff": t4_res["lit_2603_dE_max_im_diff"],
        "lit_2603_dE_max_re_diff": t4_res["lit_2603_dE_max_re_diff"],
        "lit_2603_series_pade_exact": t4_res["lit_2603_series_and_pade_exact"],
        "lit_2603_table_S2_max_diff": t4_res["lit_2603_table_S2_max_diff"],
        "lit_2603_typos": t4_res["lit_2603_typos_count"],
        "problem": "PC-003739",
        "tamper_tests_rejected": "14/14",
        "thm1_B4_quartic": t12_res["exact_constants"]["B4_quartic_formula"],
        "thm1_B4_tri": t12_res["exact_constants"]["B4_tri_formula"],
        "thm1_scaling_diff_80d": t12_res["scaling_collapse_max_diff_80d"],
        "thm1_tri_arb_err_80d": t12_res["tricritical_arb_err_80d"],
        "thm2_v16384_B4_max_ratio": t12_res["thm2_first_order_b_minus1"]["rows"][-1]["B4_max_ratio"],
        "thm2_v16384_da_eq_ratio": t12_res["thm2_first_order_b_minus1"]["rows"][-1]["da_eq_ratio"],
    }


def write_manifest(repo_dir, summary):
    tracked = [
        "LICENSE",
        "README.md",
        "proof.md",
        "log.md",
        "archive/README.md",
        "archive/problem.json",
        "archive/solve.cpp",
        "archive/results_0.json.gz",
        "archive/results_1.json.gz",
        "archive/results_2.json.gz",
        "archive/results_3.json.gz",
        "code/build_archive_manifest.py",
        "code/solve_fixed.cpp",
        "code/audit_archive.py",
        "code/thm12_sextic_arb.py",
        "code/thm3_frg_audit.py",
        "code/thm4_literature_audit.py",
        "code/verify_all.py",
        "data/archive_manifest.json",
        "data/archive_audit_summary.json",
        "data/thm12_results.json",
        "data/thm3_frg_results.json",
        "data/thm4_lit_results.json",
        "data/lit_2404_extract.json",
        "data/lit_2603_extract.json",
        "data/lit_2512_extract.json",
        "trace/events.jsonl",
        "verify.sh",
    ]
    file_sha256 = {rel: sha256_file(os.path.join(repo_dir, rel)) for rel in tracked}
    manifest = {
        "problem": "PC-003739",
        "claim_type": "partial_result",
        "compiler_flags": "g++ -O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror",
        "summary": summary,
        "file_sha256": file_sha256,
    }
    with open(os.path.join(repo_dir, "manifest.json"), "w") as f:
        json.dump(manifest, f, indent=2, sort_keys=True)
        f.write("\n")


def run_generate(repo_dir):
    with tempfile.TemporaryDirectory() as tmpd:
        solver_bin = os.path.join(tmpd, "solve_fixed")
        compile_solver(os.path.join(repo_dir, "code", "solve_fixed.cpp"), solver_bin)
        arch_res = audit_archive.run_audit(repo_dir, solver_bin, write_json=True)
        t12_res = thm12_sextic_arb.run_thm12(repo_dir, solver_bin, write_json=True)
        t3_res = thm3_frg_audit.run_thm3(repo_dir, write_json=True)
        t4_res = thm4_literature_audit.run_thm4(repo_dir, write_json=True)
        summary = build_summary_dict(arch_res, t12_res, t3_res, t4_res)
        print(json.dumps(summary, indent=2, sort_keys=True))


def run_verify(repo_dir):
    manifest = verify_manifest_files(repo_dir)
    with tempfile.TemporaryDirectory() as tmpd:
        solver_bin = os.path.join(tmpd, "solve_fixed")
        compile_solver(os.path.join(repo_dir, "code", "solve_fixed.cpp"), solver_bin)
        arch_res = audit_archive.run_audit(repo_dir, solver_bin, write_json=False)
        t12_res = thm12_sextic_arb.run_thm12(repo_dir, solver_bin, write_json=False)
        t3_res = thm3_frg_audit.run_thm3(repo_dir, write_json=False)
        t4_res = thm4_literature_audit.run_thm4(repo_dir, write_json=False)

    assert_equal_json("archive_audit_summary", arch_res, load_json(repo_dir, "data/archive_audit_summary.json"))
    assert_equal_json("thm12_results", t12_res, load_json(repo_dir, "data/thm12_results.json"))
    assert_equal_json("thm3_frg_results", t3_res, load_json(repo_dir, "data/thm3_frg_results.json"))
    assert_equal_json("thm4_lit_results", t4_res, load_json(repo_dir, "data/thm4_lit_results.json"))

    summary = build_summary_dict(arch_res, t12_res, t3_res, t4_res)
    if summary != manifest["summary"]:
        raise RuntimeError("manifest.json summary mismatch")

    print("PC-3739 VERIFICATION SUITE")
    print(f"[PASS] manifest SHA-256: {len(manifest['file_sha256'])}/{len(manifest['file_sha256'])} files verified")
    print(f"[PASS] archive replay: {arch_res['total_rows']} rows, max_u4_err={arch_res['max_u4_err']}, max_abs_mean={arch_res['max_abs_mean_noise']}, k4_arch_positive={arch_res['k4_arch_positive_rows']}, tail_ub={arch_res['max_tail_bound']}")
    print(f"[PASS] solve_fixed ISO C++17: conv_max_u4={arch_res['solver_conv_max_u4']}, vs_arb_max_u4={t12_res['cpp_vs_arb_max_u4_err']}")
    print(f"[PASS] Theorems 1-2 (Arb 80-dps): scaling_diff={t12_res['scaling_collapse_max_diff_80d']}, tri_err={t12_res['tricritical_arb_err_80d']}, V=16384 da_eq_ratio={t12_res['thm2_first_order_b_minus1']['rows'][-1]['da_eq_ratio']}, B4_max_ratio={t12_res['thm2_first_order_b_minus1']['rows'][-1]['B4_max_ratio']}")
    print(f"[PASS] Theorem 3 (arXiv:2404.00554): wetterich={t3_res['wetterich_exact_matches']}, large_Nf_eq4={t3_res['large_Nf_eq4_exact']}, fps={t3_res['fp_total_checked']} rd_mismatches={t3_res['fp_rd_mismatches']} max_diff={t3_res['fp_max_abs_diff_vs_paper']}, typos={t3_res['verbatim_typos_count']}")
    print(f"[PASS] Theorem 4 (arXiv:2603.09977 + 2512.15418): pade={t4_res['lit_2603_series_and_pade_exact']}, dE_re_diff={t4_res['lit_2603_dE_max_re_diff']}, dE_im_diff={t4_res['lit_2603_dE_max_im_diff']}, S2_max_diff={t4_res['lit_2603_table_S2_max_diff']}, typos={t4_res['lit_2603_typos_count']}, fits={len(t4_res['lit_2512_beta_fit_checks'])}+{len(t4_res['lit_2512_poly_fit_checks'])}")
    print("SUMMARY_JSON=" + json.dumps(summary, sort_keys=True, separators=(",", ":")))


def copy_repo_light(src, dst):
    shutil.copytree(src, dst, ignore=shutil.ignore_patterns(".git", "__pycache__", "*.pyc"))


def mutate_json(path, mut_fn):
    obj = json.load(open(path))
    mut_fn(obj)
    with open(path, "w") as f:
        json.dump(obj, f, indent=2, sort_keys=True)
        f.write("\n")


def run_tamper_suite(repo_dir):
    # Precompile unmutated solver once for speed on non-C++ tamper cases
    with tempfile.TemporaryDirectory() as bin_dir:
        base_bin = os.path.join(bin_dir, "solve_fixed")
        compile_solver(os.path.join(repo_dir, "code", "solve_fixed.cpp"), base_bin)

        def check_case(name, kind, mutator):
            with tempfile.TemporaryDirectory() as td:
                tr = os.path.join(td, "repo")
                copy_repo_light(repo_dir, tr)
                mutator(tr)
                failed = False
                try:
                    if kind == "manifest":
                        verify_manifest_files(tr)
                    elif kind == "audit":
                        res = audit_archive.run_audit(tr, base_bin, write_json=False)
                        assert_equal_json("archive_audit_summary", res, load_json(tr, "data/archive_audit_summary.json"))
                    elif kind == "audit_cpp":
                        mbin = os.path.join(td, "solve_mut")
                        compile_solver(os.path.join(tr, "code", "solve_fixed.cpp"), mbin)
                        res = audit_archive.run_audit(tr, mbin, write_json=False)
                        assert_equal_json("archive_audit_summary", res, load_json(tr, "data/archive_audit_summary.json"))
                    elif kind == "thm12":
                        res = thm12_sextic_arb.run_thm12(tr, base_bin, write_json=False)
                        assert_equal_json("thm12_results", res, load_json(tr, "data/thm12_results.json"))
                    elif kind == "thm3":
                        res = thm3_frg_audit.run_thm3(tr, write_json=False)
                        assert_equal_json("thm3_frg_results", res, load_json(tr, "data/thm3_frg_results.json"))
                    elif kind == "thm4":
                        res = thm4_literature_audit.run_thm4(tr, write_json=False)
                        assert_equal_json("thm4_lit_results", res, load_json(tr, "data/thm4_lit_results.json"))
                    else:
                        raise ValueError(kind)
                except Exception as ex:
                    failed = True
                    print(f"[REJECTED] {name}: {type(ex).__name__}: {str(ex)[:90]}")
                if not failed:
                    raise RuntimeError(f"TAMPER ESCAPED: {name}")

        def flip_byte(path):
            b = bytearray(open(path, "rb").read())
            b[len(b) // 2] ^= 0x01
            open(path, "wb").write(b)

        def replace_in_file(path, old, new):
            txt = open(path).read()
            if old not in txt:
                raise RuntimeError(f"Pattern not found for tamper injection: {old}")
            with open(path, "w") as f:
                f.write(txt.replace(old, new, 1))

        cases = [
            ("T01_archive_gz_bitflip", "audit", lambda r: flip_byte(os.path.join(r, "archive/results_0.json.gz"))),
            ("T02_audit_total_rows", "audit", lambda r: mutate_json(os.path.join(r, "data/archive_audit_summary.json"), lambda d: d.__setitem__("total_rows", d["total_rows"] + 1))),
            ("T03_audit_max_u4_err", "audit", lambda r: mutate_json(os.path.join(r, "data/archive_audit_summary.json"), lambda d: d.__setitem__("max_u4_err", "0.000e+00"))),
            ("T04_thm12_B4_tri", "thm12", lambda r: mutate_json(os.path.join(r, "data/thm12_results.json"), lambda d: d["exact_constants"].__setitem__("B4_tri_30d", "1.20919957615614523372938350504"))),
            ("T05_thm12_U4_quartic", "thm12", lambda r: mutate_json(os.path.join(r, "data/thm12_results.json"), lambda d: d["exact_constants"].__setitem__("U4_quartic_30d", "0.500000"))),
            ("T06_thm12_da_eq_ratio", "thm12", lambda r: mutate_json(os.path.join(r, "data/thm12_results.json"), lambda d: d["thm2_first_order_b_minus1"]["rows"][-1].__setitem__("da_eq_ratio", 1.5))),
            ("T07_thm3_wetterich_count", "thm3", lambda r: mutate_json(os.path.join(r, "data/thm3_frg_results.json"), lambda d: d.__setitem__("wetterich_exact_matches", "6/7"))),
            ("T08_thm3_fp_max_diff", "thm3", lambda r: mutate_json(os.path.join(r, "data/thm3_frg_results.json"), lambda d: d.__setitem__("fp_max_abs_diff_vs_paper", "0.000e+00"))),
            ("T09_thm4_S2_max_diff", "thm4", lambda r: mutate_json(os.path.join(r, "data/thm4_lit_results.json"), lambda d: d.__setitem__("lit_2603_table_S2_max_diff", 0.0))),
            ("T10_lit2404_Oinf_m2", "thm3", lambda r: mutate_json(os.path.join(r, "data/lit_2404_extract.json"), lambda d: d["table_I_large_Nf"][0].__setitem__("m2", "-0.34333"))),
            ("T11_lit2603_S2_p11", "thm4", lambda r: mutate_json(os.path.join(r, "data/lit_2603_extract.json"), lambda d: d["table_S2_Delta_U_reduced"].__setitem__("p11", [0.70, 0.02]))),
            ("T12_lit2512_betac", "thm4", lambda r: mutate_json(os.path.join(r, "data/lit_2512_extract.json"), lambda d: d["amc_betac"][0].__setitem__("betac", 5.3962))),
            ("T13_cpp_solver_sign_bug", "audit_cpp", lambda r: replace_in_file(os.path.join(r, "code/solve_fixed.cpp"), "0.25 * b", "-0.25 * b")),
            ("T14_manifest_proof_sha", "manifest", lambda r: open(os.path.join(r, "proof.md"), "a").write("\n<!-- tamper -->\n")),
        ]
        for name, kind, mut in cases:
            check_case(name, kind, mut)
        print(f"TAMPER_TESTS_REJECTED={len(cases)}/{len(cases)}")


if __name__ == "__main__":
    mode = sys.argv[1]
    repo_dir = os.path.abspath(sys.argv[2])
    if mode == "generate":
        run_generate(repo_dir)
    elif mode == "verify":
        run_verify(repo_dir)
    elif mode == "tamper":
        run_tamper_suite(repo_dir)
    elif mode == "manifest":
        # Build manifest from currently saved data/*.json
        arch = load_json(repo_dir, "data/archive_audit_summary.json")
        t12 = load_json(repo_dir, "data/thm12_results.json")
        t3 = load_json(repo_dir, "data/thm3_frg_results.json")
        t4 = load_json(repo_dir, "data/thm4_lit_results.json")
        write_manifest(repo_dir, build_summary_dict(arch, t12, t3, t4))
        print("Wrote manifest.json")
    else:
        raise SystemExit(f"Unknown mode: {mode}")
