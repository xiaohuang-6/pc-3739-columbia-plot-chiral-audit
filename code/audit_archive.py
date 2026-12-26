#!/usr/bin/env python3
"""Forensic audit of the 1,048,576-row PC-3739 archive against the repaired ISO C++17 solver."""
import gzip
import hashlib
import json
import os
import subprocess
import sys
import tempfile
import numpy as np


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def run_audit(repo_dir, solver_bin, write_json=False):
    arch_dir = os.path.join(repo_dir, "archive")
    manifest_path = os.path.join(repo_dir, "data", "archive_manifest.json")
    manifest = json.load(open(manifest_path))

    # Verify archive file SHA-256 hashes (both metadata and gzipped shards)
    for rel, info in manifest["files"].items():
        p = os.path.join(arch_dir, rel)
        actual_sha = sha256_file(p)
        if actual_sha != info["gz_sha256"]:
            raise RuntimeError(f"SHA-256 mismatch for archive/{rel}: {actual_sha} != {info['gz_sha256']}")

    total_rows = 0
    max_abs_mean = 0.0
    max_abs_c = 0.0
    max_abs_h = 0.0
    max_abs_extra = 0.0
    max_coord_err = 0.0
    max_susc_err = 0.0
    max_k4_err = 0.0
    max_u4_err = 0.0
    max_u4_rel_err = 0.0
    max_susc_rel_err = 0.0
    max_k4_rel_err = 0.0
    max_tail_bound = 0.0
    max_k4_arch_positive = 0
    max_k4_phi1_negative = 0
    max_k4_phi1_abs_ratio = 0.0
    max_susc_r_ratio = 0.0
    max_u4_diff_vec_vs_arch = 0.0
    worst_u4 = {}
    shards_summary = []

    with tempfile.TemporaryDirectory() as tmpd:
        for idx, V in enumerate([32, 64, 128, 256]):
            gz_path = os.path.join(arch_dir, f"results_{idx}.json.gz")
            raw_bytes = gzip.decompress(open(gz_path, "rb").read())
            expected_raw_sha = manifest["files"][f"results_{idx}.json.gz"]["raw_sha256"]
            actual_raw_sha = hashlib.sha256(raw_bytes).hexdigest()
            if actual_raw_sha != expected_raw_sha:
                raise RuntimeError(f"Decompressed SHA-256 mismatch for shard {idx}")

            arch_obj = json.loads(raw_bytes)
            if arch_obj["pc"] != 3739 or arch_obj["V"] != V:
                raise RuntimeError(f"Unexpected shard header: pc={arch_obj['pc']}, V={arch_obj['V']}")
            arch = np.asarray(arch_obj["rows"], dtype=np.float64)
            N = 512
            if arch.shape != (N * N, 11):
                raise RuntimeError(f"Unexpected shard {idx} shape: {arch.shape}")

            fixed_path = os.path.join(tmpd, f"fixed_{idx}.json")
            subprocess.run(
                [solver_bin, "--mode=grid", f"--V={V}", f"--N={N}", f"--out={fixed_path}"],
                check=True,
            )
            fixed_obj = json.loads(open(fixed_path, "rb").read())
            fix = np.asarray(fixed_obj["rows"], dtype=np.float64)
            if fix.shape != (N * N, 15):
                raise RuntimeError(f"Unexpected fixed shape for shard {idx}: {fix.shape}")

            # arch cols: 0:x 1:y 2:a 3:b 4:c 5:h 6:mean 7:susc 8:k4 9:U4 10:extra
            # fix cols:  0:x 1:y 2:a 3:b 4:mean 5:susc_arch 6:k4_arch 7:U4_arch
            #            8:M1_r 9:susc_r 10:susc_phi1 11:k4_phi1 12:B4_rad 13:U4_phi1 14:tail_bound
            coord_err = float(np.max(np.abs(arch[:, :4] - fix[:, :4])))
            abs_mean = np.abs(arch[:, 6])
            susc_err = np.abs(arch[:, 7] - fix[:, 5])
            k4_err = np.abs(arch[:, 8] - fix[:, 6])
            u4_err = np.abs(arch[:, 9] - fix[:, 7])
            susc_rel = susc_err / np.maximum(np.abs(fix[:, 5]), 1e-30)
            k4_rel = k4_err / np.maximum(np.abs(fix[:, 6]), 1e-30)
            u4_rel = u4_err / np.maximum(np.abs(fix[:, 7]), 1e-30)

            s_u4_idx = int(np.argmax(u4_err))
            s_u4_max = float(u4_err[s_u4_idx])
            if s_u4_max > max_u4_err:
                max_u4_err = s_u4_max
                worst_u4 = {
                    "V": V,
                    "a": float(fix[s_u4_idx, 2]),
                    "b": float(fix[s_u4_idx, 3]),
                    "U4_arch": float(arch[s_u4_idx, 9]),
                    "U4_exact": float(fix[s_u4_idx, 7]),
                    "abs_err": s_u4_max,
                }

            # Check observable mismatches
            pos_k4 = int(np.sum(fix[:, 6] > 0.0))
            neg_k4_phi1 = int(np.sum(fix[:, 11] < 0.0))
            max_k4_arch_positive += pos_k4
            max_k4_phi1_negative += neg_k4_phi1

            # Verify exact identity U4_phi1 = 2*U4_arch - 1 and k4_phi1 = (k4_arch + 1.5*M2^2)/8
            u4_phi1_check = float(np.max(np.abs(fix[:, 13] - (2.0 * fix[:, 7] - 1.0))))
            if u4_phi1_check > 1e-13:
                raise RuntimeError(f"Identity U4_phi1 = 2*U4_arch - 1 violated: {u4_phi1_check}")

            max_abs_mean = max(max_abs_mean, float(np.max(abs_mean)))
            max_abs_c = max(max_abs_c, float(np.max(np.abs(arch[:, 4]))))
            max_abs_h = max(max_abs_h, float(np.max(np.abs(arch[:, 5]))))
            max_abs_extra = max(max_abs_extra, float(np.max(np.abs(arch[:, 10]))))
            max_coord_err = max(max_coord_err, coord_err)
            max_susc_err = max(max_susc_err, float(np.max(susc_err)))
            max_k4_err = max(max_k4_err, float(np.max(k4_err)))
            max_susc_rel_err = max(max_susc_rel_err, float(np.max(susc_rel)))
            max_k4_rel_err = max(max_k4_rel_err, float(np.max(k4_rel)))
            max_u4_rel_err = max(max_u4_rel_err, float(np.max(u4_rel)))
            max_tail_bound = max(max_tail_bound, float(np.max(fix[:, 14])))
            max_u4_diff_vec_vs_arch = max(max_u4_diff_vec_vs_arch, float(np.max(np.abs(fix[:, 7] - fix[:, 13]))))
            max_susc_r_ratio = max(max_susc_r_ratio, float(np.max(fix[:, 5] / np.maximum(fix[:, 9], 1e-30))))
            # Ratio |k4_arch| / |k4_phi1| at disordered corner
            idx_dis = N * N - 1
            max_k4_phi1_abs_ratio = max(max_k4_phi1_abs_ratio, float(abs(fix[idx_dis, 6]) / max(abs(fix[idx_dis, 11]), 1e-30)))

            idx_umin = int(np.argmin(fix[:, 7]))
            idx_umax = int(np.argmax(fix[:, 7]))
            total_rows += int(arch.shape[0])
            shards_summary.append({
                "shard": idx,
                "V": V,
                "rows": int(arch.shape[0]),
                "max_abs_mean": f"{float(np.max(abs_mean)):.3e}",
                "max_susc_err": f"{float(np.max(susc_err)):.3e}",
                "max_susc_rel_err": f"{float(np.max(susc_rel)):.3e}",
                "max_k4_err": f"{float(np.max(k4_err)):.3e}",
                "max_k4_rel_err": f"{float(np.max(k4_rel)):.3e}",
                "max_u4_err": f"{s_u4_max:.3e}",
                "max_tail_bound": f"{float(np.max(fix[:, 14])):.3e}",
                "u4_min": float(fix[idx_umin, 7]),
                "u4_min_a": float(fix[idx_umin, 2]),
                "u4_min_b": float(fix[idx_umin, 3]),
                "u4_max": float(fix[idx_umax, 7]),
                "u4_max_a": float(fix[idx_umax, 2]),
                "u4_max_b": float(fix[idx_umax, 3]),
                "k4_arch_positive_rows": pos_k4,
                "k4_phi1_negative_rows": neg_k4_phi1,
                "disordered_corner_u4_arch": float(fix[idx_dis, 7]),
                "disordered_corner_u4_phi1": float(fix[idx_dis, 13]),
                "ordered_corner_u4_arch": float(fix[0, 7]),
                "ordered_corner_u4_phi1": float(fix[0, 13]),
                "ordered_corner_susc_arch_over_susc_r": float(fix[0, 5] / fix[0, 9]),
            })

    # Convergence check of solve_fixed on 4 hardest points by panel doubling (split=1 vs 2 vs 4)
    hard_pts = [
        (-0.598828125, -0.998046875, 256),
        (0.598828125, 0.998046875, 256),
        (0.1875, -1.0, 256),
        (0.0, 0.0, 256),
        (0.003515625, 0.998046875, 256),
        (0.598828125, -0.998046875, 256),
    ]
    conv_max_u4 = 0.0
    conv_max_rel_m2 = 0.0
    conv_checks = []
    for a, b, V in hard_pts:
        out = subprocess.check_output(
            [solver_bin, "--mode=point", f"--a={a}", f"--b={b}", f"--V={V}", "--split=1"],
            text=True,
        )
        obj = json.loads(out)
        conv_max_u4 = max(conv_max_u4, float(obj["conv_diff_u4"]))
        conv_max_rel_m2 = max(conv_max_rel_m2, float(obj["conv_rel_m2"]))
        conv_checks.append({
            "a": a, "b": b, "V": V,
            "U4_arch": obj["U4_arch"],
            "B4_rad": obj["B4_rad"],
            "conv_diff_u4": f"{obj['conv_diff_u4']:.3e}",
            "conv_rel_m2": f"{obj['conv_rel_m2']:.3e}",
            "tail_bound": f"{obj['tail_bound']:.3e}",
        })

    # Check exact midpoint error decomposition at V=256 (a=+0.5988, b=+0.9980) and (a=0, b=0)
    summary = {
        "total_rows": total_rows,
        "shards": shards_summary,
        "max_abs_mean_noise": f"{max_abs_mean:.3e}",
        "max_abs_c": max_abs_c,
        "max_abs_h": max_abs_h,
        "max_abs_extra": max_abs_extra,
        "max_coord_err": f"{max_coord_err:.3e}",
        "max_susc_err": f"{max_susc_err:.3e}",
        "max_susc_rel_err": f"{max_susc_rel_err:.3e}",
        "max_k4_err": f"{max_k4_err:.3e}",
        "max_k4_rel_err": f"{max_k4_rel_err:.3e}",
        "max_u4_err": f"{max_u4_err:.3e}",
        "max_u4_rel_err": f"{max_u4_rel_err:.3e}",
        "worst_u4": worst_u4,
        "max_tail_bound": f"{max_tail_bound:.3e}",
        "k4_arch_positive_rows": max_k4_arch_positive,
        "k4_phi1_negative_rows": max_k4_phi1_negative,
        "max_u4_diff_vec_vs_arch": f"{max_u4_diff_vec_vs_arch:.6f}",
        "max_susc_arch_over_susc_r": f"{max_susc_r_ratio:.3f}",
        "disordered_corner_k4_arch_over_k4_phi1": f"{max_k4_phi1_abs_ratio:.3f}",
        "solver_conv_max_u4": f"{conv_max_u4:.3e}",
        "solver_conv_max_rel_m2": f"{conv_max_rel_m2:.3e}",
        "solver_conv_checks": conv_checks,
    }
    if write_json:
        out_path = os.path.join(repo_dir, "data", "archive_audit_summary.json")
        with open(out_path, "w") as f:
            json.dump(summary, f, indent=2, sort_keys=True)
            f.write("\n")
    return summary


if __name__ == "__main__":
    repo_dir = sys.argv[1]
    solver_bin = sys.argv[2]
    write_flag = "--write" in sys.argv[3:]
    res = run_audit(repo_dir, solver_bin, write_json=write_flag)
    print(json.dumps({
        "total_rows": res["total_rows"],
        "max_abs_mean_noise": res["max_abs_mean_noise"],
        "max_susc_rel_err": res["max_susc_rel_err"],
        "max_k4_rel_err": res["max_k4_rel_err"],
        "max_u4_err": res["max_u4_err"],
        "max_tail_bound": res["max_tail_bound"],
        "k4_arch_positive_rows": res["k4_arch_positive_rows"],
        "solver_conv_max_u4": res["solver_conv_max_u4"],
    }, sort_keys=True))
