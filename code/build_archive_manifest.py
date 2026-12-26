#!/usr/bin/env python3
"""Compress jobs/PC-3739/results_0..3.json losslessly with gzip -9 -n and write archive_manifest.json."""
import gzip
import hashlib
import json
import os
import sys

def sha256_bytes(b):
    return hashlib.sha256(b).hexdigest()

def main():
    job_dir, repo_dir = sys.argv[1], sys.argv[2]
    arch_dir = os.path.join(repo_dir, "archive")
    os.makedirs(arch_dir, exist_ok=True)
    files = {}

    for name in ["README.md", "problem.json", "solve.cpp"]:
        p = os.path.join(arch_dir, name)
        raw = open(p, "rb").read()
        files[name] = {
            "raw_bytes": len(raw),
            "raw_sha256": sha256_bytes(raw),
            "gz_bytes": len(raw),
            "gz_sha256": sha256_bytes(raw),
        }

    for idx in range(4):
        src = os.path.join(job_dir, f"results_{idx}.json")
        gz_name = f"results_{idx}.json.gz"
        dst = os.path.join(arch_dir, gz_name)
        raw = open(src, "rb").read()
        gz = gzip.compress(raw, compresslevel=9, mtime=0)
        with open(dst, "wb") as f:
            f.write(gz)
        # Round-trip check
        assert gzip.decompress(open(dst, "rb").read()) == raw
        files[gz_name] = {
            "raw_bytes": len(raw),
            "raw_sha256": sha256_bytes(raw),
            "gz_bytes": len(gz),
            "gz_sha256": sha256_bytes(gz),
        }

    manifest = {
        "problem": "PC-003739",
        "archive_note": "Original run.sbatch and raw scheduler logs omitted to avoid publishing cluster account/path metadata.",
        "files": files,
    }
    out_path = os.path.join(repo_dir, "data", "archive_manifest.json")
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, "w") as f:
        json.dump(manifest, f, indent=2, sort_keys=True)
        f.write("\n")
    print(f"Wrote {out_path} ({len(files)} entries)")

if __name__ == "__main__":
    main()
