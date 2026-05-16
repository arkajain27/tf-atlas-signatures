#!/usr/bin/env python3
"""
Download GSE216481 (TF Atlas) raw data from GEO.

Downloads the ~18GB RAW tar and extracts per-sample 10x MTX triples
into data/tf_atlas/raw/extracted/.

Usage:
    python3 scripts/download_gse216481.py
    python3 scripts/download_gse216481.py --dest data/tf_atlas/raw --no-extract
"""

import argparse
import pathlib
import shutil
import sys
import tarfile
import urllib.request

GEO_BASE = "https://ftp.ncbi.nlm.nih.gov/geo/series"


def accession_to_url(accession: str) -> str:
    """Build the GEO download URL for a RAW tar."""
    stem = accession[:-3] + "nnn"  # GSE216481 -> GSE216nnn
    return f"{GEO_BASE}/{stem}/{accession}/suppl/{accession}_RAW.tar"


def download_with_progress(url: str, dest: pathlib.Path) -> pathlib.Path:
    """Download a large file with a progress indicator. Skips if file exists."""
    dest.parent.mkdir(parents=True, exist_ok=True)

    if dest.exists() and dest.stat().st_size > 0:
        size_gb = dest.stat().st_size / (1024**3)
        print(f"[skip] already exists: {dest} ({size_gb:.1f} GB)")
        return dest

    print(f"[download] {url}")
    print(f"       ->  {dest}")

    # Use wget/curl if available (they handle resume, progress, and large files better)
    wget = shutil.which("wget")
    curl = shutil.which("curl")

    if wget:
        import subprocess
        print("[download] Using wget (supports resume with -c)")
        rc = subprocess.run(
            ["wget", "-c", "-O", str(dest), url],
            check=False,
        ).returncode
        if rc != 0:
            raise RuntimeError(f"wget failed with exit code {rc}")
    elif curl:
        import subprocess
        print("[download] Using curl")
        rc = subprocess.run(
            ["curl", "-L", "-C", "-", "-o", str(dest), url],
            check=False,
        ).returncode
        if rc != 0:
            raise RuntimeError(f"curl failed with exit code {rc}")
    else:
        # Fallback to urllib with manual progress
        print("[download] Using urllib (no resume support)")
        response = urllib.request.urlopen(url)
        total = int(response.headers.get("Content-Length", 0))
        downloaded = 0
        chunk_size = 1024 * 1024  # 1MB chunks

        with open(dest, "wb") as f:
            while True:
                chunk = response.read(chunk_size)
                if not chunk:
                    break
                f.write(chunk)
                downloaded += len(chunk)
                if total > 0:
                    pct = downloaded / total * 100
                    gb = downloaded / (1024**3)
                    total_gb = total / (1024**3)
                    print(f"\r[download] {gb:.1f} / {total_gb:.1f} GB ({pct:.0f}%)",
                          end="", flush=True)
        print()

    size_gb = dest.stat().st_size / (1024**3)
    print(f"[download] Complete: {size_gb:.1f} GB")
    return dest


def extract_tar(tar_path: pathlib.Path, dest_dir: pathlib.Path) -> None:
    """Extract the RAW tar into dest_dir."""
    if not tar_path.exists():
        raise FileNotFoundError(f"Tar not found: {tar_path}")

    # Check if already extracted (look for matrix files)
    existing = list(dest_dir.glob("*_matrix.mtx.gz"))
    if existing:
        print(f"[skip] Already extracted: {len(existing)} matrix files in {dest_dir}")
        return

    dest_dir.mkdir(parents=True, exist_ok=True)
    print(f"[extract] {tar_path} -> {dest_dir}")
    print(f"[extract] This may take several minutes...")

    with tarfile.open(tar_path) as tar:
        tar.extractall(dest_dir)

    n_matrices = len(list(dest_dir.glob("*_matrix.mtx.gz")))
    n_total = len(list(dest_dir.iterdir()))
    print(f"[extract] Done: {n_total} files, {n_matrices} MTX matrices")


def main(accession: str, dest: pathlib.Path, extract: bool) -> None:
    url = accession_to_url(accession)
    tar_path = dest / f"{accession}_RAW.tar"
    extract_dir = dest / "extracted"

    download_with_progress(url, tar_path)

    if extract:
        extract_tar(tar_path, extract_dir)
        # Verify
        n = len(list(extract_dir.glob("*_matrix.mtx.gz")))
        print(f"[verify] {n} samples ready in {extract_dir}")
        if n == 0:
            print("[warn] No MTX files found after extraction!", file=sys.stderr)
            sys.exit(1)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="Download GSE216481 TF Atlas data from GEO")
    ap.add_argument("--accession", default="GSE216481",
                    help="GEO accession (default: GSE216481)")
    ap.add_argument("--dest", default="data/tf_atlas/raw",
                    help="Destination directory (default: data/tf_atlas/raw)")
    ap.add_argument("--no-extract", action="store_true",
                    help="Download only, do not extract the tar")
    args = ap.parse_args()

    main(args.accession, pathlib.Path(args.dest), extract=not args.no_extract)
