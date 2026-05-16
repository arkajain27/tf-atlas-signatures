#!/usr/bin/env python3
"""Generate a single QC summary report for the per-sample TF atlas run.

What it does
- Finds per-sample figure folders (each sample has ~2 QC PNGs)
- Combines (stitches) PCA-variance and UMAP PNG into ONE image per sample
- Writes a Markdown report that links the combined images + source artifacts

This is designed to be run after the per-sample pipeline finishes.

Usage (recommended)
    cd <repo-root>
    .venv/bin/python scripts/generate_tf_atlas_final_report.py \
    --pid-file results/tf_atlas/logs/full_per_sample_master_YYYY-mm-dd_HHMMSS.pid

Or explicitly
    .venv/bin/python scripts/generate_tf_atlas_final_report.py \
    --run-dir <path/to/run_dir_created_by_runner>

Notes
- Works whether figures live on local disk or on a larger external mount.
- If Pillow (PIL) is not installed, the script will still generate the Markdown report,
  but will skip image stitching.
"""

from __future__ import annotations

import argparse
import datetime as dt
import os
import re
from pathlib import Path
from typing import Optional


def _read_first_matching_value(path: Path, key_prefix: str) -> Optional[str]:
    if not path.exists():
        return None
    with path.open("r", encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith(key_prefix):
                return line[len(key_prefix) :]
    return None


def _infer_run_dir_from_pid_file(pid_file: Path) -> Path:
    log_file = pid_file.with_suffix(".log")
    # We write: [info] DROPBOX_RUN_DIR=...
    value = _read_first_matching_value(log_file, "[info] DROPBOX_RUN_DIR=")
    if value:
        return Path(value)

    # Fallback: infer from timestamp inside pid filename.
    m = re.search(r"full_per_sample_master_(\d{4}-\d{2}-\d{2}_\d{6})\.pid$", pid_file.name)
    if not m:
        raise ValueError(f"Could not infer run dir from pid file: {pid_file}")
    ts = m.group(1)

    # Default runner convention: results/tf_atlas_runs/<ts>_full_per_sample
    # We keep it relative to the repository root.
    return Path("results") / "tf_atlas_runs" / f"{ts}_full_per_sample"


def _find_first_png(folder: Path, patterns: list[str]) -> Optional[Path]:
    for pat in patterns:
        hits = sorted(folder.glob(pat))
        if hits:
            return hits[0]
    return None


def _try_stitch(pca_png: Path, umap_png: Path, out_png: Path) -> bool:
    try:
        from PIL import Image
    except Exception:
        return False

    try:
        im1 = Image.open(pca_png).convert("RGB")
        im2 = Image.open(umap_png).convert("RGB")
    except Exception:
        # Common when a file is partially written or corrupt.
        return False

    # Side-by-side with white padding.
    pad = 20
    w = im1.width + pad + im2.width
    h = max(im1.height, im2.height)
    canvas = Image.new("RGB", (w, h), (255, 255, 255))
    canvas.paste(im1, (0, 0))
    canvas.paste(im2, (im1.width + pad, 0))

    out_png.parent.mkdir(parents=True, exist_ok=True)
    # Avoid Pillow optimize-path issues on some filesystems by saving via filename.
    canvas.save(str(out_png), format="PNG")
    return True


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--pid-file", type=Path, default=None, help="Path to full_per_sample_master_*.pid")
    ap.add_argument("--run-dir", type=Path, default=None, help="Run dir created by the runner")
    ap.add_argument(
        "--out-dir",
        type=Path,
        default=Path("results") / "tf_atlas" / "report",
        help="Where to write the report + combined images (relative ok)",
    )
    ap.add_argument(
        "--only-done",
        action="store_true",
        help="Only include samples whose per-sample log contains '[done]' (safer while a run is ongoing)",
    )
    args = ap.parse_args()

    if (args.pid_file is None) == (args.run_dir is None):
        raise SystemExit("Provide exactly one of --pid-file or --run-dir")

    run_dir = args.run_dir
    if run_dir is None:
        run_dir = _infer_run_dir_from_pid_file(args.pid_file)  # type: ignore[arg-type]

    # The runner writes:
    #  processed/per_sample/*_processed.h5ad
    #  figures/per_sample/<prefix>/...
    processed_dir = run_dir / "processed" / "per_sample"
    figures_root = run_dir / "figures" / "per_sample"
    logs_dir = run_dir / "logs"

    stamp = dt.datetime.now().strftime("%Y-%m-%d_%H%M%S")
    out_dir = args.out_dir / f"tf_atlas_qc_report_{stamp}"
    combined_dir = out_dir / "combined"

    out_dir.mkdir(parents=True, exist_ok=True)

    prefixes: list[str] = []

    if args.only_done and logs_dir.exists():
        # Prefer done logs to avoid racing partially-written images.
        for log_path in sorted(logs_dir.glob("*.log")):
            try:
                txt = log_path.read_text(encoding="utf-8", errors="replace")
            except Exception:
                continue
            if "[done]" in txt:
                prefixes.append(log_path.stem)

    # Otherwise collect sample prefixes primarily from processed outputs.
    if not prefixes:
        processed = sorted(processed_dir.glob("*_processed.h5ad")) if processed_dir.exists() else []
        prefixes = [p.name[: -len("_processed.h5ad")] for p in processed]

    # Fallback: if processed dir isn’t present, infer from figures.
    if not prefixes and figures_root.exists():
        prefixes = sorted([p.name for p in figures_root.iterdir() if p.is_dir()])

    if not prefixes:
        raise SystemExit(
            f"No samples found. Looked in processed_dir={processed_dir} and figures_root={figures_root}"
        )

    stitched_ok = 0
    stitched_skipped = 0

    lines: list[str] = []
    lines.append(f"# TF Atlas QC Summary Report — {stamp}")
    lines.append("")
    lines.append("## Inputs")
    # Keep this report location-agnostic: avoid embedding absolute paths.
    lines.append(f"- Run directory (name): `{run_dir.name}`")
    lines.append(f"- Samples discovered: `{len(prefixes)}`")
    lines.append("")

    lines.append("## Summary")
    lines.append(f"- Samples discovered: **{len(prefixes)}**")
    lines.append("- Each sample should have (at least) two QC images: PCA variance ratio + UMAP (Leiden-colored).")
    lines.append("")

    lines.append("## Per-sample QC")

    for prefix in prefixes:
        figdir = figures_root / prefix
        pca_png = _find_first_png(figdir, ["*pca_variance_ratio*.png", "*variance_ratio*.png"]) if figdir.exists() else None
        umap_png = _find_first_png(figdir, ["*umap*leiden*.png", "*umap*.png"]) if figdir.exists() else None

        combined_png_rel = None
        if pca_png and umap_png:
            combined_png = combined_dir / f"{prefix}_qc.png"
            if _try_stitch(pca_png, umap_png, combined_png):
                stitched_ok += 1
                combined_png_rel = os.path.relpath(combined_png, out_dir)
            else:
                stitched_skipped += 1

        proc_h5ad = processed_dir / f"{prefix}_processed.h5ad"
        proc_name = proc_h5ad.name if proc_h5ad.exists() else None

        lines.append(f"### {prefix}")
        if combined_png_rel:
            lines.append(f"![{prefix}]({combined_png_rel})")
        else:
            if pca_png is None or umap_png is None:
                lines.append("- QC images: missing one or both PNGs")
            else:
                lines.append("- QC images: found, but stitching skipped (Pillow not available)")
        if proc_name:
            lines.append(f"- Processed `.h5ad`: `{proc_name}`")
        else:
            lines.append("- Processed `.h5ad`: not found")
        lines.append("")

    lines.append("## Stitching status")
    lines.append(f"- Combined images created: **{stitched_ok}**")
    if stitched_skipped:
        lines.append(f"- Combined images skipped (missing Pillow): **{stitched_skipped}**")
        lines.append("  - Install with: `pip install pillow` (in your active env), then re-run this script.")

    report_path = out_dir / "README.md"
    report_path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    print(f"[write] {report_path}")
    print(f"[info] samples={len(prefixes)} stitched_ok={stitched_ok} stitched_skipped={stitched_skipped}")


if __name__ == "__main__":
    main()
