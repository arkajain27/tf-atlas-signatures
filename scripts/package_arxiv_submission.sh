#!/usr/bin/env bash

set -euo pipefail

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo_root="$(cd "$script_dir/.." && pwd)"
paper_dir="$repo_root/paper"
bundle_dir="$paper_dir/arxiv_submission"
archive_path="$paper_dir/tf_atlas_analysis_arxiv.tar.gz"
main_stem="tf_atlas_analysis"

require_command() {
    local name="$1"
    if ! command -v "$name" >/dev/null 2>&1; then
        echo "Missing required command: $name" >&2
        exit 1
    fi
}

require_command pdflatex
require_command bibtex
require_command tar

cd "$paper_dir"

echo "Compiling LaTeX manuscript..."
pdflatex -interaction=nonstopmode "$main_stem.tex" >/dev/null
bibtex "$main_stem" >/dev/null
pdflatex -interaction=nonstopmode "$main_stem.tex" >/dev/null
pdflatex -interaction=nonstopmode "$main_stem.tex" >/dev/null

rm -rf "$bundle_dir"
mkdir -p "$bundle_dir"

cp "$main_stem.tex" "$main_stem.bbl" references.bib "$bundle_dir/"
cp -R figures supplementary "$bundle_dir/"

bundle_tex="$bundle_dir/$main_stem.tex"
sed -i 's/\\bibliographystyle{unsrtnat}/% Bibliography style applied via pre-built .bbl file/' "$bundle_tex"
sed -i 's/\\bibliography{references}/\\input{tf_atlas_analysis.bbl}/' "$bundle_tex"

cat > "$bundle_dir/00README.txt" <<'EOF'
Submission bundle for arXiv.

Contents:
- tf_atlas_analysis.tex: main manuscript source
- tf_atlas_analysis.bbl: prebuilt bibliography for arXiv compilation
- references.bib: source bibliography
- figures/: manuscript figures
- supplementary/: supplementary CSV tables

Recommended upload:
- Upload the contents of this directory as the arXiv source package.
- Include supplementary/ as ancillary files if you want them available alongside the paper.
EOF

tar -C "$bundle_dir" -czf "$archive_path" .

echo "Created arXiv bundle directory: $bundle_dir"
echo "Created arXiv tarball: $archive_path"
