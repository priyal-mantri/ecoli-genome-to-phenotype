"""Generate the four publication-quality summary figures from validated CSV tables."""

from __future__ import annotations

import argparse
from pathlib import Path
import sys

SRC_ROOT = Path(__file__).resolve().parents[1] / "src"
if str(SRC_ROOT) not in sys.path:
    sys.path.insert(0, str(SRC_ROOT))

from ecoli_project.visualization.summary_plots import generate_all_summary_figures


def main() -> int:
    """CLI entrypoint for reproducing all four Stage 1-10 summary figures."""
    parser = argparse.ArgumentParser(
        description="Generate the four summary PNG/SVG figures from validated repository CSV outputs."
    )
    parser.add_argument(
        "--repo-root",
        type=Path,
        default=Path(__file__).resolve().parents[1],
        help="Repository root directory (defaults to script parent parent).",
    )
    args = parser.parse_args()

    outputs = generate_all_summary_figures(repo_root=args.repo_root)
    for key, (png_path, svg_path) in outputs.items():
        print(f"{key}: PNG={png_path} | SVG={svg_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
