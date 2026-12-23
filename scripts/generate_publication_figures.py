#!/usr/bin/env python3
"""Rebuild the manuscript plates and their source/checksum manifest.

Run from any directory with the project Python environment:
  ./.venv/bin/python -W error scripts/generate_publication_figures.py
  ./.venv/bin/python -W error scripts/generate_publication_figures.py --only fig1
"""

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def main():
    if str(ROOT) not in sys.path:
        sys.path.insert(0, str(ROOT))

    from scripts.pubfigs import fig1, fig2, fig3, fig4, fig5, fig6, figS1, figS2
    from scripts.pubfigs.style import MANIFEST, OUT

    builders = {
        "fig1": fig1.genomic,
        "fig2": fig2.proteome,
        "fig3": fig3.inflation,
        "fig4": fig4.completeness,
        "fig5": fig5.expression,
        "fig6": fig6.validation,
        "figS1": figS1.sensitivity,
        "figS2": figS2.libraries,
    }
    parser = argparse.ArgumentParser(description="Generate publication figures.")
    parser.add_argument(
        "--only",
        nargs="+",
        choices=list(builders),
        help="Build only the specified figure(s) without overwriting figures_manifest.json.",
    )
    args = parser.parse_args()
    OUT.mkdir(exist_ok=True)
    keys = args.only if args.only else list(builders)
    for key in keys:
        builders[key]()
    if not args.only:
        (OUT / "figures_manifest.json").write_text(
            json.dumps(MANIFEST, indent=2) + "\n", encoding="utf-8"
        )


if __name__ == "__main__":
    main()
