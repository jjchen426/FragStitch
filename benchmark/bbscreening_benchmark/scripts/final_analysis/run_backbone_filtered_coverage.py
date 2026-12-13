"""Run the fixed historical backbone-filtered coverage experiment."""

from pathlib import Path
import argparse
import sys

ROOT = Path(__file__).resolve().parents[5]
sys.path.insert(0, str(ROOT / "method_development/rfdscreening/bbscreening_benchmark/scripts/final_analysis"))
from analyze_backbone_filtered_coverage import main


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    main(parser.parse_args().config)
