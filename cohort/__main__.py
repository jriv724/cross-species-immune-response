"""Run one stage of the cross-species dataset workflow."""
import argparse
from pathlib import Path

from .config import MASTER, QC_DIR


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    stages = parser.add_subparsers(dest="stage", required=True)
    stage = stages.add_parser("stage", help="Audit staged studies and generate feature maps")
    stage.add_argument("--restage", action="store_true", help="Also regenerate study staging from local raw inputs")
    for name in ("assemble", "report", "scanpy"):
        command = stages.add_parser(name)
        command.add_argument("--master", type=Path, default=MASTER)
        if name == "report":
            command.add_argument("--read-only", action="store_true")
            command.add_argument("--output-dir", type=Path, default=QC_DIR)
        elif name == "scanpy":
            modes = command.add_mutually_exclusive_group()
            modes.add_argument("--inspect", action="store_true")
            modes.add_argument("--pca-only", action="store_true")

    args = parser.parse_args()
    if args.stage == "stage":
        from .staging import run
        run(restage=args.restage)
    elif args.stage == "assemble":
        from .assembly import run
        run(args.master.resolve())
    elif args.stage == "report":
        from .report import run
        run(args.master.resolve(), args.output_dir, read_only=args.read_only)
    elif args.stage == "scanpy":
        from .scanpy_baseline import run
        run(args.master.resolve(), pca_only=args.pca_only, inspect=args.inspect)


if __name__ == "__main__":
    main()
