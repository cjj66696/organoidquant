"""Read a label TIFF and write an exclusive CSV without exporting source metadata."""
import argparse
import sys
from pathlib import Path

from .geometry import cell_geometry
from .io import read_stack


def main(argv=None):
    parser = argparse.ArgumentParser(description="Measure labeled cells in a single TIFF series.")
    parser.add_argument("labels", type=Path)
    parser.add_argument("output", type=Path, help="New CSV path, never overwritten")
    parser.add_argument("--spacing", nargs=3, type=float, required=True,
                        metavar=("Z", "Y", "X"), help="Voxel dimensions in micrometres")
    parser.add_argument("--axes", help="Override TIFF metadata, for example ZYX")
    args = parser.parse_args(argv)
    try:
        image = read_stack(args.labels, axes=args.axes)
        if image.shape[0] != 1:
            parser.error("provide a single-channel label image")
        if args.output.suffix.lower() != ".csv":
            parser.error("output must be a .csv file")
        table = cell_geometry(image[0], args.spacing)
        with args.output.open("x", encoding="utf-8", newline="") as stream:
            table.to_csv(stream, index=False)
    except (ValueError, OSError, IndexError) as error:
        print(f"organoidquant: {error}", file=sys.stderr)
        return 2
    print(f"Measured {len(table)} labels")
    return 0


if __name__ == "__main__":
    sys.exit(main())
