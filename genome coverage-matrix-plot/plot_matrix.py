"""Plot a precomputed binary coverage matrix from a labeled CSV file."""

import argparse
import csv
from pathlib import Path

from matplotlib.colors import ListedColormap
from matplotlib.figure import Figure


def read_matrix(path: Path):
    """Return column labels, row labels and a rectangular binary array."""
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream)
        columns = [v.strip() for v in next(reader, [])[1:]]
        if not columns or not all(columns) or len(set(columns)) != len(columns):
            raise ValueError("Provide distinct, nonempty column labels.")
        labels, values = [], []
        for number, row in enumerate(reader, start=2):
            if not row:
                continue
            label = row[0].strip()
            cells = [v.strip() for v in row[1:]]
            if not label or label in labels:
                raise ValueError(f"Row {number}: missing or duplicate row label.")
            if len(cells) != len(columns) or set(cells) - {"0", "1"}:
                raise ValueError(f"Row {number}: expected {len(columns)} binary values.")
            labels.append(label)
            values.append([int(v) for v in cells])
        if not labels:
            raise ValueError("At least one data row is required.")
        return columns, labels, values


def plot_matrix(source: Path, output: Path, title: str, dpi: int = 600):
    """Save one figure without opening a GUI or changing global styles."""
    columns, labels, values = read_matrix(source)
    width = max(6, 0.25 * len(columns) + 1)
    height = max(3, 0.24 * len(labels) + 1.5)
    figure = Figure(figsize=(width, height), layout="constrained")
    ax = figure.subplots()
    ax.pcolormesh(values, cmap=ListedColormap(["white", "#8B0000"]),
                  vmin=0, vmax=1, edgecolors="#BDBDBD", linewidth=0.5)
    ax.invert_yaxis()
    ax.set_xticks([i + 0.5 for i in range(len(columns))], columns, rotation=90)
    ax.set_yticks([i + 0.5 for i in range(len(labels))], labels)
    ax.tick_params(length=0, pad=5)
    ax.set_title(title, pad=12)
    for spine in ax.spines.values():
        spine.set_visible(False)
    output.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(output, dpi=dpi, bbox_inches="tight")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="Labeled binary CSV file")
    parser.add_argument("output", type=Path, help="Destination PNG, PDF or SVG")
    parser.add_argument("--title", default="Coverage matrix")
    parser.add_argument("--dpi", type=int, default=600, help="PNG resolution")
    args = parser.parse_args()
    if args.output.suffix.lower() not in {".png", ".pdf", ".svg"} or args.dpi < 1:
        parser.error("Use PNG, PDF or SVG output and a positive DPI.")
    try:
        plot_matrix(args.source, args.output, args.title, args.dpi)
    except (OSError, ValueError, csv.Error) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
