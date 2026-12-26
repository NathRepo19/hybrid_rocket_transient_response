"""Plot temperature histories from the simulation's temperature_profile.csv.

Run: python temperature_vs_time.py
Choose positions: python temperature_vs_time.py --x 0 0.1 0.5 1
Save without opening a window: python temperature_vs_time.py --no-show
Time and position in this CSV are nondimensional.
"""

import argparse
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", nargs="?", type=Path,
                        default=Path(__file__).with_name("temperature_profile.csv"))
    parser.add_argument("--x", nargs="+", type=float, default=[0, 0.1, 0.5, 1, 2],
                        help="Positions to plot; uses the nearest available grid points.")
    parser.add_argument("--ambient", type=float, default=300,
                        help="Ambient temperature in K (default: 300).")
    parser.add_argument("--reference", type=float, default=620,
                        help="Reference surface temperature in K (default: 620).")
    parser.add_argument("--output", type=Path,
                        help="Output image path (default: temperature_vs_time.png beside CSV).")
    parser.add_argument("--no-show", action="store_true",
                        help="Save the figure without opening a plot window.")
    args = parser.parse_args()
    if args.no_show:
        plt.switch_backend("Agg")

    # Read the numeric header as data so the spatial label and t=0 are
    # preserved exactly, even if both are written as '0'.
    try:
        data = np.loadtxt(args.csv, delimiter=",", ndmin=2)
    except (OSError, ValueError) as error:
        parser.error(str(error))
    if min(data.shape) < 2 or not np.isfinite(data).all():
        parser.error("CSV must contain a time row, position column, and finite temperatures.")

    time = data[0, 1:]
    position = data[1:, 0]
    if np.any(np.diff(time) < 0):
        parser.error("Time values must be in nondecreasing order.")
    if not np.isfinite(args.x).all():
        parser.error("Requested positions must be finite.")
    if not np.isfinite([args.ambient, args.reference]).all() or args.reference <= args.ambient:
        parser.error("Reference temperature must be greater than ambient; both must be finite.")
    temperature = args.ambient + (args.reference - args.ambient) * data[1:, 1:]

    fig, ax = plt.subplots(figsize=(10, 6))
    plotted = set()
    for requested in args.x:
        if requested < position.min() or requested > position.max():
            parser.error(f"Position {requested:g} is outside [{position.min():g}, {position.max():g}].")
        index = int(np.argmin(np.abs(position - requested)))
        if index in plotted:
            continue
        plotted.add(index)
        label = f"x = {position[index]:g}"
        if position[index] == 0:
            label += " (surface)"
        ax.plot(time, temperature[index], label=label, linewidth=2)
        print(f"Requested x={requested:g}: plotting grid point x={position[index]:g}")

    ax.set(title="Temperature change with time", xlabel="Nondimensional time",
           ylabel="Temperature (K)")
    ax.grid(True, alpha=0.3)
    ax.legend(title="Nondimensional position")
    fig.tight_layout()
    output = args.output or args.csv.with_name("temperature_vs_time.png")
    fig.savefig(output, dpi=200)
    print(f"Saved plot: {output.resolve()}")
    if not args.no_show:
        plt.show()
    plt.close(fig)


if __name__ == "__main__":
    main()
