"""Command line entry point."""
import argparse
import csv
from pathlib import Path
from .core import read_sparc, fit_curve


def main(argv=None):
    parser = argparse.ArgumentParser(description="Compare conventional rotation-curve baselines.")
    parser.add_argument("input", type=Path, help="SPARC-style MRT text file")
    parser.add_argument("--output", type=Path, default=Path("fits.csv"))
    parser.add_argument("--disk-ml", type=float, default=.5)
    parser.add_argument("--bulge-ml", type=float, default=.7)
    parser.add_argument("--error-floor", type=float, default=None, help="Optional floor in km/s")
    args = parser.parse_args(argv)
    fits = [fit_curve(c, m, disk_ml=args.disk_ml, bulge_ml=args.bulge_ml,
                      error_floor=args.error_floor)
            for c in read_sparc(args.input).values() for m in ("baryons", "nfw")]
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fields = ["galaxy", "model", "n", "k", "chi2", "rmse", "aic_relative",
              "bic_relative", "negative_v2_points", "valid", "v_scale", "r_scale"]
    with args.output.open("w", newline="", encoding="utf-8") as out:
        writer = csv.DictWriter(out, fieldnames=fields)
        writer.writeheader()
        writer.writerows(fits)
    print(f"Wrote {len(fits)} model fits to {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
