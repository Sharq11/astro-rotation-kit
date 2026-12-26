"""Generate a clearly synthetic SPARC-format example; no external data."""
import argparse
from pathlib import Path
import numpy as np
from astro_rotation import nfw_v2

p = argparse.ArgumentParser()
p.add_argument("--output", type=Path, default=Path("synthetic.mrt"))
args = p.parse_args()
radii = np.geomspace(.2, 20, 24)
rng = np.random.default_rng(42)
with args.output.open("w", encoding="utf-8") as f:
    f.write("# SYNTHETIC EXAMPLE ONLY; NOT OBSERVATIONAL DATA\n")
    for r in radii:
        gas = 12 * np.sqrt(r/(r+1))
        disk = 35 * np.sqrt(r/(r+.8))
        speed = np.sqrt(gas**2 + .5*disk**2 + nfw_v2(r, 65, 3)) + rng.normal(0, 2)
        f.write(f"ToyGalaxy 10.0 {r:.8f} {speed:.8f} 2.0 {gas:.8f} {disk:.8f} 0 0 0\n")
print(args.output)
