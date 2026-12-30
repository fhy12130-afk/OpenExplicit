#!/usr/bin/env python3
"""Generate the SI-unit M2 Mesh-S compression bar (LS-DYNA R12 MAT_003)."""

import argparse
import math
from pathlib import Path

from gen_m1_lsdyna_deck import write_bar


def field(value):
    # R12 still limits comma-separated reals to ten characters.
    for digits in range(10, 0, -1):
        text = f"{value:.{digits}G}"
        if len(text) <= 10:
            return text
    raise ValueError(f"Cannot format {value} for LS-DYNA")


def write_deck(out, sigy, etan, beta, delta, tend):
    # R12 Vol. II, 2-141: no rate dependence, default erosion threshold.
    material = f"""*MAT_PLASTIC_KINEMATIC
$ MID, RO, E, PR, SIGY, ETAN, BETA
1,2400.0,3.0E10,0.2,{field(sigy)},{field(etan)},{field(beta)}
$ SRC, SRP, FS, VP
0.0,0.0,1.0E20,0.0"""
    # D3PLOT includes all solid effective plastic strains (EPSFLG=1).
    write_bar(out, "s", stage="M2", steps=0, end_time=field(tend),
              material=material, part="J2 bar", delta=delta,
              extra_output="*DATABASE_BINARY_D3PLOT\n1.0E-4\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sigy", type=float, default=2.0e7, help="initial yield stress (Pa)")
    parser.add_argument("--etan", type=float, default=3.0e9, help="uniaxial tangent (Pa)")
    parser.add_argument("--beta", type=float, default=0.5, help="isotropic hardening fraction")
    parser.add_argument("--delta", type=float, default=0.002, help="compression stroke (m)")
    parser.add_argument("--tend", type=float, default=0.020,
                        help="termination time (s), independent of the 20 ms ramp")
    parser.add_argument("--out", type=Path, required=True, help="directory for main.k")
    args = parser.parse_args()
    if not all(map(math.isfinite, (args.sigy, args.etan, args.beta, args.delta, args.tend))):
        parser.error("all inputs must be finite")
    if not (args.sigy > 0 and 0 <= args.etan < 3.0e10 and 0 <= args.beta <= 1):
        parser.error("require sigy > 0, 0 <= etan < 3.0e10 and 0 <= beta <= 1")
    if float(field(args.etan)) >= 3.0e10:
        parser.error("--etan rounds to E in the ten-character LS-DYNA field")
    if args.tend <= 0:
        parser.error("--tend must be positive")
    args.out.mkdir(parents=True, exist_ok=True)
    path = args.out / "main.k"
    with path.open("w", encoding="ascii", newline="\n") as out:
        write_deck(out, args.sigy, args.etan, args.beta, args.delta, args.tend)
    print(path)


if __name__ == "__main__":
    main()
