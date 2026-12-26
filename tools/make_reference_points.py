"""Write tests/sample_outputs/critical_points.csv from this plugin's own results.

Run it only after a change that is meant to alter the values, and check the new ones
against an independent source: the test cannot tell a correction from a mistake.
"""

import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from qtaim_analyzer.topology import analyze
from qtaim_analyzer.wavefunction import read_wfn

COLUMNS = [
    "system",
    "kind",
    "atoms",
    "x",
    "y",
    "z",
    "rho",
    "laplacian",
    "ellipticity",
    "kinetic",
    "potential",
    "energy",
    "path_length",
]


def rows():
    for path in sorted((ROOT / "tests" / "sample_outputs").glob("*.wfn")):
        for p in analyze(read_wfn(path)).points:
            values = [
                *p.position, p.rho, p.laplacian, p.ellipticity,
                p.kinetic, p.potential, p.energy, p.path_length,
            ]  # fmt: skip
            atoms = "-".join(str(a + 1) for a in sorted(p.atoms))
            yield [path.stem, p.kind, atoms] + [
                "" if v is None else f"{v:.9f}" for v in values
            ]


if __name__ == "__main__":
    target = ROOT / "tests" / "sample_outputs" / "critical_points.csv"
    with open(target, "w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(COLUMNS)
        writer.writerows(rows())
