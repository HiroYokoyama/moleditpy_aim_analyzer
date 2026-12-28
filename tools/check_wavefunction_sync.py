"""Verify (or --sync) that wavefunction.py in all WFN-based plugins matches QTAIM Analyzer."""

from __future__ import annotations

import hashlib
import shutil
import sys
from pathlib import Path

QTAIM_ROOT = Path(__file__).resolve().parent.parent
WORKSPACE = QTAIM_ROOT.parent
CANONICAL = QTAIM_ROOT / "qtaim_analyzer" / "wavefunction.py"
TARGETS = [
    WORKSPACE / "moleditpy_nci_analyzer" / "nci_analyzer" / "wavefunction.py",
    WORKSPACE / "moleditpy_igmh_analyzer" / "igmh_analyzer" / "wavefunction.py",
    WORKSPACE / "moleditpy_esp_analyzer" / "esp_analyzer" / "wavefunction.py",
    WORKSPACE / "moleditpy_elf_analyzer" / "elf_analyzer" / "wavefunction.py",
    WORKSPACE / "moleditpy_fukui_analyzer" / "fukui_analyzer" / "wavefunction.py",
]


def norm_sha256(path: Path) -> str:
    data = path.read_bytes().replace(b"\r\n", b"\n")
    return hashlib.sha256(data).hexdigest()


def main() -> int:
    sync = "--sync" in sys.argv[1:]
    ref_hash = norm_sha256(CANONICAL)
    drifted = []
    for target in TARGETS:
        if not target.exists():
            print(f"MISSING: {target}")
            drifted.append(target)
            continue
        if norm_sha256(target) != ref_hash:
            if sync:
                shutil.copyfile(CANONICAL, target)
                print(f"SYNCED:  {target.relative_to(WORKSPACE)}")
            else:
                print(f"DRIFTED: {target.relative_to(WORKSPACE)}")
                drifted.append(target)
    if not drifted:
        print(
            f"All {len(TARGETS) + 1} plugins match canonical "
            f"qtaim_analyzer/wavefunction.py ({ref_hash[:12]})."
        )
        return 0
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
