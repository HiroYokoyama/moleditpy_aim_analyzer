"""Verify (or --sync) that the shared modules of the wavefunction plugins match QTAIM Analyzer."""

from __future__ import annotations

import hashlib
import shutil
import sys
from pathlib import Path

QTAIM_ROOT = Path(__file__).resolve().parent.parent
WORKSPACE = QTAIM_ROOT.parent
CANONICAL = QTAIM_ROOT / "qtaim_analyzer"
SHARED = ("wavefunction.py", "results.py", "results_button.py")
PLUGINS = ("nci", "igmh", "esp", "elf", "fukui")


def norm_sha256(path: Path) -> str:
    data = path.read_bytes().replace(b"\r\n", b"\n")
    return hashlib.sha256(data).hexdigest()


def main() -> int:
    sync = "--sync" in sys.argv[1:]
    drifted = False
    for name in SHARED:
        source = CANONICAL / name
        ref_hash = norm_sha256(source)
        for plugin in PLUGINS:
            folder = WORKSPACE / f"moleditpy_{plugin}_analyzer" / f"{plugin}_analyzer"
            target = folder / name
            if target.exists() and norm_sha256(target) == ref_hash:
                continue
            label = target.relative_to(WORKSPACE)
            if sync and folder.is_dir():
                shutil.copyfile(source, target)
                print(f"SYNCED:  {label}")
            else:
                print(f"{'DRIFTED' if target.exists() else 'MISSING'}: {label}")
                drifted = True
        print(f"{name}: canonical {ref_hash[:12]}")
    if not drifted:
        print(f"All {len(PLUGINS) + 1} plugins have the same shared modules.")
        return 0
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
