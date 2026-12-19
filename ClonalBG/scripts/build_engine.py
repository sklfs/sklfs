"""Compile the ClonalBG C++17 VCF intake engine into clonalbg/bin/."""

from __future__ import annotations

import os
from pathlib import Path
import shutil
import subprocess
import sys


def main():
    root = Path(__file__).resolve().parents[1]
    src = root / "src" / "intake.cpp"
    if not src.is_file():
        sys.exit(f"Missing C++ source: {src}")
    exe = "clonalbg-intake.exe" if os.name == "nt" else "clonalbg-intake"
    out_dir = root / "clonalbg" / "bin"
    out_dir.mkdir(parents=True, exist_ok=True)
    out_bin = out_dir / exe
    compiler = (
        os.environ.get("CXX")
        or shutil.which("c++")
        or shutil.which("g++")
        or shutil.which("clang++")
    )
    if not compiler:
        sys.exit("No C++17 compiler found (set CXX or install g++/clang++).")
    cmd = [compiler, "-std=c++17", "-O3", str(src), "-o", str(out_bin)]
    print("Compiling:", " ".join(cmd))
    subprocess.run(cmd, check=True)
    print("Built:", out_bin)


if __name__ == "__main__":
    main()
