"""Reproduce the finite checks with the Python standard library."""

import subprocess
import sys
from pathlib import Path

checks = Path(__file__).resolve().with_name("checks")
names = ("circles", "layers", "minors")


def main():
    for ext in ("py", "log"):
        if {p.stem for p in checks.glob("*." + ext)} != set(names):
            raise SystemExit("Unexpected inventory for " + ext)
    for name in names:
        reference = (checks / (name + ".log")).read_bytes()
        for option in ("-IB", "-IBO"):
            out = subprocess.run(
                [sys.executable, option, str(checks / (name + ".py"))],
                check=True, stdout=subprocess.PIPE, timeout=300,
            )
            if out.stdout != reference:
                raise SystemExit("Output mismatch in " + name + " " + option)
        print("PASS", name, "(-IB, -IBO)", flush=True)


if __name__ == "__main__":
    main()
