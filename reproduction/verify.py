"""Check the release manifest and, by default, the seven short computations."""

import argparse
import hashlib
from pathlib import Path, PurePosixPath
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
CHECKS = (
    ("through23/finite/replay.py", "verify"),
    ("last_word.py",),
    ("lower/check_column.py",),
    ("lower/check_long.py",),
    ("lower/check_column_second.py",),
    ("lower/check_long_second.py",),
    ("rich_circle/verify_rich_circle.py", "--replay"),
)


def check_release():
    names = set()
    for line in (ROOT / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        match = re.fullmatch(r"([0-9a-f]{64})  ([A-Za-z0-9_.\-/]+)", line)
        if not match:
            sys.exit("Invalid entry in SHA256SUMS")
        digest, name = match.groups()
        rel = PurePosixPath(name)
        if (name != rel.as_posix() or rel.is_absolute() or ".." in rel.parts
                or name.casefold() in names or name == "SHA256SUMS"):
            sys.exit("Unsafe or duplicate manifest path " + name)
        names.add(name.casefold())
        file = ROOT / rel
        if not file.resolve().is_relative_to(ROOT) or not file.is_file():
            sys.exit("Missing or external file " + name)
        if hashlib.sha256(file.read_bytes()).hexdigest() != digest:
            sys.exit("SHA-256 mismatch for " + name)
    if not names:
        sys.exit("Empty release manifest")
    print(f"Checked {len(names)} published files.", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--files-only", action="store_true", help="check the published files without L7.json")
    args = parser.parse_args()
    if not __debug__:
        sys.exit("Enable Python assertions. Do not run with -O or -OO.")
    check_release()
    if args.files_only:
        return
    if not (ROOT / "reproduction/through23/finite/proof18/L7.json").is_file():
        sys.exit("Missing L7.json. Run python -B reproduction/prepare.py or see REPRODUCE.md for local import.")
    for check in CHECKS:
        print("\nRunning", *check, flush=True)
        # Keep the script directory on the module path for fan_tables.
        result = subprocess.run([sys.executable, "-E", "-s", "-S", "-X", "utf8", "-B",
                                 "reproduction/" + check[0], *check[1:]], cwd=ROOT)
        if result.returncode:
            sys.exit(f"Failed {check[0]} (exit {result.returncode})")
    print("\nAll seven short checks passed. The full searches were not run.")


if __name__ == "__main__":
    main()
