"""Fetch or import the one external reference file used by the finite proof."""

import argparse
import hashlib
from pathlib import Path
import sys
from urllib.request import Request, urlopen

COMMIT = "8c970143bd3ad3daa185e199a86cc5b365028025"
URL = ("https://raw.githubusercontent.com/alonamit1729/planar-distance-sets/"
       + COMMIT + "/seven-distances/certificates/L7.json")
SIZE = 205381
DIGEST = "20c9ee087b99a82c3ddf145f62c31afb78ffa96cd09128c26c419996574acb6c"
TARGET = Path(__file__).resolve().parent / "through23/finite/proof18/L7.json"


def checked(data):
    if len(data) != SIZE or hashlib.sha256(data).hexdigest() != DIGEST:
        raise ValueError("L7.json size or SHA-256 mismatch. See REPRODUCE.md.")
    return data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--from-file", type=Path, help="use an existing local copy instead of the network")
    args = parser.parse_args()
    if TARGET.is_symlink():
        raise ValueError("Refusing to use a symbolic link for L7.json")
    if TARGET.exists():
        checked(TARGET.read_bytes())
        print("Existing L7.json verified. No download needed.")
    else:
        if args.from_file is not None:
            with args.from_file.open("rb") as f:
                data = checked(f.read(SIZE + 1))
        else:
            print("Fetching", URL, flush=True)
            req = Request(URL, headers={"User-Agent": "erdos-1082-note/1"})
            with urlopen(req, timeout=60) as response:
                data = checked(response.read(SIZE + 1))
        # Check before creating the destination. Never overwrite a reader's copy.
        with TARGET.open("xb") as dest:
            dest.write(data)
        checked(TARGET.read_bytes())
        print("Installed and verified L7.json.")
    print("SHA-256", DIGEST)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError) as exc:
        sys.exit(f"Preparation failed. {exc}\nFor local import see REPRODUCE.md.")
