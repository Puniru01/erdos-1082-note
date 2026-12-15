"""Compile the six papers in a new TeX-only tree with shell escape disabled."""

import argparse
import hashlib
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
DOCS = (
    "papers/03_lower/ExplicitBounds",
    "papers/02_finite/Finite",
    "papers/06_diameters/Diameter",
    "papers/04_circles/AnyRichCircle",
    "papers/05_orbits/Orbits",
    "working-paper/large-orders/Asymptotic",
)
WARN = re.compile(
    r"Overfull \\[hv]box|LaTeX (?:Font )?Warning|Package [^\s]+ Warning|"
    r"Missing character:|undefined (?:references|citations)|multiply defined|"
    r"pdfTeX warning|Rerun to get|^!", re.I | re.M)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--work", type=Path, required=True, help="new output directory outside this repository")
    cli.add_argument("--engine", default="pdflatex", help="pdfLaTeX executable")
    cli.add_argument("--compare", action="store_true", help="also require byte equality with the released PDFs")
    opts = cli.parse_args()
    engine = shutil.which(opts.engine)
    if not engine:
        cli.error("pdfLaTeX executable missing")
    engine = str(Path(engine).resolve())
    target = opts.work.resolve()
    if target.exists() or target.is_relative_to(ROOT):
        cli.error("choose a new directory outside the repository")
    target.mkdir(parents=True)
    for folder in {Path(d).parent for d in DOCS}:
        for src in (ROOT / folder).rglob("*.tex"):
            dst = target / src.relative_to(ROOT)
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(src, dst)
    env = dict(os.environ, SOURCE_DATE_EPOCH="1797379200", FORCE_SOURCE_DATE="1", TZ="UTC")
    env.pop("TEXINPUTS", None)
    print(subprocess.check_output([engine, "--version"], env=env).decode("latin1").splitlines()[0])
    failed = []
    for doc in DOCS:
        tex = (target / doc).with_suffix(".tex")
        pdf = tex.with_suffix(".pdf")
        cmd = [engine, "-no-shell-escape", "-file-line-error", "-halt-on-error",
               "-interaction=batchmode", tex.name]
        for i in range(1, 4):
            with tex.with_suffix(f".pass{i}.txt").open("wb") as out:
                run = subprocess.run(cmd, stdout=out, stderr=subprocess.STDOUT, cwd=tex.parent, env=env)
            if run.returncode:
                sys.exit(f"pdfLaTeX failed for {tex}. Inspect its log.")
        log = tex.with_suffix(".log").read_text(encoding="latin1")
        for line in log.splitlines():
            if WARN.search(line):
                print(line)
                failed.append(doc)
        data = pdf.read_bytes()
        same = data == (ROOT / doc).with_suffix(".pdf").read_bytes()
        print(doc, hashlib.sha256(data).hexdigest(), "identical" if same else "different", flush=True)
        if opts.compare and not same:
            failed.append(doc)
    if failed:
        sys.exit("Check the logs or comparison for " + ", ".join(sorted(set(failed))))
    print("Compiled", len(DOCS), "documents.")


if __name__ == "__main__":
    main()
