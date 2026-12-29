#!/usr/bin/env python3
"""Build the two-column manuscript and validate the TeX run."""
import argparse
from contextlib import contextmanager
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parent
PAPER = ROOT / "paper"
NAME = "Faster-Modes"
PDF = ROOT / f"{NAME}.pdf"
BAD = re.compile(
    r"Overfull \\[hv]box|Missing character|undefined references|"
    r"(?:Citation|Reference) .+ undefined|multiply defined|"
    r"Font shape .+ undefined|Token not allowed in a PDF string|"
    r"float is stuck|Deferred float stuck|Warning--|undefined citations|"
    r"float too large|floats lost|destination.*same identifier|undefined control sequence",
    re.IGNORECASE,
)

def markers(work, stem):
    aux = (work/f"{stem}.aux").read_text()
    labels = dict(re.findall(r"^\\newlabel\{([^}]+:[^}]+)\}\{\{([^}]*)\}", aux, re.M))
    citations = dict(re.findall(r"^\\bibcite\{([^}]+)\}\{\{?(\d+)", aux, re.M))
    if not labels or not citations:
        raise SystemExit("Missing labels or bibliography in " + stem)
    return labels, citations

def typeset(work, stem, offline):
    command = ["tectonic", "--untrusted", "--keep-logs", "--keep-intermediates"]
    if offline:
        command.append("--only-cached")
    subprocess.run(command+[stem+".tex"], cwd=work, check=True,
                   env=dict(os.environ, SOURCE_DATE_EPOCH="1798502400"))
    logs = "\n".join((work/f"{stem}.{suffix}").read_text(errors="replace")
                     for suffix in ["log","blg"])
    # The APS bibliography style reports this internal setting even for a clean run.
    issues = [line for line in logs.splitlines() if BAD.search(line)
              and line != "Warning--jnrlst (dependency: not reversed) set 1"]
    if issues:
        raise SystemExit("Resolve TeX issues\n"+"\n".join(issues))
    return markers(work, stem)

@contextmanager
def compiled(offline):
    """Expose the PDF, labels and bibliography from the same isolated run."""
    if not shutil.which("tectonic"):
        raise SystemExit("Install Tectonic to build this paper.")
    tmp = ROOT / "tmp" / "pdfs"
    tmp.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(prefix="sgb-", dir=tmp) as directory:
        work = Path(directory)
        for src in [*PAPER.glob("*.tex"), *PAPER.glob("*.bib"), *PAPER.glob("*.pdf")]:
            shutil.copyfile(src, work/src.name)
        labels, citations = typeset(work, "article", offline)
        print(f"Checked {len(labels)} labels and {len(citations)} references.")
        yield work

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--offline", action="store_true", help="use only cached packages")
    parser.add_argument("--only", choices=["b"], help="compatible with the joint archive")
    parser.add_argument("--check", action="store_true", help="compare without replacing the PDF")
    args = parser.parse_args()
    with compiled(args.offline) as work:
        result = work / "article.pdf"
        if args.check:
            if result.read_bytes() != PDF.read_bytes():
                raise SystemExit(f"{PDF.name} differs. Check the Tectonic version and package bundle.")
            print("Byte-for-byte match", PDF.name)
        else:
            shutil.copyfile(result, PDF)
            print("Built", PDF.name)

if __name__ == "__main__":
    main()
