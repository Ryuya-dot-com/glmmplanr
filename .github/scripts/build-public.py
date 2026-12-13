"""Build the R source archive and the Pages site from the same Git commit."""

import hashlib
import html
import io
import re
import subprocess
import sys
import tarfile
import tempfile
from pathlib import Path
from urllib.parse import unquote


LOCAL = re.compile(
    r"file://|(?<!\w)[a-z]:[\\/]+|(?<!\w)~[\\/][a-z]|"
    r"/(?:Users|home|Volumes|private/(?:tmp|var)|var/folders|tmp|root|"
    r"Library/Frameworks|opt/(?:R|homebrew)|usr/local|Applications)/|"
    r"(?:GoogleDrive-|CloudStorage/)|<environment:\s*0x[0-9a-f]+>",
    re.IGNORECASE,
)


def check_text(name, data):
    text = html.unescape(unquote(data.decode("utf-8", errors="replace")))
    if LOCAL.search(text.replace("\\/", "/")):
        raise ValueError(f"Local path or R environment address in {name}")


def prepare(archive, target):
    site = target / "site"
    (site / "doc").mkdir(parents=True)
    output = target / archive.name
    with tarfile.open(archive) as src, tarfile.open(output, "w:gz", format=tarfile.USTAR_FORMAT) as dst:
        for entry in src:
            # R's --user controls DESCRIPTION but tar also records the local account.
            entry.uid = entry.gid = 0
            entry.uname = entry.gname = "root"
            if entry.isdir():
                dst.addfile(entry)
                continue
            if not entry.isfile():
                raise ValueError(f"Unexpected archive member: {entry.name}")
            path = Path(entry.name).relative_to("glmmplanr")
            if ".." in path.parts or path.parts[0] in {
                "validation", "artifacts", ".github", "docs", "AGENTS.md", "ROADMAP.md"
            }:
                raise ValueError(f"Unexpected package file: {path}")
            data = src.extractfile(entry).read()
            if path.suffix not in {".png", ".rds", ".rdb", ".rdx"}:
                check_text(path, data)
            if path.name == "DESCRIPTION" and not re.search(rb"^Packaged: .*; glmmplanr$", data, re.M):
                raise ValueError("Expected an anonymous package build")
            if path.as_posix() == "inst/gallery/index.html":
                (site / "index.html").write_bytes(data.replace(b'href="../doc/', b'href="doc/'))
            if path.parent.as_posix() == "inst/doc" and path.suffix == ".html":
                # Keep the Pages site navigable at its root and in a local preview.
                (site / "doc" / path.name).write_bytes(
                    data.replace(b'href="https://ryuya-dot-com.github.io/glmmplanr/"', b'href="../index.html"')
                )
            dst.addfile(entry, io.BytesIO(data))
    required = ["index.html", "doc/planning-workflows.html",
                "doc/sequential-word-learning.html", "doc/validation-and-scope.html"]
    for name in required:
        if not (site / name).is_file():
            raise ValueError(f"Missing site file: {name}")
    digest = hashlib.sha256(output.read_bytes()).hexdigest()
    (target / "SHA256").write_text(f"{digest}  {output.name}\n", encoding="ascii")


def main():
    if len(sys.argv) > 2:
        raise SystemExit("Usage: python3 .github/scripts/build-public.py [output-directory]")
    sha = subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip()
    out = Path(sys.argv[1]) if len(sys.argv) == 2 else Path("artifacts") / sha[:12]
    if out.exists():
        raise SystemExit(f"Output already exists. Choose another directory: {out}")
    print(f"Building commit {sha}", flush=True)
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        snapshot = subprocess.check_output(["git", "archive", sha, "--", ".", ":!validation"])
        with tarfile.open(fileobj=io.BytesIO(snapshot)) as tree:
            tree.extractall(work / "glmmplanr", filter="data")
        subprocess.run(["R", "CMD", "build", "--user=glmmplanr", "--no-manual", "glmmplanr"],
                       cwd=work, check=True)
        archive, = work.glob("glmmplanr_*.tar.gz")
        out.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=out.parent) as stage:
            candidate = Path(stage) / "candidate"
            prepare(archive, candidate)
            (candidate / "COMMIT").write_text(sha + "\n", encoding="ascii")
            candidate.rename(out)
    print(f"Prepared {out}")


if __name__ == "__main__":
    main()
