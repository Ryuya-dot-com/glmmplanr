"""Build the R source archive and the Pages site from the same Git commit."""

import argparse
import base64
import hashlib
import html
import io
import json
import re
import shutil
import subprocess
import tarfile
import tempfile
import zlib
from pathlib import Path
from urllib.parse import unquote


LOCAL = re.compile(
    r"file://|(?<!\w)[a-z]:[\\/]+|(?<!\w)~[\\/][a-z]|"
    r"/(?:Users|home|Volumes|private/(?:tmp|var)|var/folders|tmp|root|"
    r"Library/Frameworks|opt/(?:R|homebrew)|usr/local|Applications)/|"
    r"(?:GoogleDrive-|CloudStorage/)|<environment:\s*0x[0-9a-f]+>",
    re.IGNORECASE,
)


def check_png(name, data):
    # An encoded pixel stream can contain a path-like substring by chance.
    # Check the PNG framing and the actual metadata, including compressed text.
    if not data.startswith(b"\x89PNG\r\n\x1a\n") or data[12:16] != b"IHDR":
        raise ValueError(f"Invalid PNG in {name}")
    offset = 8
    pixels = False
    while offset + 12 <= len(data):
        end = offset + 8 + int.from_bytes(data[offset:offset + 4], "big")
        kind = data[offset + 4:offset + 8]
        body = data[offset + 8:end]
        crc = int.from_bytes(data[end:end + 4], "big")
        if end + 4 > len(data) or zlib.crc32(kind + body) != crc:
            raise ValueError(f"Invalid PNG chunk in {name}")
        offset = end + 4
        if kind == b"IEND" and not body and pixels and offset == len(data):
            return
        if kind == b"IDAT":
            pixels = True
            continue
        if kind in (b"zTXt", b"iCCP", b"iTXt"):
            key, content = body.split(b"\0", 1)
            if kind == b"iTXt":
                language, label, text = content[2:].split(b"\0", 2)
                if content[0]:
                    text = zlib.decompress(text)
                body = b"\0".join((key, language, label, text))
            else:
                body = key + b"\0" + zlib.decompress(content[1:])
        check_text(f"{name} (PNG metadata)", body)
    raise ValueError(f"Incomplete PNG in {name}")


def check_text(name, data):
    def image(match):
        payload = match[2]
        check_png(name, base64.b64decode("".join(payload.split()), validate=True))
        return match[1] + " " * len(payload) + '"'

    text = data.decode("utf-8", errors="replace")
    if str(name).endswith(".html"):
        text = re.sub(r'(<img\b[^>]*?\ssrc="data:image/png;base64,)([^"]*)"', image, text, flags=re.I)
    text = html.unescape(unquote(text)).replace("\\/", "/")
    match = LOCAL.search(text)
    if match:
        # Report the type and position without echoing text from a blocked file.
        value = match.group().lower()
        if value.startswith("<environment:"):
            kind = "R environment address"
        elif value.startswith("file:"):
            kind = "Local file URL"
        elif value.startswith("/"):
            kind = "Absolute path"
        else:
            kind = "Local path"
        line = text.count("\n", 0, match.start()) + 1
        col = match.start() - text.rfind("\n", 0, match.start())
        raise ValueError(f"{kind} in {name} at decoded line {line}, column {col}")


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


def check_comparison(article):
    # The meta-analysis figure is optional in a local build but required on Pages.
    match = re.search(r'<figure\b[^>]*id="fig-plot-meta-candidates"[^>]*>(.*?)</figure>', article, re.S)
    if not match or not re.search(r'<img\b[^>]*\s(?:alt|aria-label)="\s*[^"\s]', match[1]):
        raise ValueError("Missing comparison figure or alternative text in the planning tutorial")


def add_surface(source, site):
    """Publish the saved R plot separately from the package and its local gallery."""
    page = (source / "power.html").read_text(encoding="utf-8")
    code = (source / "example.R").read_text(encoding="utf-8")
    figure = json.loads((source / "power.json").read_text(encoding="utf-8"))
    surface, target, selected = figure["data"]
    if (len(surface["x"]) * len(surface["y"]) != 441 or set(target["z"]) != {0.8}
            or (selected["x"], selected["y"], selected["z"]) != ([48], [18], [341 / 400])):
        raise ValueError("Saved power surface and figure note disagree")
    data = json.dumps(figure, separators=(",", ":")).replace("<", r"\u003c")
    page = page.replace("{{EXAMPLE}}", html.escape(code)).replace("{{SURFACE}}", data)
    check_text("power.html", page.encode("utf-8"))
    (site / "power.html").write_text(page, encoding="utf-8")
    check_png("power.png", (source / "power.png").read_bytes())
    shutil.copyfile(source / "power.png", site / "power.png")
    # Serve the installed Plotly distribution and its license from the same site.
    lib = Path(subprocess.check_output([
        "Rscript", "--vanilla", "-e",
        'cat(system.file("htmlwidgets/lib/plotlyjs", package="plotly", mustWork=TRUE))'
    ], text=True))
    shutil.copyfile(lib / "plotly-latest.min.js", site / "plotly.min.js")
    shutil.copyfile(lib / "LICENSE", site / "plotly-LICENSE.txt")
    index = site / "index.html"
    href = 'href="https://ryuya-dot-com.github.io/glmmplanr/power.html"'
    gallery = index.read_text(encoding="utf-8")
    if href not in gallery:
        raise ValueError("Missing gallery link to the power surface")
    index.write_text(gallery.replace(href, 'href="power.html"'), encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pages", action="store_true", help="Also include the online 3D example")
    parser.add_argument("output", type=Path, nargs="?")
    args = parser.parse_args()
    sha = subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip()
    out = args.output or Path("artifacts") / sha[:12]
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
            if args.pages:
                check_comparison((candidate / "site/doc/planning-workflows.html").read_text(encoding="utf-8"))
                add_surface(work / "glmmplanr" / ".github" / "pages", candidate / "site")
            (candidate / "COMMIT").write_text(sha + "\n", encoding="ascii")
            candidate.rename(out)
    print(f"Prepared {out}")


if __name__ == "__main__":
    main()
