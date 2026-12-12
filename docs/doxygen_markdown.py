"""Resolve checkout links, section references, figures and math for Doxygen."""

from html import escape
from os.path import relpath
from pathlib import Path
import re
import sys
from urllib.parse import unquote, urlsplit


docs_dir = Path(__file__).resolve().parent
html_dir = docs_dir / "html"
# Match code spans first so link examples stay literal.
link = re.compile(r"(?P<ticks>`+).*?(?P=ticks)|(?P<image>!?)\[(?P<label>[^\[\]]*)\]\((?P<url>[^()\s]+)\)")
heading = re.compile(r"^#{2,6} ([A-Za-z0-9][A-Za-z0-9 -]*)$")
display_math = re.compile(r"^\s*\$\$\s*(.+?)\s*\$\$\s*$")
code_or_math = re.compile(r"`[^`]*`|(?<![\\$])\$(?!\s)([^$\n]+?)(?<!\s)\$(?!\$)")


def markdown_lines(page):
    """Yield each line and whether it is outside a fenced code block."""
    fence = None
    for line in page.read_text(encoding="utf-8").splitlines(keepends=True):
        marker = re.match(r"^\s*(`{3,}|~{3,})", line)
        if marker:
            if fence is None:
                fence = marker[1]
            elif marker[1].startswith(fence) and not line[marker.end():].strip():
                fence = None
        yield line, not marker and fence is None


def section_slug(line):
    title = heading.match(line)
    if title:
        return title[1].lower().replace(" ", "-")


def local_target(page, match):
    if match["ticks"]:
        return
    parts = urlsplit(match["url"])
    if parts.scheme or parts.netloc or not (parts.path or parts.fragment):
        return
    target = (page.parent / unquote(parts.path)).resolve() if parts.path else page
    return target, unquote(parts.fragment)


def section_id(path, slug):
    # Doxygen requires globally unique section IDs even for links within a page.
    name = relpath(path, docs_dir.parent)
    return re.sub(r"[^a-zA-Z0-9]+", "_", f"section_{name}_{slug}")


def checkout_link(page, match):
    resolved = local_target(page, match)
    if not resolved:
        return match[0]
    target, fragment = resolved
    label = match["label"]
    if match["image"]:
        return f'@image html {target.name} "{label}"'
    if target.suffix == ".md" and (docs_dir in target.parents or target.parent == docs_dir.parent):
        if fragment:
            return f'@ref {section_id(target, fragment)} "{label}"'
        return match[0]
    href = relpath(target, html_dir)
    if fragment:
        href += "#" + fragment
    return f'<a href="{escape(href, quote=True)}">{escape(label)}</a>'


def render(page):
    for line, prose in markdown_lines(page):
        if prose:
            equation = display_math.match(line)
            if equation:
                print(rf"\f[{equation[1]}\f]")
                continue
            slug = section_slug(line)
            if slug:
                line = f"{line.rstrip()} {{#{section_id(page, slug)}}}\n"
            # Leave inline code (including shell variables) untouched.
            line = code_or_math.sub(lambda m: rf"\f${m[1]}\f$" if m[1] else m[0], line)
            line = link.sub(lambda m: checkout_link(page, m), line)
        sys.stdout.write(line)


if __name__ == "__main__":
    render(Path(sys.argv[1]).resolve())
