"""Resolve checkout links and guide figures in Doxygen's local HTML output."""

from html import escape
from os.path import relpath
from pathlib import Path
import re
import sys
from urllib.parse import urlsplit


page = Path(sys.argv[1]).resolve()
docs_dir = Path(__file__).resolve().parent
html_dir = docs_dir / "html"
link = re.compile(r"(!?)\[([^\[\]]+)\]\(([^()\s]+)\)")


def checkout_link(match):
    image, label, url = match.groups()
    parts = urlsplit(url)
    if parts.scheme or parts.netloc or not parts.path:
        return match[0]
    target = (page.parent / parts.path).resolve()
    if image:
        return f'@image html {target.name} "{label}"'
    if target.suffix == ".md" and (docs_dir in target.parents or target.parent == docs_dir.parent):
        return match[0]
    href = relpath(target, html_dir)
    if parts.fragment:
        href += "#" + parts.fragment
    return f'<a href="{escape(href, quote=True)}">{escape(label)}</a>'


fence = None
for line in page.read_text(encoding="utf-8").splitlines(keepends=True):
    marker = re.match(r"^\s*(`{3,}|~{3,})", line)
    if marker:
        if fence is None:
            fence = marker[1]
        elif marker[1].startswith(fence):
            fence = None
    elif fence is None:
        line = link.sub(checkout_link, line)
    sys.stdout.write(line)
