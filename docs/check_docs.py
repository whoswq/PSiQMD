"""Check local Markdown links and ownership of published PSiQMD topics."""

from collections import defaultdict
from pathlib import Path
import re
import sys

from doxygen_markdown import link, local_target, markdown_lines, section_slug


def working_record(path):
    return any(
        p.parent.name == "doc_develop" and p.name in {"code-review", "performance"}
        for p in (path, *path.parents)
    )


def topics(folder, index):
    """Only an explicit subindex can take over navigation for a subtree."""
    for path in sorted(folder.iterdir()):
        if path == index or working_record(path):
            continue
        if path.is_dir() and not path.is_symlink():
            child = path / "README.md"
            if child.is_file():
                yield child, index
                yield from topics(path, child)
            else:
                yield from topics(path, index)
        elif path.suffix == ".md":
            yield path, index


def page_owners(root):
    docs = root / "docs"
    owners = {root / name: None for name in ("README.md", "AGENTS.md", "PSiQMD.md", "docs/README.md")}
    modules = sorted(p for p in (docs / "modules").glob("*") if p.is_dir() and not p.is_symlink())
    for folder in [docs / "shared", *modules]:
        index = folder / "README.md"
        owners[index] = docs / "README.md"
        if folder.is_dir():
            owners.update(topics(folder, index))
    return owners


def valid_line_reference(target, fragment):
    lines = re.fullmatch(r"L(\d+)(?:-L(\d+))?", fragment)
    if not lines or not target.is_file():
        return False
    first = int(lines[1])
    last = int(lines[2] or lines[1])
    return 1 <= first <= last <= len(target.read_bytes().splitlines())


def check(root):
    owners = page_owners(root)
    links = defaultdict(set)
    headings = defaultdict(set)
    references = []
    errors = []
    for page in owners:
        if not page.is_file():
            errors.append(f"{page.relative_to(root)}: missing page")
            continue
        for number, (line, prose) in enumerate(markdown_lines(page), 1):
            if not prose:
                continue
            location = f"{page.relative_to(root)}:{number}"
            slug = section_slug(line)
            if slug:
                if slug in headings[page]:
                    errors.append(f"{location}: duplicate section #{slug}")
                headings[page].add(slug)
            for match in link.finditer(line):
                resolved = local_target(page, match)
                if not resolved:
                    continue
                target, fragment = resolved
                outside = target != root and root not in target.parents
                if outside or working_record(target) or not target.exists():
                    errors.append(f"{location}: missing or unpublished target {match['url']}")
                    continue
                if match["image"] and not target.is_file():
                    errors.append(f"{location}: expected an image file at {match['url']}")
                elif not match["image"]:
                    links[page].add(target)
                if fragment:
                    references.append((location, target, fragment))

    for location, target, fragment in references:
        if target.suffix == ".md":
            if fragment not in headings[target]:
                errors.append(f"{location}: unknown section {target.relative_to(root)}#{fragment}")
        elif fragment.startswith("L") and not valid_line_reference(target, fragment):
            errors.append(f"{location}: invalid line reference {target.relative_to(root)}#{fragment}")

    for page, owner in owners.items():
        if owner and page not in links[owner]:
            errors.append(f"{owner.relative_to(root)}: missing link to {page.relative_to(root)}")
    return errors


if __name__ == "__main__":
    problems = check(Path(__file__).resolve().parents[1])
    if problems:
        print("\n".join(problems), file=sys.stderr)
        sys.exit(1)
    print("Documentation links and index coverage passed.")
