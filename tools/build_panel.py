"""Render the research catalogue as a portable offline HTML panel."""
import argparse
import json
from html import escape
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def link(name, dest):
    return f'<a href="{escape(dest, quote=True)}">{escape(name)}</a>'


def render():
    rows = json.loads((ROOT / "research/candidates.json").read_text(encoding="utf-8"))
    parts = ['<!doctype html><html lang="en"><meta charset="utf-8">',
             '<meta name="viewport" content="width=device-width,initial-scale=1">',
             '<title>Flux-phase stability on the square lattice</title><style>',
             'body{max-width:880px;margin:2rem auto;padding:0 1rem;background:#fcfbf8;color:#182b36;font:16px/1.75 system-ui,sans-serif}',
             'article{padding:1.1rem 0;border-top:1px solid #bdc9cb}h1,h2{line-height:1.35}h2{margin:.3rem 0}p{margin:.4rem 0}',
             'a{color:#145977}small{color:#3d6266}strong{color:#234b53}</style>',
             '<h1>Flux-phase stability on the square lattice</h1><p>3 December 2026 · v12 · ',
             link("Paper", "PAPER.md"), ' · ', link("Open problems", "OPEN_PROBLEMS.md"), ' · ',
             link("References", "PAPER.md#references"), ' · ', link("Research log", "RESEARCH_LOG.md"),
             ' · ', link("Verification", "VERIFICATION.md"), '</p>']
    for row in rows:
        parts.extend(["<article><small>", escape(row["status"]), "</small><h2>",
                      escape(row["title"]), "</h2><p>", escape(row["question"]), "</p>"])
        for label, key in [("Background", "knownBoundary"), ("Result", "proposedContribution"),
                           ("Checks", "confidence"), ("Scope and open questions", "blocker")]:
            parts.append(f"<p><strong>{label}</strong> {escape(row[key])}</p>")
        references = [link(r["title"], r["url"]) for r in row["sources"]]
        parts.append("<p>" + " · ".join(references + [link(*v) for v in row["local"]]) + "</p></article>")
    parts.append("</html>\n")
    return "".join(parts)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    target = ROOT / "index.html"
    content = render()
    if args.check:
        if target.read_text(encoding="utf-8") != content:
            raise SystemExit("Panel differs from the candidate catalogue")
        print("Research panel matches the catalogue.")
    else:
        target.write_text(content, encoding="utf-8")
