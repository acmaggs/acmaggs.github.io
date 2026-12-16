"""Link css/modern.css into every HTML page under teach/ (idempotent).
Re-run after re-exporting notebooks:  python tools/add_style.py"""
import os, re, pathlib

root = pathlib.Path(__file__).resolve().parent.parent
css = root / "css" / "modern.css"
for p in root.rglob("*.html"):
    if p.is_symlink() or p.stat().st_size == 0:
        continue
    text = p.read_text(encoding="utf-8", errors="surrogateescape")
    if "modern.css" in text:
        continue
    href = os.path.relpath(css, p.parent)
    tag = f'<link rel="stylesheet" href="{href}"/>\n'
    m = re.search(r"</head>", text, re.I)
    if not m:
        print("no </head>:", p); continue
    text = text[:m.start()] + tag + text[m.start():]
    p.write_text(text, encoding="utf-8", errors="surrogateescape")
    print("styled", p.relative_to(root))
