import pymupdf, os, glob
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
src = os.path.join(ROOT, "文献")
out = HERE
for p in sorted(glob.glob(os.path.join(src, "*.pdf"))):
    doc = pymupdf.open(p)
    name = os.path.splitext(os.path.basename(p))[0]
    print("===", name, "pages:", len(doc))
    txt = []
    for i, page in enumerate(doc):
        t = page.get_text("text")
        txt.append(f"\n\n<<<PAGE {i+1}>>>\n" + t)
    body = "".join(txt)
    open(os.path.join(out, name + ".txt"), "w", encoding="utf-8").write(body)
    print("   chars:", len(body))
    doc.close()
