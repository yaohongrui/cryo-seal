import pymupdf, os, glob
src = r"D:\comsol\干气密封\文献"
out = r"D:\comsol\干气密封\_tmp_read"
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
