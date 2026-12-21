"""Optional independent annotation, bookmark and reference check. Requires pypdf."""

from pathlib import Path
import re, sys, collections
from pypdf import PdfReader
from indexing import pages

here = Path(__file__).resolve().parent


def run():
    for name, code in [("physics", "PRB"), ("mathematics", "PRE")]:
        b = here.parent / name / "phase6"
        source = "\n".join(
            p.read_text()
            for p in list((b / "report/src").glob("*.tex"))
            + list((b / "derivations").glob("*.tex"))
        )
        bib = (b / "report/src/library.bib").read_text()
        keys = set(re.findall(r"@\w+\{([^,\s]+)", bib))
        used = {
            v
            for entry in re.findall(r"\\cite\{([^}]+)", source)
            for v in entry.split(",")
        }
        assert used <= keys, used - keys
        print(code, len(keys), "bibliography records,", len(used), "explicit keys")
        allowed = set(
            re.findall(
                r"\\(?:href|url)\{(https?://[^}]+)",
                (bib + "\n" + source).replace(r"\#", "#"),
            )
        )
        for kind, suffix in [("R", "RESEARCH_REPORT"), ("A", "TECHNICAL_APPENDIX")]:
            p = b / "report" / (code + "_" + suffix + ".pdf")
            book = PdfReader(p)
            d = book.named_destinations
            uris = []
            seen = []
            for i, page in enumerate(book.pages, 1):
                for a in page.get("/Annots", []):
                    x = a.get_object()
                    if x.get("/Subtype") != "/Link":
                        continue
                    obj = x["/A"]
                    coords = x["/Rect"]
                    assert (
                        0 <= coords[0] < coords[2] <= page.mediabox.width
                        and 0 <= coords[1] < coords[3] <= page.mediabox.height
                    )
                    if obj["/S"] == "/URI":
                        uri = obj["/URI"]
                        assert uri in allowed, uri
                        uris.append(uri)
                    else:
                        assert obj["/S"] == "/GoTo" and obj["/D"] in d, obj
                        assert (
                            0
                            <= book.get_destination_page_number(d[obj["/D"]])
                            < len(book.pages)
                        )
                        seen.append(obj["/D"])
            assert all("cite." + k in d for k in keys)
            for k, i, topic, label, s in pages(b):
                if k != kind:
                    continue
                assert any(
                    n.startswith("sec" + topic)
                    and book.get_destination_page_number(dest) == i - 1
                    for n, dest in d.items()
                )
            print(
                p.name,
                len(book.pages),
                "pages,",
                len(seen),
                "internal,",
                len(uris),
                "external links,",
                len(set(uris)),
                "distinct URLs",
            )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    run()
