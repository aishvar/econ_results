"""Cut the addendum ("What every optimal auction must do") out of auction-proof.pdf.

The addendum is the final part of auction-proof.tex, not a separate source, so the
stand-alone PDF can never drift from the paper. Its pages keep the paper's numbering.
Usage (after building auction-proof.pdf):  python3 make_addendum.py
Requires pypdf.
"""
from pathlib import Path
import re
from pypdf import PdfReader, PdfWriter

here = Path(__file__).resolve().parent
reader = PdfReader(here / "auction-proof.pdf")


def top(page):
    return re.sub(r"\s+", " ", page.extract_text() or "")[:200]


starts = [i for i, p in enumerate(reader.pages) if "Addendum" in top(p) and "What every optimal auction must do" in top(p)]
assert len(starts) == 1, f"expected one addendum title page, found {starts}"
first = starts[0]
writer = PdfWriter()
for page in reader.pages[first:]:
    writer.add_page(page)
writer.add_metadata({"/Title": "What every optimal auction must do (addendum to An optimal prior-independent auction for two regular bidders)"})
out = here / "addendum.pdf"
with out.open("wb") as f:
    writer.write(f)
print(f"wrote {out.name}: pages {first + 1}-{len(reader.pages)} of auction-proof.pdf")
