"""Build the research note using Tectonic plus ReportLab for running matter."""
from pathlib import Path
from io import BytesIO
import subprocess
from pypdf import PdfReader, PdfWriter
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor

base = Path(__file__).resolve().parent
source = base/"autobidding.tex"
temp = base/"tmp"/"pdfs"
dest = base/"output"/"pdf"
temp.mkdir(exist_ok=True,parents=True)
dest.mkdir(exist_ok=True,parents=True)
import sys
args = ['tectonic']
if '--cached' in sys.argv: args.append('--only-cached')
subprocess.run(args+['--outdir',str(temp),'--keep-logs',str(source)],check=True)
doc = PdfReader(temp/'autobidding.pdf')
out = PdfWriter()
marks = ['RESULTS', 'EQUILIBRIUM CONDITIONS', 'WORST-CASE LOSS', 'EXISTENCE', 'MECHANISM DESIGN', 'UNDOMINATED PROFILES', 'MATCHING EXAMPLES', 'RESEARCH NOTES']
print(f"Typeset {len(doc.pages)} pages")
for i,page in enumerate(doc.pages):
    width,height = float(page.mediabox.width),float(page.mediabox.height)
    print(i+1,len(page.extract_text()),page.extract_text()[:60].replace('\n',' '))
    stream=BytesIO()
    cnv=canvas.Canvas(stream,pagesize=(width,height))
    cnv.setFillColor(HexColor('#046C68')); cnv.setFont("Helvetica-Bold",8.5)
    cnv.drawString(68,height-42,'AUCTION THEORY    /    AUTOBIDDING')
    cnv.setFillColor(HexColor('#425C69'));cnv.setFont('Helvetica',8.5)
    cnv.drawRightString(width-68,height-42,marks[i] if i<len(marks) else 'NOTES')
    cnv.setStrokeColor(HexColor('#B4CECC')); cnv.setLineWidth(.75)
    cnv.line(68,height-51,width-68,height-51)
    cnv.line(68,51,width-68,51)
    cnv.setFont('Helvetica',8)
    cnv.drawString(68,37,'RESEARCH DRAFT     /     NOT PEER REVIEWED')
    cnv.setFont('Helvetica-Bold',8.5)
    cnv.drawRightString(width-68,37,f'{i+1:02d}    /    {len(doc.pages):02d}')
    cnv.showPage();cnv.save();stream.seek(0)
    # Attach the page to the writer before merging (required by pypdf >= 7, fine on pypdf 3-6).
    out.add_page(page).merge_page(PdfReader(stream).pages[0])
out.add_metadata({'/Title':'The exact price of anarchy of proportional first-price autobidding', '/Author':'Research draft', '/Subject':'Pure equilibria, undominated profiles, and optimal mechanisms'})
with (dest/'Autobidding-PoA.pdf').open('wb') as f: out.write(f)

