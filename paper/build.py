"""Typeset scientific content with Typst and generate running matter with ReportLab."""
from pathlib import Path
from io import BytesIO
import sys
import typst
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
from pypdf import PdfReader,PdfWriter

base=Path(__file__).resolve().parent
for lang in sys.argv[1:] or ['zh']:
    data=typst.compile(str(base/(lang+'.typ')),root=str(base.parent))
    r=PdfReader(BytesIO(data))
    out=PdfWriter()
    out.add_metadata({'/Title':str(r.metadata.title),'/Subject':'First passage under distributed resetting'})
    for n,p in enumerate(r.pages,1):
        buf=BytesIO()
        w,h=map(float,(p.mediabox.width,p.mediabox.height))
        c=Canvas(buf,pagesize=(w,h),invariant=1)
        margin=23*72/25.4
        c.setFillColor(HexColor('#1d485e'))
        c.setFont('Helvetica-Bold',8)
        c.drawString(margin,h-37,'STOCHASTIC RESETTING     /     FIRST PASSAGE')
        c.setFont('Helvetica',8)
        c.drawRightString(w-margin,h-37,'RESEARCH DRAFT      /      '+lang.upper())
        c.setLineWidth(.55)
        c.setStrokeColor(HexColor('#afc8ca'))
        c.line(margin,h-45,w-margin,h-45)
        c.line(margin,43,w-margin,43)
        c.setFont('Helvetica',8)
        c.drawString(margin,30,'DISTRIBUTED RESETTING     /     2026.12')
        c.setFont('Helvetica-Bold',8.5)
        c.drawRightString(w-margin,30,f'{n:02d}   /   {len(r.pages):02d}')
        c.showPage()
        c.save()
        p.merge_page(PdfReader(buf).pages[0])
        out.add_page(p)
    out.write(str(base/('resetting-'+lang+'.pdf')))
    print(lang,len(r.pages))
