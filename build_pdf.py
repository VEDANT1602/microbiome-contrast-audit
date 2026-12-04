"""Render the Markdown preprint and its local figure as a searchable, linked PDF."""

from pathlib import Path
from xml.etree import ElementTree as ET
from xml.sax.saxutils import escape, quoteattr

import markdown
import matplotlib
from PIL import Image as Raster
from reportlab.lib import colors
from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import ParagraphStyle
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import (BaseDocTemplate, Frame, Image, PageBreak,
                                PageTemplate, Paragraph, Spacer, Table, TableStyle)


ROOT = Path(__file__).resolve().parent
WIDTH, HEIGHT = letter
MARGIN = 54
TEXT_WIDTH = WIDTH - 2 * MARGIN
INK = "#192b34"
MUTED = "#435760"
GREEN = "#105d59"


def fonts():
    directory = Path(matplotlib.get_data_path()) / "fonts/ttf"
    for name, filename in [("Text", "DejaVuSerif.ttf"), ("TextB", "DejaVuSerif-Bold.ttf"),
                           ("UI", "DejaVuSans.ttf"), ("UIB", "DejaVuSans-Bold.ttf")]:
        pdfmetrics.registerFont(TTFont(name, str(directory / filename)))
    pdfmetrics.registerFontFamily("Text", normal="Text", bold="TextB")


def style(name, font, size, leading, color=INK, **kwargs):
    return ParagraphStyle(name, fontName=font, fontSize=size, leading=leading,
                          textColor=colors.HexColor(color), allowWidows=0, allowOrphans=0, **kwargs)


def inline(node):
    content = escape(node.text or "")
    for child in node:
        inner = inline(child)
        if child.tag == "a":
            inner = f'<a href={quoteattr(child.attrib["href"])} color="{GREEN}">{inner}</a>'
        elif child.tag == "strong":
            inner = f"<b>{inner}</b>"
        elif child.tag == "em":
            inner = f"<i>{inner}</i>"
        content += inner + escape(child.tail or "")
    return content


def main():
    fonts()
    body = style("Body", "Text", 10.0, 14.15, spaceAfter=6)
    section = style("Section", "UIB", 13.1, 17, spaceAfter=6, spaceBefore=6, keepWithNext=1)
    small = style("Small", "UI", 8.4, 11.9, MUTED, spaceAfter=5)
    caption = style("Caption", "UI", 8.5, 12.0, MUTED, spaceAfter=7)
    title_style = style("Title", "TextB", 22.5, 26.5, spaceAfter=11, keepWithNext=1)
    byline = style("Byline", "UI", 10.35, 14, GREEN, spaceAfter=10, keepWithNext=1)
    md = (ROOT / "manuscript.md").read_text(encoding="utf-8")
    parts = md.split("<!-- pagebreak -->")
    doc = BaseDocTemplate(str(ROOT / "manuscript.pdf"), pagesize=letter,
                          title=md.splitlines()[0][2:], author="Vedant Thaker")

    def decorate(canvas, document):
        canvas.saveState()
        canvas.setFillColor(colors.HexColor(GREEN))
        canvas.setFont("UIB", 8)
        canvas.drawString(MARGIN, HEIGHT-32, "STATISTICAL METHODS   /   MICROBIOME")
        canvas.setFillColor(colors.HexColor(MUTED))
        canvas.setFont("UI", 8)
        canvas.drawRightString(WIDTH-MARGIN, HEIGHT-32, "Preprint v2.0   ·   4 December 2026")
        canvas.setStrokeColor(colors.HexColor("#becfce"))
        canvas.line(MARGIN, HEIGHT-40, WIDTH-MARGIN, HEIGHT-40)
        canvas.line(MARGIN, 40, WIDTH-MARGIN, 40)
        canvas.drawString(MARGIN, 25, "Vedant Thaker   ·   Not peer reviewed")
        canvas.drawRightString(WIDTH-MARGIN, 25, str(document.page))
        canvas.restoreState()

    frame = Frame(MARGIN, 49, TEXT_WIDTH, HEIGHT-104,
                  leftPadding=0, rightPadding=0, topPadding=0, bottomPadding=0)
    doc.addPageTemplates(PageTemplate(id="paper", frames=[frame], onPage=decorate))
    flow, heading = [], ""
    for page_index, source in enumerate(parts):
        if page_index:
            flow.append(PageBreak())
        article = ET.fromstring("<article>" + markdown.markdown(source, extensions=["tables"]) + "</article>")
        nodes = list(article)
        for i, el in enumerate(nodes):
            if el.tag == "h1":
                flow.append(Paragraph(inline(el), title_style))
            elif el.tag == "h2":
                heading = inline(el)
                flow.append(Paragraph(heading, section))
            elif el.tag == "table":
                table_rows = []
                for j, row in enumerate(el.iter("tr")):
                    face = "UIB" if j == 0 else "UI"
                    color = "#ffffff" if j == 0 else INK
                    cell = style("Cell", face, 8.0, 10.8, color)
                    table_rows.append([Paragraph(inline(c),cell) for c in row])
                count = len(table_rows[0])
                first = .31 if count > 4 else .37
                widths = [first*TEXT_WIDTH] + [(1-first)*TEXT_WIDTH/(count-1)]*(count-1)
                tab = Table(table_rows, colWidths=widths, repeatRows=1, hAlign="LEFT")
                tab.setStyle(TableStyle([("BACKGROUND",(0,0),(-1,0),colors.HexColor("#29595a")),
                    ("ROWBACKGROUNDS",(0,1),(-1,-1),[colors.white,colors.HexColor("#eef3f2")]),
                    ("VALIGN",(0,0),(-1,-1),"MIDDLE"),("TOPPADDING",(0,0),(-1,-1),4),
                    ("BOTTOMPADDING",(0,0),(-1,-1),4)]))
                flow.extend([tab,Spacer(1,5)])
            elif el.tag == "p":
                img = el.find("img")
                if img is not None:
                    filename = (ROOT / img.attrib["src"]).resolve()
                    assert filename.is_relative_to(ROOT)
                    with Raster.open(filename) as raster:
                        height = TEXT_WIDTH * raster.height / raster.width
                    flow.append(Image(str(filename), TEXT_WIDTH, height))
                    continue
                val = inline(el)
                fmt = body
                if page_index == 0 and i == 1:
                    fmt = byline
                elif val.startswith(("Figure ", "Table ")):
                    fmt = caption
                elif heading in ("References", "Data and code"):
                    fmt = small
                flow.append(Paragraph(val,fmt))
            else:
                raise ValueError(el.tag)
    doc.build(flow)


if __name__ == "__main__":
    main()
