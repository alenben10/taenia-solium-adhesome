#!/usr/bin/env python3
"""Build the paired A4 editions from manuscript/*.md without editing the sources.

Run .venv/bin/python scripts/export_manuscript_docx_pdf.py with mistune 3.4,
python-docx 1.2, Liberation fonts, Typst 0.15 and Pandoc 3.14. Pandoc is used
only for TeX -> Office Math and Typst math. Set ADHESOME_PDF_BIN for another
tool directory. The archive and PDF timestamps are fixed for repeatable builds.
"""

import json
import os
import re
import shutil
import subprocess
from copy import deepcopy
from dataclasses import dataclass, replace
from io import BytesIO
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import mistune
from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.opc.constants import RELATIONSHIP_TYPE as RT
from docx.shared import Inches, Mm, Pt, RGBColor

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "manuscript"
BIN = Path(
    os.getenv("ADHESOME_PDF_BIN", Path.home() / "anaconda3/envs/adhesome-pdf/bin")
)
NAVY, STEEL, TINT, INK = "1B365D", "334E68", "F4F7FA", "1A202C"
SERIF, SANS, MONO = "Liberation Serif", "Liberation Sans", "Liberation Mono"
RUNNING = "The predicted adhesome of Taenia solium"
INDEX = "Supplementary table index and legends"
MARGIN = Inches(0.85)
WIDTH = (Mm(210) - 2 * MARGIN) / Pt(1)


@dataclass(frozen=True)
class Style:
    size: float = 10.5
    font: str = SERIF
    color: str = INK
    bold: bool = False
    before: float = 0
    after: float = 6
    keep: bool = False
    pitch: float = 1.3


STYLES = {
    "metadata": Style(9, SANS, STEEL, True, after=12, keep=True),
    "title": Style(19, SANS, NAVY, True, after=13, keep=True, pitch=1.15),
    "si_title": Style(16, SANS, NAVY, True, after=13, keep=True, pitch=1.15),
    "subtitle": Style(13, SANS, STEEL, True, after=10, keep=True),
    "front": Style(9.5, SANS, STEEL),
    "section": Style(15, SANS, NAVY, True, 10, 6, True),
    "subsection": Style(11.5, SANS, STEEL, True, 7, 5, True),
    "label": Style(10, SANS, STEEL, True, 2, 3, True),
    "body": Style(),
    "lead": Style(keep=True),
    "summary": Style(),
    "abstract": Style(after=8),
    "item": Style(),
    "reference": Style(9.5, after=3.5, pitch=1.24),
    "note": Style(9, before=5, after=3),
    "table_legend": Style(before=5),
    "caption": Style(11, SANS, NAVY, True, 5, 4, True),
    "legend": Style(9, after=0, pitch=1.21),
    "code": Style(7, MONO, STEEL, pitch=1.15),
    "commands": Style(6.5, MONO, STEEL, pitch=1.4),
    "equation": Style(),
}
# Percentages follow the actual Markdown schemas, including all eight Table 3 fields.
COLUMNS = {
    4: (22, 25, 10, 43),
    5: (17, 26, 13, 18, 26),
    8: (15, 21, 8, 7, 9, 17, 13, 10),
    3: (12, 73, 15),
}


@dataclass(frozen=True)
class Span:
    text: str
    bold: bool = False
    italic: bool = False
    code: bool = False
    url: str = ""
    math: bool = False


@dataclass
class Paragraph:
    role: str
    spans: list[Span]
    new_page: bool = False

    @property
    def text(self):
        return "".join(s.text for s in self.spans)


@dataclass
class Table:
    align: list[str]
    rows: list[list[list[Span]]]

    @property
    def widths(self):
        return COLUMNS[len(self.align)]

    def style(self, header):
        size = {3: 9, 4: 8.5, 5: 8, 8: 8}[len(self.align)]
        return Style(size, SANS, NAVY if header else INK, header, after=0, pitch=1.22)


@dataclass
class Figure:
    caption: Paragraph
    legend: Paragraph
    image: Path | None


def inline(nodes, base=Span("")):
    for node in nodes:
        kind = node["type"]
        if kind in ("text", "codespan", "inline_math"):
            yield replace(
                base,
                text=node["raw"],
                code=kind == "codespan",
                math=kind == "inline_math",
            )
        elif kind in ("softbreak", "linebreak"):
            yield replace(base, text=" " if kind == "softbreak" else "\n")
        elif kind in ("strong", "emphasis", "link"):
            if kind == "link":
                style = replace(base, url=node["attrs"]["url"])
            else:
                style = replace(
                    base, **{"bold" if kind == "strong" else "italic": True}
                )
            yield from inline(node["children"], style)
        else:
            raise ValueError(f"Unhandled inline: {kind}")


def parse(path, main_title=None):
    blocks = list(parse_blocks(path, main_title))
    # Keep the sentence introducing a displayed equation with its formula.
    for previous, current in zip(blocks, blocks[1:]):
        if isinstance(current, Paragraph) and current.role == "equation":
            if isinstance(previous, Paragraph) and previous.role == "body":
                previous.role = "lead"
    return blocks


def parse_blocks(path, main_title):
    """Resolve structural roles once. Both renderers consume these same objects."""
    si = main_title is not None
    markdown = mistune.create_markdown(renderer="ast", plugins=["table", "math"])
    nodes = iter(
        n
        for n in markdown(path.read_text(encoding="utf-8"))
        if n["type"] != "blank_line"
    )
    section = ""
    for node in nodes:
        kind = node["type"]
        children = node.get("children", [])
        if kind == "table":
            head, body = children
            align = [c["attrs"]["align"] or "left" for c in head["children"]]
            rows = [
                [list(inline(c["children"])) for c in row["children"]]
                for row in [head, *body["children"]]
            ]
            yield Table(align, rows)
        elif kind == "list":
            attrs = node["attrs"]
            for i, item in enumerate(children, attrs.get("start", 1)):
                (child,) = item["children"]
                ref = section == "References"
                marker = f"[{i}]" if ref else f"{i}." if attrs["ordered"] else "•"
                yield Paragraph(
                    "reference" if ref else "item",
                    [Span(marker + "  ", bold=True), *inline(child["children"])],
                )
        elif kind == "block_code":
            yield Paragraph(
                "commands" if node.get("attrs", {}).get("info") == "bash" else "code",
                [Span(node["raw"].rstrip("\n"))],
            )
        elif kind == "block_math":
            yield Paragraph("equation", [Span(node["raw"], math=True)])
        elif kind in ("paragraph", "heading"):
            p = Paragraph("body", list(inline(children)))
            if kind == "heading":
                level = node["attrs"]["level"]
                if level == 1:
                    bar = (
                        "Supplementary Materials"
                        if si
                        else "Research Article    ·    Parasite Genomics & Molecular Biology"
                    )
                    yield Paragraph("metadata", [Span(bar)])
                    yield replace(p, role="si_title" if si else "title")
                    if si:
                        yield Paragraph("subtitle", main_title)
                    continue
                if level == 2:
                    section = p.text
                    p.role = "section"
                    p.new_page = section in (
                        "Author Summary",
                        "Main Tables",
                        "Figure Legends",
                        "Supplementary Figures",
                        "References",
                        INDEX,
                    )
                elif p.text.startswith("Figure "):
                    legend = next(nodes)
                    if legend["type"] != "paragraph":
                        raise ValueError(f"Missing legend for {p.text}")
                    image = OUT / p.spans[0].url
                    # The caption URL is a source path, not an external link.
                    p.spans = [replace(s, url="") for s in p.spans]
                    p.new_page = not p.text.startswith(("Figure 1.", "Figure S1."))
                    yield Figure(
                        replace(p, role="caption"),
                        Paragraph("legend", list(inline(legend["children"]))),
                        image,
                    )
                    continue
                else:
                    p.role = "subsection"
                    p.new_page = p.text.startswith(
                        ("Table 2.", "Table 3.", "Culture and egg-derived libraries")
                    )
            elif not section and (not si or p.spans[0].url):
                p.role = "front"
            elif section == "Abstract":
                p.role = (
                    "label" if len(p.spans) == 1 and p.spans[0].bold else "abstract"
                )
            elif section == "Author Summary":
                p.role = "summary"
            elif section == INDEX and p.text.startswith("Table S"):
                p.role = "table_legend"
            elif section == "Main Tables":
                p.role = "note"
            yield p
        else:
            raise ValueError(f"Unhandled block: {kind}")


def tool(name):
    return str(BIN / name) if (BIN / name).is_file() else name


def equations(blocks):
    """Batch-convert the same formulas into native, editable math in both formats."""
    formulas = [
        s.text for b in blocks if isinstance(b, Paragraph) for s in b.spans if s.math
    ]
    if not formulas:
        return {}, {}
    md = "\n\n".join(f"${f}$" for f in formulas).encode()

    def convert(fmt):
        return subprocess.run(
            [
                tool("pandoc"),
                "-f",
                "markdown",
                "-t",
                fmt,
                "--wrap=none",
                "--fail-if-warnings",
            ],
            input=md,
            stdout=subprocess.PIPE,
            check=True,
        ).stdout

    typ = convert("typst").decode().strip().split("\n\n")
    word = Document(BytesIO(convert("docx"))).element.xpath(".//m:oMath")
    return dict(zip(formulas, typ, strict=True)), dict(zip(formulas, word, strict=True))


def xml(parent, tag, **attrs):
    node = OxmlElement("w:" + tag)
    for key, value in attrs.items():
        node.set(qn("w:" + key), str(value))
    parent.append(node)
    return node


def font(run, style):
    run.font.name = style.font
    run.font.size = Pt(style.size)
    run.font.color.rgb = RGBColor.from_string(style.color)
    run.bold = style.bold


def border(p, side, color=NAVY, size=8):
    borders = xml(p._p.get_or_add_pPr(), "pBdr")
    xml(borders, side, val="single", sz=size, space=5, color=color)


class Word:
    def __init__(self, title, math):
        self.doc = doc = Document()
        self.math = math
        doc.core_properties.title = title
        doc.core_properties.author = ""
        doc.core_properties.comments = ""
        sec = doc.sections[0]
        sec.page_width, sec.page_height = Mm(210), Mm(297)
        sec.left_margin = sec.right_margin = sec.top_margin = sec.bottom_margin = MARGIN
        sec.header_distance = sec.footer_distance = Inches(0.42)
        sec.different_first_page_header_footer = True
        normal = doc.styles["Normal"]
        normal.font.name = SERIF
        normal.font.size = Pt(10.5)
        normal.paragraph_format.widow_control = True
        header = sec.header.paragraphs[0]
        small = Style(8.5, SANS, STEEL)
        font(header.add_run(RUNNING), small)
        border(header, "bottom", "C1CFDC", 5)
        for footer in (sec.first_page_footer, sec.footer):
            p = footer.paragraphs[0]
            p.alignment = WD_ALIGN_PARAGRAPH.RIGHT
            font(p.add_run("Page "), small)
            for field in ("PAGE", "NUMPAGES"):
                if field == "NUMPAGES":
                    font(p.add_run(" of "), small)
                xml(p._p, "fldSimple", instr=field)

    def runs(self, p, spans, style):
        for span in spans:
            if span.math:
                p._p.append(deepcopy(self.math[span.text]))
                continue
            # Keep Unicode exponents in one font, including the superscript
            # minus that is absent from some Liberation font releases.
            fragments = re.split("([⁰¹²³⁴⁵⁶⁷⁸⁹⁻]+)", span.text)
            for i, text in enumerate(fragments):
                if text:
                    self.run(
                        p,
                        replace(span, text=text),
                        replace(style, font="DejaVu Sans") if i % 2 else style,
                    )

    @staticmethod
    def run(p, span, style):
        r = p.add_run(span.text)
        font(r, style)
        if span.code:
            r.font.name = MONO
            r.font.size = Pt(max(7.5, style.size - 1.5))
        r.bold = style.bold or span.bold
        r.italic = span.italic
        if span.url:
            link = xml(p._p, "hyperlink")
            if span.url.startswith("#"):
                link.set(qn("w:anchor"), "table_index")
            else:
                link.set(
                    qn("r:id"),
                    p.part.relate_to(span.url, RT.HYPERLINK, is_external=True),
                )
            link.append(r._r)
            if not style.bold:
                r.font.color.rgb = RGBColor.from_string("215A80")

    def paragraph(self, b):
        role = b.role
        st = STYLES[role]
        heading = {
            "section": "Heading 1",
            "subsection": "Heading 2",
            "caption": "Heading 2",
        }
        p = self.doc.add_paragraph(style=heading.get(role))
        fmt = p.paragraph_format
        fmt.keep_with_next = st.keep
        fmt.keep_together = st.keep or role in (
            "reference",
            "equation",
            "legend",
            "table_legend",
        )
        fmt.page_break_before = b.new_page
        fmt.space_before = Pt(st.before)
        fmt.space_after = Pt(st.after)
        pitch = 1.23 if role == "body" else st.pitch
        fmt.line_spacing = Pt(st.size * pitch) if role != "equation" else 1.05
        if role == "metadata":
            border(p, "bottom")
        elif role in ("summary", "abstract", "label"):
            fmt.left_indent = Pt(14)
            border(p, "left", "91AEC8", 16)
        elif role in ("item", "reference"):
            fmt.left_indent = Pt(22)
            fmt.first_line_indent = Pt(-22)
        elif role in ("code", "commands"):
            fmt.left_indent = Pt(5)
            xml(p._p.get_or_add_pPr(), "shd", fill=TINT)
        elif role == "equation":
            p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        if b.text == INDEX:
            xml(p._p, "bookmarkStart", id=1, name="table_index")
        self.runs(p, b.spans, st)
        if b.text == INDEX:
            xml(p._p, "bookmarkEnd", id=1)

    def table(self, b):
        t = self.doc.add_table(rows=0, cols=len(b.widths))
        t.autofit = False
        for col, width in zip(t.columns, b.widths, strict=True):
            col.width = Pt(WIDTH * width / 100)
        props = t._tbl.tblPr
        rules = xml(props, "tblBorders")
        for side in ("top", "bottom"):
            xml(rules, side, val="single", sz=10, color=NAVY)
        pad = xml(props, "tblCellMar")
        for side in ("top", "bottom", "left", "right"):
            xml(pad, side, w=80, type="dxa")
        for i, values in enumerate(b.rows):
            row = t.add_row()
            tr = row._tr.get_or_add_trPr()
            xml(tr, "cantSplit")
            if not i:
                xml(tr, "tblHeader")
            st = b.style(i == 0)
            for cell, spans, align in zip(row.cells, values, b.align, strict=True):
                tc = cell._tc.get_or_add_tcPr()
                if not i:
                    xml(xml(tc, "tcBorders"), "bottom", val="single", sz=5, color=NAVY)
                elif i % 2:
                    xml(tc, "shd", fill=TINT)
                p = cell.paragraphs[0]
                p.alignment = getattr(WD_ALIGN_PARAGRAPH, align.upper())
                fmt = p.paragraph_format
                fmt.space_before = fmt.space_after = Pt(0)
                fmt.line_spacing = Pt(st.size * st.pitch)
                fmt.keep_with_next = i == 0
                self.runs(p, spans, st)

    def figure(self, b):
        if b.image:
            p = self.doc.add_paragraph()
            p.alignment = WD_ALIGN_PARAGRAPH.CENTER
            fmt = p.paragraph_format
            fmt.line_spacing = 1.0
            fmt.space_after = Pt(0)
            fmt.page_break_before = b.caption.new_page
            fmt.keep_with_next = True
            shape = p.add_run().add_picture(str(b.image), width=Pt(WIDTH - 1))
            # Reserve a line for wrapping and 40 pt for the first section title.
            reserve = 0 if b.caption.new_page else 40
            height = Pt(660 - len(b.legend.text) / 10 - reserve)
            if shape.height > height:
                shape.width = round(shape.width * height / shape.height)
                shape.height = height
            for side in ("distT", "distB", "distL", "distR"):
                shape._inline.set(side, "0")
            shape._inline.docPr.set("descr", b.caption.text)
        self.paragraph(replace(b.caption, new_page=b.image is None))
        self.paragraph(b.legend)

    def save(self, blocks, path):
        for b in blocks:
            if isinstance(b, Table):
                self.table(b)
            elif isinstance(b, Figure):
                self.figure(b)
            else:
                self.paragraph(b)
        buf = BytesIO()
        self.doc.save(buf)
        with ZipFile(buf) as source, ZipFile(path, "w") as dest:
            for item in source.infolist():
                data = source.read(item)
                item.date_time = (2000, 1, 1, 0, 0, 0)
                dest.writestr(item, data)


def quote(value):
    return json.dumps(value, ensure_ascii=False)


def typography(st):
    return (
        f'#set text(font: ("{st.font}", "DejaVu Sans"), size: {st.size}pt, '
        f'fill: rgb("{st.color}"), weight: {"700" if st.bold else "400"})\n'
        f"#set par(leading: {st.pitch - 0.66:.2f}em)\n"
    )


class Typeset:
    def __init__(self, title, math):
        self.math = math
        self.preamble = f"""
#set document(title: {quote(title)})
#set page(paper: "a4", margin: 0.85in,
  header: context if counter(page).get().first() > 1 [
    #text(font: "{SANS}", size: 8.5pt, fill: rgb("{STEEL}"))[{RUNNING}]
    #v(3pt)
    #line(length: 100%, stroke: 0.5pt + rgb("C1CFDC"))
  ],
  footer: context align(right, text(font: "{SANS}", size: 8.5pt,
    fill: rgb("{STEEL}"), [Page #counter(page).display("1 of 1", both: true)])))
#set text(hyphenate: false, ligatures: false)
#set par(spacing: 6pt, linebreaks: "optimized")
#set text(costs: (widow: 100%, orphan: 100%))
#show heading: it => it.body
#show math.equation: set text(font: "New Computer Modern Math")
"""

    def inline(self, spans, st):
        parts = []
        for s in spans:
            if s.math:
                parts.append(self.math[s.text])
                continue
            args = []
            if s.code:
                args.extend([f'font: "{MONO}"', f"size: {max(7.5, st.size - 1.5)}pt"])
            if s.bold:
                args.append("weight: 700")
            if s.italic:
                args.append('style: "italic"')
            if s.url and not st.bold:
                args.append('fill: rgb("215A80")')
            content = "#text(" + ", ".join([*args, quote(s.text)]) + ")"
            if s.url:
                target = "<table-index>" if s.url.startswith("#") else quote(s.url)
                content = f"#link({target})[{content}]"
            parts.append(content)
        return "".join(parts)

    def paragraph(self, b):
        role = b.role
        st = STYLES[role]
        body = self.inline(b.spans, st)
        below = 20 if role == "code" else st.after + 4
        props = [f"above: {st.before + 3}pt", f"below: {below}pt"]
        if st.keep:
            props.extend(["sticky: true", "breakable: false"])
        if role in ("reference", "legend", "equation", "table_legend"):
            props.append("breakable: false")
        if role == "metadata":
            props.extend(
                [f'stroke: (bottom: 1pt + rgb("{NAVY}"))', "inset: (bottom: 6pt)"]
            )
        if role in ("summary", "abstract", "label"):
            props.extend(['stroke: (left: 2pt + rgb("91AEC8"))', "inset: (left: 12pt)"])
        if role in ("code", "commands"):
            props.extend([f'fill: rgb("{TINT}")', "inset: 5pt"])
        if role in ("reference", "item"):
            marker = self.inline(b.spans[:1], st)
            text = self.inline(b.spans[1:], st)
            body = f"#grid(columns: (22pt,1fr), [{marker}], [{text}])"
        if role == "equation":
            body = "#align(center)[$ " + body[1:-1] + " $]"
        if role in ("section", "subsection", "caption"):
            level = 1 if role == "section" else 2
            body = f"#heading(level: {level})[{typography(st)}{body}]"
            if b.text == INDEX:
                body += " <table-index>"
        return f"#block(width: 100%, {', '.join(props)})[\n{typography(st)}{body}\n]\n"

    def table(self, b):
        widths = ", ".join(f"{w}%" for w in b.widths)
        data = []
        for i, row in enumerate(b.rows):
            st = b.style(i == 0)
            cells = ", ".join(f"[{self.inline(spans, st)}]" for spans in row)
            if not i:
                cells = f"table.header({cells})"
            data.append(cells)
        lines = ",\n".join(data)
        return f"""
#block(width: 100%)[
{typography(b.style(False))}
#show table.cell.where(y: 0): set text(weight: 700, fill: rgb("{NAVY}"))
#table(columns: ({widths}), align: ({", ".join(b.align)}),
 inset: (x: 4pt, y: 6pt), fill: (_, y) => if calc.odd(y) {{ rgb("{TINT}") }},
 stroke: none,
 table.hline(stroke: 1.25pt + rgb("{NAVY}")),
 table.hline(y: 1, stroke: .6pt + rgb("{NAVY}")),
 {lines},
 table.hline(stroke: 1.25pt + rgb("{NAVY}")))
]
"""

    def figure(self, b):
        legend = self.paragraph(b.caption) + self.paragraph(b.legend)
        if not b.image:
            return legend
        path = quote(
            "/" + b.image.with_suffix(".pdf").resolve().relative_to(ROOT).as_posix()
        )
        # Measure the actual caption in the available width, leaving room for
        # the section heading above the first plate in each document.
        reserve = 55 if not b.caption.new_page else 22
        return f"""
#block(breakable: false, width: 100%)[
#let caption = [{legend}]
#layout(size => {{
  let h = 297mm - 1.7in - {reserve}pt - measure(caption, width: size.width).height
  let plate = image({path}, alt: {quote(b.caption.text)}, width: 100%)
  let natural = measure(plate, width: size.width).height
  align(center, if natural <= h {{ plate }} else {{ image({path}, alt: {quote(b.caption.text)}, height: h) }})
  caption
}})
]
"""

    def save(self, blocks, path, attachments=()):
        source = [self.preamble]
        for file in attachments:
            filename = quote(file.name)
            src = quote("/" + file.relative_to(ROOT).as_posix())
            source.append(f"#pdf.attach({filename}, read({src}, encoding: none))\n")
        for b in blocks:
            if isinstance(b, Table):
                source.append(self.table(b))
                continue
            if (b.caption if isinstance(b, Figure) else b).new_page:
                source.append("#pagebreak(weak: true)\n")
            source.append(
                self.figure(b) if isinstance(b, Figure) else self.paragraph(b)
            )
        subprocess.run(
            [
                tool("typst"),
                "compile",
                "--creation-timestamp",
                "946684800",
                "--root",
                str(ROOT),
                "-",
                str(path),
            ],
            input="".join(source),
            text=True,
            check=True,
            cwd=ROOT,
        )


def main():
    main_blocks = parse(OUT / "manuscript.md")
    supplement = parse(OUT / "supplementary_materials.md", main_blocks[1].spans)
    tables = OUT / "supplementary_tables"
    files = [tables / "Supplementary_Tables_S1_to_S10.xlsx"]
    files.extend(tables / f"Table_S{n}.csv" for n in range(1, 11))
    with TemporaryDirectory() as tmp:
        for name, blocks in (
            ("Manuscript", main_blocks),
            ("Supplementary_Materials", supplement),
        ):
            base = Path(tmp) / f"Taenia_solium_Adhesome_{name}"
            typ, word = equations(blocks)
            title = blocks[1].text
            Word(title, word).save(blocks, base.with_suffix(".docx"))
            Typeset(title, typ).save(
                blocks, base.with_suffix(".pdf"), files if blocks is supplement else ()
            )
        for file in sorted(Path(tmp).iterdir()):
            shutil.copyfile(file, OUT / file.name)


if __name__ == "__main__":
    main()
