"""Экспорт проекта заявки в редактируемый DOCX.

Документ оформлен по формату международной заявки: сквозная нумерация абзацев
в квадратных скобках, встроенные 2D-структуры, таблицы примеров и результатов,
формула изобретения с новой страницы. Приложение с протоколом валидации и
сравнением вариантов формулы Маркуша добавляется по флагу.
"""

from __future__ import annotations

import io
from dataclasses import dataclass
from pathlib import Path
from typing import List, Optional

from docx import Document
from docx.enum.section import WD_SECTION
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_BREAK
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Mm, Pt, RGBColor

from patentforge.core.validator import ValidationReport
from patentforge.draft.document import PatentDraft
from patentforge.export.render import structure_png


@dataclass
class DocxOptions:
    """Параметры оформления. Значения по умолчанию — те, что реально применяются."""

    font_name: str = "Times New Roman"
    font_size_pt: float = 12.0
    line_spacing: float = 1.5
    margins_mm: tuple[float, float, float, float] = (20.0, 20.0, 25.0, 20.0)  # верх, низ, лево, право
    number_paragraphs: bool = True
    include_structures: bool = True
    structure_width_mm: float = 120.0
    include_appendix: bool = False
    # Машинная запись структуры (SMILES) под рисунком — служебная, в тело заявки
    # не входит: SMILES всех соединений перечислены в таблице 1, а CXSMILES
    # формулы (I) — в JSON-отчёте.
    include_smiles_captions: bool = False


def _set_cell_shading(cell, hex_color: str) -> None:
    tc_pr = cell._tc.get_or_add_tcPr()
    shd = OxmlElement("w:shd")
    shd.set(qn("w:val"), "clear")
    shd.set(qn("w:fill"), hex_color)
    tc_pr.append(shd)


def _add_page_numbers(section, font_name: str) -> None:
    footer = section.footer
    p = footer.paragraphs[0] if footer.paragraphs else footer.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    run = p.add_run()
    run.font.name = font_name
    run.font.size = Pt(10)
    fld = OxmlElement("w:fldSimple")
    fld.set(qn("w:instr"), "PAGE")
    run._r.append(fld)


def _style_paragraph(p, opts: DocxOptions, size: Optional[float] = None, bold: bool = False) -> None:
    p.paragraph_format.line_spacing = opts.line_spacing
    p.paragraph_format.space_after = Pt(6)
    for run in p.runs:
        run.font.name = opts.font_name
        run.font.size = Pt(size or opts.font_size_pt)
        run.font.bold = bold
        run._element.rPr.rFonts.set(qn("w:eastAsia"), opts.font_name)


def _new_document(opts: DocxOptions) -> "Document":
    """Чистый документ с единой настройкой страницы и колонтитула."""
    doc = Document()
    normal = doc.styles["Normal"]
    normal.font.name = opts.font_name
    normal.font.size = Pt(opts.font_size_pt)
    normal.element.rPr.rFonts.set(qn("w:eastAsia"), opts.font_name)

    section = doc.sections[0]
    section.page_width = Mm(210)
    section.page_height = Mm(297)
    top, bottom, left, right = opts.margins_mm
    section.top_margin = Mm(top)
    section.bottom_margin = Mm(bottom)
    section.left_margin = Mm(left)
    section.right_margin = Mm(right)
    _add_page_numbers(section, opts.font_name)
    return doc


def export_appendix_docx(
    path: str | Path,
    draft: PatentDraft,
    report: Optional[ValidationReport] = None,
    claim_problems: Optional[List[str]] = None,
    ingest_log: Optional[List[str]] = None,
    options: Optional[DocxOptions] = None,
) -> Path:
    """Протокол сборки и проверки отдельным файлом.

    В тело заявки он не входит: внутри одного файла его легко забыть удалить
    перед подачей.
    """
    opts = options or DocxOptions()
    doc = _new_document(opts)
    _append_appendix(doc, opts, draft, report, claim_problems, ingest_log, page_break=False)
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    doc.save(str(out))
    return out


def export_docx(
    draft: PatentDraft,
    path: str | Path,
    options: Optional[DocxOptions] = None,
    report: Optional[ValidationReport] = None,
    claim_problems: Optional[List[str]] = None,
    ingest_log: Optional[List[str]] = None,
) -> Path:
    """Пишет DOCX и возвращает путь к файлу."""
    opts = options or DocxOptions()
    doc = _new_document(opts)

    # Титул
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.add_run(draft.title.upper())
    _style_paragraph(p, opts, size=opts.font_size_pt + 2, bold=True)

    meta_rows = (
        [("Applicant", draft.applicant), ("Inventors", "; ".join(draft.inventors))]
        if draft.language == "en"
        else [("Заявитель", draft.applicant), ("Авторы", "; ".join(draft.inventors))]
    )
    table = doc.add_table(rows=len(meta_rows), cols=2)
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    table.style = "Table Grid"
    for i, (k, v) in enumerate(meta_rows):
        table.cell(i, 0).text = k
        table.cell(i, 1).text = v
    for row in table.rows:
        for cell in row.cells:
            for par in cell.paragraphs:
                _style_paragraph(par, opts, size=opts.font_size_pt - 2)

    counter = 0
    for sec in draft.sections:
        h = doc.add_paragraph()
        h.add_run(sec.title)
        _style_paragraph(h, opts, size=opts.font_size_pt + 1, bold=True)

        for block in sec.blocks:
            if block.kind == "subheading":
                sp = doc.add_paragraph()
                sp.add_run(block.text)
                _style_paragraph(sp, opts, bold=True)
            elif block.kind == "paragraph":
                if opts.number_paragraphs and block.numbered:
                    counter += 1
                    p = doc.add_paragraph(f"[{counter:04d}] {block.text}")
                else:
                    p = doc.add_paragraph(block.text)
                p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
                _style_paragraph(p, opts)
            elif block.kind == "note":
                p = doc.add_paragraph(block.text)
                _style_paragraph(p, opts, size=opts.font_size_pt - 1)
                for run in p.runs:
                    run.font.color.rgb = RGBColor(0x99, 0x33, 0x00)
                    run.font.italic = True
            elif block.kind == "list":
                for item in block.items:
                    p = doc.add_paragraph(item, style="List Bullet")
                    _style_paragraph(p, opts)
            elif block.kind == "structure":
                if opts.include_structures:
                    png = structure_png(block.smiles)
                    if png:
                        doc.add_picture(io.BytesIO(png), width=Mm(opts.structure_width_mm))
                        doc.paragraphs[-1].alignment = WD_ALIGN_PARAGRAPH.CENTER
                cap = doc.add_paragraph(block.caption)
                cap.alignment = WD_ALIGN_PARAGRAPH.CENTER
                _style_paragraph(cap, opts, size=opts.font_size_pt - 1, bold=True)
                if opts.include_smiles_captions:
                    sm = doc.add_paragraph(f"SMILES: {block.smiles}")
                    sm.alignment = WD_ALIGN_PARAGRAPH.CENTER
                    _style_paragraph(sm, opts, size=opts.font_size_pt - 3)
            elif block.kind == "table" and block.table:
                t = block.table
                cap = doc.add_paragraph()
                cap.add_run(t.caption)
                _style_paragraph(cap, opts, bold=True)
                tbl = doc.add_table(rows=1, cols=len(t.headers))
                tbl.style = "Table Grid"
                for j, head in enumerate(t.headers):
                    cell = tbl.cell(0, j)
                    cell.text = head
                    _set_cell_shading(cell, "D9E2F3")
                for row in t.rows:
                    cells = tbl.add_row().cells
                    for j, value in enumerate(row[: len(t.headers)]):
                        # Колонка структур: соединение в патенте задаётся
                        # изображением, а не строкой SMILES.
                        if j == t.structure_column and opts.include_structures and value:
                            png = structure_png(value, 520, 220)
                            if png:
                                cells[j].text = ""
                                run = cells[j].paragraphs[0].add_run()
                                run.add_picture(io.BytesIO(png), width=Mm(55))
                                continue
                        cells[j].text = value
                for row in tbl.rows:
                    for cell in row.cells:
                        for par in cell.paragraphs:
                            _style_paragraph(par, opts, size=opts.font_size_pt - 3)
                if t.note:
                    n = doc.add_paragraph(t.note)
                    _style_paragraph(n, opts, size=opts.font_size_pt - 2)

    # Формула изобретения с новой страницы
    doc.add_paragraph().add_run().add_break(WD_BREAK.PAGE)
    h = doc.add_paragraph()
    h.add_run("CLAIMS" if draft.language == "en" else "ФОРМУЛА ИЗОБРЕТЕНИЯ")
    _style_paragraph(h, opts, size=opts.font_size_pt + 1, bold=True)
    intro = "WHAT IS CLAIMED IS:" if draft.language == "en" else "Формула изобретения:"
    p = doc.add_paragraph(intro)
    _style_paragraph(p, opts, bold=True)
    # Структура формулы (I) входит в сам пункт 1: формула изобретения должна
    # быть самодостаточной, ссылка на раздел описания недопустима
    # (Правило 6.2(a) PCT). В эталонном WO 2023/083285 рисунок стоит в пункте 1.
    formula_smiles = next(
        (
            block.smiles
            for section in draft.sections
            for block in section.blocks
            if block.kind == "structure" and "Formula (I)" in (block.caption or "")
        ),
        "",
    )
    wherein = "wherein:" if draft.language == "en" else "где:"
    for claim in draft.claims:
        text = f"{claim.number}. {claim.text}"
        picture_here = (
            opts.include_structures
            and formula_smiles
            and claim.number == 1
            and wherein in text
        )
        if picture_here:
            head, tail = text.split(wherein, 1)
            p = doc.add_paragraph(head.rstrip())
            p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
            p.paragraph_format.left_indent = Mm(6)
            _style_paragraph(p, opts)
            png = structure_png(formula_smiles)
            if png:
                doc.add_picture(io.BytesIO(png), width=Mm(opts.structure_width_mm))
                doc.paragraphs[-1].alignment = WD_ALIGN_PARAGRAPH.CENTER
            text = f"{wherein}{tail}"
        p = doc.add_paragraph(text)
        p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
        p.paragraph_format.left_indent = Mm(6)
        _style_paragraph(p, opts)
        if opts.include_structures and claim.structures:
            for caption, smiles in claim.structures:
                png = structure_png(smiles)
                if not png:
                    continue
                doc.add_picture(io.BytesIO(png), width=Mm(opts.structure_width_mm * 0.7))
                doc.paragraphs[-1].alignment = WD_ALIGN_PARAGRAPH.CENTER
                cap = doc.add_paragraph(caption)
                cap.alignment = WD_ALIGN_PARAGRAPH.CENTER
                _style_paragraph(cap, opts, size=opts.font_size_pt - 1)

    # Реферат подаётся отдельным листом после формулы изобретения: Правило 8
    # и Инструкция к РСТ помещают его в конец заявки, а не на первую страницу.
    if draft.abstract:
        doc.add_paragraph().add_run().add_break(WD_BREAK.PAGE)
        h = doc.add_paragraph()
        h.add_run("ABSTRACT" if draft.language == "en" else "РЕФЕРАТ")
        _style_paragraph(h, opts, size=opts.font_size_pt + 1, bold=True)
        p = doc.add_paragraph(draft.abstract)
        p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
        _style_paragraph(p, opts)
        words = len(draft.abstract.split())
        if words > 150:
            note = doc.add_paragraph(
                f"[Реферат: {words} слов. Правило 8 РСТ рекомендует не более 150.]"
            )
            _style_paragraph(note, opts, size=opts.font_size_pt - 1)

    if opts.include_appendix:
        _append_appendix(doc, opts, draft, report, claim_problems, ingest_log)

    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    doc.save(str(out))
    return out


def _append_appendix(
    doc,
    opts: DocxOptions,
    draft: PatentDraft,
    report: Optional[ValidationReport],
    claim_problems: Optional[List[str]],
    ingest_log: Optional[List[str]],
    page_break: bool = True,
) -> None:
    if page_break:
        doc.add_paragraph().add_run().add_break(WD_BREAK.PAGE)
    h = doc.add_paragraph()
    h.add_run("ПРИЛОЖЕНИЕ (не часть заявки): протокол сборки и проверки")
    _style_paragraph(h, opts, size=opts.font_size_pt + 1, bold=True)

    p = doc.add_paragraph(
        "Протокол формируется автоматически и предназначен для патентного поверенного. "
        "В состав заявки не входит и подаётся отдельным файлом."
    )
    _style_paragraph(p, opts, size=opts.font_size_pt - 1)

    def _table(caption: str, headers: List[str], rows: List[List[str]]) -> None:
        if not rows:
            return
        cap = doc.add_paragraph()
        cap.add_run(caption)
        _style_paragraph(cap, opts, bold=True)
        tbl = doc.add_table(rows=1, cols=len(headers))
        tbl.style = "Table Grid"
        for j, head in enumerate(headers):
            cell = tbl.cell(0, j)
            cell.text = head
            _set_cell_shading(cell, "EDEDED")
        for row in rows:
            cells = tbl.add_row().cells
            for j, value in enumerate(row[: len(headers)]):
                cells[j].text = str(value)
        for row in tbl.rows:
            for cell in row.cells:
                for par in cell.paragraphs:
                    _style_paragraph(par, opts, size=opts.font_size_pt - 3)

    _table(
        "П1. Сравнение вариантов формулы Маркуша",
        ["Вариант", "Покрытие", "Размер пространства", "К числу примеров", "Пустые альтернативы", "Хим. валидность"],
        draft.markush_report_rows,
    )
    _table(
        "П2. Карта перенумерации соединений",
        ["Номер в заявке", "Исходный номер", "Метка в файле", "Источники"],
        draft.renumbering_rows,
    )

    if getattr(draft, "smiles_rows", None):
        _table(
            "П3. Машинные записи структур (SMILES) для сверки",
            ["№", "SMILES", "Брутто-формула", "М.м."],
            draft.smiles_rows,
        )
        note = doc.add_paragraph(
            "В тело заявки SMILES не входит: соединение в патенте задаётся изображением "
            "структуры (так построена таблица 1 эталонного WO 2023/083285). Эта таблица "
            "нужна для машинной сверки структур и для подачи в базы данных."
        )
        _style_paragraph(note, opts, size=opts.font_size_pt - 2)

    if getattr(draft, "similarity_rows", None):
        _table(
            "П4. Сходство исходных файлов с текстом заявки (TF-IDF, косинус)",
            ["Исходный файл", "С заявкой", "Ближайший раздел", "С разделом", "Общие термины"],
            draft.similarity_rows,
        )
        note = doc.add_paragraph(
            "Мера показывает, какая доля лексики файла (с весами TF-IDF) дошла до текста "
            "заявки. Низкое значение у файла с данными — повод проверить, не потеряны ли "
            "они; у файла настроек прибора или служебной таблицы оно ожидаемо."
        )
        _style_paragraph(note, opts, size=opts.font_size_pt - 2)

    if ingest_log:
        cap = doc.add_paragraph()
        cap.add_run("П5. Журнал чтения и сопоставления источников")
        _style_paragraph(cap, opts, bold=True)
        for line in ingest_log:
            p = doc.add_paragraph(line, style="List Bullet")
            _style_paragraph(p, opts, size=opts.font_size_pt - 2)

    if report is not None:
        cap = doc.add_paragraph()
        cap.add_run(f"П6. Протокол валидации ({report.summary()})")
        _style_paragraph(cap, opts, bold=True)
        rows = [[i.severity.upper(), i.code, i.message + (f" | {i.hint}" if i.hint else "")] for i in report.issues]
        _table("", ["Уровень", "Код", "Сообщение"], rows)

    if claim_problems:
        cap = doc.add_paragraph()
        cap.add_run("П7. Замечания к формуле изобретения")
        _style_paragraph(cap, opts, bold=True)
        for line in claim_problems:
            p = doc.add_paragraph(line, style="List Bullet")
            _style_paragraph(p, opts, size=opts.font_size_pt - 2)
