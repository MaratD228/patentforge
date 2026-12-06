"""Сверка заявочной выгрузки и поиск исходных фрагментов для вычитки."""
from __future__ import annotations

import re
from collections import Counter, defaultdict
from decimal import Decimal
from difflib import SequenceMatcher
from hashlib import sha256

from docx import Document
from docx.oxml.ns import qn
from rdkit import Chem
from patentforge.core.labels import normalize_label
from patentforge.draft.builder import _pk_header
from patentforge.export.render import structure_png

LABEL_KEYS = ("исходный номер", "исходное обозначение", "метка в файле")
CONCENTRATION = {
    "pm": Decimal("0.001"), "пм": Decimal("0.001"), "nm": Decimal(1), "нм": Decimal(1),
    "um": Decimal(1000), "мкм": Decimal(1000), "mm": Decimal(1000000), "мм": Decimal(1000000),
    "m": Decimal(1000000000),
}


def normalized_measurement(value, unit):
    unit = str(unit).strip().lower().replace("μ", "u").replace("µ", "u")
    number = Decimal(str(value).replace(",", "."))
    if not number.is_finite():
        raise ValueError("Значение измерения должно быть конечным.")
    if unit in CONCENTRATION:
        return number * CONCENTRATION[unit], "nM"
    return number, unit


EXAMPLE_HEADING = re.compile(r"^(?:Example|Пример) (\d+)\.\s", re.IGNORECASE)
PARAGRAPH_NUMBER = re.compile(r"^\[\d+\]\s*")


def _synthesis_export(draft, document):
    """Compare the planned body of each numbered example with its DOCX paragraphs."""
    expected = defaultdict(Counter)
    number = None
    section = draft.section("examples")
    if section is None:
        return set()
    boundaries = {item.title for item in draft.sections} | {"CLAIMS", "ФОРМУЛА ИЗОБРЕТЕНИЯ"}
    for block in section.blocks:
        if block.kind == "subheading":
            boundaries.add(block.text)
            match = EXAMPLE_HEADING.match(block.text)
            number = int(match.group(1)) if match else None
        elif number is not None and block.kind == "paragraph":
            expected[number][" ".join(block.text.split())] += 1

    actual = defaultdict(Counter)
    number = None
    for paragraph in document.paragraphs:
        text = paragraph.text.strip()
        if text in boundaries or EXAMPLE_HEADING.match(text):
            match = EXAMPLE_HEADING.match(text)
            number = int(match.group(1)) if match else None
        elif number is not None:
            clean = " ".join(PARAGRAPH_NUMBER.sub("", text).split())
            if clean:
                actual[number][clean] += 1
    return {number for number, content in expected.items() if content and content <= actual[number]}


def _drawing_keys(compounds):
    keys = defaultdict(set)
    for compound in compounds:
        if not compound.inchikey:
            continue
        png = structure_png(compound.smiles, 520, 220)
        if png:
            keys[sha256(png).digest()].add(compound.inchikey)
    return keys


def _structure_keys(cell, drawing_keys):
    drawings = cell._tc.xpath(".//a:blip")
    if drawings:
        keys = []
        for drawing in drawings:
            part = cell.part.related_parts.get(drawing.get(qn("r:embed")))
            matches = drawing_keys.get(sha256(part.blob).digest(), set()) if part else set()
            keys.append(next(iter(matches)) if len(matches) == 1 else "")
        return keys
    smiles = cell.text.strip()
    mol = Chem.MolFromSmiles(smiles) if smiles else None
    return [Chem.MolToInchiKey(mol) if mol else ""]


def _docx_tables(document, compounds):
    structures = defaultdict(list)
    cells = defaultdict(list)
    drawing_keys = None
    for table in document.tables:
        if not table.rows:
            continue
        headings = [cell.text.strip() for cell in table.rows[0].cells]
        if headings[:2] in (["No.", "SMILES"], ["№", "SMILES"], ["No.", "Structure"], ["№", "Структура"]):
            if drawing_keys is None and headings[1] != "SMILES":
                drawing_keys = _drawing_keys(compounds)
            for row in table.rows[1:]:
                label = row.cells[0].text.strip()
                if label.isdecimal():
                    structures[int(label)].extend(_structure_keys(row.cells[1], drawing_keys or {}))
        elif headings and headings[0] in {"Example No.", "№ примера"}:
            for row in table.rows[1:]:
                values = [cell.text.strip() for cell in row.cells]
                for heading, value in zip(headings[1:], values[1:]):
                    cells[values[0], heading].append(value)
    return structures, cells


def audit_data(result, docx_path):
    compounds = []
    measurements = []
    document = Document(docx_path)
    structures, cells = _docx_tables(document, result.dataset.compounds)
    synthesis_examples = _synthesis_export(result.draft, document)
    passages = {}
    pk_units = {}
    for c in result.dataset.compounds:
        for r in c.results:
            if r.role == "pk" and r.unit:
                pk_units.setdefault(r.assay_id, r.unit)
    for c in result.dataset.compounds:
        labels = sorted({label for key in LABEL_KEYS if (label := normalize_label(c.source_labels.get(key)))})
        docx_keys = structures.get(c.number, [])
        structure_matches = bool(c.inchikey) and docx_keys == [c.inchikey]
        compounds.append({"number": c.number, "inchikey": c.inchikey, "labels": labels,
                          "docx_keys": docx_keys, "structure_matches": structure_matches,
                          "has_synthesis": c.has_synthesis,
                          "synthesis_exported": c.has_synthesis and c.number in synthesis_examples,
                          "synthesis": str(c.synthesis.source) if c.has_synthesis and c.synthesis.source else ""})
        if c.has_synthesis and c.synthesis.source:
            for step in c.synthesis.steps:
                passages.setdefault(step.text_ru, str(c.synthesis.source))
        for r in c.results:
            if r.missing:
                continue
            if r.role == "pk":
                heading = _pk_header(r.assay_id, pk_units.get(r.assay_id, ""), result.draft.language)
                displayed = str(int(r.value)) if float(r.value).is_integer() else str(r.value)
            else:
                heading = f"{r.assay_id} IC₅₀"
                displayed = r.category
            printed = cells.get((str(c.number), heading), [])
            exported = bool(structure_matches and displayed and printed == [displayed])
            measurements.append({"number": c.number, "inchikey": c.inchikey, "assay": r.assay_id,
                                 "kind": r.kind, "value": r.value, "unit": r.unit,
                                 "source": str(r.source or ""), "exported": exported,
                                 "representation": "число" if r.role == "pk" else "категория"})
    for assay in result.dataset.assays:
        if assay.source:
            for paragraph in assay.protocol_ru.splitlines():
                passages.setdefault(paragraph, str(assay.source))
    items = review_passages(document, passages)
    unregistered = sorted(structures.keys() - {row["number"] for row in compounds})
    return {"compounds": compounds, "measurements": measurements, "items": items,
            "unregistered": unregistered}


def registry_result(audit):
    compounds = audit["compounds"]
    differences = []
    for row in compounds:
        if row["structure_matches"]:
            continue
        keys = row["docx_keys"]
        reason = "Строка не найдена в таблице структур DOCX."
        if len(keys) > 1:
            reason = "Номер повторяется в таблице структур DOCX."
        elif keys:
            reason = "Рисунок или запись SMILES не совпали с ожидаемой структурой."
        differences.append(f'Соединение {row["number"]}. {reason}')
    for number in audit["unregistered"]:
        differences.append(f"Соединение {number}. Номер есть в DOCX, но отсутствует в реестре.")
    measurements = audit["measurements"]
    for row in measurements:
        if not row["exported"]:
            differences.append(f'Соединение {row["number"]}, {row["assay"]}. Показатель отсутствует или расходится с ожидаемым в DOCX.')
    syntheses = [row for row in compounds if row["has_synthesis"]]
    for row in syntheses:
        if not (row["synthesis_exported"] and row["structure_matches"]):
            differences.append(f'Соединение {row["number"]}. Структура или текст примера синтеза не совпали с ожидаемыми.')
    return {
        "structures": [sum(row["structure_matches"] for row in compounds), len(compounds)],
        "measurements": [sum(row["exported"] for row in measurements), len(measurements)],
        "syntheses": [sum(row["synthesis_exported"] and row["structure_matches"] for row in syntheses), len(syntheses)],
        "differences": differences,
    }


def plain_paragraph(paragraph):
    return not paragraph._p.xpath("./*[not(self::w:r or self::w:pPr)]") and all(
        not run._r.xpath("./*[not(self::w:t or self::w:rPr or self::w:tab)]") for run in paragraph.runs
    )


def review_passages(document, sources):
    def tokens(text):
        return set(re.findall(r"[^\W_]{3,}", text.casefold()))
    normalized = [(text, ref, tokens(text)) for text, ref in sources.items() if text.strip()]
    index = defaultdict(set)
    for idx, (_, _, words) in enumerate(normalized):
        for word in words:
            index[word].add(idx)
    items = []
    in_claims = False
    for i, paragraph in enumerate(document.paragraphs):
        text = paragraph.text.strip()
        if text in {"CLAIMS", "ФОРМУЛА ИЗОБРЕТЕНИЯ"}:
            in_claims = True
        if not (re.match(r"^\[\d+\]", text) or in_claims and re.match(r"^\d+\.\s", text)):
            continue
        if not plain_paragraph(paragraph):
            continue
        body = re.sub(r"^(?:\[\d+\]|\d+\.)\s*", "", text)
        words = tokens(body)
        candidates = set().union(*(index[word] for word in words))
        ranked = sorted(candidates, key=lambda n: (-len(words & normalized[n][2]), n))[:5]
        evidence = []
        for n in ranked:
            excerpt, ref, _ = normalized[n]
            ratio = SequenceMatcher(None, body.casefold()[:2500], excerpt.casefold()[:2500]).ratio()
            if ratio >= .40:
                evidence.append({"source": ref, "text": excerpt, "ratio": ratio})
        evidence.sort(key=lambda hit: -hit["ratio"])
        status = "Совпадает с источником" if any(" ".join(hit["text"].split()) == " ".join(body.split()) for hit in evidence) else (
            "Найден похожий фрагмент" if evidence else "Похожий фрагмент не найден")
        items.append({"id": i, "text": paragraph.text, "status": status, "evidence": evidence[:2]})
    return items


def benchmark_reference(name, root):
    if name not in {"ru2704967", "wo2023085367"}:
        raise ValueError("Выберите эталон из списка.")
    import json
    from rdkit import Chem
    data = json.loads((root / "benchmarks" / name / "ground_truth.json").read_text(encoding="utf-8"))
    rows = data.get("compounds") or data["соединения"]
    return {"links": [{"label": row.get("label") or row["метка_п2"],
                       "inchikey": row.get("inchikey") or Chem.MolToInchiKey(Chem.MolFromSmiles(row["smiles"]))}
                      for row in rows]}


def compare_reference(audit, reference):
    by_key = defaultdict(list)
    by_label = defaultdict(list)
    measure = defaultdict(list)
    for compound in audit["compounds"]:
        by_key[compound["inchikey"]].append(compound)
        for label in compound["labels"]:
            by_label[label].append(compound)
    for row in audit["measurements"]:
        measure[row["inchikey"], row["assay"].strip().casefold(), row["kind"].strip().casefold()].append(row)

    links = reference.get("links", [])
    facts = reference.get("facts", [])
    if not isinstance(links, list) or not isinstance(facts, list) or not (links or facts):
        raise ValueError("В эталоне нужен хотя бы один список записей links или facts.")
    counts = {"links": [0, len(links)], "facts": [0, len(facts)]}
    differences = []
    seen = set()
    for link in links:
        key = str(link["inchikey"]).strip().upper()
        label = normalize_label(link["label"])
        assay = str(link.get("assay", "")).strip()
        kind = str(link.get("kind", "IC50")).strip()
        synthesis = link.get("synthesis", False)
        source = str(link.get("source", "")).strip()
        if not key or not label or not isinstance(synthesis, bool):
            raise ValueError("Для связи укажите InChIKey, обозначение и при необходимости испытание или отметку о синтезе.")
        if source and not (synthesis or assay):
            raise ValueError("Для сверки источника связи задайте испытание или отметку о синтезе.")
        identifier = (key, label, assay.casefold(), kind.casefold(), synthesis, source)
        if identifier in seen:
            raise ValueError("В эталоне повторяется одна и та же связь.")
        seen.add(identifier)
        linked = by_label[label]
        matched = len(linked) == 1 and linked[0]["inchikey"] == key and linked[0]["docx_keys"] == [key]
        synthesis_ok = not synthesis or any(
            row["synthesis_exported"] and (not source or row["synthesis"] == source) for row in linked
        )
        assay_ok = not assay or matched and any(
            row["number"] == linked[0]["number"] and row["exported"] and (not source or row["source"] == source)
            for row in measure[key, assay.casefold(), kind.casefold()]
        )
        if matched and synthesis_ok and assay_ok:
            counts["links"][0] += 1
        else:
            differences.append(["Связь", str(link["label"]), "Строка структуры, пример синтеза или запись испытания в DOCX не подтвердили связь с эталоном."])
    seen.clear()
    for fact in facts:
        key = str(fact["inchikey"]).strip().upper()
        assay = str(fact["assay"]).strip()
        kind = str(fact["kind"]).strip()
        expected = normalized_measurement(fact["value"], fact["unit"])
        identifier = (key, assay.casefold(), kind.casefold(), expected)
        if identifier in seen:
            raise ValueError("В эталоне повторяется один и тот же факт.")
        seen.add(identifier)
        candidates = measure[key, assay.casefold(), kind.casefold()]
        matches = [r for r in candidates if normalized_measurement(r["value"], r["unit"]) == expected]
        if matches and any(r["exported"] for r in matches):
            counts["facts"][0] += 1
            continue
        description = "Измерение совпало в данных, но не найдено в таблицах DOCX." if matches else (
            "Значение или единица расходятся с эталоном." if candidates else "Совпадающее измерение не найдено.")
        differences.append(["Факт", f'{key} · {assay} · {kind} · {fact["value"]} {fact["unit"]}', description])
    if links and not any(str(link["inchikey"]).strip().upper() in by_key for link in links):
        note = "Ни одна структура из связей эталона не найдена в заявке. Проверьте, тот ли эталон выбран."
    else:
        note = "Структуры проверяются по встроенному рисунку или записи SMILES из таблицы DOCX. Если испытание представлено категорией, в DOCX сверяется категория, а число проверяется по источнику в реестре."
    return {"counts": counts, "differences": differences, "note": note}
