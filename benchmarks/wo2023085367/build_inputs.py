"""Сборка третьего тестового набора из WO 2023/085367 A1.

Патент Ono Pharmaceutical, ингибиторы GCL (глутамат-цистеинлигазы), 22 примера.
Режет опубликованный текст на четыре входных файла в формате организаторов:
SDF со структурами, таблицу характеристик, записку синтетика и записку биолога.

Два правила те же, что и для набора RU 2704967:
  * текст переносится **дословно** из опубликованной заявки — иначе бенчмарк
    проверял бы качество пересказа, а не инструмент;
  * **ничего не добавляется** — чего в патенте нет, того нет и во входных файлах.

Структуры получены из названий примеров по ИЮПАК разборщиком OPSIN (EBI).
PubChem этих соединений не знает: заявка 2023 года, вещества новые.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

from docx import Document
from openpyxl import Workbook
from rdkit import Chem

HERE = Path(__file__).resolve().parent
SOURCE = HERE / "source"
INPUTS = HERE / "inputs"

# Заголовок примера и ссылочного примера в опубликованном тексте.
_EXAMPLE = re.compile(r"^Example\s+([\d-]+):\s*(.+)$")
_REFERENCE = re.compile(r"^Reference Example\s+([\d-]+):\s*(.+)$")
_ANY_HEAD = re.compile(r"^(?:Reference )?Example\s+[\d-]+\s*[:.]")
# «A compound of the present disclosure (23 mg) having the following physical
# properties was obtained. HPLC retention time (min): 0.683; MS (ESI, Pos.): 263 (M+H)+ ; ...»
_AMOUNT = re.compile(r"\((\d+(?:\.\d+)?)\s*(mg|g)\)\s*having the following physical properties")
_RT = re.compile(r"HPLC retention time \(min\)\s*:\s*([\d.]+)")
_MS = re.compile(r"MS \(ESI, Pos\.\)\s*:\s*([\d.]+)")


def load():
    paragraphs = json.loads((SOURCE / "paragraphs.json").read_text(encoding="utf-8"))
    structures = json.loads((SOURCE / "structures.json").read_text(encoding="utf-8"))
    return paragraphs, structures


def split_blocks(paragraphs):
    """Делит текст на блоки: ссылочные примеры, примеры и всё остальное."""
    examples: dict[str, list[str]] = {}
    references: list[tuple[str, list[str]]] = []
    current: list[str] | None = None
    for _, text in paragraphs:
        head_ref = _REFERENCE.match(text)
        head_ex = _EXAMPLE.match(text)
        if head_ref:
            current = [text]
            references.append((head_ref.group(1), current))
            continue
        if head_ex:
            current = [text]
            examples[head_ex.group(1)] = current
            continue
        if _ANY_HEAD.match(text):
            current = None
            continue
        if current is not None:
            current.append(text)
    return references, examples


def bio_paragraphs(paragraphs):
    """Абзацы фармакологического примера — протокол испытания."""
    out, inside = [], False
    for _, text in paragraphs:
        if text.startswith("[Pharmacological Example"):
            inside = True
        elif inside and text.startswith("["):
            inside = False
        if inside:
            out.append(text)
    return out


def write_sdf(structures, path: Path) -> int:
    writer = Chem.SDWriter(str(path))
    written = 0
    for label, item in structures.items():
        if not item["smiles"]:
            continue
        mol = Chem.MolFromSmiles(item["smiles"])
        if mol is None:
            continue
        mol.SetProp("_Name", f"Example {label}")
        mol.SetProp("Compound", label)
        mol.SetProp("IUPAC_Name", item["name"])
        writer.write(mol)
        written += 1
    writer.close()
    return written


def write_table(structures, examples, path: Path) -> int:
    """Таблица характеристик: только то, что напечатано в примерах."""
    wb = Workbook()
    ws = wb.active
    ws.title = "Characteristics"
    ws.append(["Compound", "IUPAC name", "Amount obtained, mg", "HPLC retention time, min", "MS (ESI, Pos.) m/z"])
    rows = 0
    for label, item in structures.items():
        text = " ".join(examples.get(label, []))
        amount = _AMOUNT.search(text)
        mg = ""
        if amount:
            mg = amount.group(1) if amount.group(2) == "mg" else str(float(amount.group(1)) * 1000)
        rt = _RT.search(text)
        ms = _MS.search(text)
        ws.append([label, item["name"], mg, rt.group(1) if rt else "", ms.group(1) if ms else ""])
        rows += 1
    wb.save(path)
    return rows


def write_synthesis_note(references, examples, preamble, path: Path) -> None:
    doc = Document()
    for text in preamble:
        doc.add_paragraph(text)
    doc.add_paragraph("Reference Examples (common intermediates)")
    for label, block in references:
        doc.add_paragraph(f"Reference Example {label}")
        for text in block[1:]:
            doc.add_paragraph(text)
        # Заголовок ссылочного примера несёт и название продукта, и начало текста.
        doc.add_paragraph(block[0].split(":", 1)[1].strip() if ":" in block[0] else block[0])
    for label, block in examples.items():
        doc.add_paragraph(f"Example {label}")
        head = block[0].split(":", 1)[1].strip() if ":" in block[0] else block[0]
        doc.add_paragraph(head)
        for text in block[1:]:
            doc.add_paragraph(text)
    doc.save(path)


def write_bio_note(paragraphs, path: Path) -> None:
    doc = Document()
    for text in paragraphs:
        doc.add_paragraph(text)
    doc.save(path)


def main() -> None:
    paragraphs, structures = load()
    references, examples = split_blocks(paragraphs)
    preamble = [t for _, t in paragraphs if t.startswith("[Synthesis example]")]
    bio = bio_paragraphs(paragraphs)

    INPUTS.mkdir(parents=True, exist_ok=True)
    n_sdf = write_sdf(structures, INPUTS / "gcl_mols.sdf")
    n_tab = write_table(structures, examples, INPUTS / "Characteristics_WO2023085367.xlsx")
    write_synthesis_note(
        references, examples, preamble, INPUTS / "Synthesis note WO2023085367.docx"
    )
    write_bio_note(bio, INPUTS / "Biology note WO2023085367.docx")

    truth = {
        "patent": "WO 2023/085367 A1",
        "applicant": "Ono Pharmaceutical Co., Ltd.",
        "target": "GCL (glutamate-cysteine ligase)",
        "compounds": [
            {"label": label, "name": item["name"], "smiles": item["smiles"]}
            for label, item in structures.items()
        ],
        "reference_examples": len(references),
        "activity_values": 0,
        "note": (
            "Численных значений активности в наборе нет: таблица 1 опубликованной "
            "заявки — изображение, её содержимое в текст не попало. Выдумывать "
            "значения нельзя, поэтому результатов испытаний в наборе нет."
        ),
    }
    (HERE / "ground_truth.json").write_text(
        json.dumps(truth, ensure_ascii=False, indent=1), encoding="utf-8"
    )
    print(f"структур в SDF: {n_sdf}; строк таблицы: {n_tab}; "
          f"ссылочных примеров: {len(references)}; примеров: {len(examples)}; "
          f"абзацев биопротокола: {len(bio)}")
    print(f"Готово: {INPUTS}")


if __name__ == "__main__":
    main()
