"""Разбор патента RU 2704967 C1 на исходные материалы.

То же, что организаторы сделали с WO 2023/083285: готовый патент разрезается на
«сырьё» исследовательской команды — SDF со структурами, таблица характеристик и
две лабораторные записки. Инструмент потом должен собрать из этого проект заявки.

Два правила разбора:

1. **Текст методик переносится дословно** из опубликованного патента. Ничего не
   пересказывается своими словами: иначе бенчмарк проверял бы не инструмент,
   а качество пересказа.
2. **Ничего не добавляется.** Чего в патенте нет (численной активности, ЯМР для
   1o), того нет и во входных файлах. Пробелы — часть задачи.

Что НЕ попадает во входные файлы и почему:
   * ЯМР-спектры: в PDF таблица 1 целиком картинка, текст оттуда не извлекается,
     а ручная перепечатка 15 спектров внесла бы в эталон собственные опечатки.
     Выход и Т пл. (короткие и сверенные при 300 dpi) взяты, ЯМР — нет.
   * структурные формулы: тоже картинки, поэтому SMILES собраны из названий
     в п. 2 формулы изобретения (см. structures.py).

Запуск:  python3 benchmarks/ru2704967/build_inputs.py
Результат: benchmarks/ru2704967/inputs/
"""

from __future__ import annotations

import glob
import os
import json
import re
import subprocess
import sys
import unicodedata
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import structures as R  # noqa: E402

from rdkit import Chem, RDLogger  # noqa: E402
from rdkit.Chem import AllChem, Descriptors  # noqa: E402

RDLogger.DisableLog("rdApp.*")


def find_patent_pdf() -> Path:
    """Ищет PDF патента глобом.

    Путь набирать вручную нельзя: имя папки «Кейс-чемпионат» записано в форме NFD
    (создана на macOS), и NFC-литерал её не находит, а при записи создаёт дубль.
    """
    env = os.environ.get("PF_PATENT_PDF")
    patterns = [env] if env else []
    patterns += ["../Законы РФ/document.pdf", "../../Законы РФ/document.pdf",
                 "../*/Законы РФ/document.pdf"]
    for pattern in patterns:
        for hit in glob.glob(pattern):
            p = Path(hit)
            if p.is_file() and "2 704 967" in _pdftotext(p)[:4000]:
                return p
    raise FileNotFoundError("Не найден PDF патента RU 2704967 C1")


def _pdftotext(pdf: Path) -> str:
    return subprocess.run(
        ["pdftotext", "-layout", str(pdf), "-"],
        capture_output=True, text=True, check=True,
    ).stdout


# Строки-«мусор» вёрстки: колонтитулы и вертикальная подпись на полях.
_JUNK = re.compile(
    r"^\s*(Стр\.:\s*\d+|RU\s+2\s*704\s*967\s*C1|R\s?U|C\s?1|2\s7\s0\s4\s9\s6\s7|\d{1,2})\s*$"
)

# Номер строки на левом поле патента: 5, 10, … 45 в колонках 0–2, дальше текст.
# Без этого номер вклеивается внутрь фразы («Раствор препаратов 15 готовили»).
_MARGIN_NO = re.compile(r"^\s{0,2}(\d{1,2})\s+(?=\S)")

# Абзац в вёрстке патента начинается с отступа в 8 пробелов, продолжение — с 5.
_NEW_PARA_INDENT = 7


def _strip_margin_number(line: str) -> str:
    """Убирает номер строки с поля, сохраняя колонку текста."""
    m = _MARGIN_NO.match(line)
    if not m:
        return line
    n = int(m.group(1))
    if n % 5 or not 5 <= n <= 45:
        return line
    return " " * m.end() + line[m.end():]


def clean(block: str) -> str:
    """Убирает вёрстку и склеивает перенесённые строки в абзацы.

    Абзацы определяются по отступу исходной вёрстки, а не по пунктуации:
    в этом патенте полно предложений без точки в конце строки.
    """
    paras: list[str] = []
    for raw in block.splitlines():
        line = _strip_margin_number(raw.rstrip())
        if not line.strip() or _JUNK.match(line):
            continue
        indent = len(line) - len(line.lstrip())
        if not paras or indent >= _NEW_PARA_INDENT:
            paras.append(line.strip())
        else:
            paras[-1] += " " + line.strip()
    return "\n".join(re.sub(r"\s+", " ", p).strip() for p in paras)


def slice_between(text: str, start: str, end: str) -> str:
    i = text.index(start)
    j = text.index(end, i)
    return text[i:j]


def build(out_dir: Path) -> None:
    pdf = find_patent_pdf()
    text = _pdftotext(pdf)
    out_dir.mkdir(parents=True, exist_ok=True)

    gt = json.loads((HERE / "ground_truth.json").read_text(encoding="utf-8"))
    # Из эталона берём ТОЛЬКО выход и Т пл. — это данные патента, а не ответ:
    # ответ (какой InChIKey какому выходу соответствует) проверяет compare.py.
    facts = {c["метка_п2"]: c for c in gt["соединения"]}

    _write_sdf(out_dir / "izoxazoline_mols.sdf", facts)
    _write_xlsx(out_dir / "Характеристики_соединений.xlsx", facts)
    _write_synth(out_dir / "Записка синтетика RU2704967.docx", text, facts)
    _write_bio(out_dir / "Записка биолога RU2704967.docx", text)
    print("Готово:", out_dir)


def _write_sdf(path: Path, facts: dict) -> None:
    """SDF со структурами. Числовых SD-тегов нет сознательно.

    Инструмент считает «тестом» любой числовой SD-тег, поэтому выход и Т пл. сюда
    не кладутся — иначе выход синтеза превратился бы в биологический тест.
    """
    w = Chem.SDWriter(str(path))
    for label, aryl, het in R.COMPOUNDS:
        mol = Chem.MolFromSmiles(R.smiles_of(label))
        mol.SetProp("_Name", label)
        mol.SetProp("Обозначение", label)
        mol.SetProp("Амин", aryl)
        AllChem.Compute2DCoords(mol)
        w.write(mol)
    w.close()


def _write_xlsx(path: Path, facts: dict) -> None:
    """Таблица характеристик — по образцу Excel организаторов.

    У организаторов в таблице была активность; здесь её нет, потому что в патенте
    нет ни одного численного значения. Вместо неё — выход и температура плавления.
    """
    import openpyxl

    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = "Характеристики"
    ws.append(["ЯГПУ им. К.Д. Ушинского  /  производные изоксазолина, PAR-2"])
    ws.append([])
    ws.append(["№ соединения", "Амин (R1)", "Выход, %", "Т пл., °C"])
    for label, aryl, het in R.COMPOUNDS:
        f = facts[label]
        ws.append([label, aryl, f["выход_процент"], f["т_пл_C"]])
    wb.save(path)


_SYNTH_INTRO = (
    "Записка по синтезу. Ниже общие методики всех четырёх стадий и характеристики "
    "полученных амидов. Методики приведены дословно по лабораторному журналу."
)


def _write_synth(path: Path, text: str, facts: dict) -> None:
    import docx

    doc = docx.Document()
    doc.add_paragraph(_SYNTH_INTRO)

    general = clean(slice_between(text, "Пример 1. Общая методика получения оксимов 3.",
                                  "Пример 5. Исследование противоартритной"))
    doc.add_paragraph("Общие методики")
    for para in general.split("\n"):
        doc.add_paragraph(para)

    doc.add_paragraph("Характеристики полученных соединений")
    for label, aryl, het in R.COMPOUNDS:
        f = facts[label]
        doc.add_paragraph(f"Соединение {label}")
        if f["выход_процент"] is None:
            doc.add_paragraph(
                "Соединение получено по общей методике примера 4. "
                "Выход и температура плавления в лабораторном журнале не записаны."
            )
            continue
        doc.add_paragraph(
            f"Получено по общей методике примера 4 из соответствующей кислоты 5 и амина "
            f"({aryl}). Выход {f['выход_процент']} %. Т пл. {f['т_пл_C']} °C."
        )
    doc.save(path)


def _write_bio(path: Path, text: str) -> None:
    import docx

    doc = docx.Document()
    doc.add_paragraph(
        "Записка по биологии. Численных значений активности нет: оценка велась "
        "в баллах по шкале выраженности признаков артрита и по площади под кривой (AUC)."
    )
    body = clean(slice_between(text, "Пример 5. Исследование противоартритной",
                               "Пример 6. Получение фармацевтической композиции"))
    for para in body.split("\n"):
        doc.add_paragraph(para)
    doc.save(path)


if __name__ == "__main__":
    build(HERE / "inputs")
