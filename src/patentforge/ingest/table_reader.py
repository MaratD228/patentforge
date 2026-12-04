"""Чтение таблиц активности из Excel/CSV.

Заголовки распознаются по смыслу, а не по точному совпадению строки: формат
исходных таблиц в кейсе намеренно не унифицирован. Структуры в Excel кейса —
картинки, поэтому из таблицы берём только номер соединения и числовые
результаты, а структуры получаем из SDF.
"""

from __future__ import annotations

import csv
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional

from patentforge.core.labels import normalize_label
from patentforge.models import SourceRef
from patentforge.paths import resolve

_NUM_HEADER = re.compile(r"(№|номер|compound|cpd|\bno\b|\bid\b)", re.I)
_STRUCT_HEADER = re.compile(r"(структур|structure|smiles|изображ)", re.I)
# Столбцы-характеристики: числа, но не результат испытания. Без этого списка
# выход синтеза и температура плавления попадали в заявку как биологический
# тест с единицей «нМ» и даже переводились в категории активности.
_NOT_ASSAY_HEADER = re.compile(
    r"(выход|yield|т\.?\s*пл|темп\w*\s+плавл|melting|\bm\.?p\.?\b|"
    r"молекулярн\w*\s+масс|мол\.?\s*масс|\bm\.?w\.?\b|брутто|формул|formula|"
    r"назван|наименован|\bname\b|амин|amine|заместит|substituent|"
    r"растворител|solvent|примечан|коммент|\bnote\b|CAS|"
    # Аналитика: масс-спектр, ЯМР, хроматография, навеска, чистота. Это
    # характеристика вещества, а не испытание. На наборе WO 2023/085367
    # столбец «MS (ESI, Pos.) m/z» становился биологическим тестом, и мишенью
    # заявки оказывалась «MS».
    r"\bms\b|масс-?спектр|\bm/z\b|\besi\b|ЯМР|\bnmr\b|"
    r"\bhplc\b|\bвэжх\b|\blc\b|хроматограф|retention|удержив|\brt\b|\brf\b|"
    r"навеск|amount|получено|чистот|purity|\bee\b|оптическ)", re.I
)
_VALUE = re.compile(r"^\s*([<>]?=?)\s*([0-9]+(?:[.,][0-9]+)?)\s*$")

# Фармакокинетика: это не активность, в категории не переводится и единицы
# у каждого показателя свои. Без этого списка «Cmax, нг/мл» попадал в заявку
# как IC50 в нМ и получал категорию A.
_PK_HEADER = re.compile(
    r"(c\s*max|t\s*max|t\s*1/2|полувывед|auc|клиренс|clearance|\bcl\b|"
    r"биодоступ|bioavail|доза|\bdose\b|введени|\bpo\b\b|мозг|brain|плазм|plasma)", re.I
)
# Испытания безопасности: своя шкала и свои единицы (мкМ).
_SAFETY = re.compile(r"(herg|кардиотокс|cardiotox|цитотокс\w*\s+контрол)", re.I)
# Единицы в заголовке: «Cmax, нг/мл» -> «нг/мл».
_UNIT_IN_HEADER = re.compile(r"[,(]\s*([^,()]*(?:/|мкМ|нМ|мкм|нм|%|ч|h)[^,()]*)\s*\)?\s*$", re.I)


@dataclass
class ActivityColumn:
    """Распознанный столбец с результатами испытания."""

    column_index: int
    raw_header: str
    assay_key: str
    kind: str = "IC50"
    unit: str = "nM"
    # Роль показателя: efficacy — активность, safety — безопасность (hERG),
    # pk — фармакокинетика. От роли зависит, по какой шкале переводить в
    # категории и переводить ли вообще. Раньше роли не было, и столбцы
    # «Cmax», «AUC0–24» попадали в заявку как IC50 в нМ с категорией A.
    role: str = "efficacy"


@dataclass
class ActivityTable:
    """Таблица активности: обозначение соединения -> {assay_key: значение}."""

    source: SourceRef
    columns: List[ActivityColumn] = field(default_factory=list)
    rows: Dict[str, Dict[str, Optional[float]]] = field(default_factory=dict)
    notes: List[str] = field(default_factory=list)
    title: str = ""
    # Строки контрольных образцов: «Ref-A», «ML-323». Обозначением соединения
    # они не являются и раньше отбрасывались молча, хотя по требованиям
    # заказчика цифры по контролям в заявке остаются.
    references: Dict[str, Dict[str, Optional[float]]] = field(default_factory=dict)
    # Текстовые листы книги: методика испытания лежит рядом с результатами.
    texts: List[str] = field(default_factory=list)


def _clean(text: object) -> str:
    return re.sub(r"\s+", " ", str(text or "")).strip()


def _parse_header(raw: str, source_hint: str = "") -> Optional[ActivityColumn]:
    text = _clean(raw)
    if not text or _NUM_HEADER.search(text) or _STRUCT_HEADER.search(text):
        return None
    if _NOT_ASSAY_HEADER.search(text):
        return None
    if _PK_HEADER.search(text) or _PK_HEADER.search(source_hint):
        unit = ""
        m_unit = _UNIT_IN_HEADER.search(text)
        if m_unit:
            unit = m_unit.group(1).strip()
        key = re.split(r"[,(]", text)[0].strip(" ,;:-") or text
        return ActivityColumn(
            column_index=-1, raw_header=text, assay_key=key,
            kind="PK", unit=unit, role="pk",
        )
    kind = "IC50"
    for candidate in ("IC50", "IC₅₀", "EC50", "EC₅₀", "Ki", "Kd", "GI50"):
        if candidate.lower().replace("₅₀", "50") in text.lower().replace("₅₀", "50"):
            kind = candidate.replace("₅₀", "50")
            break
    unit = "nM"
    low = text.lower()
    if "мкм" in low or "µm" in low or "um" in low:
        unit = "uM"
    elif "нм" in low or "nm" in low:
        unit = "nM"
    # Ключ теста — текст заголовка без указания величины и единиц.
    key = re.split(r"[,(]", text)[0]
    key = re.sub(r"(IC|EC|GI)\s*[₅5][₀0]", "", key, flags=re.I).strip(" ,;:-")
    role = "safety" if (_SAFETY.search(text) or _SAFETY.search(source_hint)) else "efficacy"
    return ActivityColumn(
        column_index=-1, raw_header=text, assay_key=key or text,
        kind=kind, unit=unit, role=role,
    )


def _sheets_from_xlsx(path: Path) -> List[tuple[str, List[List[object]], int]]:
    """Все листы книги, а не только первый.

    В материалах экспертной сессии первый лист — текст методики («Записи»),
    а результаты лежат на втором. Пока читался только `sheetnames[0]`, все
    значения активности терялись, а в журнал попадало «Не удалось распознать
    строку заголовков — файл пропущен».
    """
    import openpyxl

    wb = openpyxl.load_workbook(str(path), data_only=True)
    out = []
    for name in wb.sheetnames:
        ws = wb[name]
        grid = [list(r) for r in ws.iter_rows(values_only=True)]
        out.append((name, grid, len(getattr(ws, "_images", []))))
    return out


def _rows_from_csv(path: Path) -> tuple[List[List[object]], int]:
    with open(path, newline="", encoding="utf-8-sig") as fh:
        sample = fh.read(4096)
        fh.seek(0)
        try:
            dialect = csv.Sniffer().sniff(sample, delimiters=";,\t")
        except csv.Error:
            dialect = csv.excel
        return [list(r) for r in csv.reader(fh, dialect)], 0


def _find_label_column(grid: List[List[object]]) -> tuple[int, int]:
    """Столбец обозначений и строка заголовков: (num_col, header_idx).

    Столбец ищется по значениям, а не по заголовку. Шаблон заголовка искал
    «№», «номер», «compound», «id», а в таблицах экспертной сессии столбец
    называется «Образец» и «Код образца» — распознавание срывалось, и файл
    пропускался целиком.
    """
    best_col, best_hits, best_first = -1, 0, 0
    width = max((len(r) for r in grid), default=0)
    for j in range(width):
        hits, first = 0, -1
        for i, row in enumerate(grid):
            if j >= len(row):
                continue
            if normalize_label(row[j]):
                hits += 1
                if first < 0:
                    first = i
        if hits > best_hits:
            best_col, best_hits, best_first = j, hits, first
    if best_hits < 1:
        return -1, -1
    # Одной строки с обозначением мало: в текстовом листе методики случайная
    # ячейка «1» тоже даёт совпадение. Требуем, чтобы рядом было число.
    if best_hits < 2:
        has_number = any(
            _VALUE.match(_clean(row[j]))
            for row in grid
            if best_col < len(row) and normalize_label(row[best_col])
            for j in range(len(row))
            if j != best_col
        )
        if not has_number:
            return -1, -1
    # Заголовок — ближайшая непустая строка над первой строкой с обозначением.
    header_idx = 0
    for i in range(best_first - 1, -1, -1):
        if any(_clean(c) for c in grid[i]):
            header_idx = i
            break
    else:
        header_idx = max(best_first - 1, 0)
    return best_col, header_idx


# Слова, которые в имени файла или листа ничего не говорят о самом испытании.
_GENERIC_TOKENS = re.compile(
    r"^(результат\w*|results?|данн\w*|сводк\w*|таблиц\w*|table|sheet|лист\d*|"
    r"выгрузк\w*|итог\w*|ic50|ес50|ec50)$", re.I
)


def _name_from_source(file_stem: str, sheet: str) -> str:
    """Название испытания из имени файла или листа.

    Заголовок столбца в новых таблицах — просто «IC50, нМ», одинаковый и у
    фермента, и у клеток: по нему два разных испытания склеивались в одно.
    Название теста лежит в имени файла («USP1_UAF1», «MDA-MB-436»).
    """
    for raw in (file_stem, sheet):
        tokens = [t for t in re.split(r"[_\s]+", _clean(raw)) if t]
        tokens = [t for t in tokens if not _GENERIC_TOKENS.match(t)]
        if tokens:
            return "/".join(tokens)
    return ""


def _read_grid(
    table: ActivityTable,
    grid: List[List[object]],
    sheet: str,
    file_stem: str,
) -> bool:
    """Разбирает один лист. True, если что-то прочитано."""
    num_col, header_idx = _find_label_column(grid)
    if num_col < 0:
        return False

    if header_idx > 0 and not table.title:
        first = [_clean(c) for c in grid[0] if _clean(c)]
        if first:
            table.title = first[0]

    header = [_clean(c) for c in grid[header_idx]]
    fallback = _name_from_source(file_stem, sheet)
    columns: List[ActivityColumn] = []
    for j, raw in enumerate(header):
        if j == num_col:
            continue
        col = _parse_header(raw, source_hint=f"{file_stem} {sheet}")
        if col is None:
            continue
        col.column_index = j
        # Заголовок вида «IC50, нМ» описывает величину, а не испытание.
        if fallback and _GENERIC_TOKENS.match(col.assay_key.replace(" ", "")):
            col.assay_key = fallback
        elif fallback and col.assay_key.lower() == col.raw_header.lower() and "," in col.raw_header:
            col.assay_key = fallback
        if any(c.assay_key == col.assay_key for c in table.columns):
            col.assay_key = f"{col.assay_key} ({sheet})" if sheet else col.assay_key
        columns.append(col)
    if not columns:
        return False
    table.columns.extend(columns)

    for row in grid[header_idx + 1 :]:
        if num_col >= len(row):
            continue
        raw_label = _clean(row[num_col])
        if not raw_label:
            continue
        values: Dict[str, Optional[float]] = {}
        for col in columns:
            value: Optional[float] = None
            if col.column_index < len(row):
                vm = _VALUE.match(_clean(row[col.column_index]))
                if vm:
                    value = float(vm.group(2).replace(",", "."))
            values[col.assay_key] = value
        label = normalize_label(raw_label)
        if label:
            table.rows.setdefault(label, {}).update(values)
        elif any(v is not None for v in values.values()):
            # Строка с числами, но без обозначения соединения — контрольный
            # образец («Ref-A», «ML-323»). По требованиям заказчика
            # цифры по контролям в заявке сохраняются как есть.
            table.references.setdefault(raw_label, {}).update(values)
    return True


def _sheet_text(grid: List[List[object]]) -> str:
    """Текст листа построчно: ячейки строки через « — », строки с новой строки."""
    lines = []
    for row in grid:
        cells = [_clean(c) for c in row if _clean(c)]
        if cells:
            lines.append(" — ".join(cells))
    return "\n".join(lines)


def read_activity_table(path: str | Path) -> ActivityTable:
    """Читает Excel/CSV и возвращает таблицу активности по всем листам книги."""
    fp = resolve(path)
    if fp.suffix.lower() in (".xlsx", ".xlsm", ".xltx"):
        sheets = _sheets_from_xlsx(fp)
    else:
        grid, images = _rows_from_csv(fp)
        sheets = [("", grid, images)]

    table = ActivityTable(source=SourceRef(file=fp.name))
    images_total = sum(n for _, _, n in sheets)
    if images_total:
        table.notes.append(
            f"В файле {images_total} встроенных изображений: структуры в таблице заданы картинками "
            "и машинно не читаются, структуры берутся из SDF, а номера соединений — из таблицы."
        )

    read_any = False
    skipped: List[str] = []
    for sheet, grid, _ in sheets:
        if _read_grid(table, grid, sheet, fp.stem):
            read_any = True
            continue
        if not any(any(_clean(c) for c in row) for row in grid):
            continue
        # Лист без таблицы результатов — это методика испытания: в книгах
        # экспертной сессии первый лист «Записи» описывает постановку теста.
        # Раньше такой лист просто пропускался, и в заявке не оказывалось
        # текста протокола для теста, цифры которого в ней приведены.
        text = _sheet_text(grid)
        if len(text) >= 200:
            table.texts.append(text)
        else:
            skipped.append(sheet or fp.name)
    if not read_any:
        table.notes.append("Не удалось распознать строку заголовков — файл пропущен.")
        return table
    if skipped:
        table.notes.append(
            "Листы без таблицы результатов пропущены: " + ", ".join(f"«{s}»" for s in skipped) + "."
        )
    if table.texts:
        table.notes.append(
            f"Из листов книги взят текст методики испытания ({len(table.texts)})."
        )

    # Столбец, в котором не разобралось ни одного числа, — не результат испытания,
    # а текстовое описание (например, «Амин»). Иначе он попадал в заявку как
    # тест со сплошь пустыми значениями.
    empty = [
        col for col in table.columns
        if all(row.get(col.assay_key) is None for row in table.rows.values())
    ]
    for col in empty:
        table.columns.remove(col)
        for row in table.rows.values():
            row.pop(col.assay_key, None)
        table.notes.append(
            f"Столбец «{col.raw_header}» не содержит числовых значений — "
            f"в результаты испытаний не включён."
        )
    return table
