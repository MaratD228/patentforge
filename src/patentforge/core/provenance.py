"""TF-IDF: насколько готовая заявка покрывает каждый исходный файл.

Зачем. Проверка «ничего не потеряли и ничего не придумали» до сих пор делалась
глазами. Мера сходства даёт по каждому входному файлу число: какая доля его
лексики (с весами TF-IDF) дошла до текста заявки, и в какой раздел она попала.
Файл с низким сходством — это либо потерянные данные, либо файл, который и не
должен был попасть в текст (настройки прибора, служебная таблица).

Как считается. Классическая схема scikit-learn:

* корпус — все исходные файлы и все разделы заявки, каждый документ отдельно;
* TF сублинейный: 1 + ln(f), иначе длинная методика синтеза с двадцатью
  «mixture» перевешивает всё остальное;
* IDF сглаженный: ln((1 + N) / (1 + df)) + 1, как в scikit-learn, поэтому слово,
  встречающееся во всех документах, получает вес 1, а не 0;
* L2-нормировка вектора, мера — косинус.

Прежняя реализация в `similarity.py` считала IDF по корпусу из двух
документов с зашитыми константами: при N = 2 различить общие и редкие слова
нельзя, и мера вырождалась в косинус по частотам. Здесь корпус — все файлы
и разделы сразу, поэтому IDF осмысленный.

Русский источник сравнивается с английской заявкой, поэтому исходный текст
прогоняется тем же конвертером `to_patent_english`: без этого сходство
русской записки с английским текстом всегда около нуля и мера бесполезна.
"""

from __future__ import annotations

import math
import re
import unicodedata
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

_TOKEN = re.compile(r"[^\W_]+", re.UNICODE)
_CYRILLIC = re.compile(r"[А-Яа-яЁё]")

# Слова, которые есть в любом тексте и сходство только зашумляют.
_STOP = {
    "the", "a", "an", "of", "and", "or", "to", "in", "on", "at", "for", "with",
    "was", "were", "is", "are", "be", "been", "by", "as", "from", "that", "this",
    "it", "its", "then", "than", "which", "not", "no", "mixture", "solution",
}


def tokenize(text: str) -> List[str]:
    """Слова и числа в нижнем регистре, без стоп-слов и однобуквенных огрызков."""
    norm = unicodedata.normalize("NFKC", text).casefold()
    return [t for t in _TOKEN.findall(norm) if len(t) > 1 and t not in _STOP]


@dataclass
class Document:
    """Один документ корпуса: исходный файл или раздел заявки."""

    key: str
    kind: str  # "source" | "section"
    tokens: List[str]
    vector: Dict[str, float] = field(default_factory=dict)


def _tf(tokens: Sequence[str]) -> Dict[str, float]:
    counts: Dict[str, int] = {}
    for t in tokens:
        counts[t] = counts.get(t, 0) + 1
    return {t: 1.0 + math.log(c) for t, c in counts.items()}


def _idf(docs: Sequence[Document]) -> Dict[str, float]:
    n = len(docs)
    df: Dict[str, int] = {}
    for d in docs:
        for t in set(d.tokens):
            df[t] = df.get(t, 0) + 1
    return {t: math.log((1 + n) / (1 + v)) + 1.0 for t, v in df.items()}


def _vectorize(docs: Sequence[Document]) -> None:
    idf = _idf(docs)
    for d in docs:
        vec = {t: w * idf[t] for t, w in _tf(d.tokens).items()}
        norm = math.sqrt(sum(v * v for v in vec.values()))
        d.vector = {t: v / norm for t, v in vec.items()} if norm else {}


def cosine(a: Dict[str, float], b: Dict[str, float]) -> float:
    if len(a) > len(b):
        a, b = b, a
    return sum(w * b[t] for t, w in a.items() if t in b)


def _translated(text: str) -> str:
    """Русский источник приводится к тому же языку, что и заявка."""
    if not _CYRILLIC.search(text):
        return text
    from patentforge.core.translate import to_patent_english

    try:
        return to_patent_english(text).text
    except Exception:  # noqa: BLE001  — мера не должна ронять сборку документа
        return text


@dataclass
class SourceMatch:
    """Результат по одному исходному файлу."""

    file: str
    similarity_to_patent: float
    best_section: Optional[str]
    best_section_similarity: float
    top_terms: List[str]
    tokens: int

    def as_dict(self) -> Dict:
        return {
            "файл": self.file,
            "сходство_с_заявкой": round(self.similarity_to_patent, 3),
            "ближайший_раздел": self.best_section,
            "сходство_с_разделом": round(self.best_section_similarity, 3),
            "общие_термины": self.top_terms,
            "слов_в_файле": self.tokens,
        }


def compare_sources_to_patent(
    sources: Sequence[Tuple[str, str]],
    sections: Sequence[Tuple[str, str]],
) -> Dict:
    """Сходство каждого исходного файла с заявкой и с её разделами.

    sources — пары (имя файла, его текст); sections — пары (название раздела,
    его текст). Возвращает словарь для отчёта JSON.
    """
    if not sources or not sections:
        return {"файлы": [], "порог": 0.1, "метод": "TF-IDF (sublinear tf, smooth idf, L2), косинус"}

    docs: List[Document] = [
        Document(name, "source", tokenize(_translated(text)))
        for name, text in sources
        if text.strip()
    ] + [Document(name, "section", tokenize(text)) for name, text in sections]
    empty = [name for name, text in sources if not text.strip()]
    _vectorize(docs)

    src_docs = [d for d in docs if d.kind == "source"]
    sec_docs = [d for d in docs if d.kind == "section"]

    whole_tokens: List[str] = []
    for d in sec_docs:
        whole_tokens.extend(d.tokens)
    whole = Document("__patent__", "section", whole_tokens)
    _vectorize(list(docs) + [whole])

    results: List[SourceMatch] = []
    for d in src_docs:
        per_section = [(s.key, cosine(d.vector, s.vector)) for s in sec_docs]
        best = max(per_section, key=lambda x: x[1]) if per_section else (None, 0.0)
        shared = sorted(
            ((t, w * whole.vector.get(t, 0.0)) for t, w in d.vector.items() if t in whole.vector),
            key=lambda x: -x[1],
        )
        results.append(
            SourceMatch(
                file=d.key,
                similarity_to_patent=cosine(d.vector, whole.vector),
                best_section=best[0],
                best_section_similarity=best[1],
                top_terms=[t for t, _ in shared[:8]],
                tokens=len(set(d.tokens)),
            )
        )
    results.sort(key=lambda r: -r.similarity_to_patent)
    # Низкое сходство у таблицы активности и у SDF — норма, а не потеря:
    # численные IC50 в заявке превращаются в категории A-D, а структуры —
    # в рисунки, и в текст их лексика попасть не может. Предупреждение
    # оставлено только для текстовых источников.
    weak = [
        r.file
        for r in results
        if r.similarity_to_patent < 0.1
        and Path(r.file).suffix.lower() in {".docx", ".txt", ".md"}
    ]
    return {
        "метод": "TF-IDF (sublinear tf, smooth idf, L2-норма), косинусная мера",
        "порог": 0.1,
        "файлы": [r.as_dict() for r in results],
        "слабо_отражены": weak,
        "без_текста": empty,
        "среднее_сходство": round(
            sum(r.similarity_to_patent for r in results) / len(results), 3
        ),
    }


def section_texts(draft) -> List[Tuple[str, str]]:
    """Текст каждого раздела проекта заявки одной строкой."""
    out: List[Tuple[str, str]] = []
    for section in draft.sections:
        parts: List[str] = []
        for block in section.blocks:
            text = getattr(block, "text", "") or ""
            if text:
                parts.append(text)
            for row in getattr(block, "rows", []) or []:
                parts.append(" ".join(str(c) for c in row))
        if parts:
            out.append((section.title, "\n".join(parts)))
    claims = []
    for claim in getattr(draft, "claims", []) or []:
        claims.append(getattr(claim, "text", "") or "")
    if claims:
        out.append(("CLAIMS", "\n".join(claims)))
    return out


def source_texts(paths: Sequence[Path]) -> List[Tuple[str, str]]:
    """Текст исходных файлов: DOCX, XLSX, SDF, TXT/MD."""
    out: List[Tuple[str, str]] = []
    for path in paths:
        try:
            text = _read_any(Path(path))
        except Exception:  # noqa: BLE001 — нечитаемый файл не должен ронять сборку
            continue
        if text and text.strip():
            out.append((Path(path).name, text))
        else:
            # Файл без извлекаемого текста (SDF без SD-тегов, книга из одних
            # картинок) всё равно должен быть виден в таблице: иначе входной
            # файл молча пропадает из отчёта.
            out.append((Path(path).name, ""))
    return out


def _read_any(path: Path) -> str:
    suffix = path.suffix.lower()
    if suffix == ".docx":
        from docx import Document as Docx

        doc = Docx(str(path))
        parts = [p.text for p in doc.paragraphs]
        for table in doc.tables:
            for row in table.rows:
                parts.extend(cell.text for cell in row.cells)
        return "\n".join(parts)
    if suffix in {".xlsx", ".xlsm"}:
        from openpyxl import load_workbook

        wb = load_workbook(str(path), data_only=True, read_only=True)
        parts: List[str] = []
        for sheet in wb.worksheets:
            for row in sheet.iter_rows(values_only=True):
                parts.append(" ".join(str(c) for c in row if c is not None))
        wb.close()
        return "\n".join(parts)
    if suffix in {".sdf", ".mol"}:
        # Блок координат атомов — это не текст: сравнение по нему даёт
        # сходство по числам «20 16 30» и ничего не значит. Берутся только
        # заголовки записей и SD-теги с их значениями.
        out: List[str] = []
        keep = False
        for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
            if line.startswith(">"):
                keep = True
                out.append(line.strip("> <>"))
                continue
            if line.startswith("$$$$") or not line.strip():
                keep = False
                continue
            if keep:
                out.append(line.strip())
        return "\n".join(out)
    if suffix in {".txt", ".md", ".csv", ".json"}:
        return path.read_text(encoding="utf-8", errors="ignore")
    return ""
