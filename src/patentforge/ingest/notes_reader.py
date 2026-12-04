"""Чтение лабораторных записок (.docx/.md/.txt).

Записка синтетика в кейсе — текст от первого лица, разбитый на блоки
«Соединение N», где общие промежуточные стадии дословно повторяются у каждого
соединения. Парсер разбивает её по соединениям, вытаскивает аналитику и
находит повторяющиеся стадии, чтобы вынести их в общую схему синтеза.
"""

from __future__ import annotations

import hashlib
import re
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

from patentforge.core.labels import label_sort_key, normalize_label
from patentforge.models import Analytics, Assay, SourceRef, SynthesisProcedure, SynthesisStep
from patentforge.paths import resolve

# Заголовок примера: «Соединение 12», «Соединение 1a», «Compound 3b».
_COMPOUND_HEADER = re.compile(
    r"^\s*(?:соединение|compound|пример|example)\s*[№#]?\s*"
    r"(\d{1,3}(?:\s*-\s*\d{1,3})?\s*[A-Za-zА-Яа-я]{0,2})\s*$",
    re.I,
)
_LCMS = re.compile(
    r"(LC[–\-—]?MS|ЖХ[–\-—]?МС|LCMS)\s*[:：]?\s*(.+?)(?=\s*(?:[¹1]H\s*(?:ЯМР|NMR))|$)",
    re.I,
)
_NMR = re.compile(r"(¹H\s*ЯМР|1H\s*ЯМР|¹H\s*NMR|1H\s*NMR)\s*(.+)", re.I)
# «Название: …» в документе на одно соединение — готовое название по ИЮПАК.
_IUPAC_NAME = re.compile(r"^\s*(?:название|наименование|name)\s*[:：]\s*(.+)$", re.I)
# Записка прямо сообщает, что методики для соединения нет.
_NO_RECORDS = re.compile(
    r"(не нашёл|не нашел|записей нет|отсутству\w+ запис|no records?)", re.I
)
_YIELD = re.compile(r"выход\s*([0-9]{1,3})\s*%", re.I)
_MASS = re.compile(r"получил\s+([0-9]+[.,]?[0-9]*)\s*(мг|г)\b", re.I)
_APPEARANCE = re.compile(r"в виде ([^.,;]{3,60})", re.I)

# Фразы, которыми записка сама отмечает дефекты первоисточника.
_HEDGE_PATTERNS = [
    (re.compile(r"не указан[аоы]?", re.I), "в исходной записи не указан параметр"),
    (re.compile(r"указанн?[ыоа][мй]? в исходной записи", re.I), "идентификация продукта в исходной записи под вопросом"),
    (re.compile(r"приведённый выход|приведенный выход", re.I), "выход приведён по исходной записи без проверки"),
    (re.compile(r"дополнительно не очищал", re.I), "продукт использован без дополнительной очистки"),
]


def _paragraphs(path: Path) -> List[str]:
    if path.suffix.lower() == ".docx":
        import docx

        doc = docx.Document(str(path))
        return [p.text for p in doc.paragraphs]
    text = path.read_text(encoding="utf-8", errors="replace")
    return text.splitlines()


def read_text(path: str | Path) -> str:
    """Весь текст документа одной строкой. Нужен для разбора по содержимому."""
    return "\n".join(_paragraphs(resolve(path)))


def _extract_analytics(text: str) -> Analytics:
    a = Analytics()
    m = _LCMS.search(text)
    if m:
        a.lcms = m.group(2).strip().rstrip(".")
    m = _NMR.search(text)
    if m:
        a.nmr = (m.group(1) + " " + m.group(2)).strip().rstrip(".")
    m = _YIELD.search(text)
    if m:
        a.yield_text = m.group(1) + "%"
    m = _MASS.search(text)
    if m:
        a.mass_text = f"{m.group(1)} {m.group(2)}"
    m = _APPEARANCE.search(text)
    if m:
        a.appearance = m.group(1).strip()
    return a


def _norm_for_hash(text: str) -> str:
    return re.sub(r"\s+", " ", text.strip().lower())


_ANALYTICS_TAIL = re.compile(r"(LC[\u2013-]MS|\u00b9H\s*(?:\u042f\u041c\u0420|NMR))")


def fact_signature(text: str) -> Tuple[str, ...]:
    """Набор числовых фактов стадии: навески, объёмы, температуры, время, выход.

    Записка синтетика пересказывает одну и ту же стадию разными словами
    («очистил колоночной хроматографией на силикагеле, используя...» и
    «очистил на силикагеле, элюент — ...»), поэтому сравнение по тексту
    такие повторы не ловит. Числа при этом совпадают до последней цифры.
    Аналитический хвост (LC-MS, ЯМР) отбрасывается: он есть не у всех
    вариантов одной и той же стадии.
    """
    body = _ANALYTICS_TAIL.split(text, maxsplit=1)[0]
    return tuple(sorted(re.findall(r"\d+[,.]?\d*", body)))


def dedupe_steps(steps: Sequence[SynthesisStep]) -> List[SynthesisStep]:
    """Схлопывает стадии с одинаковым набором фактов, оставляя полный вариант."""
    best: Dict[Tuple[str, ...], SynthesisStep] = {}
    order: List[Tuple[str, ...]] = []
    for step in steps:
        key = fact_signature(step.text_ru)
        if not key:
            key = (_norm_for_hash(step.text_ru),)
        if key not in best:
            best[key] = step
            order.append(key)
        elif len(step.text_ru) > len(best[key].text_ru):
            # из двух пересказов оставляем тот, где больше данных
            best[key] = step
    return [best[k] for k in order]


# Заголовок стадии в документе на одно соединение: «Стадия 7. Получение …».
_STAGE_HEADER = re.compile(r"^\s*(?:стади[яи]|stage|step)\s*\d+\s*[.．:]", re.I)


def _group_stages(texts: Sequence[str]) -> List[str]:
    """Собирает абзацы одной стадии в один шаг.

    В документе на соединение стадия разбита на три абзаца: заголовок
    «Стадия 7. Получение …», сам текст и «Аналитика: …». Каждый абзац
    считался отдельным шагом, поэтому одна стадия попадала в заявку как три
    «промежуточных продукта», а в примере оставался заголовок стадии без
    методики — её текст уезжал в общий список.

    Если заголовков стадий в документе нет (сводная записка синтетика, где
    абзац и есть стадия), группировка ничего не меняет.
    """
    if not any(_STAGE_HEADER.match(t) for t in texts):
        return list(texts)
    grouped: List[str] = []
    current: List[str] = []
    for t in texts:
        if _STAGE_HEADER.match(t):
            if current:
                grouped.append("\n".join(current))
            current = [t]
        elif current:
            current.append(t)
        else:
            grouped.append(t)
    if current:
        grouped.append("\n".join(current))
    return grouped


def mark_shared_steps(
    procedures: Dict[str, SynthesisProcedure]
) -> List[SynthesisStep]:
    """Отмечает стадии, повторяющиеся у двух и более соединений, по всем записям.

    Внутри одной записки повторы считались и раньше. Но в материалах
    экспертной сессии на каждое соединение отдельный файл, и при подсчёте
    по файлу общих стадий не находилось ни одной: одна и та же первая стадия
    переписывалась в примеры 27 раз подряд.
    """
    counts: Dict[Tuple[str, ...], int] = {}
    for proc in procedures.values():
        seen = {fact_signature(s.text_ru) or (_norm_for_hash(s.text_ru),) for s in proc.steps}
        for key in seen:
            counts[key] = counts.get(key, 0) + 1

    shared: Dict[str, SynthesisStep] = {}
    for proc in procedures.values():
        for step in proc.steps:
            key = fact_signature(step.text_ru) or (_norm_for_hash(step.text_ru),)
            is_shared = counts.get(key, 0) >= 2
            step.is_shared_intermediate = is_shared
            step.shared_key = (
                hashlib.md5("|".join(key).encode()).hexdigest()[:10] if is_shared else None
            )
            if is_shared and step.shared_key not in shared:
                shared[step.shared_key] = step
    return dedupe_steps(list(shared.values()))


def read_synthesis_note(path: str | Path) -> Tuple[Dict[str, SynthesisProcedure], List[SynthesisStep]]:
    """Разбирает записку синтетика.

    Возвращает (методики по обозначению соединения, общие стадии).
    Общей считается стадия, дословно повторяющаяся у двух и более соединений.
    """
    fp = resolve(path)
    ref = SourceRef(file=fp.name)
    paras = [p.strip() for p in _paragraphs(fp)]

    blocks: Dict[str, List[str]] = {}
    current: Optional[str] = None
    intro: List[str] = []
    for text in paras:
        if not text:
            continue
        m = _COMPOUND_HEADER.match(text)
        if m:
            current = normalize_label(m.group(1))
            if current is None:
                continue
            blocks.setdefault(current, [])
            continue
        if current is None:
            intro.append(text)
        else:
            blocks[current].append(text)

    # Документ на одно соединение: заголовка «Соединение N» в нём нет, а
    # обозначение стоит первой строкой и повторяется в имени файла
    # («ABC0247.docx»). Без этого ни одна из 27 методик экспертной сессии
    # не находилась, и все соединения уходили в заявку без синтеза.
    if not blocks:
        head = next((p for p in paras if p), "")
        label = normalize_label(head) or normalize_label(fp.stem)
        if label:
            body = [p for p in paras if p]
            if body and normalize_label(body[0]) == label:
                body = body[1:]
            blocks[label] = body

    # Подсчёт повторов каждой стадии по всем соединениям.
    counts: Dict[str, int] = {}
    for texts in blocks.values():
        for t in set(_norm_for_hash(x) for x in texts):
            counts[t] = counts.get(t, 0) + 1

    procedures: Dict[str, SynthesisProcedure] = {}
    shared: Dict[str, SynthesisStep] = {}
    blocks = {number: _group_stages(texts) for number, texts in blocks.items()}
    counts = {}
    for texts in blocks.values():
        for t in set(_norm_for_hash(x) for x in texts):
            counts[t] = counts.get(t, 0) + 1

    for number, texts in sorted(blocks.items(), key=lambda kv: label_sort_key(kv[0])):
        proc = SynthesisProcedure(source_label=f"Соединение {number}", source=ref)
        # «Название: 3-(2-изопропилпиридин-3-ил)-…» — готовое название по ИЮПАК.
        # Раньше их в материалах не было и заголовки примеров строились из
        # брутто-формулы и молекулярной массы.
        rest: List[str] = []
        for t in texts:
            m_name = _IUPAC_NAME.match(t)
            if m_name and not proc.iupac_name:
                proc.iupac_name = m_name.group(1).strip()
                continue
            rest.append(t)
        texts = rest
        if _NO_RECORDS.search("\n".join(texts)):
            proc.missing_declared = True
            procedures[number] = proc
            continue
        if texts and not re.search(r"\d", texts[0][:40]):
            proc.summary_ru = texts[0]
        for t in texts:
            key = _norm_for_hash(t)
            is_shared = counts.get(key, 0) >= 2
            step = SynthesisStep(
                text_ru=t,
                analytics=_extract_analytics(t),
                is_shared_intermediate=is_shared,
                shared_key=hashlib.md5(key.encode()).hexdigest()[:10] if is_shared else None,
            )
            proc.steps.append(step)
            if is_shared and step.shared_key not in shared:
                shared[step.shared_key] = step
        # Аналитика самого целевого соединения — из последних абзацев блока.
        tail = "\n".join(texts[-2:])
        proc.final_analytics = _extract_analytics(tail)
        for pattern, message in _HEDGE_PATTERNS:
            if pattern.search("\n".join(texts)):
                proc.warnings.append(message)
        procedures[number] = proc

    return procedures, dedupe_steps(list(shared.values()))


# --- Записка биолога -------------------------------------------------------

_ASSAY_HINTS = [
    (
        "enzymatic",
        re.compile(r"(ферментативн|рекомбинантн|фермент|субстрат|флуоресценц|энзим)", re.I),
        "Biochemical assay",
        "Ферментативное испытание",
    ),
    (
        "cellular",
        re.compile(r"(клеточн|клетк|линии|планшет|жизнеспособн|люминесценц|культур)", re.I),
        "Cell proliferation assay",
        "Клеточное испытание",
    ),
]
_TARGET = re.compile(r"\b([A-Z][A-Za-z0-9]{1,9}(?:/[A-Z][A-Za-z0-9]{1,9})?)\b")
_CELL_LINE = re.compile(r"\b([A-Z]{2,6}-[A-Z]{0,3}-?\d{2,4}[A-Za-z]?)\b")
# Названия известных клеточных линий без дефисной формы: шаблон выше их не
# ловит, а мишенью заявки они быть не могут.
_CELL_LINE_NAMES = re.compile(
    r"^(HeLa|A549|MCF7|MCF-7|HEK|HEK293|CHO|Jurkat|K562|U2OS|U-2OS|HCT116|SW480)$",
    re.I,
)


def assay_modality(assay_id: str, text: str = "") -> str:
    """Тип испытания: biochemical, cellular, safety, pk или пустая строка.

    Нужен, чтобы отличить мишень от клеточной линии. Раньше типа не было, и
    название заявки строилось по первому попавшемуся идентификатору в верхнем
    регистре — им оказалась линия MDA-MB-436.
    """
    if _PK_NAME.search(assay_id):
        return "pk"
    if _SAFETY_NAME.search(assay_id):
        return "safety"
    if _CELL_LINE.match(assay_id.strip()) or _CELL_LINE_NAMES.match(assay_id.strip()):
        return "cellular"
    scores = {
        key: len(pattern.findall(text))
        for key, pattern, _, _ in _ASSAY_HINTS
    }
    if scores and max(scores.values()) > 0:
        best = max(scores, key=lambda k: scores[k])
        return "biochemical" if best == "enzymatic" else best
    return ""
_REFERENCE = re.compile(r"(?:референсн\w*|контрол\w*)[^.]*?\b([A-Z]{1,4}-?\d{2,4})\b", re.I)


# Служебные слова протокола: мишенью быть не могут.
_TARGET_STOP = {
    "Example", "Evaluation", "Pharmacological", "Assay", "Test", "Method",
    "Using", "Recombinant", "Human", "Buffer", "Compound", "Compounds",
    "Table", "Results", "Biology", "Experiment", "Reference", "Note",
    "Pos", "Neg", "ESI", "DMSO", "ATP", "BSA",
}


def _pick_target(text: str) -> str:
    """Название мишени из текста протокола.

    Предпочитается аббревиатура вида GCL, USP1, TYK2: заглавные буквы или
    цифра в составе. Раньше бралось первое слово с заглавной буквы, и мишенью
    становилось «Example» из «[Pharmacological Example 1]».
    """
    candidates = [m.group(1) for m in _TARGET.finditer(text)]
    candidates = [c for c in candidates if c not in _TARGET_STOP]
    if not candidates:
        return ""
    abbrev = [
        c for c in candidates
        if c.isupper() or any(ch.isdigit() for ch in c) or "/" in c
    ]
    pool = abbrev or candidates
    counts: Dict[str, int] = {}
    for c in pool:
        counts[c] = counts.get(c, 0) + 1
    order = {c: i for i, c in enumerate(pool)}
    # Частота одна не годится: в протоколе препарат сравнения упоминается не
    # реже мишени (на наборе WO 2023/085367 BSO встречается 20 раз, GCL — 15).
    # Решает соседство со словами, которые стоят только возле мишени.
    cue = re.compile(
        r"\b(?:ингибир\w*|inhibit\w*)\s+(?:of\s+|the\s+)?([A-Z][A-Za-z0-9/]{1,9})\b"
        r"|\b([A-Z][A-Za-z0-9/]{1,9})\s+(?:enzyme|kinase|receptor|protease|protein|"
        r"activity|inhibitory|фермент\w*|киназ\w*|рецептор\w*)",
        re.I,
    )
    cues: Dict[str, int] = {}
    for m in cue.finditer(text):
        name = m.group(1) or m.group(2)
        if name in counts:
            cues[name] = cues.get(name, 0) + 1
    return max(counts, key=lambda c: (cues.get(c, 0), counts[c], -order[c]))


# Слова в имени файла, которые не называют испытание.
_FILENAME_NOISE = re.compile(
    r"^(методик\w*|метод\w*|протокол\w*|protocol|method|записк\w*|заметк\w*|note|notes|"
    r"биолог\w*|biolog\w*|синтетик\w*|результат\w*|results?|данн\w*|\(\d+\)|\d+)$",
    re.I,
)
_PUBLICATION_CODE = re.compile(r"^[A-Za-z]{0,3}\d{5,}[A-Za-z]?\d*$")
_PK_NAME = re.compile(r"^(pk|фк|фармакокинетик\w*|pharmacokinetic\w*)$", re.I)
# Испытание безопасности: своя шкала (мкМ) и свой раздел заявки.
_SAFETY_NAME = re.compile(r"(herg|кардиотокс|cardiotox)", re.I)


def _assay_name_from_filename(stem: str) -> str:
    """Название испытания из имени файла: «hERG_методика» -> «hERG»."""
    tokens = [t for t in re.split(r"[_\s\-]+", stem.strip()) if t]
    tokens = [t for t in tokens if not _FILENAME_NOISE.match(t)]
    # Номер публикации в имени файла («Biology note WO2023085367») названием
    # испытания не является: иначе мишенью заявки становился сам номер.
    tokens = [t for t in tokens if not _PUBLICATION_CODE.match(t)]
    return " ".join(tokens)


def _assay_title(name: str, text: str, lang: str) -> str:
    """Заголовок биологического примера по названию испытания."""
    if _PK_NAME.search(name):
        return "Pharmacokinetics" if lang == "en" else "Фармакокинетика"
    if _SAFETY_NAME.search(name):
        return (
            f"{name} channel inhibition (whole-cell patch clamp)"
            if lang == "en"
            else f"Ингибирование канала {name} (patch clamp)"
        )
    for _key, pattern, title_en, title_ru in _ASSAY_HINTS:
        if pattern.search(text):
            base = title_en if lang == "en" else title_ru
            return f"{base} ({name})"
    return name


def read_bio_note(path: str | Path) -> List[Assay]:
    """Разбирает записку биолога на отдельные протоколы испытаний."""
    fp = resolve(path)
    ref = SourceRef(file=fp.name)
    paras = [p.strip() for p in _paragraphs(fp) if p.strip()]
    if not paras:
        return []

    # Отдельный документ на одно испытание: «hERG_методика.docx»,
    # «PK_методика.docx». Разбивать его на «ферментативное» и «клеточное»
    # нельзя: hERG разбирался на два протокола с именами «LogIC50» и
    # «cellular», и ни один не связывался с таблицей результатов.
    own = _assay_name_from_filename(fp.stem)
    if own:
        joined = "\n".join(paras)
        if _PK_NAME.search(own):
            role = "pk"
        elif _SAFETY_NAME.search(own):
            role = "safety"
        else:
            role = "efficacy"
        m_ref = _REFERENCE.search(joined)
        return [
            Assay(
                assay_id=own,
                title_en=_assay_title(own, joined, "en"),
                title_ru=_assay_title(own, joined, "ru"),
                protocol_ru=joined,
                reference_inhibitor=m_ref.group(1) if m_ref else None,
                source=ref,
                role=role,
                modality=assay_modality(own, joined),
            )
        ]

    buckets: Dict[str, List[str]] = {}
    for text in paras:
        best: Optional[str] = None
        best_score = 0
        for key, pattern, _, _ in _ASSAY_HINTS:
            score = len(pattern.findall(text))
            if score > best_score:
                best, best_score = key, score
        if best is None:
            best = next(iter(buckets), _ASSAY_HINTS[0][0])
        buckets.setdefault(best, []).append(text)

    assays: List[Assay] = []
    for key, _pattern, title_en, title_ru in _ASSAY_HINTS:
        texts = buckets.get(key)
        if not texts:
            continue
        joined = "\n".join(texts)
        subject = ""
        if key == "cellular":
            m = _CELL_LINE.search(joined)
            subject = m.group(1) if m else ""
        else:
            subject = _pick_target(joined)
        ref_inhib = None
        m = _REFERENCE.search(joined)
        if m:
            ref_inhib = m.group(1)
        assays.append(
            Assay(
                assay_id=subject or key,
                title_en=f"{title_en} ({subject})" if subject else title_en,
                title_ru=f"{title_ru} ({subject})" if subject else title_ru,
                protocol_ru=joined,
                reference_inhibitor=ref_inhib,
                source=ref,
                modality="biochemical" if key == "enzymatic" else key,
            )
        )
    return assays
