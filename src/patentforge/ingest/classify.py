"""Определение роли текстового документа по его содержимому.

Раньше роль текста определялась только по имени файла: в имени искались
«синтет»/«synth» или «биолог»/«bio». На материалах экспертной сессии это
развалилось полностью — там документы названы по коду соединения
(«ABC0247.docx»), а методики — «hERG_методика.docx», «PK_методика.docx»,
«LCMS.docx». Все 35 текстовых файлов уходили в «не распознано», и заявка
собиралась из одних структур, без единой методики и без единого результата.

Имя файла осталось первым признаком: на прежних наборах оно работало и менять
их поведение незачем. Если имя ничего не говорит, смотрим в текст.
"""

from __future__ import annotations

import re
from pathlib import Path
from typing import Optional

# Роли: synthesis — методика получения; bio — протокол испытания;
# analytics — настройки прибора; instructions — требования к заявке.
SYNTH_HINTS = ("синтет", "синтез", "synth", "chem", "хим")
BIO_HINTS = ("биолог", "bio", "assay", "протокол", "protocol")

# Заголовок стадии — самый надёжный признак методики получения.
_STAGE = re.compile(r"(?:^|\n)\s*(?:стади[яи]|stage|step)\s*\d", re.I)

# Строка, состоящая из одного обозначения соединения: «ABC0368», «Соединение 7».
_LABEL_ONLY = re.compile(
    r"^(?:соединени[ея]|compound|пример|example)?\s*"
    r"[A-Za-z]{0,6}[-_ ]?\d{1,4}(?:\s*-\s*\d{1,3})?[A-Za-z]{0,2}\s*$",
    re.I,
)

_MARKERS = {
    "instructions": (
        "в заявку", "в публичную заявку", "не раскрываем", "не выводить",
        "пронумеровать", "коллеги", "прочерк", "скрывать", "внутренние коды",
    ),
    "analytics": (
        "колонка", "элюент", "градиент", "прибор", "ацетонитрил",
        "расход", "муравьиной кислоты", "мин/прогон", "настройки",
    ),
    "bio": (
        "ic50", "клетк", "буфер", "инкубир", "планшет", "patch clamp",
        "крыс", "плазм", "субстрат", "лунк", "ингибирован", "культур",
        "референс", "мкм", "введени", "доза", "concentration", "assay",
    ),
    "synthesis": (
        "ммоль", "экстрагировали", "упарили", "перемешивали",
        "силикагел", "высушили", "рассол", "получено",
    ),
}


def _count(text: str, words) -> int:
    return sum(1 for w in words if w in text)


def classify_text(path: str | Path, text: str) -> Optional[str]:
    """Роль документа: synthesis, bio, analytics, instructions или None."""
    name = Path(path).name.lower()
    if any(h in name for h in BIO_HINTS):
        return "bio"
    if any(h in name for h in SYNTH_HINTS):
        return "synthesis"

    low = text.lower()
    # Документ на одно соединение, в котором методики нет: «ABC0368» и строка
    # «Записи о синтезе и аналитике по этому соединению пока не нашёл».
    # Такой файл тоже относится к синтезу: иначе факт отсутствия методики
    # нигде не фиксируется, а соединение молча остаётся без объяснения.
    first = next((ln.strip() for ln in text.splitlines() if ln.strip()), "")
    if len(text) < 600 and _LABEL_ONLY.match(first):
        return "synthesis"
    # Методика получения распознаётся по заголовкам стадий: они есть и в
    # документах на отдельное соединение, и в сводной записке синтетика.
    if _STAGE.search(text) or _count(low, _MARKERS["synthesis"]) >= 3:
        return "synthesis"
    scores = {role: _count(low, words) for role, words in _MARKERS.items()}
    # Требования заказчика короткие, поэтому порог ниже.
    if scores["instructions"] >= 2:
        return "instructions"
    if scores["analytics"] >= 3 and scores["analytics"] > scores["bio"]:
        return "analytics"
    if scores["bio"] >= 3:
        return "bio"
    return None
