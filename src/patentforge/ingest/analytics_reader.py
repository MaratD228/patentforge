"""Настройки аналитических приборов и методы хроматографии.

В материалах экспертной сессии условия ЖХ-МС вынесены в отдельный документ,
а в каждой методике синтеза стоит только пометка «старт градиента: 70% водной
фазы». Без связи этих двух мест заявка теряет описание аналитического метода, а
в тексте остаётся обрывок, который читателю ничего не говорит.

Варианты градиента нумеруются буквами в порядке появления: метод A, метод B.
Ключ связывания — начальный процент водной фазы, как и сказано в документе:
«В записях химиков смотрите начальный процент водной фазы».
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional

from patentforge.models import SourceRef
from patentforge.paths import resolve

# Пункт перечня вариантов: «1) Старт 70% воды с кислотой. …»
_VARIANT = re.compile(r"^\s*(\d)\s*[).]\s*(.+)$")
# Начальный процент водной фазы внутри варианта и внутри пометки в методике.
_START_PCT = re.compile(r"старт\w*\s*(?:градиента\s*[:：]?\s*)?(\d{1,3})\s*%", re.I)
_ANY_PCT = re.compile(r"(\d{1,3})\s*%")
# Пометка в тексте методики: «старт градиента: 70% водной фазы».
# «В обоих случаях 2,6 мин на прогон».
_RUN_TIME = re.compile(r"(\d+(?:[.,]\d+)?)\s*мин\w*\s+на\s+прогон", re.I)
GRADIENT_MARK = re.compile(
    r"[,;]?\s*старт\w*\s+градиента\s*[:：]?\s*(\d{1,3})\s*%\s*водн\w+\s+фаз\w+", re.I
)


@dataclass
class AnalyticalMethods:
    """Описание прибора и пронумерованные варианты градиента."""

    instrument: str = ""
    # начальный процент водной фазы -> буква метода
    letters: Dict[int, str] = field(default_factory=dict)
    # буква метода -> описание варианта
    descriptions: Dict[str, str] = field(default_factory=dict)
    # Общая длительность прогона, если она указана отдельно от вариантов.
    run_time: str = ""
    source: Optional[SourceRef] = None

    @property
    def empty(self) -> bool:
        return not self.descriptions

    def letter_for(self, percent: int) -> Optional[str]:
        return self.letters.get(percent)


def _paragraphs(path: Path) -> List[str]:
    if path.suffix.lower() == ".docx":
        import docx

        return [p.text.strip() for p in docx.Document(str(path)).paragraphs]
    return [line.strip() for line in path.read_text(encoding="utf-8").splitlines()]


def read_analytical_methods(path: str | Path) -> AnalyticalMethods:
    """Читает документ с настройками прибора и вариантами градиента."""
    fp = resolve(path)
    methods = AnalyticalMethods(source=SourceRef(file=fp.name))
    paras = [p for p in _paragraphs(fp) if p]
    if not paras:
        return methods

    variants: List[tuple[int, str]] = []
    other: List[str] = []
    for text in paras:
        m = _VARIANT.match(text)
        if m:
            body = m.group(2).strip()
            pct = _START_PCT.search(body) or _ANY_PCT.search(body)
            variants.append((int(pct.group(1)) if pct else -1, body))
            continue
        other.append(text)

    if not variants:
        return methods

    # Прибор и колонка — самый длинный абзац вне перечня: там перечислены
    # модель, колонка, температура, расход и состав фаз.
    body = [t for t in other if len(t) > 60]
    if body:
        methods.instrument = max(body, key=len)
    # Остальные абзацы — рабочие пояснения химику («В записях химиков смотрите
    # начальный процент водной фазы»). В заявку они не идут: это не параметр
    # метода. Берётся из них только длительность прогона.
    for text in other:
        m_time = _RUN_TIME.search(text)
        if m_time and not methods.run_time:
            methods.run_time = m_time.group(1).replace(",", ".")

    for i, (pct, text) in enumerate(variants):
        letter = chr(ord("A") + i)
        methods.descriptions[letter] = text
        if pct >= 0:
            methods.letters[pct] = letter
    return methods


def resolve_gradient_marks(text: str, methods: AnalyticalMethods, lang: str) -> str:
    """Заменяет пометку «старт градиента: 70% водной фазы» ссылкой на метод."""
    if methods.empty:
        return text

    def repl(m: "re.Match[str]") -> str:
        letter = methods.letter_for(int(m.group(1)))
        if letter is None:
            return m.group(0)
        return (
            f", LC-MS method {letter}"
            if lang == "en"
            else f", метод ЖХ-МС {letter}"
        )

    return GRADIENT_MARK.sub(repl, text)
