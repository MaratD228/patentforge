"""Структура проекта заявки: разделы, блоки, пункты формулы."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import List, Optional, Tuple


@dataclass
class TableBlock:
    """Таблица с заголовками и строками."""

    caption: str
    headers: List[str]
    rows: List[List[str]]
    note: str = ""
    # Номер колонки, в которой лежит SMILES и которую экспорт рисует
    # структурой. В патенте соединение задаётся изображением структуры,
    # а не машинной строкой: в эталонном WO 2023/083285 таблица 1 —
    # это «Compound | Structure».
    structure_column: Optional[int] = None


@dataclass
class Block:
    """Элемент текста раздела.

    kind: paragraph | subheading | structure | table | list | note
    """

    kind: str
    text: str = ""
    smiles: str = ""
    caption: str = ""
    items: List[str] = field(default_factory=list)
    table: Optional[TableBlock] = None
    numbered: bool = True


@dataclass
class Section:
    """Раздел заявки."""

    key: str
    title: str
    blocks: List[Block] = field(default_factory=list)

    def para(self, text: str, numbered: bool = True) -> "Section":
        self.blocks.append(Block("paragraph", text=text, numbered=numbered))
        return self

    def sub(self, text: str) -> "Section":
        self.blocks.append(Block("subheading", text=text, numbered=False))
        return self

    def note(self, text: str) -> "Section":
        self.blocks.append(Block("note", text=text, numbered=False))
        return self

    def structure(self, smiles: str, caption: str) -> "Section":
        self.blocks.append(Block("structure", smiles=smiles, caption=caption, numbered=False))
        return self

    def table(self, table: TableBlock) -> "Section":
        self.blocks.append(Block("table", table=table, numbered=False))
        return self

    def bullets(self, items: List[str]) -> "Section":
        self.blocks.append(Block("list", items=items, numbered=False))
        return self


@dataclass
class ClaimItem:
    """Пункт формулы изобретения."""

    number: int
    text: str
    depends_on: List[int] = field(default_factory=list)
    independent: bool = True
    object_type: str = "compound"  # compound | composition | use | process
    # Структуры, которые печатаются внутри пункта: (подпись, SMILES).
    structures: List[Tuple[str, str]] = field(default_factory=list)


@dataclass
class PatentDraft:
    """Готовый к экспорту проект заявки."""

    title: str
    language: str = "en"
    applicant: str = ""
    inventors: List[str] = field(default_factory=list)
    ipc_codes: List[str] = field(default_factory=list)
    abstract: str = ""
    sections: List[Section] = field(default_factory=list)
    claims: List[ClaimItem] = field(default_factory=list)
    markush_report_rows: List[List[str]] = field(default_factory=list)
    similarity_rows: List[List[str]] = field(default_factory=list)
    smiles_rows: List[List[str]] = field(default_factory=list)
    renumbering_rows: List[List[str]] = field(default_factory=list)
    notes: List[str] = field(default_factory=list)
    translation_stats: dict = field(default_factory=dict)

    def section(self, key: str) -> Optional[Section]:
        for s in self.sections:
            if s.key == key:
                return s
        return None

    @property
    def independent_claims(self) -> List[ClaimItem]:
        return [c for c in self.claims if c.independent]
