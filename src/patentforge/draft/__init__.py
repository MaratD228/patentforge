"""Сборка структуры документа заявки."""

from patentforge.draft.document import (
    Block,
    ClaimItem,
    PatentDraft,
    Section,
    TableBlock,
)
from patentforge.draft.builder import build_draft

__all__ = ["Block", "ClaimItem", "PatentDraft", "Section", "TableBlock", "build_draft"]
