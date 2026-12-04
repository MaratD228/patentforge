"""Общие помощники тестов: путь к пакету и к данным кейса."""

from __future__ import annotations

import os
import sys
import unicodedata
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))


def _sibling_dir(prefix: str, env_var: str) -> Path | None:
    """Папка с материалами рядом с проектом, либо путь из переменной окружения.

    Абсолютных путей в тестах нет сознательно: материалы кейса в репозиторий
    не входят, и у каждого они лежат в своём месте. Сравнение имён идёт по
    форме NFC, потому что папки, созданные на macOS, хранят кириллическую «й»
    как два символа (NFD) и прямое сравнение строк их не находит.
    """
    override = os.environ.get(env_var)
    if override:
        path = Path(override).expanduser()
        return path if path.is_dir() else None
    parent = ROOT.parent
    if not parent.is_dir():
        return None
    target = unicodedata.normalize("NFC", prefix)
    for entry in sorted(os.listdir(parent)):
        if unicodedata.normalize("NFC", entry).startswith(target):
            candidate = parent / entry
            if candidate.is_dir():
                return candidate
    return None


def case_data_dir() -> Path | None:
    """Папка «Данные от компании». Переопределяется переменной PF_CASE_DATA."""
    return _sibling_dir("Данные от компании", "PF_CASE_DATA")


def expert_data_dir() -> Path | None:
    """Папка «Данные экспертной сессии». Переопределяется PF_EXPERT_DATA."""
    return _sibling_dir("Данные экспертной сессии", "PF_EXPERT_DATA")
