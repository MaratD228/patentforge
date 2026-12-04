"""Безопасная работа с путями.

В материалах кейса папки созданы на macOS, где кириллическая «й» записана в форме
NFD (и + U+0306). Литерал в коде на Linux обычно имеет форму NFC, и такой путь
не находится. Поэтому любой путь сопоставляем с содержимым файловой системы по
нормализованному имени, а не по байтам литерала.
"""

from __future__ import annotations

import os
import unicodedata
from pathlib import Path
from typing import Iterable, Optional


def _nfc(text: str) -> str:
    return unicodedata.normalize("NFC", text)


def resolve(path: str | os.PathLike[str]) -> Path:
    """Возвращает реально существующий путь, сопоставляя имена по форме NFC."""
    p = Path(path)
    if p.exists():
        return p

    parts = p.parts
    if not parts:
        return p

    current = Path(parts[0]) if p.is_absolute() else Path(".")
    for part in parts[1:] if p.is_absolute() else parts:
        candidate = current / part
        if candidate.exists():
            current = candidate
            continue
        target = _nfc(part)
        found: Optional[Path] = None
        try:
            for entry in os.listdir(current):
                if _nfc(entry) == target:
                    found = current / entry
                    break
        except OSError:
            return p
        if found is None:
            return p
        current = found
    return current


# Папки, в которые заходить не нужно: результаты работы самого инструмента и
# служебные каталоги окружений и систем контроля версий.
_SKIP_DIRS = {
    "output", "out", "__pycache__", ".git", ".venv", "venv",
    "node_modules", ".idea", ".ipynb_checkpoints",
}


def find_files(
    directory: str | os.PathLike[str],
    suffixes: Iterable[str],
    *,
    recursive: bool = True,
) -> list[Path]:
    """Файлы каталога с указанными расширениями, без служебных macOS-файлов.

    Обход рекурсивный. Материалы экспертной сессии приходят деревом папок
    («Химия», «Биология», «Доклиника», «Аналитика»), и при обходе на один
    уровень инструмент не находил вообще ничего: запуск падал с сообщением
    «нет ни одного SDF со структурами», хотя SDF лежал в подпапке.
    """
    root = resolve(directory)
    if not root.is_dir():
        return []
    wanted = {s.lower() if s.startswith(".") else "." + s.lower() for s in suffixes}
    out: list[Path] = []
    for entry in sorted(os.listdir(root)):
        if entry.startswith("._") or entry == ".DS_Store":
            continue
        fp = root / entry
        if fp.is_file() and fp.suffix.lower() in wanted:
            out.append(fp)
        elif recursive and fp.is_dir() and entry.lower() not in _SKIP_DIRS:
            out.extend(find_files(fp, suffixes, recursive=True))
    return out
