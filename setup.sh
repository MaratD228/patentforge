#!/usr/bin/env bash
# Установка PatentForge на macOS или Linux. Запуск:  bash setup.sh
set -euo pipefail

cd "$(dirname "$0")"

echo "=== PatentForge: установка ==="

# 1. Ищем подходящий Python: 3.12 -> 3.11 -> 3.10 -> python3.
PY=""
for candidate in python3.12 python3.11 python3.10 python3; do
  if command -v "$candidate" >/dev/null 2>&1; then
    version="$("$candidate" -c 'import sys; print("%d.%d" % sys.version_info[:2])')"
    major="${version%%.*}"
    minor="${version##*.}"
    if [ "$major" -eq 3 ] && [ "$minor" -ge 10 ]; then
      PY="$candidate"
      break
    fi
    [ -z "$PY" ] && PY="$candidate"
  fi
done

if [ -z "$PY" ]; then
  echo "[ОШИБКА] Python 3 не найден."
  echo "  macOS:  brew install python@3.12   (или скачайте с https://www.python.org/downloads/)"
  echo "  Ubuntu: sudo apt install python3 python3-venv"
  exit 1
fi

echo "[1/4] Python: $PY ($("$PY" --version 2>&1))"

# 2. Виртуальное окружение.
# Битое окружение от прерванной установки пересоздаём.
if [ -d .venv ] && [ ! -f .venv/bin/activate ]; then
  echo "[2/4] Нахожу незавершённое окружение .venv — пересоздаю"
  rm -rf .venv
fi

if [ ! -f .venv/bin/activate ]; then
  echo "[2/4] Создаю окружение .venv"
  if ! "$PY" -m venv .venv 2>/tmp/patentforge_venv.log; then
    rm -rf .venv
    echo
    echo "[ОШИБКА] Не удалось создать виртуальное окружение. Вывод:"
    sed 's/^/    /' /tmp/patentforge_venv.log
    echo
    echo "  На macOS модуль venv входит в Python — вероятно, выбран урезанный интерпретатор."
    echo "  Поставьте полноценный Python и повторите:"
    echo "      brew install python@3.12"
    echo "  На Debian/Ubuntu установите пакет venv:"
    echo "      sudo apt install python3-venv"
    exit 1
  fi
else
  echo "[2/4] Окружение .venv уже есть"
fi

# shellcheck disable=SC1091
source .venv/bin/activate

# 3. Зависимости.
# Веб-зависимости ставятся вместе с основными: без них не запускается
# web_server.py, то есть основной интерфейс продукта.
echo "[3/4] Устанавливаю зависимости (RDKit, python-docx, openpyxl, Pillow, FastAPI)"
python -m pip install --upgrade pip >/dev/null
python -m pip install -r requirements.txt
python -m pip install -r requirements-web.txt

# 4. Проверка.
echo "[4/4] Проверяю установку"
python -m unittest discover -s tests -t . 2>&1 | tail -3

cat <<'MSG'

=== Готово ===

Активировать окружение в новом терминале:
    source .venv/bin/activate

Запуск веб-интерфейса, затем откройте http://localhost:8000
    uvicorn web_server:app --port 8000

Запуск из командной строки на готовом наборе из репозитория:
    python cli.py --input benchmarks/ru2704967/inputs --out output/par2

Сверка с эталонами двух опубликованных патентов:
    python benchmarks/ru2704967/compare.py
    python benchmarks/wo2023085367/compare.py

MSG
