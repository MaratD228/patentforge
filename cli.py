#!/usr/bin/env python3
"""Командная строка PatentForge.

Примеры:
  python cli.py --input "../Данные от компании" --out output/usp1 --variant medium
  python cli.py --input data/mols.sdf data/activity.xlsx data/synth.docx --out output/draft
  python cli.py --input "../Данные от компании" --compare-variants
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from patentforge.export.docx_exporter import DocxOptions  # noqa: E402
from patentforge.pipeline import load_config, run_pipeline, write_outputs  # noqa: E402


def main() -> int:
    parser = argparse.ArgumentParser(
        description="PatentForge — сборка проекта международной патентной заявки из лабораторных данных",
    )
    parser.add_argument(
        "--input",
        "-i",
        nargs="+",
        required=True,
        help="Файлы или папки с исходными материалами (SDF, XLSX/CSV, DOCX-записки)",
    )
    parser.add_argument("--out", "-o", default="output/draft", help="Префикс выходных файлов")
    parser.add_argument(
        "--variant",
        choices=["narrow", "medium", "broad"],
        default="medium",
        help="Вариант формулы Маркуша для независимого пункта (по умолчанию medium)",
    )
    parser.add_argument("--lang", choices=["en", "ru"], default="en", help="Язык документа")
    parser.add_argument(
        "--order",
        choices=["source", "potency"],
        default="source",
        help="Порядок перенумерации соединений",
    )
    parser.add_argument("--config", default=None, help="JSON-конфигурация (шкала категорий и пороги)")
    parser.add_argument("--applicant", default="", help="Заявитель")
    parser.add_argument("--inventors", nargs="*", default=[], help="Авторы")
    parser.add_argument("--title", default="", help="Название изобретения")
    parser.add_argument("--no-translate", action="store_true", help="Не переводить методики на английский")
    parser.add_argument(
        "--appendix-inside",
        action="store_true",
        help="Вложить протокол проверок в файл заявки (по умолчанию он пишется отдельным файлом)",
    )
    parser.add_argument("--no-structures", action="store_true", help="Не вставлять изображения структур")
    parser.add_argument(
        "--compare-variants",
        action="store_true",
        help="Только сравнить три варианта формулы Маркуша и выйти, без записи документа",
    )
    parser.add_argument("--validity-samples", type=int, default=400, help="Сколько комбинаций проверять на валидность")
    parser.add_argument("--mcs-timeout", type=int, default=120, help="Лимит времени поиска MCS, с")
    parser.add_argument(
        "--llm-polish",
        action="store_true",
        help="Литературная правка методик через LLM (нужен OPENAI_API_KEY или ANTHROPIC_API_KEY). "
        "Числа проверяются: правка с изменённым числом отклоняется",
    )
    parser.add_argument("--llm-provider", choices=["auto", "openai", "anthropic"], default="auto")
    parser.add_argument("--llm-model", default=None, help="Имя модели LLM")
    parser.add_argument("--strict", action="store_true", help="Ненулевой код возврата при ошибках валидации")

    args = parser.parse_args()

    try:
        result = run_pipeline(
            paths=args.input,
            variant=args.variant,
            language=args.lang,
            order=args.order,
            config=load_config(args.config),
            applicant=args.applicant,
            inventors=args.inventors,
            title=args.title,
            translate_procedures=not args.no_translate,
            validity_samples=args.validity_samples,
            mcs_timeout=args.mcs_timeout,
            llm_polish=args.llm_polish,
            llm_provider=args.llm_provider,
            llm_model=args.llm_model,
        )
    except Exception as exc:  # noqa: BLE001
        print(f"ОШИБКА: {exc}", file=sys.stderr)
        return 2

    print("=== ВХОДНЫЕ МАТЕРИАЛЫ ===")
    for line in result.inputs.describe():
        print("  " + line)

    print("\n=== СОПОСТАВЛЕНИЕ И НУМЕРАЦИЯ ===")
    for line in result.dataset.ingest_log:
        print("  - " + line)

    m = result.markush
    print("\n=== ФОРМУЛА МАРКУША ===")
    print(f"  ядро: {m.mcs_atoms} атомов, режим {m.mcs_mode}")
    print(f"  переменных атомов кольца: {len(m.ring_positions)}; R-позиций: {len(m.substituent_positions)}")
    for w in m.warnings:
        print(f"  ! {w}")
    header = f"  {'вариант':<28}{'покрытие':>12}{'простр-во':>14}{'/примеры':>11}{'пустые':>16}{'валидность':>12}"
    print(header)
    for level, v in m.variants.items():
        mm = v.metrics
        mark = " <-" if level == result.selected_variant else ""
        validity = "—" if mm.validity_pct is None else f"{mm.validity_pct}%"
        print(
            f"  {v.title_ru:<28}{mm.coverage_pct:>11}%{mm.space_size:>14,}"
            f"{mm.space_per_example:>10.0f}x{len(mm.empty_alternatives):>8}/{len(mm.support):<7}"
            f"{validity:>12}{mark}"
        )

    print("\n=== ВАЛИДАЦИЯ ===")
    print("  " + result.report.summary())
    for issue in result.report.issues:
        print(f"  {issue}")
        if issue.hint:
            print(f"      подсказка: {issue.hint}")
    if result.claim_problems:
        print("\n=== ЗАМЕЧАНИЯ К ФОРМУЛЕ ИЗОБРЕТЕНИЯ ===")
        for line in result.claim_problems:
            print("  - " + line)
    else:
        print("\n  Формальных замечаний к формуле изобретения нет.")

    if args.compare_variants:
        return 0

    paths = write_outputs(
        result,
        args.out,
        docx_options=DocxOptions(
            include_appendix=args.appendix_inside,
            include_structures=not args.no_structures,
        ),
    )
    for note in result.draft.notes:
        print(f"\n  {note}")

    print("\n=== ФАЙЛЫ ===")
    for key, path in paths.items():
        print(f"  {key:<10} {path}")
    print(f"\n  пунктов формулы: {len(result.draft.claims)} "
          f"(независимых {len(result.draft.independent_claims)})")

    if args.strict and not result.report.ok:
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
