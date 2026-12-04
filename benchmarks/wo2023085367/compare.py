"""Сверка результата PatentForge с эталоном по набору WO 2023/085367 A1.

Эталон — `ground_truth.json`: структуры, их обозначения и тот факт, что
численных значений активности в опубликованном тексте нет.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
sys.path.insert(0, str(ROOT / "src"))

from rdkit import Chem  # noqa: E402

from patentforge.pipeline import run_pipeline  # noqa: E402


def canon(smiles: str) -> str:
    mol = Chem.MolFromSmiles(smiles)
    return Chem.MolToSmiles(mol) if mol is not None else ""


def main() -> int:
    truth = json.loads((HERE / "ground_truth.json").read_text(encoding="utf-8"))
    expected = {c["label"]: canon(c["smiles"]) for c in truth["compounds"]}
    result = run_pipeline([str(HERE / "inputs")])
    compounds = result.dataset.compounds

    checks: list[tuple[bool, str, str]] = []

    checks.append(
        (len(compounds) == len(expected), "найдено 22 структуры", f"найдено {len(compounds)}")
    )

    got = {}
    for c in compounds:
        label = c.source_labels.get("исходное обозначение") or c.source_labels.get("исходный номер")
        got[str(label)] = canon(c.smiles)
    matched = sum(1 for k, v in expected.items() if got.get(k) == v)
    checks.append(
        (matched == len(expected), "структуры совпали с эталоном", f"совпало {matched} из {len(expected)}")
    )

    composite = [k for k in expected if "-" in k]
    kept = [k for k in composite if k in got]
    checks.append(
        (
            len(kept) == len(composite),
            "составные обозначения (1-1, 3-2, …) сохранены",
            f"{len(kept)} из {len(composite)}",
        )
    )

    numbers = sorted(c.number for c in compounds)
    checks.append(
        (numbers == list(range(1, len(compounds) + 1)), "сквозная нумерация 1..22", "")
    )

    with_synth = sum(1 for c in compounds if c.has_synthesis)
    checks.append(
        (with_synth == len(expected), "методика привязана к каждому соединению", f"{with_synth} из {len(expected)}")
    )

    values = [r.value for c in compounds for r in c.results if r.value is not None]
    checks.append(
        (not values, "активность не выдумана", f"найдено значений: {len(values)}")
    )

    for level, variant in result.markush.variants.items():
        m = variant.metrics
        checks.append(
            (
                m.coverage_matched == m.coverage_total,
                f"покрытие вариантом «{level}»",
                f"{m.coverage_matched}/{m.coverage_total}",
            )
        )

    errors = [i for i in result.report.issues if i.severity == "error"]
    checks.append((not errors, "ошибок валидации нет", f"ошибок {len(errors)}"))

    target = (result.dataset.assays[0].assay_id if result.dataset.assays else "")
    checks.append((target == "GCL", "мишень распознана как GCL", target or "не распознана"))

    print(f"\n{truth['patent']} — сверка с эталоном ({len(expected)} соединений)\n")
    ok = 0
    for passed, name, detail in checks:
        print(f"  {'OK  ' if passed else 'FAIL'}  {name:<48} {detail}")
        ok += bool(passed)
    print(f"\n  пройдено {ok} из {len(checks)}\n")
    print(
        f"  переменных позиций у инструмента: "
        f"{len(result.markush.ring_positions)} X, {len(result.markush.substituent_positions)} R"
    )
    return 0 if ok == len(checks) else 1


if __name__ == "__main__":
    raise SystemExit(main())
