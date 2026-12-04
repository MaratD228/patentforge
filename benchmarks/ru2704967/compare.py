"""Сравнение результата PatentForge с эталоном RU 2704967 C1.

Проверяется не «похоже ли», а конкретные утверждения: найдены ли все соединения,
привязан ли выход к правильной структуре, не выдуманы ли отсутствующие данные,
и покрывает ли формула п. 1 оригинала все примеры.

Запуск: python3 benchmarks/ru2704967/compare.py
"""

from __future__ import annotations

import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent.parent / "src"))

from rdkit import Chem, RDLogger  # noqa: E402

RDLogger.DisableLog("rdApp.*")

from patentforge.pipeline import run_pipeline  # noqa: E402

GT = json.loads((HERE / "ground_truth.json").read_text(encoding="utf-8"))
BY_KEY = {c["inchikey"]: c for c in GT["соединения"]}


class Checks:
    def __init__(self) -> None:
        self.rows: list[tuple[str, bool, str]] = []

    def add(self, name: str, ok: bool, detail: str = "") -> None:
        self.rows.append((name, ok, detail))

    def report(self) -> int:
        width = max(len(n) for n, _, _ in self.rows)
        failed = 0
        for name, ok, detail in self.rows:
            mark = "OK  " if ok else "ПЛОХО"
            failed += not ok
            print(f"  {mark}  {name.ljust(width)}  {detail}")
        print(f"\n  пройдено {len(self.rows) - failed} из {len(self.rows)}")
        return failed


def claim1_x_position(mol: Chem.Mol) -> str:
    """Что стоит в позиции X имидазола: H, Cl, N или иное.

    П. 1 оригинала допускает только N, C-H и C-Cl. Позиция X — это соседний по
    кольцу с точкой присоединения атом C5 (второй сосед — кольцевой азот N3).
    Проверка нужна именно позиционная: родовое «алкил» пропустило бы метил
    в этой позиции, хотя п. 1 его не допускает.
    """
    core = Chem.MolFromSmarts("[#6]1(-[#6]2=[#7]-[#8]-[#6]-[#6]-2)[#7,#6][#7,#6][#7,#6][#7,#6]1")
    ring_info = mol.GetRingInfo()
    # Точка присоединения: ароматический атом пятичленного кольца, связанный
    # с sp2-углеродом изоксазолина.
    iso = mol.GetSubstructMatch(Chem.MolFromSmarts("[#6]1(-[#6])=[#7]-[#8]-[#6]-[#6]-1"))
    if not iso:
        return "ядро не найдено"
    c3 = iso[0]
    attach = next(
        (nb.GetIdx() for nb in mol.GetAtomWithIdx(c3).GetNeighbors()
         if nb.GetIsAromatic()), None
    )
    if attach is None:
        return "гетарил не найден"
    ring = next((r for r in ring_info.AtomRings() if attach in r and len(r) == 5), None)
    if ring is None:
        return "кольцо не найдено"
    carbons = [
        nb.GetIdx() for nb in mol.GetAtomWithIdx(attach).GetNeighbors()
        if nb.GetIdx() in ring and nb.GetSymbol() == "C"
    ]
    if not carbons:
        return "N"
    c5 = carbons[0]
    exo = [
        nb for nb in mol.GetAtomWithIdx(c5).GetNeighbors()
        if nb.GetIdx() not in ring
    ]
    if not exo:
        return "H"
    if len(exo) == 1 and exo[0].GetSymbol() == "Cl":
        return "Cl"
    return "C-" + "".join(sorted(a.GetSymbol() for a in exo))


def main() -> int:
    result = run_pipeline(paths=[str(HERE / "inputs")], variant="medium", validity_samples=200)
    ds = result.dataset
    c = Checks()

    # 1. Все соединения найдены и перенумерованы 1..N.
    found = {Chem.MolToInchiKey(Chem.MolFromSmiles(x.smiles)): x for x in ds.compounds}
    c.add("найдено 15 структур", len(ds.compounds) == 15, f"найдено {len(ds.compounds)}")
    c.add("все структуры совпали с эталоном", set(found) == set(BY_KEY),
          f"совпало {len(set(found) & set(BY_KEY))} из 15")
    c.add("сквозная нумерация 1..15",
          sorted(x.number for x in ds.compounds) == list(range(1, 16)))

    # 2. Выход и Т пл. привязаны к правильной структуре (здесь ловится сдвиг меток).
    wrong, missing = [], []
    for key, comp in found.items():
        want = BY_KEY[key]
        text = ""
        if comp.synthesis is not None:
            a = comp.synthesis.final_analytics
            text = " ".join(filter(None, [a.yield_text, a.mass_text, a.appearance]))
            text += " " + " ".join(s.text_ru for s in comp.synthesis.steps)
        if want["выход_процент"] is None:
            continue
        m = re.search(r"[Вв]ыход\s*(\d{1,3})\s*%", text)
        if not m:
            missing.append(want["метка_п2"])
        elif int(m.group(1)) != want["выход_процент"]:
            wrong.append(f"{want['метка_п2']}: {m.group(1)} вместо {want['выход_процент']}")
    c.add("выход привязан к правильной структуре", not wrong and not missing,
          ("; ".join(wrong) or "") + (f" нет выхода у {missing}" if missing else ""))

    # 3. У 1o данных нет — и они не выдуманы.
    key_1o = next(x["inchikey"] for x in GT["соединения"] if x["метка_п2"] == "1o")
    comp_1o = found.get(key_1o)
    body = ""
    if comp_1o is not None and comp_1o.synthesis is not None:
        body = " ".join(s.text_ru for s in comp_1o.synthesis.steps)
    c.add("у 1o выход не выдуман", "Выход" not in body or "не записаны" in body,
          f"№{comp_1o.number if comp_1o else '?'} в заявке")

    # 4. Численной активности нет — категории не выдуманы.
    cats = [r.category for x in ds.compounds for r in x.results if r.category]
    c.add("категории активности не выдуманы", not cats, f"найдено категорий: {len(cats)}")

    # 5. Формула Маркуша инструмента покрывает все 15 примеров.
    for level, v in result.markush.variants.items():
        c.add(f"покрытие вариантом «{level}»", v.metrics.coverage_matched == 15,
              f"{v.metrics.coverage_matched}/15")

    # 6. П. 1 оригинала: X только N, C-H или C-Cl.
    bad_x = []
    for key, comp in found.items():
        x = claim1_x_position(Chem.MolFromSmiles(comp.smiles))
        if x not in ("H", "Cl", "N"):
            bad_x.append(f"{BY_KEY[key]['метка_п2']}={x}")
    c.add("все структуры удовлетворяют п. 1 (X = N/C-H/C-Cl)", not bad_x, "; ".join(bad_x))

    # 7. Валидатор не должен выдавать ошибок.
    c.add("ошибок валидации нет", result.report.ok,
          f"ошибок {len(result.report.errors)}")

    print(f"\nRU 2704967 C1 — сверка с эталоном ({len(GT['соединения'])} соединений)\n")
    failed = c.report()
    print(f"\n  переменных позиций у инструмента: {len(result.markush.ring_positions)} X, "
          f"{len(result.markush.substituent_positions)} R; у патента: 1 X, 3 R (R1-R3)")
    return failed


if __name__ == "__main__":
    sys.exit(1 if main() else 0)
