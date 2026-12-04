"""Сопоставление источников и сквозная перенумерация.

Главная проверка: номера присваиваются заново и не зависят от исходной
нумерации проекта. Для этого генерируются синтетические SDF и CSV, где
исходные номера намеренно перемешаны и не начинаются с единицы.
"""

import csv
import tempfile
import unittest
from pathlib import Path

from tests._common import ROOT  # noqa: F401

from rdkit import Chem

from patentforge.core.activity import CategoryScale
from patentforge.core.registry import build_dataset

SMILES = [
    "c1ccccc1C(=O)O",
    "c1ccccc1CC(=O)O",
    "c1ccc(Cl)cc1C(=O)O",
    "c1ccc(F)cc1C(=O)O",
]
# Исходные обозначения проекта: не 1..N, не по порядку.
ORIGINAL = [107, 42, 980, 7]


def _write_sdf(path: Path, numbers, with_activity: bool) -> None:
    writer = Chem.SDWriter(str(path))
    for smi, num in zip(SMILES, numbers):
        mol = Chem.MolFromSmiles(smi)
        mol.SetProp("Compound_No", str(num))
        if with_activity:
            mol.SetProp("TARGET_IC50_nM", {107: "12.0", 42: "800", 980: "5000", 7: ""}[num])
        writer.write(mol)
    writer.close()


class TestRegistry(unittest.TestCase):
    def setUp(self) -> None:
        self.tmp = Path(tempfile.mkdtemp(prefix="pf_test_"))

    def test_renumbering_is_independent_of_original_codes(self) -> None:
        sdf = self.tmp / "mols.sdf"
        _write_sdf(sdf, ORIGINAL, with_activity=True)
        ds = build_dataset(sdf_paths=[sdf], scale=CategoryScale.default())

        self.assertEqual([c.number for c in ds.compounds], [1, 2, 3, 4])
        # Порядок «source» сортирует по исходному номеру: 7, 42, 107, 980.
        self.assertEqual(
            [c.source_labels["исходный номер"] for c in ds.compounds],
            ["7", "42", "107", "980"],
        )
        self.assertTrue(any("номер изменился у 4" in line for line in ds.ingest_log))

    def test_duplicate_structures_across_files_are_merged(self) -> None:
        a = self.tmp / "a.sdf"
        b = self.tmp / "b.sdf"
        _write_sdf(a, ORIGINAL, with_activity=False)
        _write_sdf(b, ORIGINAL, with_activity=True)
        ds = build_dataset(sdf_paths=[a, b], scale=CategoryScale.default())

        self.assertEqual(len(ds.compounds), len(SMILES))
        self.assertTrue(any("Дедупликация" in line for line in ds.ingest_log))

    def test_activity_is_joined_from_table_by_original_number(self) -> None:
        sdf = self.tmp / "mols.sdf"
        _write_sdf(sdf, ORIGINAL, with_activity=False)
        table = self.tmp / "activity.csv"
        with open(table, "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(["№ соединения", "TARGET IC50, нМ"])
            for num, value in zip(ORIGINAL, ["12.0", "800", "5000", ""]):
                w.writerow([num, value])

        ds = build_dataset(sdf_paths=[sdf], table_paths=[table], scale=CategoryScale.default())
        by_original = {c.source_labels["исходный номер"]: c for c in ds.compounds}
        self.assertEqual(by_original["107"].results[0].value, 12.0)
        self.assertEqual(by_original["107"].results[0].category, "A")
        self.assertEqual(by_original["42"].results[0].category, "B")
        self.assertEqual(by_original["980"].results[0].category, "C")
        # Пустое значение не превращается в ноль и не получает категорию.
        self.assertIsNone(by_original["7"].results[0].value)
        self.assertIsNone(by_original["7"].results[0].category)

    def test_missing_structures_raise(self) -> None:
        with self.assertRaises(ValueError):
            build_dataset(sdf_paths=[])


if __name__ == "__main__":
    unittest.main()
