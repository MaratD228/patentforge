"""Построение формулы Маркуша и её метрики."""

import json
import unittest
from pathlib import Path

from tests._common import ROOT  # noqa: F401

from patentforge.core.markush import build_markush
from patentforge.core.substituents import classify, describe_fragment, generalize
from patentforge.models import Compound

SERIES = [
    "c1ccc(C)cc1C(=O)OC",
    "c1ccc(CC)cc1C(=O)OC",
    "c1ccc(CCC)cc1C(=O)OC",
    "c1ccc(C(C)C)cc1C(=O)OC",
]


def _compounds():
    return [Compound(number=i + 1, smiles=s) for i, s in enumerate(SERIES)]


class TestSubstituents(unittest.TestCase):
    def test_known_fragments_get_names(self) -> None:
        self.assertEqual(describe_fragment("[*]C"), "methyl")
        self.assertEqual(describe_fragment("[*]C(F)(F)F"), "trifluoromethyl")
        self.assertEqual(describe_fragment("[*]=O"), "oxo")

    def test_alkyls_classify_into_one_class(self) -> None:
        self.assertEqual(classify("[*]C").name_en, classify("[*]CC").name_en)

    def test_generalization_levels_differ(self) -> None:
        # Хлор и бром — половина класса галогенов, обобщение обосновано.
        observed = ["[*]Cl", "[*]Br"]
        narrow = generalize(observed, "narrow")
        medium = generalize(observed, "medium")
        broad = generalize(observed, "broad")
        self.assertEqual(sum(c.size for c in narrow), 2)
        self.assertGreater(sum(c.size for c in medium), sum(c.size for c in narrow))
        self.assertGreaterEqual(sum(c.size for c in broad), sum(c.size for c in medium))

    def test_medium_does_not_claim_a_class_shown_by_two_members(self) -> None:
        # Метил и этил — 2 группы из 33 в классе «C1-C6 алкил». Средний
        # вариант перечисляет их поимённо: иначе пункт притязает на 31
        # неподтверждённую альтернативу (п. 53 Правил). Широкий вариант
        # обобщает сознательно — это его назначение.
        medium = generalize(["[*]C", "[*]CC"], "medium")
        self.assertEqual(sum(c.size for c in medium), 2)
        self.assertGreater(sum(c.size for c in generalize(["[*]C", "[*]CC"], "broad")), 2)

    def test_single_example_is_not_generalized_in_medium(self) -> None:
        # Один пример в классе не даёт права обобщать (порог min_examples_for_class).
        medium = generalize(["[*]C"], "medium", min_examples_for_class=2)
        self.assertEqual(sum(c.size for c in medium), 1)


class TestMarkush(unittest.TestCase):
    def setUp(self) -> None:
        self.model = build_markush(_compounds(), validity_samples=120)

    def test_core_covers_all_inputs(self) -> None:
        for variant in self.model.variants.values():
            self.assertEqual(variant.metrics.coverage_matched, len(SERIES))
            self.assertEqual(variant.metrics.coverage_pct, 100.0)

    def test_three_variants_are_built(self) -> None:
        self.assertEqual(set(self.model.variants), {"narrow", "medium", "broad"})

    def test_narrow_is_limited_to_observed_combinations(self) -> None:
        narrow = self.model.variants["narrow"]
        self.assertTrue(narrow.enumerated_only)
        self.assertLessEqual(narrow.metrics.space_size, len(SERIES))
        self.assertEqual(narrow.metrics.empty_alternatives, [])
        self.assertEqual(narrow.metrics.validity_pct, 100.0)

    def test_broad_covers_more_space_than_narrow(self) -> None:
        self.assertGreater(
            self.model.variants["broad"].metrics.space_size,
            self.model.variants["narrow"].metrics.space_size,
        )

    def test_broad_reports_unsupported_alternatives(self) -> None:
        broad = self.model.variants["broad"]
        self.assertGreater(len(broad.metrics.empty_alternatives), 0)

    def test_support_lists_real_compound_numbers(self) -> None:
        medium = self.model.variants["medium"]
        supported = [s for s in medium.metrics.support if s.supported]
        self.assertTrue(supported)
        for s in supported:
            for number in s.compounds:
                self.assertIn(number, range(1, len(SERIES) + 1))

    def test_definitions_are_produced_in_both_languages(self) -> None:
        variant = self.model.variants["medium"]
        self.assertTrue(variant.definition_lines_en())
        self.assertTrue(variant.definition_lines_ru())

    def test_formula_drawing_carries_variable_labels(self) -> None:
        from rdkit import Chem

        # Серия с вариацией атома кольца (бензол / пиридин) и заместителя.
        series = [
            Compound(number=1, smiles="Cc1ccc(C(=O)OC)cc1"),
            Compound(number=2, smiles="CCc1ccc(C(=O)OC)cn1"),
            Compound(number=3, smiles="c1ccc(C(=O)OC)cc1"),
        ]
        model = build_markush(series, validity_samples=40)
        self.assertTrue(model.ring_positions)
        mol = Chem.MolFromSmiles(model.formula_smiles)
        self.assertIsNotNone(mol)
        labels = {a.GetProp("atomLabel") for a in mol.GetAtoms() if a.HasProp("atomLabel")}
        for rp in model.ring_positions:
            self.assertIn(rp.label, labels)
        for sp in model.substituent_positions:
            self.assertIn(sp.label, labels)
        # Рисунок общей формулы не совпадает ни с одним конкретным соединением.
        canon = {Chem.CanonSmiles(c.smiles) for c in series}
        self.assertNotIn(Chem.MolToSmiles(mol), canon)

    def test_ring_definitions_do_not_reference_undefined_r_groups(self) -> None:
        import re

        series = [
            Compound(number=1, smiles="Cc1ccc(C(=O)OC)cc1"),
            Compound(number=2, smiles="CCc1ccc(C(=O)OC)cn1"),
            Compound(number=3, smiles="c1ccc(C(=O)OC)cc1"),
        ]
        model = build_markush(series, validity_samples=40)
        variant = model.variants["medium"]
        defined = {sp.label for sp in variant.substituent_positions}
        for line in variant.definition_lines_en():
            if " is " not in line:
                # Оговорки о совместимости переменных и о валентности
                # определениями позиций не являются.
                continue
            for ref in re.findall(r"\bC?(R\d+)\b", line.split(" is ", 1)[1]):
                self.assertIn(ref, defined, line)

    def test_russian_definitions_are_grammatical_and_russian(self) -> None:
        import re

        variant = self.model.variants["narrow"]
        for line in variant.definition_lines_ru():
            self.assertNotIn("представляет собой отсутствует", line)
            # Имена заместителей — по-русски; латиница допустима только в метках и формулах.
            words = re.findall(r"[a-z]{3,}", line)
            self.assertEqual(words, [], line)

    def test_gem_substitution_is_counted(self) -> None:
        # На атоме-якоре от 0 до 2 метилов: метил, этил (якорь + метил), изопропил.
        series = [
            Compound(number=1, smiles="Cc1ccc(C(=O)OC)cc1"),
            Compound(number=2, smiles="CCc1ccc(C(=O)OC)cc1"),
            Compound(number=3, smiles="CC(C)c1ccc(C(=O)OC)cc1"),
        ]
        model = build_markush(series, validity_samples=60)
        gem = [sp for sp in model.substituent_positions if sp.max_count == 2]
        self.assertTrue(gem, [(sp.label, sp.max_count) for sp in model.substituent_positions])
        label = gem[0].label
        sp = [x for x in model.variants["medium"].substituent_positions if x.label == label][0]
        self.assertIn((), sp.choices)  # заместитель может отсутствовать
        self.assertIn(("*C", "*C"), sp.choices)
        line = [x for x in model.variants["medium"].definition_lines_en() if sp.label in x][0]
        self.assertIn("from 0 to 2", line)
        self.assertEqual(model.variants["medium"].metrics.validity_pct, 100.0)

    def test_two_compounds_minimum(self) -> None:
        with self.assertRaises(ValueError):
            build_markush([Compound(number=1, smiles=SERIES[0])])


if __name__ == "__main__":
    unittest.main()


class TestFormulaIsAlwaysCorrect(unittest.TestCase):
    """Формула Маркуша обязана охватывать все примеры и всегда собираться.

    Тест закрывает дефект, из-за которого в заявку попала формула
    с химической валидностью 18 %: замены целых колец описывались
    независимыми переменными атомами, и большинство допускаемых текстом
    пункта 1 сочетаний не давало существующей молекулы. Проверка идёт по
    четырём наборам (данные компании, экспертная сессия, RU 2704967,
    WO 2023/085367) и по всем трём вариантам формулы.
    """

    DATA = Path(__file__).resolve().parent / "data"

    def test_every_variant_covers_every_compound(self) -> None:
        for name in ("company", "expert", "ru", "wo"):
            path = self.DATA / f"markush_{name}.json"
            if not path.is_file():
                self.skipTest(f"нет набора {name}")
            smiles = json.loads(path.read_text(encoding="utf-8"))
            compounds = [Compound(number=i + 1, smiles=s) for i, s in enumerate(smiles)]
            model = build_markush(compounds, validity_samples=120)
            for key, variant in model.variants.items():
                with self.subTest(dataset=name, variant=key):
                    self.assertEqual(variant.metrics.uncovered, [])
                    self.assertEqual(
                        variant.metrics.coverage_matched, variant.metrics.coverage_total
                    )
                    self.assertEqual(variant.metrics.validity_pct, 100.0)
