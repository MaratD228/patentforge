"""Сквозной прогон на реальных материалах кейса.

Тест пропускается, если проект скопирован отдельно от папки «Данные от компании».
"""

import re
import tempfile
import unittest
from pathlib import Path

from tests._common import ROOT, case_data_dir  # noqa: F401

import docx

from patentforge.core.markush import describe_ring
from patentforge.pipeline import run_pipeline, write_outputs

DATA = case_data_dir()


@unittest.skipIf(DATA is None or not DATA.is_dir(), "Папка «Данные от компании» не найдена")
class TestEndToEnd(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.result = run_pipeline(paths=[str(DATA)], variant="medium", validity_samples=80)

    def test_all_fifteen_compounds_found_and_renumbered(self) -> None:
        compounds = self.result.dataset.compounds
        self.assertEqual(len(compounds), 15)
        self.assertEqual([c.number for c in compounds], list(range(1, 16)))

    def test_duplicate_sdf_files_are_deduplicated(self) -> None:
        # В папке два SDF с одними и теми же 15 структурами.
        self.assertEqual(len(self.result.inputs.sdf), 2)
        self.assertTrue(any("Дедупликация" in line for line in self.result.dataset.ingest_log))

    def test_activity_categories_match_reference_patent(self) -> None:
        # Категории эталонного патента WO 2023/083285 A1, таблица 2.
        expected = {1: "A", 2: "B", 3: "C", 5: "C", 6: "D", 8: "B", 10: "A", 11: "A", 12: "B"}
        by_number = {c.number: c for c in self.result.dataset.compounds}
        for number, category in expected.items():
            result = by_number[number].result_for("USP1/UAF1")
            self.assertIsNotNone(result, f"нет результата для соединения {number}")
            self.assertEqual(result.category, category, f"соединение {number}")

    def test_compounds_without_data_are_flagged_not_invented(self) -> None:
        by_number = {c.number: c for c in self.result.dataset.compounds}
        for number in (13, 14, 15):
            self.assertFalse(by_number[number].has_synthesis)
            self.assertFalse(by_number[number].has_any_activity)
        codes = [i.code for i in self.result.report.issues]
        self.assertIn("COMPOUND_WITHOUT_DATA", codes)

    def test_both_assay_protocols_recognised(self) -> None:
        ids = {a.assay_id for a in self.result.dataset.assays}
        self.assertIn("USP1/UAF1", ids)
        self.assertIn("MDA-MB-436", ids)

    def test_shared_intermediates_are_extracted(self) -> None:
        # Общий пиримидиновый фрагмент повторяется в записке у каждого соединения.
        self.assertGreater(len(self.result.dataset.shared_intermediates), 0)

    def test_markush_covers_every_compound(self) -> None:
        # Каркасная вариация 10, 11 и 15 описана переменным кольцом Y1, поэтому
        # определения переменных описывают все 15 соединений (Prompt.pdf §2).
        self.assertEqual(set(self.result.markush.scaffold_compounds), {10, 11, 15})
        self.assertTrue(self.result.markush.ring_variations)
        for variant in self.result.markush.variants.values():
            self.assertEqual(variant.metrics.core_matched, 15)
            self.assertEqual(variant.metrics.coverage_matched, 15)
            self.assertEqual(variant.metrics.uncovered, [])

    def test_scaffold_variation_is_a_formula_variable(self) -> None:
        # Каркасная вариация описана переменным кольцом в самой формуле (I),
        # а не отдельным независимым пунктом: лидеры 10 и 11 остаются в п. 1.
        variation = self.result.markush.ring_variations[0]
        named = {variation.name(frag): comps for frag, comps in variation.alternatives.items()}
        self.assertIn("cubane-1,4-diyl", named)
        self.assertEqual(sorted(named["cubane-1,4-diyl"]), [10, 11, 15])
        definitions = " ".join(
            self.result.markush.variants["medium"].definition_lines_en()
        )
        # Альтернативы кольца определяются рисунками с метками (Y1-a), (Y1-b)…:
        # кольцо с заместителями названием не описать, а определение обязано
        # быть однозначным.
        self.assertIn(f"{variation.label} is a group of formula", definitions)
        tag = variation.tag(
            next(f for f, c in variation.alternatives.items() if sorted(c) == [10, 11, 15])
        )
        self.assertIn(tag, definitions)
        # И отдельный зависимый пункт сужает формулу именно до этой альтернативы.
        texts = " ".join(c.text for c in self.result.draft.claims)
        self.assertIn(f"{variation.label} is the group of formula ({tag})", texts)

    def test_compound_numbers_are_collapsed_into_ranges(self) -> None:
        # «compounds 1, 2, 3, ... 12» в пункте нечитаемо; подряд идущие номера
        # сворачиваются в диапазон, а пара — остаётся перечислением.
        texts = " ".join(c.text for c in self.result.draft.claims)
        self.assertIn("compounds 1 to 12", texts)
        self.assertNotIn("10 to 11", texts)

    def test_scaffold_variation_detected(self) -> None:
        # Соединения 10, 11 и 15 несут мостиковый каркас вместо фенильного кольца.
        joined = " ".join(self.result.markush.warnings)
        self.assertIn("10", joined)
        self.assertIn("15", joined)

    def test_formula_i_is_a_generic_scaffold_not_compound_1(self) -> None:
        import re

        from rdkit import Chem

        from patentforge.export.render import structure_png

        m = self.result.markush
        mol = Chem.MolFromSmiles(m.formula_smiles)
        self.assertIsNotNone(mol)
        labels = {a.GetProp("atomLabel") for a in mol.GetAtoms() if a.HasProp("atomLabel")}
        self.assertEqual(
            labels,
            {rp.label for rp in m.ring_positions}
            | {sp.label for sp in m.substituent_positions}
            | {rv.label for rv in m.ring_variations},
        )
        # Переменное кольцо на рисунке — одна вершина с подписью Y_i: показать
        # на одном рисунке и бензол, и кубан нельзя.
        for rv in m.ring_variations:
            self.assertIn(rv.label, labels)
        self.assertNotEqual(Chem.MolToSmiles(mol), Chem.CanonSmiles(m.core_smiles))
        self.assertTrue(structure_png(m.formula_smiles))
        # Каждая R-группа, упомянутая в определениях, определена (раньше X4 is CR4 при R1..R3).
        variant = m.variants[self.result.selected_variant]
        defined = {sp.label for sp in variant.substituent_positions}
        for line in variant.definition_lines_en():
            if " is " not in line:
                # Оговорки о совместимости переменных и о валентности
                # определениями позиций не являются.
                continue
            for ref in re.findall(r"\bC?(R\d+)\b", line.split(" is ", 1)[1]):
                self.assertIn(ref, defined, line)

    def test_formula_i_dashes_only_variable_rings(self) -> None:
        from rdkit import Chem

        from patentforge.export.render import _prepare

        mol = _prepare(self.result.markush.formula_smiles)
        ri = mol.GetRingInfo()
        # Пунктир «одинарная или двойная» ставится только там, где в кольце
        # стоит переменный атом X. Кольцо, целиком перешедшее в переменную Y,
        # из формулы (I) исчезает, а неизменные кольца рисуются как есть.
        for atoms, bonds in zip(ri.AtomRings(), ri.BondRings()):
            variable = any(mol.GetAtomWithIdx(i).GetAtomicNum() == 0 for i in atoms)
            if not variable:
                continue
            self.assertTrue(
                all(mol.GetBondWithIdx(b).GetBondType() == Chem.BondType.AROMATIC for b in bonds),
                atoms,
            )

    def test_r3_isopropyl_is_described_as_gem_substitution(self) -> None:
        # У 11, 14 и 15 на месте метила пиразола — изопропил/этил: до двух R3 на атоме.
        gem = [sp for sp in self.result.markush.substituent_positions if sp.max_count > 1]
        self.assertTrue(gem)

    def test_abstract_does_not_overstate(self) -> None:
        # Реферат описывает сущность изобретения и не приписывает соединениям
        # данных, которых нет: у 13-15 нет ни синтеза, ни активности. Сводку по
        # числу примеров из реферата убрали как нетипичную для него (Правило 8
        # PCT), поэтому проверяется отсутствие завышающих утверждений.
        abstract = self.result.draft.abstract
        self.assertNotIn("each characterised", abstract)
        self.assertNotIn("15 compounds are exemplified", abstract)
        for overstated in ("all compounds", "every compound"):
            self.assertNotIn(overstated, abstract.lower())
        # Числа остаются в описании, где им место.
        summary = " ".join(
            b.text for b in self.result.draft.section("summary").blocks if b.text
        )
        with_synthesis = sum(1 for c in self.result.dataset.compounds if c.has_synthesis)
        self.assertLess(with_synthesis, 15)
        self.assertIn(str(with_synthesis), summary)

    def test_no_validation_errors_on_case_data(self) -> None:
        self.assertTrue(self.result.report.ok, self.result.report.summary())

    def test_outputs_are_written_and_parseable(self) -> None:
        out = Path(tempfile.mkdtemp(prefix="pf_e2e_")) / "draft"
        paths = write_outputs(self.result, out)
        self.assertTrue(paths["docx"].is_file())
        doc = docx.Document(str(paths["docx"]))
        text = "\n".join(p.text for p in doc.paragraphs)
        self.assertIn("CLAIMS", text)
        self.assertIn("USP1", text)
        # Рисунок формулы (I) в описании, по рисунку на каждый пример
        # осуществления и ещё раз формула (I) внутри пункта 1 формулы.
        worked = [c for c in self.result.dataset.compounds if c.has_synthesis or c.has_any_activity]
        in_claims = sum(len(c.structures) for c in self.result.draft.claims)
        # Помимо формулы (I) в описании и в пункте 1 печатаются рисунки
        # альтернатив переменных колец: определение «Y1 — группа формулы
        # (Y1-a)…» без рисунка нечитаемо.
        in_summary = sum(
            1 for b in self.result.draft.section("summary").blocks if b.kind == "structure"
        )
        # Плюс структура каждого соединения в таблице 1: в патенте соединение
        # задаётся изображением, а не строкой SMILES (эталонный WO 2023/083285,
        # таблица 1 — «Compound | Structure»).
        in_table = len(self.result.dataset.compounds)
        self.assertEqual(
            len(doc.inline_shapes), 1 + in_summary + in_table + len(worked) + in_claims
        )

    def test_lead_claim_carries_structures(self) -> None:
        # Короткий перечень лидеров читается без обращения к описанию:
        # структуры печатаются прямо в пункте.
        # У пункта 1 свои рисунки — формула (I) и альтернативы колец;
        # проверяется зависимый пункт на лидеров.
        with_structures = [
            c for c in self.result.draft.claims if c.structures and not c.independent
        ]
        self.assertEqual(len(with_structures), 1)
        self.assertTrue(2 <= len(with_structures[0].structures) <= 3)

    def test_claim_one_contains_the_structure(self) -> None:
        # Формула изобретения самодостаточна: структура стоит в самом пункте 1,
        # а не только в описании (Правило 6.2(a) PCT).
        out = Path(tempfile.mkdtemp(prefix="pf_claim1_")) / "draft"
        paths = write_outputs(self.result, out)
        doc = docx.Document(str(paths["docx"]))
        texts = [p.text for p in doc.paragraphs]
        start = next(i for i, t in enumerate(texts) if t.startswith("WHAT IS CLAIMED"))
        head = next(i for i, t in enumerate(texts) if t.startswith("1. A compound"))
        self.assertGreater(head, start)
        self.assertFalse(texts[head].endswith(";"))
        following = doc.paragraphs[head + 1]
        self.assertTrue(
            following._element.findall(
                ".//{http://schemas.openxmlformats.org/drawingml/2006/wordprocessingDrawing}inline"
            )
            or following.text.startswith("wherein:"),
            "после первой части пункта 1 должен идти рисунок формулы",
        )

    def test_unsupported_compounds_are_not_worked_examples(self) -> None:
        # Соединение без методики и без результатов примером не является:
        # оно описывается в химическом пространстве (Prompt.pdf §1.4).
        bare = [
            c.number
            for c in self.result.dataset.compounds
            if not c.has_synthesis and not c.has_any_activity
        ]
        self.assertEqual(bare, [13, 14, 15])
        section = self.result.draft.section("examples")
        headings = [b.text for b in section.blocks if b.kind == "subheading"]
        for number in bare:
            self.assertFalse(
                any(h.startswith(f"Example {number}.") for h in headings),
                f"соединение {number} не должно быть примером осуществления",
            )
        detailed = " ".join(
            b.text for b in self.result.draft.section("detailed").blocks if b.text
        )
        self.assertIn("13 to 15", detailed)

    def test_dependent_claims_stay_within_claim_one(self) -> None:
        # Зависимый пункт не может охватывать соединение, не подпадающее под
        # независимый (Правило 6.4 PCT). Соединения с каркасной вариацией
        # заявлены отдельным пунктом и в зависимые попадать не должны.
        excluded = set(self.result.markush.variants["medium"].metrics.uncovered)
        for claim in self.result.draft.claims:
            if claim.independent or claim.object_type != "compound":
                continue
            listed = {int(n) for n in re.findall(r"compounds? ([\d, and to]+)", claim.text)
                      for n in re.findall(r"\d+", n)}
            self.assertFalse(
                listed & excluded,
                f"п. {claim.number} ссылается на соединения вне пункта 1: {listed & excluded}",
            )

    def test_claim_counts_match_the_brief(self) -> None:
        claims = self.result.draft.claims
        self.assertTrue(8 <= len(claims) <= 15)
        self.assertTrue(1 <= sum(1 for c in claims if c.independent) <= 3)

    def test_use_claims_cover_every_compound_claim(self) -> None:
        # Самые активные соединения заявлены отдельным пунктом, и применение
        # должно ссылаться и на него тоже.
        compound_claims = [c.number for c in self.result.draft.claims if c.object_type == "compound"]
        for claim in self.result.draft.claims:
            if claim.object_type in ("use", "composition"):
                self.assertEqual(claim.depends_on, compound_claims)


if __name__ == "__main__":
    unittest.main()
