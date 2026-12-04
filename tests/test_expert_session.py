"""Проверки, появившиеся после прогона на материалах экспертной сессии.

Материалы ХимРар, выданные 03.12.2026, устроены иначе прежних: дерево папок,
документ на каждое соединение с внутренним кодом в заголовке, методика
испытания на отдельном листе книги Excel, показатели фармакокинетики и hERG
со своими единицами. На этих данных инструмент собирал заявку из одних
структур: ни одной методики, ни одного результата. Каждый тест здесь закрывает
один из найденных тогда дефектов.
"""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from tests._common import ROOT, expert_data_dir  # noqa: F401

from patentforge.core.activity import CategoryScale
from patentforge.core.translate import to_patent_english
from patentforge.draft.builder import _mask_internal_codes
from patentforge.ingest.classify import classify_text
from patentforge.ingest.notes_reader import (
    assay_modality,
    mark_shared_steps,
    read_bio_note,
    read_synthesis_note,
)
from patentforge.ingest.table_reader import read_activity_table
from patentforge.paths import find_files


def _docx(path: Path, paragraphs) -> None:
    import docx

    doc = docx.Document()
    for text in paragraphs:
        doc.add_paragraph(text)
    doc.save(str(path))


def _xlsx(path: Path, sheets) -> None:
    import openpyxl

    wb = openpyxl.Workbook()
    wb.remove(wb.active)
    for name, rows in sheets:
        ws = wb.create_sheet(title=name)
        for row in rows:
            ws.append(list(row))
    wb.save(str(path))


STAGE = (
    "Стадия 1. Получение трет-бутил-3-йод-1-метил-пиразоло[4,3-c]пиридин-5-карбоксилат\n"
    "К раствору исходного вещества (50.00 г, 223.93 ммоль) в DMF (800 мл) при 0 °C "
    "добавили I2 (113.67 г, 447.87 ммоль). Перемешивали при 60 °C 16 ч. "
    "Экстрагировали EtOAc (6 × 350 мл), высушили над Na2SO4. Получено 32.50 г (42%)."
)


class TestRecursiveSearch(unittest.TestCase):
    """find_files заходил только на один уровень и не видел дерево папок."""

    def test_finds_files_in_subdirectories(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "Химия").mkdir()
            (root / "Биология" / "вложенная").mkdir(parents=True)
            (root / "Химия" / "a.sdf").write_text("x", encoding="utf-8")
            (root / "Биология" / "вложенная" / "b.sdf").write_text("x", encoding="utf-8")
            found = {p.name for p in find_files(root, (".sdf",))}
            self.assertEqual(found, {"a.sdf", "b.sdf"})

    def test_skips_output_directory(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "output").mkdir()
            (root / "output" / "draft.sdf").write_text("x", encoding="utf-8")
            self.assertEqual(find_files(root, (".sdf",)), [])


class TestClassifyByContent(unittest.TestCase):
    """Роль текста определялась только по имени файла."""

    def test_synthesis_document_named_by_code(self) -> None:
        self.assertEqual(classify_text("ABC0247.docx", "ABC0247\n" + STAGE), "synthesis")

    def test_document_without_records_is_still_synthesis(self) -> None:
        text = "ABC0368\nЗаписи о синтезе и аналитике по этому соединению пока не нашёл."
        self.assertEqual(classify_text("ABC0368.docx", text), "synthesis")

    def test_instrument_settings(self) -> None:
        text = (
            "LC-MS — настройки прибора. Колонка SunFire C18, 50 × 4,6 мм. "
            "Элюент: вода с 0,1% муравьиной кислоты и ацетонитрил. "
            "Расход 2 мл/мин. Всего два варианта градиента."
        )
        self.assertEqual(classify_text("LCMS.docx", text), "analytics")

    def test_project_requirements(self) -> None:
        text = (
            "Коллеги, в заявку нужно включить нашу серию. Химические примеры "
            "пронумеровать заново. Внутренние коды в публичную заявку не выводить. "
            "Если замера нет — прочерк."
        )
        self.assertEqual(classify_text("Руководитель проекта.docx", text), "instructions")


class TestPerCompoundNotes(unittest.TestCase):
    """Документ на одно соединение: заголовка «Соединение N» в нём нет."""

    def test_label_from_first_line(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "ABC0247.docx"
            _docx(path, ["ABC0247", "Название: 3-(2-изопропилпиридин-3-ил)пиридин", STAGE])
            procs, _ = read_synthesis_note(path)
            self.assertIn("247", procs)
            self.assertEqual(
                procs["247"].iupac_name, "3-(2-изопропилпиридин-3-ил)пиридин"
            )
            self.assertTrue(procs["247"].steps)

    def test_missing_records_are_declared(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "ABC0368.docx"
            _docx(path, ["ABC0368", "Записи о синтезе и аналитике по этому соединению пока не нашёл."])
            procs, _ = read_synthesis_note(path)
            self.assertTrue(procs["368"].missing_declared)
            self.assertEqual(procs["368"].steps, [])

    def test_shared_steps_counted_across_files(self) -> None:
        """Внутри одного файла повторов нет: общие стадии считаются по всем."""
        with tempfile.TemporaryDirectory() as tmp:
            procedures = {}
            for code in ("ABC0247", "ABC0260"):
                path = Path(tmp) / f"{code}.docx"
                _docx(path, [code, STAGE])
                procs, shared = read_synthesis_note(path)
                self.assertEqual(shared, [])
                procedures.update(procs)
            shared = mark_shared_steps(procedures)
            self.assertEqual(len(shared), 1)
            self.assertTrue(all(s.is_shared_intermediate for p in procedures.values() for s in p.steps))


class TestWorkbookSheets(unittest.TestCase):
    """Читался только первый лист, а результаты лежат на втором."""

    def _book(self, tmp: str) -> Path:
        path = Path(tmp) / "USP1_UAF1.xlsx"
        _xlsx(
            path,
            [
                (
                    "Записи",
                    [
                        ("Что", "Запись"),
                        ("Белок", "USP1/UAF1 человеческий, рекомбинантный. " * 12),
                    ],
                ),
                (
                    "Результаты",
                    [
                        ("Код образца", "IC50, nM"),
                        ("ABC0247", 12.6),
                        ("ABC0260", 187),
                        ("Ref-A", 90.0),
                    ],
                ),
            ],
        )
        return path

    def test_results_from_second_sheet(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            table = read_activity_table(self._book(tmp))
            self.assertEqual(sorted(table.rows), ["247", "260"])

    def test_assay_named_from_filename(self) -> None:
        """Заголовок «IC50, nM» одинаков у разных испытаний и склеивал их."""
        with tempfile.TemporaryDirectory() as tmp:
            table = read_activity_table(self._book(tmp))
            self.assertEqual([c.assay_key for c in table.columns], ["USP1/UAF1"])

    def test_method_sheet_is_kept(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            table = read_activity_table(self._book(tmp))
            self.assertTrue(table.texts)

    def test_control_row_is_kept(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            table = read_activity_table(self._book(tmp))
            self.assertEqual(table.references["Ref-A"]["USP1/UAF1"], 90.0)


class TestPharmacokineticsAndSafety(unittest.TestCase):
    """Cmax и AUC попадали в заявку как IC50 в нМ и получали категорию."""

    def test_pk_columns_marked(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "PK_результаты.xlsx"
            _xlsx(
                path,
                [
                    (
                        "PK",
                        [
                            ("Образец", "Доза, мг/кг", "Cmax, нг/мл", "AUC0-24, нг·ч/мл"),
                            ("ABC0382", 10, 968, 2416),
                            ("ABC0463", 10, 1383, 6565),
                        ],
                    )
                ],
            )
            table = read_activity_table(path)
            self.assertTrue(all(c.role == "pk" for c in table.columns))
            units = {c.assay_key: c.unit for c in table.columns}
            self.assertEqual(units["Cmax"], "нг/мл")

    def test_herg_column_is_safety_in_micromolar(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "hERG_результаты.xlsx"
            _xlsx(path, [("hERG", [("Образец", "IC50, мкМ"), ("ABC0247", 6.7)])])
            table = read_activity_table(path)
            col = table.columns[0]
            self.assertEqual((col.role, col.unit, col.assay_key), ("safety", "uM", "hERG"))

    def test_safety_scale_boundaries(self) -> None:
        """«меньше 10; от 10 до 20 включительно» — 10 мкМ попадает в B."""
        scale = CategoryScale.safety_default()
        self.assertEqual(scale.categorize(6.7), "A")
        self.assertEqual(scale.categorize(10.0), "B")
        self.assertEqual(scale.categorize(20.0), "B")
        self.assertEqual(scale.categorize(20.1), "C")

    def test_activity_scale_boundary_unchanged(self) -> None:
        """Шкала активности осталась прежней: 50 нМ — это A."""
        scale = CategoryScale.default()
        self.assertEqual(scale.categorize(50.0), "A")
        self.assertEqual(scale.categorize(50.1), "B")

    def test_assay_named_from_method_filename(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "hERG_методика.docx"
            _docx(path, ["hERG — рабочая запись", "Клетки hERG-HEK, whole-cell patch clamp."])
            assays = read_bio_note(path)
            self.assertEqual([a.assay_id for a in assays], ["hERG"])
            self.assertEqual(assays[0].role, "safety")

    def test_publication_number_is_not_an_assay_name(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "Biology note WO2023085367.docx"
            _docx(path, ["Ингибирование фермента GCL оценивали в клетках."])
            assays = read_bio_note(path)
            self.assertNotIn("WO2023085367", [a.assay_id for a in assays])


class TestInternalCodes(unittest.TestCase):
    """Внутренние коды проекта в публичную заявку не выводятся."""

    def test_codes_replaced_by_example_numbers(self) -> None:
        text = "В этой постановке были ABC0382 и ABC0463."
        out = _mask_internal_codes(text, {"abc0382": 15, "abc0463": 27}, "en")
        self.assertNotIn("ABC", out)
        self.assertIn("compound 15", out)
        self.assertIn("compound 27", out)

    def test_cell_line_name_is_not_a_code(self) -> None:
        """«MDA-MB-436» — линия клеток, а не внутренний код соединения 24."""
        out = _mask_internal_codes(
            "Культура — MDA-MB-436, клетки рака молочной железы.",
            {"abc0436": 24},
            "en",
        )
        self.assertIn("MDA-MB-436", out)
        self.assertNotIn("compound 24", out)

    def test_unknown_code_is_left_alone(self) -> None:
        self.assertEqual(_mask_internal_codes("ABC9999", {"382": 15}, "en"), "ABC9999")


class TestTranslationLosses(unittest.TestCase):
    """Перевод удалял части названий, а не только падежные окончания."""

    def test_sulfonate_is_not_dropped(self) -> None:
        out = to_patent_english("трифторметансульфонат").text
        self.assertIn("sulfonate", out.lower())

    def test_iodo_is_not_dropped(self) -> None:
        out = to_patent_english("трет-бутил-3-йод-1-метил-карбоксилат").text
        self.assertIn("iodo", out.lower())

    def test_seconds_are_not_a_preposition(self) -> None:
        """«0,5 с» — полсекунды, а переводилось как «0.5 with»."""
        out = to_patent_english("Импульс +30 мВ, 2,5 с.").text
        self.assertIn("2.5 s", out)
        self.assertNotIn("2.5 with", out)


if __name__ == "__main__":
    unittest.main()


class TestAnalyticalMethods(unittest.TestCase):
    """Градиент ЖХ-МС описан отдельным документом, а в методиках — пометка."""

    DOC = [
        "LC-MS — настройки прибора",
        "По синтезам работали на одном приборе, меняли только начальный состав элюента.",
        "Прибор Shimadzu LC-MS2020. Колонка SunFire C18, 50 × 4,6 мм, частицы 5 мкм. "
        "Температура 40 °C, расход 2 мл/мин. Вода с 0,1% муравьиной кислоты и ацетонитрил.",
        "1) Старт 70% воды с кислотой. Первые 0,4 мин держим состав, потом за 1,6 мин до 5%.",
        "2) Старт 50% воды с кислотой. Первые 0,4 мин без изменения, потом за 1,6 мин до 5%.",
        "В обоих случаях 2,6 мин на прогон. В записях химиков смотрите начальный процент.",
    ]

    def _methods(self, tmp: str):
        from patentforge.ingest.analytics_reader import read_analytical_methods

        path = Path(tmp) / "LCMS.docx"
        _docx(path, self.DOC)
        return read_analytical_methods(path)

    def test_variants_are_lettered_by_starting_percent(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            methods = self._methods(tmp)
            self.assertEqual(methods.letters, {70: "A", 50: "B"})
            self.assertEqual(methods.run_time, "2.6")

    def test_instrument_paragraph_is_picked(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            self.assertIn("SunFire", self._methods(tmp).instrument)

    def test_mark_in_procedure_becomes_method_reference(self) -> None:
        from patentforge.ingest.analytics_reader import resolve_gradient_marks

        with tempfile.TemporaryDirectory() as tmp:
            methods = self._methods(tmp)
            text = "LC-MS: tR: 1.825 мин, (M+H)+ = 364.1, старт градиента: 70% водной фазы."
            out = resolve_gradient_marks(text, methods, "en")
            self.assertIn("LC-MS method A", out)
            self.assertNotIn("старт градиента", out)

    def test_unknown_percent_is_left_alone(self) -> None:
        from patentforge.ingest.analytics_reader import resolve_gradient_marks

        with tempfile.TemporaryDirectory() as tmp:
            methods = self._methods(tmp)
            text = "старт градиента: 95% водной фазы"
            self.assertEqual(resolve_gradient_marks(text, methods, "en"), text)


class TestFormulaOnSplitRing(unittest.TestCase):
    """Срез ядра рассекал ароматический цикл, и формула (I) пропадала."""

    @classmethod
    def _find_sdf(cls) -> Path | None:
        """SDF набора экспертной сессии, если он есть рядом с проектом.

        Абсолютного пути здесь нет: материалы в репозиторий не входят.
        Папку можно указать переменной окружения PF_EXPERT_DATA.
        """
        data = expert_data_dir()
        if data is None:
            return None
        return next((p for p in sorted(data.rglob("*.sdf")) if p.is_file()), None)

    @classmethod
    def setUpClass(cls) -> None:
        sdf = cls._find_sdf()
        if sdf is None:
            raise unittest.SkipTest("набор экспертной сессии недоступен")
        cls.SDF = str(sdf)
        from patentforge.core.markush import build_markush
        from patentforge.core.registry import build_dataset

        dataset = build_dataset(sdf_paths=[cls.SDF])
        cls.model = build_markush(dataset.compounds)

    def test_formula_drawing_is_produced(self) -> None:
        self.assertTrue(self.model.formula_smiles)

    def test_substituent_on_variable_ring_is_drawn(self) -> None:
        """R-группа на поглощённом кольце вешается на вершину Y1."""
        self.assertIn("R4", self.model.formula_smiles)
        self.assertIn("Y1", self.model.formula_smiles)

    def test_chemical_validity_is_measured(self) -> None:
        medium = self.model.variants["medium"]
        self.assertIsNotNone(medium.metrics.validity_pct)


class TestDocxReviewFixes(unittest.TestCase):
    """Правки по разбору готового DOCX от 03.12.2026."""

    def test_cell_line_is_not_a_target(self) -> None:
        """Мишенью заявки была клеточная линия MDA-MB-436."""
        from patentforge.draft.builder import _target_name
        from patentforge.models import Assay, Dataset

        ds = Dataset(
            assays=[
                Assay("MDA-MB-436", "", "", modality="cellular"),
                Assay("USP1/UAF1", "", "", modality="biochemical"),
                Assay("hERG", "", "", role="safety", modality="safety"),
            ]
        )
        self.assertEqual(_target_name(ds), "USP1")

    def test_modality_from_assay_name(self) -> None:
        self.assertEqual(assay_modality("MDA-MB-436"), "cellular")
        self.assertEqual(assay_modality("hERG"), "safety")
        self.assertEqual(assay_modality("PK"), "pk")

    def test_primary_assay_prefers_biochemical(self) -> None:
        """Лидеры выбираются по испытанию на мишени, а не по клеткам."""
        from patentforge.draft.builder import _primary_assay
        from patentforge.models import Assay, AssayResult, Compound, Dataset

        comps = [
            Compound(
                number=i,
                smiles="C",
                results=[
                    AssayResult("MDA-MB-436", 1.0),
                    AssayResult("USP1/UAF1", 1.0),
                ],
            )
            for i in range(1, 4)
        ]
        comps[0].results = [AssayResult("MDA-MB-436", 1.0)]
        ds = Dataset(
            compounds=comps,
            assays=[
                Assay("MDA-MB-436", "", "", modality="cellular"),
                Assay("USP1/UAF1", "", "", modality="biochemical"),
            ],
        )
        self.assertEqual(_primary_assay(ds), "USP1/UAF1")

    def test_stages_are_grouped(self) -> None:
        """Стадия — одна единица, а не три абзаца (заголовок, текст, аналитика)."""
        from patentforge.ingest.notes_reader import _group_stages

        out = _group_stages(
            [
                "Стадия 1. Получение A",
                "К раствору добавили B.",
                "Аналитика: LC-MS 100.",
                "Стадия 2. Получение C",
                "Нагрели до 80 °C.",
            ]
        )
        self.assertEqual(len(out), 2)
        self.assertIn("Аналитика", out[0])

    def test_group_stages_without_headers_is_unchanged(self) -> None:
        from patentforge.ingest.notes_reader import _group_stages

        texts = ["Сначала получил фрагмент.", "Затем сочетание."]
        self.assertEqual(_group_stages(texts), texts)

    def test_step_labels_are_rewritten(self) -> None:
        """Номера стадий из записки заменяются сквозными метками примера."""
        from patentforge.draft.builder import _relabel_steps

        out = _relabel_steps(
            "Step 4. Preparation of X from the product of step 3.",
            {3: "Intermediate 2", 4: "Step 1"},
            "Step 1",
            "en",
        )
        self.assertTrue(out.startswith("Step 1. Preparation"))
        self.assertIn("the product of Intermediate 2", out)

    def test_unresolved_step_reference_is_dropped(self) -> None:
        from patentforge.draft.builder import _relabel_steps

        out = _relabel_steps("X (the product of step 7) was used.", {}, "", "en")
        self.assertNotIn("step 7", out)
        self.assertIn("X was used.", out)

    def test_ring_name_lookup_is_canonical(self) -> None:
        """Ключи таблицы названий колец не были канонизированы."""
        from patentforge.core.markush import describe_ring

        self.assertEqual(describe_ring("*c1cnc(*)nc1"), "pyrimidine-2,5-diyl")
        self.assertEqual(describe_ring("*c1cnc(*)cn1"), "pyrazine-2,5-diyl")
        self.assertNotIn("heterocyclic ring", describe_ring("*c1ccc(*)nn1"))

    def test_substituent_names_instead_of_placeholders(self) -> None:
        """«substituent (1 heavy atoms)» — служебная подпись, не определение."""
        from patentforge.core.substituents import describe_fragment

        for frag, name in (
            ("[*]CCCC", "n-butyl"),
            ("[*]CC(C)C", "isobutyl"),
            ("*O", "hydroxy"),
            ("*OC(F)F", "difluoromethoxy"),
            ("*C([2H])([2H])[2H]", "(2H3)methyl"),
        ):
            self.assertEqual(describe_fragment(frag), name)

    def test_alkane_e_only_before_vowel(self) -> None:
        """«propan-2-one», но «trifluoromethanesulfonate» и «pentane-2,4-dione»."""
        self.assertIn(
            "trifluoromethanesulfonate",
            to_patent_english("трифторметансульфонат").text.lower(),
        )
        self.assertIn(
            "propan-2-one",
            to_patent_english("3,3-дибром-1,1,1-трифторпропан-2-он").text,
        )
        self.assertIn(
            "pentane-2,4-dione",
            to_patent_english("1,1,1-трифторпентан-2,4-дион").text,
        )

    def test_solvent_is_not_split(self) -> None:
        """«растворитель» давало «a solutionитель»."""
        out = to_patent_english("Раствор в растворителе.").text
        self.assertIn("solvent", out)
        self.assertNotIn("solutionи", out)

    def test_coverage_counts_ring_substituent(self) -> None:
        """Фтор на самом переменном кольце не выбрасывает соединение из покрытия."""
        from patentforge.core.markush import build_markush
        from patentforge.models import Compound

        smiles = [
            "COc1ncnc(C2CC2)c1-c1nn(C)c2c1CN(c1ccc(-c3nc(C(F)(F)F)cn3C)cc1)CC2",
            "COc1ncnc(C2CC2)c1-c1nn(C)c2c1CN(c1ccc(-c3nc(C(F)(F)F)cn3C)cc1F)CC2",
            "COc1ncnc(C2CC2)c1-c1nn(C)c2c1CN(c1ccc(-c3nc(C(F)(F)F)cn3C)nc1)CC2",
            "COc1ncnc(C2CC2)c1-c1nn(C)c2c1CN(C13C4C5C1C1C3C4C51c1nc(C(F)(F)F)cn1C)CC2",
        ]
        comps = [Compound(number=i + 1, smiles=s) for i, s in enumerate(smiles)]
        model = build_markush(comps)
        self.assertEqual(model.variants["medium"].metrics.uncovered, [])

    def test_validator_compares_scaffold_membership(self) -> None:
        """Проверка сравнивала количества (1 <= 1), а не состав списков."""
        import inspect

        from patentforge.core import validator

        src = inspect.getsource(validator)
        self.assertIn("set(\n                    m.uncovered\n                ) <= set(", src)
