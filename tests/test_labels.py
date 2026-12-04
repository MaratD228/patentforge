"""Буквенные обозначения соединений и столбцы-характеристики.

Все проверки здесь появились после прогона на RU 2704967 C1: на данных
организаторов (обозначения 1..15) эти пути не задействовались, а на патенте
с метками 1a..1o ломались молча.
"""

import tempfile
import unittest
from pathlib import Path

from tests._common import ROOT  # noqa: F401

from patentforge.core.labels import label_as_int, label_sort_key, normalize_label
from patentforge.ingest.notes_reader import read_synthesis_note
from patentforge.ingest.table_reader import read_activity_table

LABELS = ["1a", "1b", "1c", "1d", "1e"]


class TestNormalizeLabel(unittest.TestCase):
    def test_plain_numbers(self) -> None:
        self.assertEqual(normalize_label("12"), "12")
        self.assertEqual(normalize_label(" 7 "), "7")
        self.assertEqual(normalize_label(3), "3")
        self.assertEqual(normalize_label("007"), "7")

    def test_letter_suffix_is_kept(self) -> None:
        self.assertEqual(normalize_label("1a"), "1a")
        self.assertEqual(normalize_label("1 B"), "1b")

    def test_prefixes_are_stripped(self) -> None:
        self.assertEqual(normalize_label("Соединение 1a"), "1a")
        self.assertEqual(normalize_label("Compound 12"), "12")
        self.assertEqual(normalize_label("№ 5"), "5")

    def test_cyrillic_lookalike_matches_latin(self) -> None:
        # В патентах метки набирают вперемешку: «1а» кириллицей и «1a» латиницей.
        self.assertEqual(normalize_label("1а"), normalize_label("1a"))

    def test_project_prefix_is_stripped(self) -> None:
        # Обещано в ФОРМАТ_ВХОДНЫХ_ДАННЫХ.md: «ABC-0042» должно дать 42,
        # иначе SDF с кодами проекта не свяжется с таблицей по числу.
        self.assertEqual(normalize_label("ABC-0042"), "42")
        self.assertEqual(normalize_label("CPD-15"), "15")
        self.assertEqual(normalize_label("XYZ-401"), "401")
        self.assertEqual(normalize_label("ABC-0042b"), "42b")

    def test_non_labels_rejected(self) -> None:
        for raw in ("", None, "Т пл.", "структура", "1-метилпиразол"):
            self.assertIsNone(normalize_label(raw), raw)

    def test_sort_is_natural(self) -> None:
        got = sorted(["10", "2", "1b", "1a", "1"], key=label_sort_key)
        self.assertEqual(got, ["1", "1a", "1b", "2", "10"])

    def test_label_as_int_only_for_pure_numbers(self) -> None:
        self.assertEqual(label_as_int("12"), 12)
        self.assertIsNone(label_as_int("1a"))


class TestTableWithLetterLabels(unittest.TestCase):
    """Раньше «1a».."1e" давали один ключ 1, и 4 строки из 5 терялись молча."""

    def setUp(self) -> None:
        import openpyxl

        self.dir = Path(tempfile.mkdtemp(prefix="pf_labels_"))
        wb = openpyxl.Workbook()
        ws = wb.active
        ws.append(["Серия X / мишень Y"])
        ws.append([])
        ws.append(["№ соединения", "Амин", "Выход, %", "Т пл., °C", "Y IC₅₀, нМ"])
        for i, label in enumerate(LABELS):
            ws.append([label, f"амин-{i}", 60 + i, "150-152", 10.0 * (i + 1)])
        self.path = self.dir / "table.xlsx"
        wb.save(self.path)

    def test_every_row_is_kept(self) -> None:
        table = read_activity_table(self.path)
        self.assertEqual(sorted(table.rows, key=label_sort_key), LABELS)

    def test_values_stay_with_their_own_row(self) -> None:
        table = read_activity_table(self.path)
        self.assertEqual(table.rows["1a"]["Y"], 10.0)
        self.assertEqual(table.rows["1e"]["Y"], 50.0)

    def test_yield_and_melting_point_are_not_assays(self) -> None:
        # Иначе выход синтеза попадал в заявку как испытание в наномолях
        # и переводился в категорию активности.
        keys = {c.assay_key for c in read_activity_table(self.path).columns}
        self.assertEqual(keys, {"Y"})

    def test_text_column_is_dropped_with_a_note(self) -> None:
        import openpyxl

        wb = openpyxl.Workbook()
        ws = wb.active
        ws.append(["№", "Партия", "Y IC₅₀, нМ"])
        ws.append(["1", "серия-А", 5.0])
        ws.append(["2", "серия-Б", 6.0])
        path = self.dir / "text_col.xlsx"
        wb.save(path)
        table = read_activity_table(path)
        self.assertEqual({c.assay_key for c in table.columns}, {"Y"})
        self.assertTrue(any("Партия" in n for n in table.notes), table.notes)


class TestSynthesisNoteWithLetterLabels(unittest.TestCase):
    def setUp(self) -> None:
        import docx

        self.dir = Path(tempfile.mkdtemp(prefix="pf_notes_"))
        doc = docx.Document()
        doc.add_paragraph("Записка по синтезу.")
        for label in LABELS:
            doc.add_paragraph(f"Соединение {label}")
            doc.add_paragraph(
                f"Растворял кислоту в дихлорметане и прибавлял амин. "
                f"Выход {60 + LABELS.index(label)} %."
            )
        self.path = self.dir / "Записка синтетика.docx"
        doc.save(self.path)

    def test_letter_headings_are_recognised(self) -> None:
        procs, _ = read_synthesis_note(self.path)
        self.assertEqual(sorted(procs, key=label_sort_key), LABELS)

    def test_each_procedure_keeps_its_own_text(self) -> None:
        procs, _ = read_synthesis_note(self.path)
        self.assertIn("Выход 60 %", " ".join(s.text_ru for s in procs["1a"].steps))
        self.assertIn("Выход 64 %", " ".join(s.text_ru for s in procs["1e"].steps))


if __name__ == "__main__":
    unittest.main()
