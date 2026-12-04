"""Валидатор согласованности: находки должны появляться на реальных дефектах."""

import unittest

from tests._common import ROOT  # noqa: F401

from patentforge.core.validator import validate
from patentforge.models import AssayResult, Assay, Compound, Dataset, SynthesisProcedure, SynthesisStep


def _compound(number: int, smiles: str, value=None, synthesis=True) -> Compound:
    c = Compound(number=number, smiles=smiles, inchikey=f"KEY{number}")
    if value is not None:
        c.results.append(AssayResult(assay_id="TARGET", value=value, category="A" if value < 50 else "B"))
    if synthesis:
        c.synthesis = SynthesisProcedure(source_label=f"Соединение {number}", steps=[SynthesisStep("текст")])
    return c


class TestValidator(unittest.TestCase):
    def test_clean_dataset_has_no_errors(self) -> None:
        ds = Dataset(
            compounds=[_compound(1, "CCO", 10.0), _compound(2, "CCC", 100.0)],
            assays=[Assay(assay_id="TARGET", title_en="t", title_ru="т", protocol_ru="протокол")],
        )
        report = validate(ds)
        self.assertTrue(report.ok, report.summary())

    def test_activity_without_synthesis_is_an_error(self) -> None:
        # Такой дефект есть в реальном EA 033923: Пример 45 в таблице без методики.
        ds = Dataset(compounds=[_compound(1, "CCO", 10.0, synthesis=False)])
        report = validate(ds)
        codes = [i.code for i in report.errors]
        self.assertIn("ACTIVITY_WITHOUT_SYNTHESIS", codes)

    def test_numbering_gap_is_an_error(self) -> None:
        ds = Dataset(compounds=[_compound(1, "CCO", 10.0), _compound(3, "CCC", 20.0)])
        report = validate(ds)
        self.assertIn("NUMBERING_NOT_SEQUENTIAL", [i.code for i in report.errors])

    def test_duplicate_structure_is_an_error(self) -> None:
        a = _compound(1, "CCO", 10.0)
        b = _compound(2, "CCO", 20.0)
        b.inchikey = a.inchikey
        report = validate(Dataset(compounds=[a, b]))
        self.assertIn("DUPLICATE_STRUCTURE", [i.code for i in report.errors])

    def test_orphan_protocol_is_reported(self) -> None:
        # Протокол описан, но результатов по нему нет (дефект RU 2704967).
        ds = Dataset(
            compounds=[_compound(1, "CCO", 10.0)],
            assays=[
                Assay(assay_id="TARGET", title_en="t", title_ru="т", protocol_ru="протокол"),
                Assay(assay_id="OTHER", title_en="o", title_ru="о", protocol_ru="протокол"),
            ],
        )
        report = validate(ds)
        self.assertIn("ORPHAN_PROTOCOL", [i.code for i in report.warnings])

    def test_compound_without_any_data_is_warned(self) -> None:
        ds = Dataset(compounds=[_compound(1, "CCO", 10.0), _compound(2, "CCC", None, synthesis=False)])
        report = validate(ds)
        self.assertIn("COMPOUND_WITHOUT_DATA", [i.code for i in report.warnings])

    def test_translation_warning_appears_on_residual_russian(self) -> None:
        ds = Dataset(compounds=[_compound(1, "CCO", 10.0)])
        report = validate(ds, translation_stats={"средняя_остаточная_кириллица_процент": 20.0})
        self.assertIn("TRANSLATION_RESIDUAL_RUSSIAN", [i.code for i in report.warnings])


if __name__ == "__main__":
    unittest.main()
