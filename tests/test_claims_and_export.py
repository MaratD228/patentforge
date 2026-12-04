"""Формула изобретения и экспорт в DOCX."""

import tempfile
import unittest
from pathlib import Path

from tests._common import ROOT  # noqa: F401

import docx

from patentforge.core.activity import CategoryScale
from patentforge.core.markush import build_markush
from patentforge.draft.builder import build_draft, lint_claims
from patentforge.draft.document import ClaimItem
from patentforge.export.docx_exporter import DocxOptions, export_docx
from patentforge.export.markdown_exporter import export_markdown
from patentforge.llm.polish import verify_numbers_preserved
from patentforge.models import Assay, AssayResult, Compound, Dataset, SynthesisProcedure, SynthesisStep

SERIES = [
    "c1ccc(C)cc1C(=O)OC",
    "c1ccc(CC)cc1C(=O)OC",
    "c1ccc(CCC)cc1C(=O)OC",
]


def _dataset() -> Dataset:
    compounds = []
    for i, smi in enumerate(SERIES, start=1):
        c = Compound(number=i, smiles=smi, formula="C9H10O2", mol_weight=150.0, inchikey=f"K{i}")
        c.results.append(
            AssayResult(assay_id="TARGET", value=10.0 * i, category=CategoryScale.default().categorize(10.0 * i))
        )
        c.synthesis = SynthesisProcedure(
            source_label=f"Соединение {i}", steps=[SynthesisStep("Добавил воду и перемешивал 2 ч.")]
        )
        compounds.append(c)
    return Dataset(
        compounds=compounds,
        assays=[Assay(assay_id="TARGET", title_en="Target assay", title_ru="Тест", protocol_ru="Протокол испытания.")],
    )


class TestClaims(unittest.TestCase):
    def setUp(self) -> None:
        self.ds = _dataset()
        self.markush = build_markush(self.ds.compounds, primary_assay="TARGET", validity_samples=80)

    def _draft(self, variant: str = "medium", lang: str = "en"):
        return build_draft(self.ds, self.markush, CategoryScale.default(), selected_variant=variant, language=lang)

    def test_all_required_sections_present(self) -> None:
        draft = self._draft()
        keys = {s.key for s in draft.sections}
        for required in ("summary", "detailed", "examples", "technical_field", "background"):
            self.assertIn(required, keys)

    def test_claims_within_practical_range(self) -> None:
        draft = self._draft()
        self.assertGreaterEqual(len(draft.claims), 5)
        self.assertLessEqual(len(draft.claims), 15)
        self.assertLessEqual(len(draft.independent_claims), 3)

    def test_compound_claim_has_no_two_part_form(self) -> None:
        # Для соединения и применения формула составляется без «отличающийся тем, что».
        draft = self._draft(lang="ru")
        for claim in draft.claims:
            if claim.object_type in ("compound", "use"):
                self.assertNotIn("отличающийся тем, что", claim.text.lower())
        self.assertEqual(lint_claims(draft), [])

    def test_composition_claim_rejects_dosing_features(self) -> None:
        # п. 46(3) Требований: дозы и режимы в пункте на композицию недопустимы.
        draft = self._draft()
        draft.claims.append(
            ClaimItem(99, "A composition comprising the compound at a dose of 10 mg/kg once daily.", object_type="composition")
        )
        problems = lint_claims(draft)
        self.assertTrue(any("46(3)" in p for p in problems))

    def test_claims_cover_compound_composition_and_use(self) -> None:
        # Композиция и применение ссылаются на предшествующие пункты на
        # соединение и потому составлены в зависимой форме (Правило 6.4 PCT):
        # независимыми остаются только пункты на соединение.
        draft = self._draft()
        self.assertEqual(
            {c.object_type for c in draft.claims}, {"compound", "composition", "use"}
        )
        self.assertEqual({c.object_type for c in draft.independent_claims}, {"compound"})
        for claim in draft.claims:
            if claim.object_type in ("composition", "use"):
                self.assertTrue(claim.depends_on)

    def test_markdown_contains_claims_and_table(self) -> None:
        text = export_markdown(self._draft())
        self.assertIn("## CLAIMS", text)
        self.assertIn("SUMMARY", text)
        self.assertIn("Table 1", text)


class TestDocxExport(unittest.TestCase):
    def test_docx_is_readable_and_complete(self) -> None:
        ds = _dataset()
        markush = build_markush(ds.compounds, primary_assay="TARGET", validity_samples=60)
        draft = build_draft(ds, markush, CategoryScale.default())
        out = Path(tempfile.mkdtemp(prefix="pf_docx_")) / "draft.docx"
        export_docx(draft, out, options=DocxOptions(include_appendix=True))

        self.assertTrue(out.is_file())
        doc = docx.Document(str(out))
        text = "\n".join(p.text for p in doc.paragraphs)
        for heading in ("TECHNICAL FIELD", "SUMMARY", "DETAILED DESCRIPTION", "EXAMPLES", "CLAIMS"):
            self.assertIn(heading, text)
        self.assertIn("[0001]", text)                     # сквозная нумерация абзацев
        self.assertGreaterEqual(len(doc.inline_shapes), 1)  # встроенные структуры
        self.assertGreaterEqual(len(doc.tables), 2)         # примеры и результаты

    def test_declared_formatting_matches_output(self) -> None:
        ds = _dataset()
        markush = build_markush(ds.compounds, validity_samples=40)
        draft = build_draft(ds, markush, CategoryScale.default())
        opts = DocxOptions()
        out = Path(tempfile.mkdtemp(prefix="pf_fmt_")) / "draft.docx"
        export_docx(draft, out, options=opts)
        doc = docx.Document(str(out))
        section = doc.sections[0]
        top, bottom, left, right = opts.margins_mm
        self.assertAlmostEqual(section.top_margin.mm, top, places=1)
        self.assertAlmostEqual(section.left_margin.mm, left, places=1)
        self.assertEqual(doc.styles["Normal"].font.name, opts.font_name)
        self.assertAlmostEqual(doc.styles["Normal"].font.size.pt, opts.font_size_pt, places=1)


class TestLlmGuard(unittest.TestCase):
    def test_polish_rejected_when_a_number_is_lost(self) -> None:
        result = verify_numbers_preserved("Added 0.36 g at 100 C for 16 h.", "Added 0.36 g at 100 C.")
        self.assertFalse(result.accepted)
        self.assertIn("16", result.lost_numbers)

    def test_polish_rejected_when_a_number_is_invented(self) -> None:
        result = verify_numbers_preserved("Added 0.36 g.", "Added 0.36 g at 25 C.")
        self.assertFalse(result.accepted)
        self.assertIn("25", result.added_numbers)

    def test_polish_accepted_when_numbers_match(self) -> None:
        result = verify_numbers_preserved(
            "was added 0.36 g and was stirred 16 h.", "0.36 g was added and the mixture was stirred for 16 h."
        )
        self.assertTrue(result.accepted)


if __name__ == "__main__":
    unittest.main()


class TestRender(unittest.TestCase):
    """Отрисовка структур должна работать и без Cairo."""

    def test_png_is_produced(self) -> None:
        from patentforge.export.render import structure_png

        data = structure_png("c1ccccc1C(=O)O", width=300, height=200)
        self.assertIsNotNone(data)
        self.assertTrue(data.startswith(b"\x89PNG"))

    def test_pillow_fallback_works_without_cairo(self) -> None:
        from patentforge.export import render

        data = render._png_pillow(render._prepare("c1ccccc1C(=O)O"), 300, 200)
        self.assertIsNotNone(data)
        self.assertTrue(data.startswith(b"\x89PNG"))

    def test_invalid_smiles_returns_none(self) -> None:
        from patentforge.export.render import structure_png

        self.assertIsNone(structure_png("не-smiles(((" ))

    def test_svg_needs_no_cairo(self) -> None:
        from patentforge.export.render import structure_svg

        svg = structure_svg("c1ccccc1C(=O)O", 300, 200)
        self.assertIsNotNone(svg)
        self.assertIn("<svg", svg)
