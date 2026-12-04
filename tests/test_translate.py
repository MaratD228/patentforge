"""Перевод методик в патентный английский."""

import unittest

from tests._common import ROOT  # noqa: F401

from patentforge.core.translate import residual_russian, to_patent_english


class TestTranslate(unittest.TestCase):
    def test_first_person_becomes_passive(self) -> None:
        out = to_patent_english("Добавил K2CO3 и перемешивал при 100 °C 16 ч.").text
        self.assertIn("was added", out)
        self.assertIn("was stirred", out)
        self.assertNotIn("Добавил", out)

    def test_ring_fusion_locants_are_not_damaged(self) -> None:
        # Запятая в [4,3-c] — часть названия, её нельзя менять на точку.
        out = to_patent_english("Взял 6-хлор-1H-пиразоло[4,3-c]пиридина (200 мг).").text
        self.assertIn("[4,3-c]", out)
        self.assertNotIn("[4.3-c]", out)

    def test_decimal_comma_becomes_point(self) -> None:
        out = to_patent_english("Добавил K2CO3 (0,36 г).").text
        self.assertIn("0.36", out)

    def test_nmr_multiplicity_is_not_translated_as_preposition(self) -> None:
        # «с» в ЯМР — синглет, а не предлог «с» (with).
        out = to_patent_english("¹H ЯМР: δ 9,17 (с, 1H), 7,51–7,44 (м, 4H).").text
        self.assertIn("(s, 1H)", out)
        self.assertIn("(m, 4H)", out)
        self.assertNotIn("with, 1H", out)

    def test_units_are_converted(self) -> None:
        out = to_patent_english("Растворил в 10 мл воды и получил 50 мг продукта.").text
        self.assertIn("mL", out)
        self.assertIn("mg", out)

    def test_residual_russian_is_measured(self) -> None:
        self.assertEqual(residual_russian("pure english text"), 0.0)
        self.assertGreater(residual_russian("смесь mixture"), 0.0)

    def test_quality_counters_are_reported(self) -> None:
        result = to_patent_english("Добавил воду. Перемешивал 2 ч.")
        self.assertEqual(result.total_sentences, 2)
        self.assertGreaterEqual(result.clean_sentences, 1)

    def test_glued_prefixes_and_endings_are_translated(self) -> None:
        # Приставка и окончание, приклеенные к уже переведённому корню:
        # «диchloro», «pyrimidin-4-амина» — в заявку такое попадать не должно.
        out = to_patent_english("К раствору 1,2-дихлорэтана добавил пиримидин-4-амина.").text
        self.assertNotIn("ди", out.lower().replace("dichloro", ""))
        self.assertIn("amine", out)

    def test_short_prefixes_do_not_corrupt_names(self) -> None:
        # «три» как подстрока однажды превратила «нитрил» в «ниtriл».
        out = to_patent_english("Остаток промыл ацетонитрилом и получил бензонитрил.").text
        self.assertIn("acetonitrile", out)
        self.assertIn("benzonitrile", out)
        self.assertNotIn("tri\u043b", out)

    def test_duration_gets_preposition(self) -> None:
        out = to_patent_english("Смесь перемешивал при 100 °C 16 ч.").text
        self.assertIn("for 16 h", out)


if __name__ == "__main__":
    unittest.main()
