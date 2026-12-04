"""Шкала категорий активности."""

import unittest

from tests._common import ROOT  # noqa: F401  (настраивает sys.path)

from patentforge.core.activity import CategoryScale


class TestCategoryScale(unittest.TestCase):
    def setUp(self) -> None:
        self.scale = CategoryScale.default()

    def test_boundaries_match_reference_patent(self) -> None:
        # Шкала WO 2023/083285 A1: 0<A<50; 50<B<1000; 1000<C<10000; 10000<D.
        self.assertEqual(self.scale.categorize(18.7), "A")
        self.assertEqual(self.scale.categorize(49.9), "A")
        self.assertEqual(self.scale.categorize(50.0), "A")
        self.assertEqual(self.scale.categorize(50.1), "B")
        self.assertEqual(self.scale.categorize(1000.0), "B")
        self.assertEqual(self.scale.categorize(3420.0), "C")
        self.assertEqual(self.scale.categorize(18900.0), "D")

    def test_missing_value_has_no_category(self) -> None:
        self.assertIsNone(self.scale.categorize(None))

    def test_custom_scale_from_config(self) -> None:
        scale = CategoryScale.from_config(
            {"unit": "uM", "bins": [{"label": "high", "low": 0, "high": 1}, {"label": "low", "low": 1, "high": None}]}
        )
        self.assertEqual(scale.categorize(0.5), "high")
        self.assertEqual(scale.categorize(5), "low")
        self.assertIn("uM", scale.legend())

    def test_legend_lists_every_bin(self) -> None:
        legend = self.scale.legend()
        for label in ("A", "B", "C", "D"):
            self.assertIn(label, legend)


if __name__ == "__main__":
    unittest.main()
