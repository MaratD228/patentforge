"""Перевод численных результатов испытаний в категории активности.

Шкала задаётся пользователем (config/default.json). Значения по умолчанию
совпадают со шкалой эталонного патента WO 2023/083285 A1, п. [0177]:
0 < A < 50; 50 < B < 1000; 1000 < C < 10000; 10000 < D (нМ).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import List, Optional, Sequence


@dataclass
class CategoryBin:
    """Одна категория: label для (low, high] в единицах unit."""

    label: str
    low: Optional[float]
    high: Optional[float]
    # Включается ли сама граница в категорию. По умолчанию — как в шкале
    # эталонного патента: нижняя граница не включается, верхняя включается
    # (50 нМ — это A, а не B). Для hERG из требований заказчика
    # наоборот: «меньше 10» и «от 10 до 20 включительно», поэтому 10 мкМ
    # попадает в среднюю категорию, и без этих флагов шкалу не записать.
    low_inclusive: bool = False
    high_inclusive: bool = True

    def contains(self, value: float) -> bool:
        if self.low is not None:
            if value < self.low or (value == self.low and not self.low_inclusive):
                return False
        if self.high is not None:
            if value > self.high or (value == self.high and not self.high_inclusive):
                return False
        return True

    def describe(self, unit: str = "nM") -> str:
        # Верхняя граница включается в категорию (contains: value > high -> False),
        # поэтому в записи стоит \u2264, а не <: 50 \u043d\u041c \u2014 \u044d\u0442\u043e A, \u0430 \u043d\u0435 B.
        hi = "\u2264" if self.high_inclusive else "<"
        lo = "\u2264" if self.low_inclusive else "<"
        lo_open = "\u2265" if self.low_inclusive else ">"
        if self.low in (None, 0) and self.high is not None:
            return f"{self.label} {hi} {_fmt(self.high)}"
        if self.high is None and self.low is not None:
            return f"{self.label} {lo_open} {_fmt(self.low)}"
        return f"{_fmt(self.low)} {lo} {self.label} {hi} {_fmt(self.high)}"


def _fmt(value: Optional[float]) -> str:
    if value is None:
        return ""
    if float(value).is_integer():
        # Без разделителя разрядов: в английском тексте «1,000» и русская
        # десятичная запятая в одном документе читаются противоречиво.
        return str(int(value))
    return str(value)


@dataclass
class CategoryScale:
    """Шкала категорий активности."""

    unit: str = "nM"
    bins: List[CategoryBin] = field(default_factory=list)

    @classmethod
    def default(cls) -> "CategoryScale":
        return cls(
            unit="nM",
            bins=[
                CategoryBin("A", 0.0, 50.0),
                CategoryBin("B", 50.0, 1000.0),
                CategoryBin("C", 1000.0, 10000.0),
                CategoryBin("D", 10000.0, None),
            ],
        )

    @classmethod
    def safety_default(cls) -> "CategoryScale":
        """Шкала для hERG из требований заказчика: мкМ, три категории.

        «меньше 10; от 10 до 20 включительно; больше 20 мкМ». Границы здесь
        расставлены иначе, чем в шкале активности, поэтому 10 мкМ — это B.
        """
        return cls(
            unit="uM",
            bins=[
                CategoryBin("A", None, 10.0, high_inclusive=False),
                CategoryBin("B", 10.0, 20.0, low_inclusive=True),
                CategoryBin("C", 20.0, None),
            ],
        )

    @classmethod
    def from_config(cls, data: dict) -> "CategoryScale":
        bins = [
            CategoryBin(
                label=str(b["label"]),
                low=None if b.get("low") is None else float(b["low"]),
                high=None if b.get("high") is None else float(b["high"]),
                low_inclusive=bool(b.get("low_inclusive", False)),
                high_inclusive=bool(b.get("high_inclusive", True)),
            )
            for b in data.get("bins", [])
        ]
        if not bins:
            return cls.default()
        return cls(unit=str(data.get("unit", "nM")), bins=bins)

    def categorize(self, value: Optional[float]) -> Optional[str]:
        """Категория для значения; None, если значения нет."""
        if value is None:
            return None
        for b in self.bins:
            if b.contains(value):
                return b.label
        return self.bins[-1].label if self.bins else None

    def legend(self) -> str:
        """Пояснительная строка под таблицу результатов."""
        parts = [b.describe(self.unit) for b in self.bins]
        return f"{self.unit}: " + "; ".join(parts)

    @property
    def labels(self) -> Sequence[str]:
        return [b.label for b in self.bins]

    def rank(self, label: Optional[str]) -> int:
        """Порядковый номер категории: 0 — самая активная. Нет данных — в конец."""
        if label is None:
            return len(self.bins)
        try:
            return list(self.labels).index(label)
        except ValueError:
            return len(self.bins)
