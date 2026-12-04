"""Модель данных проекта: соединения, биологические результаты, методики, заявка."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Optional


@dataclass
class SourceRef:
    """Откуда взят факт. Нужна для трассируемости каждого утверждения в заявке."""

    file: str
    locator: str = ""

    def __str__(self) -> str:
        return f"{self.file}" + (f" ({self.locator})" if self.locator else "")


@dataclass
class AssayResult:
    """Один численный результат биологического испытания."""

    assay_id: str
    value: Optional[float]
    unit: str = "nM"
    kind: str = "IC50"
    category: Optional[str] = None
    source: Optional[SourceRef] = None
    # efficacy — активность, safety — безопасность (hERG), pk — фармакокинетика.
    # У каждой роли своя шкала категорий, а у фармакокинетики категорий нет
    # вовсе: там в заявке остаются цифры с единицами.
    role: str = "efficacy"

    @property
    def missing(self) -> bool:
        return self.value is None


@dataclass
class Analytics:
    """Аналитическая характеризация соединения."""

    lcms: Optional[str] = None
    nmr: Optional[str] = None
    appearance: Optional[str] = None
    yield_text: Optional[str] = None
    mass_text: Optional[str] = None


@dataclass
class SynthesisStep:
    """Одна стадия синтеза в исходной (русской) формулировке."""

    text_ru: str
    text_en: str = ""
    product_name: Optional[str] = None
    analytics: Analytics = field(default_factory=Analytics)
    is_shared_intermediate: bool = False
    shared_key: Optional[str] = None


@dataclass
class SynthesisProcedure:
    """Полная методика получения одного соединения."""

    source_label: str
    summary_ru: str = ""
    steps: List[SynthesisStep] = field(default_factory=list)
    final_analytics: Analytics = field(default_factory=Analytics)
    source: Optional[SourceRef] = None
    warnings: List[str] = field(default_factory=list)
    # Название по ИЮПАК, если оно указано в записке («Название: …»).
    iupac_name: str = ""
    # Записка явно сообщает, что методики нет («записей не нашёл»).
    missing_declared: bool = False


@dataclass
class Compound:
    """Соединение с единым номером заявки и всеми привязанными к нему данными."""

    number: int
    smiles: str
    inchikey: str = ""
    formula: str = ""
    mol_weight: float = 0.0
    source_labels: Dict[str, str] = field(default_factory=dict)
    results: List[AssayResult] = field(default_factory=list)
    synthesis: Optional[SynthesisProcedure] = None
    iupac_name: Optional[str] = None
    sources: List[SourceRef] = field(default_factory=list)

    def result_for(self, assay_id: str) -> Optional[AssayResult]:
        for r in self.results:
            if r.assay_id == assay_id:
                return r
        return None

    @property
    def has_synthesis(self) -> bool:
        return self.synthesis is not None and bool(self.synthesis.steps)

    @property
    def has_any_activity(self) -> bool:
        return any(not r.missing for r in self.results)


@dataclass
class Assay:
    """Описание биологического испытания (протокол)."""

    assay_id: str
    title_en: str
    title_ru: str
    kind: str = "IC50"
    unit: str = "nM"
    protocol_ru: str = ""
    protocol_en: str = ""
    reference_inhibitor: Optional[str] = None
    source: Optional[SourceRef] = None
    # efficacy / safety / pk — см. AssayResult.role.
    role: str = "efficacy"
    # Тип испытания: biochemical — на выделенном белке, cellular — на клеточной
    # линии, safety — безопасность, pk — фармакокинетика. Нужен, чтобы мишенью
    # заявки не становилась клеточная линия: заголовок получался
    # «SMALL MOLECULE INHIBITORS OF MDA-MB-436», а MDA-MB-436 — это клетки.
    modality: str = ""
    # Результаты по контрольным образцам: «Ref-A» -> 3.4. По требованиям
    # заказчика цифры по контролям в заявке не скрываются.
    references: Dict[str, Optional[float]] = field(default_factory=dict)


@dataclass
class Dataset:
    """Результат слоя ingest + сопоставления: всё, из чего собирается заявка."""

    compounds: List[Compound] = field(default_factory=list)
    assays: List[Assay] = field(default_factory=list)
    shared_intermediates: List[SynthesisStep] = field(default_factory=list)
    ingest_log: List[str] = field(default_factory=list)
    unmatched: List[str] = field(default_factory=list)
    # Настройки прибора и варианты градиента ЖХ-МС: в методиках синтеза стоит
    # только пометка «старт градиента: 70% водной фазы», а сам метод описан
    # отдельным документом. Тип — ingest.analytics_reader.AnalyticalMethods.
    analytical_methods: object = None

    def assay(self, assay_id: str) -> Optional[Assay]:
        for a in self.assays:
            if a.assay_id == assay_id:
                return a
        return None
