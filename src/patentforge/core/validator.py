"""Валидатор согласованности проекта заявки.

Проверки отвечают требованиям кейса и дефектам, найденным в реальных патентах
из материалов «Законов РФ»: разрывы в нумерации, номера в таблице без примера
синтеза, переменные формулы без подтверждения примерами, осиротевшие протоколы,
пункты формулы, опирающиеся на не раскрытые признаки.

Валидатор ничего не «починяет» молча: он возвращает отчёт, который попадает
в приложение к документу и в консоль.
"""

from __future__ import annotations

import re

from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence

from patentforge.core.markush import MarkushModel, MarkushVariant
from patentforge.models import Dataset

Severity = str  # "error" | "warning" | "info"


@dataclass
class Issue:
    """Одна находка валидатора."""

    severity: Severity
    code: str
    message: str
    hint: str = ""

    def __str__(self) -> str:
        return f"[{self.severity.upper()}] {self.code}: {self.message}"


@dataclass
class ValidationReport:
    """Итог проверки."""

    issues: List[Issue] = field(default_factory=list)
    checks_run: int = 0
    stats: Dict[str, object] = field(default_factory=dict)

    @property
    def errors(self) -> List[Issue]:
        return [i for i in self.issues if i.severity == "error"]

    @property
    def warnings(self) -> List[Issue]:
        return [i for i in self.issues if i.severity == "warning"]

    @property
    def infos(self) -> List[Issue]:
        return [i for i in self.issues if i.severity == "info"]

    @property
    def ok(self) -> bool:
        return not self.errors

    def add(self, severity: Severity, code: str, message: str, hint: str = "") -> None:
        self.issues.append(Issue(severity, code, message, hint))

    def summary(self) -> str:
        return (
            f"проверок: {self.checks_run}; ошибок: {len(self.errors)}; "
            f"предупреждений: {len(self.warnings)}; замечаний: {len(self.infos)}"
        )


def _compact(numbers: Sequence[int]) -> str:
    if not numbers:
        return "—"
    nums = sorted(set(numbers))
    out: List[str] = []
    start = prev = nums[0]
    for n in nums[1:]:
        if n == prev + 1:
            prev = n
            continue
        out.append(str(start) if start == prev else f"{start}-{prev}")
        start = prev = n
    out.append(str(start) if start == prev else f"{start}-{prev}")
    return ", ".join(out)


_PLACEHOLDER_RE = re.compile(r"\[\*\]|\*\]|\[[0-9]*\*|\bNone\b|\?\?")


def _check_formula_text(report: "ValidationReport", markush: MarkushModel, variant: MarkushVariant) -> None:
    """Текст пункта 1 согласован с рисунком формулы и сам с собой.

    Проверяет: в определениях нет машинных записей фрагментов («[*]CC»),
    в перечне одного определения нет повторов, каждая переменная рисунка
    определена в тексте, и наоборот; каждая группа «(S1)», на которую
    ссылается текст, нарисована.
    """
    for lang, lines in (("en", variant.definition_lines_en()), ("ru", variant.definition_lines_ru())):
        for line in lines:
            if _PLACEHOLDER_RE.search(line):
                report.add(
                    "error",
                    "MARKUSH_TEXT_PLACEHOLDER",
                    f"В определении ({lang}) осталась машинная запись вместо названия: «{line[:120]}».",
                )
            head, _, rest = line.partition(" is " if lang == "en" else " представляет собой ")
            if not rest:
                continue
            body = rest.rstrip(";").split(", and the atom")[0].split(", а атом")[0]
            items = [x.strip() for x in re.split(r",\s+|\s+or\s+|\s+или\s+", body) if x.strip()]
            dup = sorted({x for x in items if items.count(x) > 1})
            if dup:
                report.add(
                    "error",
                    "MARKUSH_TEXT_DUPLICATE",
                    f"В определении {head.strip()} ({lang}) значения повторяются: {', '.join(dup)}.",
                )
    drawn = set()
    if markush.formula_smiles and "|$" in markush.formula_smiles:
        labels = markush.formula_smiles.split("|$", 1)[1].split("$", 1)[0].split(";")
        drawn = {x for x in labels if x}
    defined = (
        {rv.label for rv in variant.ring_variations}
        | {rp.label for rp in variant.ring_positions}
        | {sp.label for sp in variant.substituent_positions}
    )
    if drawn and drawn != defined:
        missing = sorted(drawn - defined)
        extra = sorted(defined - drawn)
        report.add(
            "error",
            "MARKUSH_DRAWING_MISMATCH",
            "Переменные на рисунке формулы (I) и в тексте пункта 1 не совпадают"
            + (f"; на рисунке без определения: {', '.join(missing)}" if missing else "")
            + (f"; определены, но не нарисованы: {', '.join(extra)}" if extra else "")
            + ".",
        )
    text = " ".join(variant.definition_lines_en())
    referenced = set(re.findall(r"\((S\d+)\)", text))
    known = set((markush.drawn_groups or {}).values())
    if referenced - known:
        report.add(
            "error",
            "MARKUSH_GROUP_NOT_DRAWN",
            "Текст ссылается на группы без рисунка: " + ", ".join(sorted(referenced - known)) + ".",
        )


def validate(
    dataset: Dataset,
    markush: Optional[MarkushModel] = None,
    selected_variant: str = "medium",
    require_synthesis_for_all: bool = False,
    translation_stats: Optional[Dict[str, object]] = None,
) -> ValidationReport:
    """Полная проверка согласованности набора данных и формулы Маркуша."""
    report = ValidationReport()
    compounds = sorted(dataset.compounds, key=lambda c: c.number)

    # 1. Сквозная нумерация 1..N без разрывов и дублей.
    report.checks_run += 1
    numbers = [c.number for c in compounds]
    expected = list(range(1, len(compounds) + 1))
    if numbers != expected:
        report.add(
            "error",
            "NUMBERING_NOT_SEQUENTIAL",
            f"Нумерация соединений не является непрерывной 1..{len(compounds)}: получено {_compact(numbers)}.",
            "Проверьте слой сопоставления: номера присваиваются подряд независимо от исходных кодов.",
        )
    if len(set(numbers)) != len(numbers):
        report.add("error", "NUMBERING_DUPLICATE", "Есть повторяющиеся номера соединений.")

    # 2. Уникальность структур.
    report.checks_run += 1
    seen: Dict[str, int] = {}
    for c in compounds:
        key = c.inchikey or c.smiles
        if key in seen:
            report.add(
                "error",
                "DUPLICATE_STRUCTURE",
                f"Соединения {seen[key]} и {c.number} имеют одинаковую структуру.",
                "Дедупликация по InChIKey не сработала — проверьте входные файлы.",
            )
        else:
            seen[key] = c.number

    # 3. Каждый номер в таблице результатов должен иметь пример синтеза.
    report.checks_run += 1
    with_activity_no_synth = [
        c.number for c in compounds if c.has_any_activity and not c.has_synthesis
    ]
    if with_activity_no_synth:
        report.add(
            "error",
            "ACTIVITY_WITHOUT_SYNTHESIS",
            "Есть соединения с биологическими данными, но без методики синтеза: "
            f"{_compact(with_activity_no_synth)}.",
            "Такое расхождение — классический дефект реальных заявок (например, Пример 45 "
            "в EA 033923). Либо добавьте методику, либо исключите соединение из таблицы.",
        )

    # 4. Соединения без данных вообще.
    report.checks_run += 1
    empty = [c.number for c in compounds if not c.has_any_activity and not c.has_synthesis]
    if empty:
        severity = "error" if require_synthesis_for_all else "warning"
        report.add(
            severity,
            "COMPOUND_WITHOUT_DATA",
            f"Соединения {_compact(empty)} заявлены структурами, но не имеют ни методики "
            f"синтеза, ни результатов испытаний.",
            "По п. 53 Правил такие структуры не подкреплены раскрытием. Их стоит либо убрать "
            "из примеров, либо оставить только в описании химического пространства.",
        )

    # 5. Соединения с синтезом, но без биологии.
    report.checks_run += 1
    synth_no_bio = [c.number for c in compounds if c.has_synthesis and not c.has_any_activity]
    if synth_no_bio:
        report.add(
            "warning",
            "SYNTHESIS_WITHOUT_ACTIVITY",
            f"Соединения {_compact(synth_no_bio)} синтезированы, но результатов испытаний нет.",
        )

    # 6. Протоколы испытаний без результатов и результаты без протокола.
    report.checks_run += 1
    result_ids = {r.assay_id for c in compounds for r in c.results}
    result_roles = {r.role for c in compounds for r in c.results}
    for assay in dataset.assays:
        # Методика фармакокинетики описывает сразу все её показатели, поэтому
        # её идентификатор («PK») не совпадает ни с одним столбцом таблицы.
        if assay.role == "pk" and "pk" in result_roles:
            pass
        elif assay.assay_id not in result_ids:
            report.add(
                "warning",
                "ORPHAN_PROTOCOL",
                f"Протокол «{assay.assay_id}» описан, но ни одного результата по нему нет.",
                "В RU 2704967 такие протоколы без результатов — отмеченный дефект.",
            )
        # Отдельные показатели фармакокинетики («Cmax», «AUC0–24») — не
        # самостоятельные испытания: методика у них общая и описана один раз.
        if not assay.protocol_ru.strip() and assay.role != "pk":
            report.add(
                "warning",
                "PROTOCOL_TEXT_MISSING",
                f"Для теста «{assay.assay_id}» нет текста протокола во входных материалах.",
            )
    for assay_id in sorted(result_ids):
        if dataset.assay(assay_id) is None:
            report.add(
                "warning",
                "RESULTS_WITHOUT_PROTOCOL",
                f"Есть результаты по тесту «{assay_id}», но методика испытания не описана.",
            )

    # 7. Частичные данные по тестам.
    report.checks_run += 1
    for assay_id in sorted(result_ids):
        missing = [
            c.number
            for c in compounds
            if (res := c.result_for(assay_id)) is not None and res.missing
        ]
        if missing:
            report.add(
                "info",
                "PARTIAL_RESULTS",
                f"По тесту «{assay_id}» нет значений для соединений {_compact(missing)}; "
                f"в таблице заявки ячейки останутся пустыми.",
            )

    # 8. Категории активности рассчитаны для всех значений.
    report.checks_run += 1
    # Показатели фармакокинетики в категории не переводятся: по требованиям
    # заказчика там остаются цифры с единицами.
    uncategorised = [
        c.number
        for c in compounds
        for r in c.results
        if r.value is not None and not r.category and r.role != "pk"
    ]
    if uncategorised:
        report.add(
            "error",
            "CATEGORY_MISSING",
            f"Для соединений {_compact(uncategorised)} есть численное значение, но категория "
            f"не присвоена — шкала категорий не покрывает этот диапазон.",
        )

    # 9. Предупреждения, пришедшие из записок.
    report.checks_run += 1
    hedges: Dict[str, List[int]] = {}
    for c in compounds:
        if c.synthesis and c.synthesis.warnings:
            for w in sorted(set(c.synthesis.warnings)):
                hedges.setdefault(w, []).append(c.number)
    for message, numbers_ in sorted(hedges.items()):
        report.add(
            "info",
            "SOURCE_NOTE_HEDGE",
            f"{message.capitalize()} — соединения {_compact(numbers_)}.",
            "Отметка сохранена из исходной записки и не исправлена автоматически.",
        )

    # 10. Формула Маркуша: покрытие и обоснованность.
    if markush is not None:
        variant: Optional[MarkushVariant] = markush.variants.get(selected_variant)
        report.checks_run += 1
        if variant is None:
            report.add("error", "MARKUSH_VARIANT_MISSING", f"Вариант «{selected_variant}» не построен.")
        else:
            m = variant.metrics
            uncovered = m.coverage_total - m.coverage_matched
            if uncovered:
                # Соединения с каркасной вариацией нельзя описать R-группами —
                # для них выпускается отдельный независимый пункт. Если непокрытых
                # ровно столько же, это объяснённый разрыв, а не дефект формулы.
                # Сравнивать нужно состав, а не количество: при равных
                # количествах проверка 1 <= 1 принимала за «объяснённый разрыв»
                # случай, когда непокрыто соединение 7, а каркасную вариацию
                # несёт соединение 12. Реальная ошибка покрытия уходила в
                # предупреждение, а в формулу — пункт, приписывавший
                # соединению 7 чужую структуру.
                explained = bool(markush.scaffold_compounds) and set(
                    m.uncovered
                ) <= set(markush.scaffold_compounds)
                if explained:
                    report.add(
                        "warning",
                        "MARKUSH_COVERAGE_SCAFFOLD",
                        f"Независимый пункт описывает {m.coverage_matched} из "
                        f"{m.coverage_total} соединений (скелету соответствуют все "
                        f"{m.core_matched}); остальные несут каркасную вариацию "
                        f"(соединения "
                        + ", ".join(str(n) for n in markush.scaffold_compounds)
                        + ") и заявлены отдельным независимым пунктом.",
                        "Проверьте, что независимый пункт на каркасную вариацию "
                        "действительно включён в формулу.",
                    )
                else:
                    report.add(
                        "error",
                        "MARKUSH_COVERAGE",
                        f"Формула Маркуша описывает {m.coverage_matched} из "
                        f"{m.coverage_total} исходных соединений.",
                        "Независимый пункт обязан охватывать все заявляемые примеры. "
                        "Покрытие считается по текстовым определениям переменных, "
                        "а не по совпадению со скелетом.",
                    )
            report.checks_run += 1
            if m.empty_alternatives:
                severity = "warning" if m.empty_fraction_pct < 50 else "error"
                report.add(
                    severity,
                    "MARKUSH_UNSUPPORTED_ALTERNATIVES",
                    f"В варианте «{variant.title_ru}» не подтверждены примерами "
                    f"{len(m.empty_alternatives)} из {len(m.support)} альтернатив "
                    f"({m.empty_fraction_pct}%): {', '.join(m.empty_alternatives[:6])}"
                    + (" и др." if len(m.empty_alternatives) > 6 else "")
                    + ".",
                    "По п. 53 Правил и обзору ФИПС 2024 на каждую альтернативу нужен пример "
                    "осуществления либо теоретическое обоснование со ссылкой на уровень техники.",
                )
            report.checks_run += 1
            # Раньше здесь было предупреждение при валидности ниже 50 %, и
            # формула USP1 с валидностью 18 % («X5 is C, N or O» на атомах
            # конденсированного цикла) уходила в документ с одним
            # предупреждением. Формула, которая при допустимом выборе
            # переменных даёт несуществующую молекулу, неверна, поэтому любой
            # провал сборки — ошибка.
            if m.validity_pct is not None and m.validity_pct < 100:
                report.add(
                    "error",
                    "MARKUSH_CHEMICAL_VALIDITY",
                    f"Только {m.validity_pct}% перебранных комбинаций переменных дают химически "
                    f"корректную структуру (проверено {m.validity_sampled} комбинаций).",
                    "Каждое сочетание значений, допускаемое текстом пункта 1, обязано "
                    "собираться в существующую молекулу. Несовместимые сочетания "
                    "исключаются оговорками либо кольцо описывается переменной Y.",
                )
            report.checks_run += 1
            _check_formula_text(report, markush, variant)
        report.checks_run += 1
        # Покрытие и валидность проверяются у всех вариантов, а не только у
        # выбранного: все три выводятся в сравнении и любой может быть выбран.
        for key, other in markush.variants.items():
            if key == selected_variant:
                continue
            om = other.metrics
            if om.coverage_matched < om.coverage_total and not set(om.uncovered) <= set(
                markush.scaffold_compounds or []
            ):
                report.add(
                    "error",
                    "MARKUSH_COVERAGE_OTHER_VARIANT",
                    f"Вариант «{other.title_ru}» описывает {om.coverage_matched} из "
                    f"{om.coverage_total} соединений (не охвачены: "
                    + _compact(om.uncovered) + ").",
                )
            if om.validity_pct is not None and om.validity_pct < 100:
                report.add(
                    "error",
                    "MARKUSH_CHEMICAL_VALIDITY_OTHER_VARIANT",
                    f"В варианте «{other.title_ru}» только {om.validity_pct}% комбинаций "
                    f"собираются в корректную структуру.",
                )
            report.checks_run += 1
            ratio = m.space_per_example
            if ratio > 1000:
                report.add(
                    "warning",
                    "MARKUSH_SPACE_TO_EXAMPLES",
                    f"Размер химического пространства превышает число примеров в {ratio:.0f} раз "
                    f"({m.space_size:,} комбинаций против {m.examples} примеров).",
                    "Числового порога в правилах нет, но при таком разрыве возникает риск "
                    "недостаточной обоснованности по п. 53 Правил — объём притязаний "
                    "заметно шире подтверждённого примерами.",
                )
        report.checks_run += 1
        for w in markush.warnings:
            report.add("warning", "MARKUSH_SCAFFOLD", w)

    # 11. Качество автоматического перевода методик.
    if translation_stats:
        report.checks_run += 1
        avg = float(translation_stats.get("средняя_остаточная_кириллица_процент", 0) or 0)
        if avg > 5:
            report.add(
                "warning",
                "TRANSLATION_RESIDUAL_RUSSIAN",
                f"В переведённых методиках осталось в среднем {avg}% кириллицы "
                f"(в основном систематические химические названия).",
                "Перевод выполнен по правилам, без LLM. Названия соединений и оставшиеся "
                "фрагменты нужно вычитать вручную либо включить проход через LLM "
                "(--llm-polish) перед подачей.",
            )

    report.stats = {
        "соединений": len(compounds),
        "с методикой синтеза": sum(1 for c in compounds if c.has_synthesis),
        "с биологическими данными": sum(1 for c in compounds if c.has_any_activity),
        "протоколов испытаний": len(dataset.assays),
        "общих промежуточных стадий": len(dataset.shared_intermediates),
    }
    return report
