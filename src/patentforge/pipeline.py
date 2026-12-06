"""Полный пайплайн: от папки с материалами до готового DOCX."""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Sequence

from patentforge.core.activity import CategoryScale
from patentforge.core.markush import MarkushModel, build_markush
from patentforge.core.registry import build_dataset
from patentforge.core.validator import ValidationReport, validate
from patentforge.draft.builder import build_draft, lint_claims
from patentforge.draft.document import PatentDraft
from patentforge.export.docx_exporter import DocxOptions, export_docx, export_appendix_docx
from patentforge.export.markdown_exporter import export_markdown
from patentforge.ingest import classify
from patentforge.ingest.notes_reader import read_text
from patentforge.models import Dataset
from patentforge.paths import find_files, resolve

SDF_EXT = (".sdf", ".sd", ".mol")
TABLE_EXT = (".xlsx", ".xlsm", ".csv", ".tsv")
TEXT_EXT = (".docx", ".md", ".txt")

# По каким признакам в имени файла текст относится к синтезу, а какой — к биологии.
SYNTH_HINTS = classify.SYNTH_HINTS
BIO_HINTS = classify.BIO_HINTS


@dataclass
class Inputs:
    """Разложенные по типам входные файлы."""

    sdf: List[Path] = field(default_factory=list)
    tables: List[Path] = field(default_factory=list)
    synthesis: List[Path] = field(default_factory=list)
    bio: List[Path] = field(default_factory=list)
    analytics: List[Path] = field(default_factory=list)
    instructions: List[Path] = field(default_factory=list)
    unclassified: List[Path] = field(default_factory=list)

    def describe(self) -> List[str]:
        out = []
        for label, items in (
            ("структуры (SDF)", self.sdf),
            ("таблицы результатов", self.tables),
            ("записки по синтезу", self.synthesis),
            ("протоколы биологии", self.bio),
            ("настройки приборов", self.analytics),
            ("требования к заявке", self.instructions),
            ("не распознано", self.unclassified),
        ):
            if items:
                out.append(f"{label}: " + ", ".join(p.name for p in items))
        return out


def classify_inputs(paths: Sequence[str | Path]) -> Inputs:
    """Раскладывает файлы по типам: по расширению, а текст — по имени и содержимому."""
    inputs = Inputs()
    for raw in paths:
        p = resolve(raw)
        if p.is_dir():
            nested = classify_inputs(
                find_files(p, SDF_EXT) + find_files(p, TABLE_EXT) + find_files(p, TEXT_EXT)
            )
            inputs.sdf += nested.sdf
            inputs.tables += nested.tables
            inputs.synthesis += nested.synthesis
            inputs.bio += nested.bio
            inputs.analytics += nested.analytics
            inputs.instructions += nested.instructions
            inputs.unclassified += nested.unclassified
            continue
        if not p.is_file():
            continue
        suffix = p.suffix.lower()
        if suffix in SDF_EXT:
            inputs.sdf.append(p)
        elif suffix in TABLE_EXT:
            inputs.tables.append(p)
        elif suffix in TEXT_EXT:
            try:
                text = read_text(p)
            except Exception:
                text = ""
            role = classify.classify_text(p, text)
            bucket = {
                "synthesis": inputs.synthesis,
                "bio": inputs.bio,
                "analytics": inputs.analytics,
                "instructions": inputs.instructions,
            }.get(role or "", inputs.unclassified)
            bucket.append(p)
        else:
            inputs.unclassified.append(p)
    return inputs


@dataclass
class PipelineResult:
    """Всё, что получилось: данные, формула, проект, отчёты."""

    dataset: Dataset
    markush: MarkushModel
    draft: PatentDraft
    report: ValidationReport
    claim_problems: List[str]
    inputs: Inputs
    selected_variant: str


def load_config(path: Optional[str | Path] = None) -> Dict:
    """Читает конфигурацию (шкала категорий, пороги). Без файла — значения по умолчанию."""
    if path is None:
        return {}
    fp = resolve(path)
    if not fp.is_file():
        return {}
    return json.loads(fp.read_text(encoding="utf-8"))


def run_pipeline(
    paths: Sequence[str | Path],
    variant: str = "medium",
    language: str = "en",
    order: str = "source",
    config: Optional[Dict] = None,
    applicant: str = "",
    inventors: Sequence[str] = (),
    title: str = "",
    translate_procedures: bool = True,
    validity_samples: int = 400,
    mcs_timeout: int = 120,
    llm_polish: bool = False,
    llm_provider: str = "auto",
    llm_model: Optional[str] = None,
) -> PipelineResult:
    """Запускает весь путь: чтение -> сопоставление -> Маркуш -> проект -> валидация."""
    cfg = config or {}
    scale = CategoryScale.from_config(cfg.get("activity_scale", {})) if cfg.get("activity_scale") else CategoryScale.default()
    min_examples = int(cfg.get("min_examples_for_class", 2))

    inputs = classify_inputs(paths)
    if not inputs.sdf:
        raise ValueError(
            "Среди входных файлов нет ни одного SDF со структурами. "
            "Структуры обязательны: активность и методики привязываются к ним."
        )

    dataset = build_dataset(
        sdf_paths=inputs.sdf,
        table_paths=inputs.tables,
        synthesis_paths=inputs.synthesis,
        bio_paths=inputs.bio,
        analytics_paths=inputs.analytics,
        scale=scale,
        order=order,
    )
    for line in inputs.describe():
        dataset.ingest_log.insert(0, line)
    for p in inputs.unclassified:
        dataset.ingest_log.append(
            f"{p.name}: роль файла не определена ни по имени, ни по содержимому — "
            f"файл не использован. Добавьте в имя «синтет»/«synth» или «биолог»/«bio»."
        )

    primary = None
    counts: Dict[str, int] = {}
    for c in dataset.compounds:
        for r in c.results:
            if not r.missing:
                counts[r.assay_id] = counts.get(r.assay_id, 0) + 1
    if counts:
        primary = max(counts, key=lambda k: counts[k])

    markush = build_markush(
        dataset.compounds,
        primary_assay=primary,
        mcs_timeout=mcs_timeout,
        min_examples_for_class=min_examples,
        validity_samples=validity_samples,
    )

    draft = build_draft(
        dataset=dataset,
        markush=markush,
        scale=scale,
        selected_variant=variant,
        language=language,
        applicant=applicant,
        inventors=inventors,
        title=title,
        translate_procedures=translate_procedures,
    )
    if llm_polish:
        polish_stats = _polish_draft(draft, provider=llm_provider, model=llm_model)
        if int(polish_stats["не_выполнено"]) and not int(polish_stats["принято"]):
            draft.notes.append(
                f"Языковая правка через LLM не выполнена: {polish_stats['причина']} "
                f"Текст остался в версии, собранной по правилам."
            )
        else:
            draft.notes.append(
                f"Языковая правка через LLM ({llm_provider}): абзацев отправлено "
                f"{polish_stats['отправлено']}, принято {polish_stats['принято']}, "
                f"отклонено из-за изменения чисел {polish_stats['отклонено_числа']}, "
                f"не выполнено {polish_stats['не_выполнено']}. "
                f"Непринятые абзацы остались в версии, собранной по правилам."
            )
        draft.translation_stats["llm_правка"] = polish_stats

    claim_problems = lint_claims(draft)
    report = validate(
        dataset,
        markush=markush,
        selected_variant=variant,
        translation_stats=draft.translation_stats,
    )

    return PipelineResult(
        dataset=dataset,
        markush=markush,
        draft=draft,
        report=report,
        claim_problems=claim_problems,
        inputs=inputs,
        selected_variant=variant,
    )


def write_outputs(
    result: PipelineResult,
    out_prefix: str | Path,
    docx_options: Optional[DocxOptions] = None,
) -> Dict[str, Path]:
    """Пишет DOCX, Markdown и JSON-отчёт. Возвращает пути."""
    prefix = Path(out_prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)

    # Сходство источников считается до экспорта: таблица печатается в приложении.
    similarity = _similarity_dict(result)
    result.draft.similarity_rows = [
        [
            f["файл"],
            f"{f['сходство_с_заявкой']:.3f}",
            f["ближайший_раздел"] or "—",
            f"{f['сходство_с_разделом']:.3f}",
            ", ".join(f["общие_термины"][:6]),
        ]
        for f in similarity.get("файлы", [])
    ]

    # Машинные записи структур нужны поверенному для сверки, но в тело
    # заявки не входят: они печатаются в приложении.
    result.draft.smiles_rows = [
        [str(c.number), c.smiles or "", c.formula or "", f"{c.mol_weight:.2f}" if c.mol_weight else ""]
        for c in result.dataset.compounds
    ]

    docx_path = export_docx(
        result.draft,
        prefix.with_suffix(".docx"),
        options=docx_options,
        report=result.report,
        claim_problems=result.claim_problems,
        ingest_log=result.dataset.ingest_log,
    )
    appendix_path = prefix.with_name(prefix.name + "_appendix").with_suffix(".docx")
    export_appendix_docx(
        appendix_path,
        result.draft,
        report=result.report,
        claim_problems=result.claim_problems,
        ingest_log=result.dataset.ingest_log,
        options=docx_options,
    )

    md_path = prefix.with_suffix(".md")
    md_path.write_text(export_markdown(result.draft), encoding="utf-8")

    report_path = prefix.with_name(prefix.name + "_report").with_suffix(".json")
    report_path.write_text(
        json.dumps(_report_dict(result), ensure_ascii=False, indent=2), encoding="utf-8"
    )
    return {
        "docx": docx_path,
        "appendix": appendix_path,
        "markdown": md_path,
        "report": report_path,
    }


def _polish_draft(draft: PatentDraft, provider: str = "auto", model: Optional[str] = None) -> Dict[str, int]:
    """Прогоняет абзацы примеров через LLM с проверкой сохранности чисел."""
    from patentforge.llm.polish import polish_text

    stats: Dict[str, object] = {
        "отправлено": 0,
        "принято": 0,
        "отклонено_числа": 0,
        "не_выполнено": 0,
        "причина": "",
    }
    section = draft.section("examples")
    if section is None:
        return stats
    for block in section.blocks:
        if block.kind != "paragraph" or len(block.text) < 80:
            continue
        stats["отправлено"] = int(stats["отправлено"]) + 1
        result = polish_text(block.text, provider=provider, model=model)
        if result.accepted:
            block.text = result.text
            stats["принято"] = int(stats["принято"]) + 1
        elif result.lost_numbers or result.added_numbers:
            stats["отклонено_числа"] = int(stats["отклонено_числа"]) + 1
        else:
            stats["не_выполнено"] = int(stats["не_выполнено"]) + 1
            if not stats["причина"]:
                stats["причина"] = result.reason
    return stats


def _similarity_dict(result: PipelineResult) -> Dict:
    """TF-IDF: какая часть каждого исходного файла дошла до текста заявки."""
    from patentforge.core.provenance import (
        compare_sources_to_patent,
        section_texts,
        source_texts,
    )

    files = (
        result.inputs.sdf
        + result.inputs.tables
        + result.inputs.synthesis
        + result.inputs.bio
        + result.inputs.analytics
        + result.inputs.unclassified
    )
    return compare_sources_to_patent(source_texts(files), section_texts(result.draft))


def _report_dict(result: PipelineResult) -> Dict:
    m = result.markush
    return {
        "входные_файлы": {
            "структуры": [p.name for p in result.inputs.sdf],
            "таблицы": [p.name for p in result.inputs.tables],
            "синтез": [p.name for p in result.inputs.synthesis],
            "биология": [p.name for p in result.inputs.bio],
            "не_распознано": [p.name for p in result.inputs.unclassified],
        },
        "журнал_сопоставления": result.dataset.ingest_log,
        "соединения": [
            {
                "номер": c.number,
                "исходный_номер": c.source_labels.get("исходный номер"),
                "smiles": c.smiles,
                "брутто_формула": c.formula,
                "молекулярная_масса": c.mol_weight,
                "есть_методика_синтеза": c.has_synthesis,
                "результаты": [
                    {
                        "тест": r.assay_id,
                        "значение": r.value,
                        "единица": r.unit,
                        "категория": r.category,
                        "источник": str(r.source) if r.source else None,
                    }
                    for r in c.results
                ],
            }
            for c in result.dataset.compounds
        ],
        "формула_маркуша": {
            "режим_mcs": m.mcs_mode,
            "атомов_в_ядре": m.mcs_atoms,
            "ядро_smiles": m.core_smiles,
            "формула_cxsmiles": m.formula_smiles,
            "ядро_smarts": m.core_smarts,
            "переменных_атомов": len(m.ring_positions),
            "r_позиций": len(m.substituent_positions),
            "предупреждения": m.warnings,
            "выбранный_вариант": result.selected_variant,
            "варианты": {
                level: {
                    "название": v.title_ru,
                    "покрытие": f"{v.metrics.coverage_matched}/{v.metrics.coverage_total}",
                    "покрытие_процент": v.metrics.coverage_pct,
                    "размер_пространства": v.metrics.space_size,
                    "отношение_к_примерам": v.metrics.space_per_example,
                    "пустых_альтернатив": len(v.metrics.empty_alternatives),
                    "всего_альтернатив": len(v.metrics.support),
                    "доля_пустых_процент": v.metrics.empty_fraction_pct,
                    "химическая_валидность_процент": v.metrics.validity_pct,
                    "комбинаций_проверено": v.metrics.validity_sampled,
                    "полный_перебор": v.metrics.validity_exhaustive,
                    "перечень_пустых": v.metrics.empty_alternatives,
                    "определения": v.definition_lines_en(),
                }
                for level, v in m.variants.items()
            },
        },
        "валидация": {
            "итог": result.report.summary(),
            "проверок": result.report.checks_run,
            "ошибок": len(result.report.errors),
            "предупреждений": len(result.report.warnings),
            "статистика": result.report.stats,
            "находки": [
                {"уровень": i.severity, "код": i.code, "сообщение": i.message, "подсказка": i.hint}
                for i in result.report.issues
            ],
        },
        "качество_перевода": result.draft.translation_stats,
        "сходство_источников_с_заявкой": _similarity_dict(result),
        "пометки": result.draft.notes,
        "замечания_к_формуле_изобретения": result.claim_problems,
        "формула_изобретения": [
            {
                "номер": c.number,
                "независимый": c.independent,
                "объект": c.object_type,
                "текст": c.text,
            }
            for c in result.draft.claims
        ],
    }
