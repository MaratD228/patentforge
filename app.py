#!/usr/bin/env python3
"""Веб-интерфейс PatentForge (Streamlit).

Запуск:  streamlit run app.py
"""

from __future__ import annotations

import io
import sys
import tempfile
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

import streamlit as st  # noqa: E402

from patentforge.core.output_metrics import document_rows, variant_rows
from patentforge.core.activity import CategoryScale  # noqa: E402
from patentforge.export.docx_exporter import DocxOptions  # noqa: E402
from patentforge.export.markdown_exporter import export_markdown  # noqa: E402
from patentforge.export.render import structure_png  # noqa: E402
from patentforge.pipeline import run_pipeline, write_outputs  # noqa: E402

st.set_page_config(page_title="PatentForge", page_icon="📄", layout="wide")
st.title("PatentForge")
st.caption(
    "Проект международной патентной заявки на семейство биологически активных соединений — "
    "из SDF, таблиц результатов и лабораторных записок."
)

with st.sidebar:
    st.header("Исходные материалы")
    uploads = st.file_uploader(
        "Загрузите файлы: SDF со структурами, XLSX/CSV с результатами, DOCX-записки",
        type=["sdf", "sd", "mol", "xlsx", "xlsm", "csv", "tsv", "docx", "md", "txt"],
        accept_multiple_files=True,
    )
    st.caption(
        "В имени текстового файла должно быть «синтет»/«synth» или «биолог»/«bio», "
        "чтобы записку отнесли к нужному типу."
    )
    folder = st.text_input("…или путь к папке на диске", value="")

    st.header("Параметры")
    variant = st.selectbox(
        "Вариант формулы Маркуша для независимого пункта",
        options=["narrow", "medium", "broad"],
        index=1,
        format_func=lambda v: {"narrow": "Узкий", "medium": "Средний", "broad": "Широкий"}[v],
    )
    language = st.selectbox("Язык документа", ["en", "ru"], index=0)
    order = st.selectbox(
        "Порядок перенумерации",
        ["source", "potency"],
        format_func=lambda v: {"source": "по исходному порядку", "potency": "по активности"}[v],
    )
    translate = st.checkbox("Переводить методики на английский", value=True)
    appendix = st.checkbox("Добавить приложение с протоколом проверки", value=True)

    st.header("Шкала категорий активности")
    st.caption("Границы в нМ. По умолчанию — как в WO 2023/083285 A1.")
    bounds = st.text_input("Границы через запятую", value="50, 1000, 10000")
    applicant = st.text_input("Заявитель", value="")
    inventors = st.text_input("Авторы (через точку с запятой)", value="")
    title = st.text_input("Название изобретения (пусто — сгенерировать)", value="")

    run = st.button("Собрать проект заявки", type="primary", use_container_width=True)


def _scale_config(text: str) -> dict:
    try:
        edges = [float(x.strip()) for x in text.split(",") if x.strip()]
    except ValueError:
        return {}
    if not edges:
        return {}
    labels = [chr(ord("A") + i) for i in range(len(edges) + 1)]
    bins = []
    low = 0.0
    for label, high in zip(labels, edges):
        bins.append({"label": label, "low": low, "high": high})
        low = high
    bins.append({"label": labels[len(edges)], "low": low, "high": None})
    return {"unit": "nM", "bins": bins}


if run:
    workdir = Path(tempfile.mkdtemp(prefix="patentforge_"))
    paths: list[str] = []
    if uploads:
        for up in uploads:
            fp = workdir / up.name
            fp.write_bytes(up.getbuffer())
            paths.append(str(fp))
    if folder.strip():
        paths.append(folder.strip())

    if not paths:
        st.error("Не выбрано ни одного файла и не указана папка.")
        st.stop()

    with st.spinner("Чтение материалов, сопоставление соединений, построение формулы Маркуша…"):
        try:
            result = run_pipeline(
                paths=paths,
                variant=variant,
                language=language,
                order=order,
                config={"activity_scale": _scale_config(bounds)},
                applicant=applicant,
                inventors=[i.strip() for i in inventors.split(";") if i.strip()],
                title=title,
                translate_procedures=translate,
            )
        except Exception as exc:  # noqa: BLE001
            st.error(f"Не удалось собрать проект: {exc}")
            st.stop()

    st.success(
        f"Соединений: {len(result.dataset.compounds)}; "
        f"пунктов формулы: {len(result.draft.claims)} "
        f"(независимых {len(result.draft.independent_claims)})"
    )

    tabs = st.tabs(
        ["Формула Маркуша", "Соединения", "Валидация", "Документ", "Журнал источников"]
    )

    with tabs[0]:
        m = result.markush
        st.write(f"**Ядро:** {m.mcs_atoms} атомов, режим — {m.mcs_mode}")
        png = structure_png(m.formula_smiles or m.core_smiles)
        if png:
            st.image(png, caption="Общая формула (I)", width=520)
        st.code(m.formula_smiles or m.core_smiles, language=None)
        for w in m.warnings:
            st.warning(w)
        if m.scaffold_compounds:
            st.info(
                "Соединения "
                + ", ".join(str(n) for n in m.scaffold_compounds)
                + " несут мостиковый биоизостер вместо кольца. Такую вариацию нельзя "
                "описать R-группами, поэтому они совпадают со скелетом, но не "
                "описываются определениями переменных и заявлены отдельным "
                "зависимым пунктом."
            )
        st.subheader("Показатели выбранной формулы")
        for label, value, note in variant_rows(m.variants[result.selected_variant]):
            st.write(f"**{label} — {value}.** {note}")
        st.subheader("Сравнение вариантов")
        st.dataframe(
            {
                "Вариант": [v.title_ru for v in m.variants.values()],
                "Описано определениями": [
                    f"{v.metrics.coverage_matched}/{v.metrics.coverage_total} "
                    f"({v.metrics.coverage_pct}%)"
                    for v in m.variants.values()
                ],
                "Совпало со скелетом": [
                    f"{v.metrics.core_matched}/{v.metrics.coverage_total}"
                    for v in m.variants.values()
                ],
                "Размер пространства": [f"{v.metrics.space_size:,}" for v in m.variants.values()],
                "К числу примеров": [f"{v.metrics.space_per_example:.0f}x" for v in m.variants.values()],
                "Пустые альтернативы": [
                    f"{len(v.metrics.empty_alternatives)}/{len(v.metrics.support)}"
                    for v in m.variants.values()
                ],
                "Хим. валидность": [
                    "—" if v.metrics.validity_pct is None else f"{v.metrics.validity_pct}%"
                    for v in m.variants.values()
                ],
            },
            use_container_width=True,
        )
        st.subheader(f"Определения переменных — вариант «{m.variants[variant].title_ru}»")
        for line in m.variants[variant].definition_lines_en():
            st.markdown(f"- {line}")

    with tabs[1]:
        assay_ids: list[str] = []
        for c in result.dataset.compounds:
            for r in c.results:
                if r.assay_id not in assay_ids:
                    assay_ids.append(r.assay_id)
        table = {
            "№ в заявке": [c.number for c in result.dataset.compounds],
            "Исходный №": [
                c.source_labels.get("исходный номер", "—") for c in result.dataset.compounds
            ],
            "Брутто-формула": [c.formula for c in result.dataset.compounds],
            "М.м.": [c.mol_weight for c in result.dataset.compounds],
            "Синтез": ["да" if c.has_synthesis else "нет" for c in result.dataset.compounds],
        }
        for a in assay_ids:
            table[a] = [
                (lambda r: "" if (r is None or r.value is None) else f"{r.value} ({r.category})")(
                    c.result_for(a)
                )
                for c in result.dataset.compounds
            ]
        st.dataframe(table, use_container_width=True)

    with tabs[2]:
        st.write(f"**{result.report.summary()}**")
        for issue in result.report.issues:
            text = f"**{issue.code}** — {issue.message}" + (
                f"\n\n_{issue.hint}_" if issue.hint else ""
            )
            if issue.severity == "error":
                st.error(text)
            elif issue.severity == "warning":
                st.warning(text)
            else:
                st.info(text)
        if result.claim_problems:
            st.subheader("Замечания к формуле изобретения")
            for line in result.claim_problems:
                st.warning(line)

    with tabs[3]:
        outputs = write_outputs(
            result,
            workdir / "draft",
            docx_options=DocxOptions(include_appendix=appendix),
        )
        st.subheader("Показатели собранной заявки")
        for label, value, note in document_rows(result, outputs["docx"]):
            st.write(f"**{label} — {value}.** {note}")
        col1, col2, col3 = st.columns(3)
        with col1:
            st.download_button(
                "Скачать DOCX",
                data=outputs["docx"].read_bytes(),
                file_name="patent_draft.docx",
                mime="application/vnd.openxmlformats-officedocument.wordprocessingml.document",
                use_container_width=True,
            )
        with col2:
            st.download_button(
                "Скачать Markdown",
                data=export_markdown(result.draft),
                file_name="patent_draft.md",
                use_container_width=True,
            )
        with col3:
            st.download_button(
                "Скачать JSON-отчёт",
                data=outputs["report"].read_bytes(),
                file_name="patent_report.json",
                use_container_width=True,
            )
        for note in result.draft.notes:
            st.info(note)
        st.subheader("Формула изобретения")
        for claim in result.draft.claims:
            st.markdown(f"**{claim.number}.** {claim.text}")
        st.subheader("Предпросмотр документа")
        st.markdown(export_markdown(result.draft)[:20000])

    with tabs[4]:
        for line in result.dataset.ingest_log:
            st.markdown(f"- {line}")
else:
    st.info(
        "Загрузите материалы слева и нажмите «Собрать проект заявки». "
        "Для демонстрации на данных кейса укажите путь к папке «Данные от компании»."
    )
