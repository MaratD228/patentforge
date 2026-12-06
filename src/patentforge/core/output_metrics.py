"""Показатели фактически выбранного варианта и загруженного проекта."""
from zipfile import ZipFile
from xml.etree import ElementTree as ET
import unicodedata


def variant_rows(variant):
    m = variant.metrics
    supported = sum(bool(item.compounds) for item in m.support)
    total = len(m.support)
    def n(value):
        return f"{value:,}".replace(",", " ").replace(".", ",")
    if not m.validity_sampled:
        check = "Нет проверки"
        explanation = "Для этого варианта нет результатов проверки структур."
    else:
        check = f"{n(m.validity_valid)} из {n(m.validity_sampled)} ({n(m.validity_pct)} %)"
        if variant.enumerated_only:
            explanation = "Узкий вариант перечисляет сочетания из исходных структур. Они учтены как корректные по построению."
        else:
            scope = "все сочетания" if m.validity_exhaustive else "выборку сочетаний"
            explanation = f"Программа проверила {scope}. Число слева показывает, сколько молекул удалось собрать с допустимыми связями. Активность этих молекул оценивают в эксперименте."
    return [
        ("Охвачено соединений", f"{n(m.coverage_matched)} из {n(m.coverage_total)}", "Столько исходных соединений соответствует и общему каркасу, и условиям для его переменных частей."),
        ("Возможные сочетания", n(m.space_size), f"Столько комбинаций допускает выбранная модель. На один исходный пример приходится примерно {n(m.space_per_example)} комбинаций."),
        ("Варианты с примерами", f"{n(supported)} из {n(total)}" if total else "Нет вариантов для оценки", "Для стольких вариантов атома, кольца или заместителя нашлось хотя бы одно соединение в исходных данных."),
        ("Варианты без примеров", n(len(m.empty_alternatives)), "Столько разрешённых вариантов ни разу не встретилось в исходных соединениях. Для них стоит проверить обоснование в описании."),
        ("Химически корректные структуры", check, explanation),
    ]


def document_rows(result, docx_path):
    compounds = result.dataset.compounds
    rows = [
        ("Методики получения", f"{sum(c.has_synthesis for c in compounds)} из {len(compounds)}", "Соединения, для которых удалось сопоставить описание синтеза."),
        ("Результаты испытаний", f"{sum(c.has_any_activity for c in compounds)} из {len(compounds)}", "Соединения хотя бы с одним численным результатом испытания."),
    ]
    from patentforge.draft.builder import SECTION_TITLES
    lang = result.draft.language
    ns = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
    with ZipFile(docx_path) as z:
        root = ET.fromstring(z.read("word/document.xml"))
    lines = ["".join(t.text or "" for t in p.iter(ns + "t")).strip() for p in root.iter(ns + "p")]
    titles = SECTION_TITLES[lang]
    expected = [titles[key] for key in ("summary","detailed","examples")] + ["CLAIMS" if lang=="en" else "ФОРМУЛА ИЗОБРЕТЕНИЯ"]
    missing = [h for h in expected if h not in lines]
    rows.append(("Обязательные разделы кейса", f"{4-len(missing)} из 4", "Проверены заголовки сущности изобретения, подробного описания, примеров и формулы в DOCX." + (" Отсутствуют: " + ", ".join(missing) + "." if missing else "")))
    if lang == "en":
        hits = sum(any("CYRILLIC" in unicodedata.name(ch, "") for ch in line) for line in lines)
        rows.append(("Абзацы с кириллицей", str(hits), "Столько абзацев основного текста DOCX, включая ячейки таблиц и приложение, содержат кириллицу. Среди них могут быть имена и названия файлов."))
    return rows


def automatic_review_rows(result, docx_path, elapsed):
    from docx import Document

    links = []
    expected = []
    for compound in result.dataset.compounds:
        if compound.has_synthesis:
            links.append(compound.synthesis.source)
        for measurement in compound.results:
            if measurement.missing:
                continue
            links.append(measurement.source)
            if measurement.role in {"efficacy", "safety"}:
                expected.append((str(compound.number), f"{measurement.assay_id} IC₅₀", measurement.category))

    observed = set()
    for table in Document(docx_path).tables:
        header = [cell.text.strip() for cell in table.rows[0].cells]
        if header[0] not in {"Example No.", "№ примера"}:
            continue
        for row in table.rows[1:]:
            values = [cell.text.strip() for cell in row.cells]
            observed.update((values[0], column, value) for column, value in zip(header[1:], values[1:]))

    documented = sum(bool(source and source.file) for source in links)
    preserved = sum(bool(category and (number, assay, category) in observed)
                    for number, assay, category in expected)
    variant = result.markush.variants.get(result.selected_variant)
    unsupported = len(variant.metrics.empty_alternatives) if variant else None
    return [
        ("Связи с указанным источником", f"{documented} из {len(links)}" if links else "Нет данных для проверки",
         "Для скольких привязанных методик и измерений указан исходный файл. Правильность самой привязки измеряется по проверенному эталону."),
        ("Результаты испытаний в DOCX", f"{preserved} из {len(expected)}" if expected else "Нет данных для проверки",
         "Сверены категории активности и безопасности по номеру соединения и названию испытания. Охват проверки ограничен этими таблицами."),
        ("Варианты формулы без примеров", str(unsupported) if unsupported is not None else "Нет данных для проверки",
         "Число вариантов в формуле Маркуша без примера среди исходных соединений. Проверка охватывает варианты формулы."),
        ("Время автоматической сборки", f"{elapsed:.2f} с".replace(".", ","),
         "Время обработки данных и создания файлов на сервере. Время внешней правки DOCX приложению недоступно."),
    ]
