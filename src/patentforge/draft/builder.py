"""Сборка разделов заявки из сопоставленных данных и формулы Маркуша.

Весь текст собирается из фактов, извлечённых из входных файлов: ни один раздел
не берётся из заранее заготовленного документа. Если факта во входных данных
нет, в тексте остаётся явная пометка, а не выдуманное утверждение.
"""

from __future__ import annotations

from rdkit import Chem

import re

from typing import Dict, List, Optional, Sequence, Tuple

from patentforge.core.activity import CategoryScale
from patentforge.core.markush import MarkushModel, MarkushVariant, _ring_options
from patentforge.core.labels import normalize_label
from patentforge.ingest.analytics_reader import resolve_gradient_marks
from patentforge.ingest.notes_reader import fact_signature
from patentforge.core.translate import strip_source_hedges, to_patent_english
from patentforge.draft.document import ClaimItem, PatentDraft, Section, TableBlock
from patentforge.models import Assay, Compound, Dataset

PLACEHOLDER = "[НЕТ ДАННЫХ ВО ВХОДНЫХ МАТЕРИАЛАХ]"   # для протокола и приложения
TO_FILL = {"en": "[to be completed]", "ru": "[подлежит заполнению]"}

# Признаки, запрещённые в пункте на фармацевтическую композицию
# (п. 46(3) Требований Роспатента, действует с 29.04.2023).
FORBIDDEN_IN_COMPOSITION = (
    "dose",
    "dosage",
    "mg/kg",
    "regimen",
    "administered",
    "pharmacokinetic",
    "viscosity",
    "once daily",
    "доз",
    "режим",
    "введени",
    "вязкост",
    "фармакокинет",
)

SECTION_TITLES = {
    "en": {
        "technical_field": "TECHNICAL FIELD",
        "background": "BACKGROUND",
        "summary": "SUMMARY",
        "detailed": "DETAILED DESCRIPTION",
        "examples": "EXAMPLES",
        "claims": "CLAIMS",
    },
    "ru": {
        "technical_field": "ОБЛАСТЬ ТЕХНИКИ",
        "background": "УРОВЕНЬ ТЕХНИКИ",
        "summary": "СУЩНОСТЬ ИЗОБРЕТЕНИЯ",
        "detailed": "ПОДРОБНОЕ ОПИСАНИЕ",
        "examples": "ПРИМЕРЫ",
        "claims": "ФОРМУЛА ИЗОБРЕТЕНИЯ",
    },
}


def _enumerate_and(items: Sequence[str], lang: str) -> str:
    """«a, b и c» — для перечней, где верны все элементы сразу."""
    values = [i for i in dict.fromkeys(items) if i]
    if not values:
        return "—"
    if len(values) == 1:
        return values[0]
    tail = " and " if lang == "en" else " и "
    return ", ".join(values[:-1]) + tail + values[-1]


_SUBSCRIPT = str.maketrans("0123456789", "\u2080\u2081\u2082\u2083\u2084\u2085\u2086\u2087\u2088\u2089")


def _formula_subscripts(formula: str) -> str:
    """C26H22F3N7O -> C\u2082\u2086H\u2082\u2082F\u2083N\u2087O. Подстрочные знаки Unicode, как в K\u2082CO\u2083 в тексте методик."""
    out = []
    for ch in formula or "":
        out.append(ch.translate(_SUBSCRIPT) if ch.isdigit() else ch)
    return "".join(out)


def _number_ranges(numbers: Sequence[int], lang: str) -> str:
    """«1 to 12», «1 to 5, 7 and 9 to 12» — вместо перечисления через запятую."""
    nums = sorted(set(int(n) for n in numbers))
    if not nums:
        return "—"
    runs: List[List[int]] = [[nums[0]]]
    for n in nums[1:]:
        if n == runs[-1][-1] + 1:
            runs[-1].append(n)
        else:
            runs.append([n])
    dash = " to " if lang == "en" else "\u2013"
    parts: List[str] = []
    for r in runs:
        if len(r) < 3:
            # «10 to 11» короче не становится и читается хуже, чем «10 и 11»
            parts.extend(str(n) for n in r)
        else:
            parts.append(f"{r[0]}{dash}{r[-1]}")
    return _enumerate_and(parts, lang)


def _enumerate(items: Sequence[str], lang: str) -> str:
    """«a», «a or b», «a, b or c» — без повторяющихся «or»."""
    values = [i for i in dict.fromkeys(items) if i]
    if not values:
        return "—"
    if len(values) == 1:
        return values[0]
    tail = " or " if lang == "en" else " или "
    return ", ".join(values[:-1]) + tail + values[-1]


def _primary_assay(dataset: Dataset) -> Optional[str]:
    """Основной тест: испытание на мишени, по которому больше всего значений.

    Испытания безопасности и фармакокинетика основными быть не могут, а
    биохимическое испытание предпочтительнее клеточного: именно оно измеряет
    действие на мишень, и именно по нему выбираются лидеры.
    """
    modality = {a.assay_id: a.modality for a in dataset.assays}
    roles = {a.assay_id: a.role for a in dataset.assays}
    counts: Dict[str, int] = {}
    for c in dataset.compounds:
        for r in c.results:
            if r.missing or r.role != "efficacy":
                continue
            if roles.get(r.assay_id, "efficacy") != "efficacy":
                continue
            counts[r.assay_id] = counts.get(r.assay_id, 0) + 1
    if not counts:
        return None
    return max(
        counts,
        key=lambda k: (modality.get(k) == "biochemical", counts[k]),
    )


def _leads(dataset: Dataset, assay_id: Optional[str], scale: CategoryScale, limit: int = 3) -> List[Compound]:
    if assay_id is None:
        return []
    scored = [
        c
        for c in dataset.compounds
        if (r := c.result_for(assay_id)) is not None and r.value is not None
    ]
    scored.sort(key=lambda c: c.result_for(assay_id).value or float("inf"))
    return scored[:limit]


# Сокращения показателей и моделей: мишенью они не являются. Без этого списка
# на наборе RU 2704967 заголовок получался «Ингибиторы AUC», хотя AUC — это
# площадь под кривой, способ подсчёта, а не биологическая мишень.
_NOT_A_TARGET = {
    "AUC", "IC50", "EC50", "MIC", "CMAX", "TMAX", "AUCT", "ED50", "LD50",
    "CELLULAR", "ENZYMATIC", "SD", "SEM", "PK", "PD", "MTD", "GI50", "KI",
    "MS", "NMR", "HPLC", "LC", "RT", "BIOLOGY", "ASSAY", "EXAMPLE", "TEST",
    "SYNTHESIS", "NOTE", "DATA", "RESULT", "RESULTS",
}


def _target_name(dataset: Dataset) -> str:
    """Название мишени: белок, на котором ставили биохимическое испытание.

    Клеточная линия («MDA-MB-436»), испытание безопасности («hERG») и
    фармакокинетика мишенью быть не могут. Раньше тип испытания не учитывался,
    и заголовок заявки получался «SMALL MOLECULE INHIBITORS OF MDA-MB-436»,
    а в BACKGROUND попадало «MDA-MB-436 is a validated biological target».
    """
    ordered = sorted(
        dataset.assays,
        key=lambda a: 0 if a.modality == "biochemical" else 1,
    )
    for pass_strict in (True, False):
        for a in ordered:
            if a.modality in ("cellular", "safety", "pk") or a.role != "efficacy":
                continue
            name = a.assay_id.split("/")[0]
            if name.upper() in _NOT_A_TARGET:
                continue
            if pass_strict and not ("/" in a.assay_id or a.assay_id.isupper()):
                continue
            return name
    return ""


# Показание берётся из протоколов испытаний. Подставлять «пролиферативные
# заболевания», когда в источнике о них ни слова, нельзя: на наборе RU 2704967
# записка говорит про артрит, а в заявку уходило выдуманное показание.
_INDICATIONS = [
    (("молочной железы", "breast"), ("breast cancer", "рака молочной железы")),
    (("яичник", "ovarian"), ("ovarian cancer", "рака яичников")),
    (("артрит", "arthritis"), ("arthritis", "артрита")),
    (("воспал", "inflammat"), ("inflammatory disorders", "воспалительных заболеваний")),
    (("опухол", "tumour", "tumor", "рака", "cancer"), ("cancer", "рака")),
    (("диабет", "diabet"), ("diabetes", "диабета")),
    (("тромб", "thromb"), ("thrombotic disorders", "тромботических состояний")),
]
_INDICATION_UNKNOWN = ("[indication to be specified]", "[показание подлежит уточнению]")


def _indication(dataset: Dataset, lang: str = "en") -> str:
    """Показание выводится из клеточной линии, если она названа в протоколах.

    Возвращается на языке документа: иначе в русской заявке оставалось
    английское «breast cancer».
    """
    idx = 0 if lang == "en" else 1
    texts = [a.protocol_ru.lower() for a in dataset.assays]
    texts += [a.title_ru.lower() + " " + a.title_en.lower() for a in dataset.assays]
    for keys, names in _INDICATIONS:
        if any(k in text for text in texts for k in keys):
            return names[idx]
    # Ничего не распознано — показание не выдумывается, а помечается к заполнению.
    return _INDICATION_UNKNOWN[idx]


def build_draft(
    dataset: Dataset,
    markush: MarkushModel,
    scale: CategoryScale,
    selected_variant: str = "medium",
    language: str = "en",
    applicant: str = "",
    inventors: Sequence[str] = (),
    title: str = "",
    translate_procedures: bool = True,
) -> PatentDraft:
    """Собирает проект заявки."""
    lang = "ru" if language == "ru" else "en"
    titles = SECTION_TITLES[lang]
    variant = markush.variants[selected_variant]
    assay_id = _primary_assay(dataset)
    target = _target_name(dataset)
    indication = _indication(dataset, lang)
    leads = _leads(dataset, assay_id, scale)

    # Без распознанной мишени название не называет её: «ингибиторы AUC» —
    # хуже, чем нейтральное название, потому что утверждает неправду.
    if target:
        auto_title = (
            f"Small molecule inhibitors of {target} and uses thereof"
            if lang == "en"
            else f"Низкомолекулярные ингибиторы {target} и их применение"
        )
    else:
        auto_title = (
            "Small molecule compounds and uses thereof"
            if lang == "en"
            else "Низкомолекулярные соединения и их применение"
        )
    draft = PatentDraft(
        title=title or auto_title,
        language=lang,
        applicant=applicant or TO_FILL[lang],
        inventors=list(inventors) or [TO_FILL[lang]],
        ipc_codes=[],
    )

    _build_technical_field(draft, titles, target, indication, lang)
    _build_background(draft, titles, dataset, target, indication, lang)
    _build_summary(draft, titles, dataset, markush, variant, scale, assay_id, target, indication, leads, lang)
    _build_detailed(draft, titles, dataset, markush, variant, scale, assay_id, lang, target, indication)
    _build_examples(draft, titles, dataset, scale, lang, translate_procedures)
    _build_claims(draft, dataset, markush, variant, scale, assay_id, leads, target, indication, lang)
    _build_abstract(draft, dataset, target, indication, variant, lang)
    _build_reports(draft, dataset, markush)

    return draft


# --- разделы ---------------------------------------------------------------


def _build_technical_field(draft: PatentDraft, titles, target: str, indication: str, lang: str) -> None:
    s = Section("technical_field", titles["technical_field"])
    if lang == "en":
        s.para(
            f"The present disclosure relates to the field of medicinal chemistry and, more "
            f"particularly, to small molecule compounds"
            + (f" that inhibit {target}" if target else "")
            + f", to "
            f"pharmaceutical compositions comprising them and to their use in the treatment of "
            f"{indication}."
        )
    else:
        s.para(
            f"Изобретение относится к области медицинской химии, а именно к низкомолекулярным "
            f"соединениям"
            + (f", ингибирующим {target}," if target else ",")
            + f" к содержащим их фармацевтическим композициям "
            f"и к их применению для лечения заболеваний, в том числе {indication}."
        )
    draft.sections.append(s)


def _build_background(draft: PatentDraft, titles, dataset: Dataset, target: str, indication: str, lang: str) -> None:
    s = Section("background", titles["background"])
    reference = next((a.reference_inhibitor for a in dataset.assays if a.reference_inhibitor), None)
    if lang == "en":
        s.para(
            (
                f"{target} is a validated biological target the modulation of which is "
                f"relevant to {indication}. The need therefore remains for compounds that "
                f"inhibit {target} with high potency and that translate this biochemical "
                f"activity into an effect in relevant models."
                if target
                else f"There remains a need for small molecule compounds for the treatment of "
                f"{indication}."
            )
        )
        if reference:
            s.para(
                f"{reference} is used in the art as a reference inhibitor of {target} and served "
                f"as the comparator in the biochemical assay described herein. Compounds of the "
                f"present disclosure were characterised against this reference."
            )
        else:
            # Указание составителю («раздел подлежит дополнению по результатам
            # патентного поиска») в тело заявки не идёт: это служебный текст.
            # Факт отсутствия уровня техники сохраняется в пометках заявки.
            draft.notes.append(
                "BACKGROUND: уровень техники по конкретным аналогам в исходных "
                "материалах не описан, патентный поиск инструментом не выполняется. "
                "Раздел подлежит дополнению вручную."
            )
    else:
        s.para(
            (
                f"{target} является валидированной биологической мишенью, модуляция которой "
                f"значима при лечении {indication}. Сохраняется потребность в соединениях, "
                f"ингибирующих {target} с высокой активностью и проявляющих эффект в "
                f"релевантных моделях."
                if target
                else f"Сохраняется потребность в низкомолекулярных соединениях для лечения "
                f"{indication}."
            )
        )
        if reference:
            s.para(
                f"В качестве референсного ингибитора {target} в уровне техники известен "
                f"{reference}; он использован как препарат сравнения в описанном ниже "
                f"биохимическом испытании."
            )
        else:
            s.note(
                "No information on the closest prior art is available from the source materials."
                if lang == "en"
                else "Сведения о ближайших аналогах в исходных материалах отсутствуют."
            )
    draft.sections.append(s)


def _supported_embodiments(variant: MarkushVariant, lang: str) -> List[str]:
    """«X1 is CH in compounds 1, 2 and 4 to 6, and N in ...» — какие значения
    каждой переменной подтверждены конкретными примерами.

    Дословный повтор определений переменных в подробном описании ничего не
    добавляет: тот же перечень уже приведён в разделе сущности изобретения.
    Здесь перечисляются именно подтверждённые примерами значения.
    """
    # Запись значений берём из самих определений: там углерод кольца записан
    # как «CH», и расхождения между разделами быть не должно.
    spelling: Dict[str, Dict[str, str]] = {}
    for rp in variant.ring_positions:
        for option in _ring_options(rp):
            if option.startswith("C"):
                spelling.setdefault(rp.label, {})["C"] = option
    by_position: Dict[str, List] = {}
    for sup in getattr(variant.metrics, "support", []) or []:
        if sup.compounds:
            by_position.setdefault(sup.position, []).append(sup)
    lines: List[str] = []
    for label, sups in by_position.items():
        parts = []
        for sup in sups:
            value = spelling.get(label, {}).get(sup.value, sup.value)
            nums = _number_ranges(sup.compounds, lang)
            many = len(sup.compounds) > 1
            if lang == "en":
                parts.append(f"{value} in {'compounds' if many else 'compound'} {nums}")
            else:
                parts.append(f"{value} — в {'соединениях' if many else 'соединении'} {nums}")
        if lang == "en":
            lines.append(f"{label} is {_enumerate_and(parts, lang)}.")
        else:
            lines.append(f"{label} представляет собой {_enumerate_and(parts, lang)}.")
    return lines


def _formula_definitions(variant: MarkushVariant, lang: str) -> List[str]:
    return variant.definition_lines_en() if lang == "en" else variant.definition_lines_ru()


def _definition_structures(
    variant: MarkushVariant, markush: MarkushModel, lang: str
) -> List[Tuple[str, str]]:
    """Рисунки, на которые ссылаются определения: альтернативы колец Y и группы S.

    Определение «Y2 is a group of formula (Y2-a) … (Y2-k)» без рисунков
    неполно, поэтому рисунки идут и в описание, и в пункт 1.
    """
    out: List[Tuple[str, str]] = []
    for rv in variant.ring_variations:
        out.extend(rv.structures(lang))
    text = " ".join(_formula_definitions(variant, lang))
    by_label = {label: frag for frag, label in (markush.drawn_groups or {}).items()}
    for label in sorted(set(re.findall(r"\((S\d+)\)", text)), key=lambda x: int(x[1:])):
        frag = by_label.get(label)
        if not frag:
            continue
        mol = Chem.MolFromSmiles(frag)
        if mol is None:
            continue
        for atom in mol.GetAtoms():
            if atom.GetAtomicNum() == 0:
                atom.SetProp("atomLabel", "*")
        out.append((f"({label})", Chem.MolToCXSmiles(mol)))
    return out


def _build_summary(
    draft, titles, dataset: Dataset, markush: MarkushModel, variant: MarkushVariant,
    scale: CategoryScale, assay_id: Optional[str], target: str, indication: str,
    leads: Sequence[Compound], lang: str,
) -> None:
    s = Section("summary", titles["summary"])
    n = len(dataset.compounds)
    if lang == "en":
        s.para(
            f"In one aspect, provided herein is a compound having the structure of Formula (I), "
            f"or a pharmaceutically acceptable salt or solvate thereof, wherein the variable "
            f"positions are as defined below."
        )
        s.structure(markush.formula_smiles or markush.core_smiles, "Formula (I)")
        s.para("wherein:", numbered=False)
        s.bullets(_formula_definitions(variant, lang))
        for caption, smiles in _definition_structures(variant, markush, lang):
            s.structure(smiles, caption)
        s.para(
            (f"The compounds of Formula (I) inhibit {target}. " if target else "")
            + f"A total of {n} compounds falling "
            f"within Formula (I) are exemplified herein, of which "
            f"{sum(1 for c in dataset.compounds if c.has_synthesis)} are accompanied by a "
            f"synthetic procedure and analytical characterisation."
        )
        if leads and assay_id:
            parts = []
            for c in leads:
                r = c.result_for(assay_id)
                parts.append(f"compound {c.number} ({r.category})")
            s.para(
                f"In certain embodiments the compound is selected from "
                f"{_enumerate(parts, lang)}, each of which falls within the highest activity "
                f"category observed in the {assay_id} assay."
            )
        s.para(
            f"In a further aspect, provided herein is a pharmaceutical composition comprising a "
            f"compound of Formula (I), or a pharmaceutically acceptable salt thereof, and a "
            f"pharmaceutically acceptable carrier or excipient."
        )
        s.para(
            f"In a further aspect, provided herein is the use of a compound of Formula (I) for "
            f"the treatment of {indication}."
        )
    else:
        s.para(
            "Согласно одному из аспектов предложено соединение общей формулы (I) или его "
            "фармацевтически приемлемая соль либо сольват, где значения переменных приведены ниже."
        )
        s.structure(markush.formula_smiles or markush.core_smiles, "Формула (I)")
        s.para("где:", numbered=False)
        s.bullets(_formula_definitions(variant, lang))
        for caption, smiles in _definition_structures(variant, markush, lang):
            s.structure(smiles, caption)
        s.para(
            (f"Соединения формулы (I) ингибируют {target}. " if target else "")
            + f"В настоящем описании приведено {n} "
            f"соединений, охватываемых формулой (I); для "
            f"{sum(1 for c in dataset.compounds if c.has_synthesis)} из них приведены методика "
            f"синтеза и аналитическая характеризация."
        )
        s.para(
            "Согласно следующему аспекту предложена фармацевтическая композиция, содержащая "
            "соединение формулы (I) или его фармацевтически приемлемую соль и фармацевтически "
            "приемлемый носитель или вспомогательное вещество."
        )
        s.para(
            f"Согласно следующему аспекту предложено применение соединения формулы (I) для "
            f"лечения {indication}."
        )
    draft.sections.append(s)


def _build_detailed(
    draft, titles, dataset: Dataset, markush: MarkushModel, variant: MarkushVariant,
    scale: CategoryScale, assay_id: Optional[str], lang: str,
    target: str = "", indication: str = "",
) -> None:
    s = Section("detailed", titles["detailed"])
    if lang == "en":
        # Глоссарий даётся только по терминам, которые действительно
        # встречаются в определениях формулы: лишние определения вызывают
        # замечание по ясности (внешний разбор, п. 3).
        used = " ".join(_formula_definitions(variant, lang)).lower()
        glossary = [
            ("alkyl", "“C1-C6 alkyl” means a straight or branched saturated "
                      "hydrocarbon radical having from 1 to 6 carbon atoms."),
            ("cycloalkyl", "“C3-C6 cycloalkyl” means a saturated monocyclic "
                           "hydrocarbon radical having from 3 to 6 carbon atoms."),
            ("halogen", "“Halogen” means fluoro, chloro, bromo or iodo."),
            ("haloalkyl", "“Haloalkyl” means an alkyl radical in which one or more "
                          "hydrogen atoms are replaced by halogen."),
            ("methyl", "“Methyl” means the -CH₃ radical."),
            ("oxo", "“Oxo” means a divalent =O substituent; “thioxo” means =S."),
        ]
        lines_out = [text for key, text in glossary if key in used]
        lines_out.append(
            "“Pharmaceutically acceptable salt” means a salt that retains the "
            "biological activity of the parent compound and is not unacceptably toxic."
        )
        lines_out.append(
            "“Solvate” means a complex of a compound of Formula (I) with one or more "
            "molecules of a solvent."
        )
        if "bearing" in used or "optionally" in used:
            lines_out.append(
                "A position is said to “optionally bear” a group when that group may be "
                "present or absent at the position, the remaining valency being filled by "
                "hydrogen."
            )
        s.sub("Definitions")
        s.bullets(lines_out)
        s.sub("The chemical space of Formula (I)")
        s.para(
            f"The scaffold of Formula (I) is the structure common to the exemplified compounds "
            f"({markush.mcs_atoms} ring and chain atoms). The variable definitions describe "
            f"{variant.metrics.coverage_matched} of {variant.metrics.coverage_total} exemplified "
            f"compounds"
            + (
                "; the scaffold variation observed in compounds "
                + _enumerate_and([str(n) for n in markush.scaffold_compounds], lang)
                + ", in which a ring is replaced by a bridged polycyclic bioisostere, is "
                + "described by the ring variable "
                + _enumerate_and([rv.label for rv in markush.ring_variations], lang)
                + "."
                if markush.scaffold_compounds and markush.ring_variations
                else "."
            )
        )
        s.para(
            "The variable positions of Formula (I) are as defined in the Summary above."
        )
        theoretical = [
            c.number
            for c in dataset.compounds
            if not c.has_synthesis and not c.has_any_activity
        ]
        if theoretical:
            nums = _number_ranges(theoretical, lang)
            s.para(
                f"Compounds {nums} of Table 1 fall within the chemical space of Formula (I) "
                f"on structural grounds. No synthetic procedure and no assay result is "
                f"reported herein for them, and they are therefore described as part of the "
                f"chemical space rather than as worked examples."
            )
        embodiments = _supported_embodiments(variant, lang)
        if embodiments:
            s.sub("Preferred embodiments")
            s.para(
                "In certain embodiments, each variable position bears a value that is "
                "specifically exemplified herein. The values so exemplified, and the "
                "compounds supporting each of them, are as follows:"
            )
            s.bullets(embodiments)
        s.sub("Exemplary compounds of Formula (I)")
        _compound_table(s, dataset, lang)
    else:
        s.sub("Определения")
        s.bullets(
            [
                "«C1-C6-алкил» — линейный или разветвлённый насыщенный углеводородный радикал, "
                "содержащий от 1 до 6 атомов углерода.",
                "«C3-C6-циклоалкил» — насыщенный моноциклический углеводородный радикал, "
                "содержащий от 3 до 6 атомов углерода.",
                "«Галоген» — фтор, хлор, бром или иод.",
                "«Галогеналкил» — алкильный радикал, в котором один или несколько атомов "
                "водорода заменены галогеном.",
                "«Оксо» — двухвалентный заместитель =O; «тиоксо» — =S.",
                "«Фармацевтически приемлемая соль» — соль, сохраняющая биологическую активность "
                "исходного соединения и не обладающая неприемлемой токсичностью.",
            ]
        )
        s.sub("Химическое пространство формулы (I)")
        s.para(
            f"Каркас формулы (I) получен из приведённых примеров как их максимальная общая "
            f"подструктура ({markush.mcs_atoms} атомов). "
            f"Приведённые ниже определения переменных описывают "
            f"{variant.metrics.coverage_matched} из {variant.metrics.coverage_total} "
            f"приведённых соединений"
            + (
                "; соединения "
                + _enumerate_and([str(n) for n in markush.scaffold_compounds], lang)
                + " несут мостиковый полициклический биоизостер вместо кольца; эта вариация "
                  "описана переменным кольцом "
                + _enumerate_and([rv.label for rv in markush.ring_variations], lang)
                + " формулы (I)."
                if markush.scaffold_compounds
                else "."
            )
        )
        s.para("Переменные позиции формулы (I) определены в разделе сущности изобретения.")
        embodiments_ru = _supported_embodiments(variant, lang)
        if embodiments_ru:
            s.sub("Предпочтительные варианты")
            s.para(
                "В отдельных вариантах осуществления каждая переменная позиция принимает "
                "значение, подтверждённое конкретным примером. Такие значения и "
                "подтверждающие их соединения приведены ниже:"
            )
            s.bullets(embodiments_ru)
        theoretical_ru = [
            c.number
            for c in dataset.compounds
            if not c.has_synthesis and not c.has_any_activity
        ]
        if theoretical_ru:
            s.para(
                f"Соединения {_number_ranges(theoretical_ru, lang)} таблицы 1 по структуре "
                f"входят в химическое пространство формулы (I). Методика синтеза и результаты "
                f"испытаний для них в настоящем описании не приводятся, поэтому они описаны "
                f"как часть химического пространства, а не как примеры осуществления."
            )
        s.sub("Примеры соединений формулы (I)")
        _compound_table(s, dataset, lang)

    # Фармацевтические композиции и применение: без них пункты на композицию
    # и на применение не подкреплены описанием (ст. 5 PCT, Prompt.pdf §3.6).
    # Конкретных составов и доз во входных материалах нет, поэтому раздел
    # описывает только то, что не требует экспериментальных данных.
    if lang == "en":
        s.sub("Pharmaceutical compositions")
        s.para(
            "A compound of Formula (I), or a pharmaceutically acceptable salt or solvate "
            "thereof, may be formulated as a pharmaceutical composition together with one or "
            "more pharmaceutically acceptable carriers or excipients."
        )
        s.para(
            "Suitable dosage forms include tablets, capsules, granules, powders, solutions, "
            "suspensions, emulsions and compositions for parenteral administration. Suitable "
            "carriers and excipients include fillers, binders, disintegrants, lubricants, "
            "glidants, solvents, solubilisers, buffering agents and preservatives of the kind "
            "conventionally employed in pharmaceutical practice."
        )
        s.para(
            "Administration may be oral, parenteral, intravenous, intramuscular, subcutaneous, "
            "transdermal, rectal or topical. The amount of active compound, the dosage form and "
            "the regimen are selected by the attending physician according to the condition "
            "treated and the age, body weight and general state of the patient. No particular "
            "quantitative composition is required in order to obtain the effect described "
            "herein; quantitative formulation examples are not reported in the present "
            "application."
        )
        s.sub("Medical use")
        has_results = any(
            r.value is not None for c in dataset.compounds for r in c.results
        )
        if target and has_results:
            s.para(
                f"The compounds of Formula (I) inhibit {target} and are therefore useful in "
                f"the treatment of conditions that respond to such inhibition, in particular "
                f"{indication}. The results obtained in the assays described below are "
                f"reported in the examples."
            )
        else:
            # Утверждать ингибирование мишени без единого результата нельзя.
            s.para(
                f"The compounds of Formula (I) are intended for the treatment of "
                f"{indication}. The biological examples below describe the testing carried "
                f"out. No numerical assay result is reported in the source materials, and "
                f"none is stated herein."
            )
        s.para(
            "A therapeutically effective amount of a compound of Formula (I), or of a "
            "pharmaceutically acceptable salt or solvate thereof, is administered to a subject "
            "in need thereof. The treatment may be combined with other therapies at the "
            "discretion of the attending physician."
        )
    else:
        s.sub("Фармацевтические композиции")
        s.para(
            "Соединение формулы (I) или его фармацевтически приемлемая соль либо сольват может "
            "быть представлено в виде фармацевтической композиции в сочетании с одним или "
            "несколькими фармацевтически приемлемыми носителями или вспомогательными "
            "веществами."
        )
        s.para(
            "Пригодные лекарственные формы включают таблетки, капсулы, гранулы, порошки, "
            "растворы, суспензии, эмульсии и композиции для парентерального введения. В "
            "качестве носителей и вспомогательных веществ применяют наполнители, связующие, "
            "разрыхлители, скользящие и смазывающие вещества, растворители, солюбилизаторы, "
            "буферные агенты и консерванты, обычные в фармацевтической практике."
        )
        s.para(
            "Введение может быть пероральным, парентеральным, внутривенным, внутримышечным, "
            "подкожным, трансдермальным, ректальным или местным. Количество действующего "
            "вещества, лекарственную форму и режим введения выбирает лечащий врач с учётом "
            "состояния, возраста, массы тела и общего состояния пациента. Для достижения "
            "описанного эффекта конкретный количественный состав не требуется; количественные "
            "примеры составов в настоящей заявке не приводятся."
        )
        s.sub("Применение")
        has_results = any(
            r.value is not None for c in dataset.compounds for r in c.results
        )
        if target and has_results:
            s.para(
                f"Соединения формулы (I) ингибируют {target} и поэтому применимы для лечения "
                f"состояний, отвечающих на такое ингибирование, в частности {indication}. "
                f"Результаты испытаний приведены в примерах ниже."
            )
        else:
            s.para(
                f"Соединения формулы (I) предназначены для лечения {indication}. В приведённых "
                f"ниже биологических примерах описаны проведённые испытания. Численных "
                f"результатов в исходных материалах нет, и в настоящем описании они не "
                f"приводятся."
            )

    draft.sections.append(s)


# Внутренний код вещества в тексте записки: «ABC0382», «ABC-0382», «CPD 15».
_INTERNAL_CODE = re.compile(r"\b([A-Za-z]{2,6})[-_ ]?(\d{2,5})\b")


def _internal_code_map(dataset: Dataset) -> Dict[str, int]:
    """Соответствие «внутренний код целиком -> номер примера в заявке».

    Ключом должен быть код как он написан («ABC0436»), а не нормализованное
    обозначение («436»): нормализация срезает буквенный префикс, и под один
    ключ попадало всё, что кончается теми же цифрами. Название клеточной линии
    «MDA-MB-436» превращалось в заявке в «MDA-compound 24».
    """
    out: Dict[str, int] = {}
    for c in dataset.compounds:
        for key in ("метка в файле", "исходное обозначение"):
            raw = c.source_labels.get(key)
            if raw and re.search(r"[A-Za-zА-Яа-я]", str(raw)):
                out[_code_key(str(raw))] = c.number
                break
    return out


def _code_key(text: str) -> str:
    """Код без разделителей и регистра: «ABC-0436» и «ABC 0436» -> «abc0436»."""
    return re.sub(r"[-_\s]", "", text).lower()


def _mask_internal_codes(text: str, code_map: Dict[str, int], lang: str) -> str:
    """Заменяет внутренние коды на номера примеров.

    Требование заказчика: внутренние коды проекта в публичную заявку не выводить.
    Коды встречаются в тексте методик («Стадия 10. Получение ABC0382: …») и в
    протоколах доклиники («в этой постановке были ABC0382 и ABC0463»), то есть
    в тексте, который переносится в заявку дословно.
    """
    if not code_map:
        return text

    def repl(m: "re.Match[str]") -> str:
        number = code_map.get(_code_key(m.group(0)))
        if number is None:
            return m.group(0)
        return f"compound {number}" if lang == "en" else f"соединение {number}"

    return _INTERNAL_CODE.sub(repl, text)


# Заголовок стадии и ссылка на неё в уже переведённом тексте.
_STEP_HEAD = {
    "en": re.compile(r"^\s*Step\s+(\d+)\s*[.．:]\s*"),
    "ru": re.compile(r"^\s*Стади[яи]\s+(\d+)\s*[.．:]\s*"),
}
_STEP_REF = {
    "en": re.compile(r"\bthe product of step\s+(\d+)\b", re.I),
    "ru": re.compile(r"\bпродукт[а]?\s+стадии\s+(\d+)\b", re.I),
}
_STEP_REF_PAREN = {
    "en": re.compile(r"\s*\(the product of step\s+\d+\)", re.I),
    "ru": re.compile(r"\s*\(продукт[а]?\s+стадии\s+\d+\)", re.I),
}


def _source_step_number(text: str, lang: str) -> Optional[int]:
    """Номер стадии, как он записан в исходной записке."""
    m = _STEP_HEAD[lang].match(text) or _STEP_HEAD["ru"].match(text)
    return int(m.group(1)) if m else None


def _relabel_steps(text: str, mapping: Dict[int, str], label: str, lang: str) -> str:
    """Перенумеровывает стадию и её ссылки.

    В исходных записках нумерация стадий своя у каждого соединения, и в общем
    списке промежуточных продуктов подряд шли несколько «Step 4» и «Step 5», а
    ссылка «the product of step 4» указывала сразу на несколько разных стадий.
    Здесь заголовок заменяется сквозной меткой примера, а ссылки — метками тех
    стадий, на которые они указывают.
    """
    head = _STEP_HEAD[lang]
    text = head.sub(f"{label}. " if label else "", text, count=1)

    def repl(m: "re.Match[str]") -> str:
        target = mapping.get(int(m.group(1)))
        if target is None:
            return m.group(0)
        return (
            f"the product of {target}" if lang == "en" else f"продукт стадии «{target}»"
        )

    text = _STEP_REF[lang].sub(repl, text)
    # Ссылка, которую нечем разрешить, из документа убирается: номер стадии из
    # чужой записки читателю заявки ничего не говорит. Само вещество в таких
    # местах названо рядом, поэтому ничего не теряется.
    return _STEP_REF_PAREN[lang].sub("", text)


def _own_steps(proc, shared_signatures) -> list:
    """Шаги, которые действительно печатаются в примере.

    Фильтр должен быть один и тот же для нумерации и для печати: иначе метка
    «Step 1» уходила шагу, который потом отбрасывался как пересказ общей
    стадии, и пример начинался со «Step 2».
    """
    steps = [st for st in proc.steps if not st.is_shared_intermediate]
    if proc.summary_ru:
        steps = [st for st in steps if st.text_ru != proc.summary_ru]
    return [
        st for st in steps if fact_signature(st.text_ru) not in shared_signatures
    ]


def _compound_table(s, dataset: Dataset, lang: str) -> None:
    """Таблица 1 печатается сразу под своим заголовком.

    Раньше она добавлялась в конец раздела описания, поэтому заголовок
    «Exemplary compounds of Formula (I)» оставался пустым, а сама таблица
    оказывалась после раздела о применении.
    """
    # SMILES — машинная запись, в теле заявки ей не место: в эталонном
    # WO 2023/083285 таблица 1 состоит из колонок «Compound | Structure»,
    # то есть соединение задаётся изображением структуры. Строка SMILES
    # вынесена в приложение для патентного поверенного.
    headers = (
        ["No.", "Structure", "Molecular formula", "MW"]
        if lang == "en"
        else ["№", "Структура", "Брутто-формула", "М.м."]
    )
    rows = [
        [str(c.number), c.smiles, _formula_subscripts(c.formula), f"{c.mol_weight:.2f}"]
        for c in dataset.compounds
    ]
    caption = (
        "Table 1. Compounds of Formula (I) described herein"
        if lang == "en"
        else "Таблица 1. Соединения формулы (I), приведённые в описании"
    )
    s.table(
        TableBlock(caption=caption, headers=headers, rows=rows, structure_column=1)
    )


def _build_examples(
    draft, titles, dataset: Dataset, scale: CategoryScale, lang: str, translate: bool
) -> None:
    s = Section("examples", titles["examples"])
    residuals: List[float] = []
    review_needed: List[str] = []

    code_map = _internal_code_map(dataset)
    methods = dataset.analytical_methods

    def _convert(text: str) -> str:
        """Перевод с накоплением статистики качества."""
        text = strip_source_hedges(text)
        text = _mask_internal_codes(text, code_map, lang)
        # «старт градиента: 70% водной фазы» -> ссылка на метод ЖХ-МС,
        # описанный ниже одним разделом вместо обрывка в каждом примере.
        if methods is not None:
            text = resolve_gradient_marks(text, methods, lang)
        if not (translate and lang == "en"):
            return text
        tr = to_patent_english(text)
        residuals.append(tr.residual_cyrillic_pct)
        review_needed.extend(tr.needs_review)
        return _mask_internal_codes(tr.text, code_map, lang)

    # Аналитические методы: прибор и варианты градиента описываются один раз,
    # а в примерах на них даётся ссылка «LC-MS method A».
    if methods is not None and not methods.empty:
        s.sub("General analytical methods" if lang == "en" else "Общие аналитические методы")
        if methods.instrument:
            s.para(_convert(methods.instrument))
        for letter, text in sorted(methods.descriptions.items()):
            label = (
                f"LC-MS method {letter}." if lang == "en" else f"Метод ЖХ-МС {letter}."
            )
            tail = ""
            if methods.run_time:
                tail = (
                    f" Total run time {methods.run_time} min."
                    if lang == "en"
                    else f" Общая длительность прогона {methods.run_time} мин."
                )
            s.para(f"{label} {_convert(text)}{tail}")

    # Общие промежуточные продукты — один раз вместо повтора в каждом примере.
    # Метки стадий считаются заранее: общий список печатается до примеров, а
    # ссылки в нём нужно переписать теми же метками, что и в примерах.
    shared_label_by_sig: Dict[tuple, str] = {}
    for i, step in enumerate(dataset.shared_intermediates, start=1):
        sig = fact_signature(step.text_ru)
        if sig:
            shared_label_by_sig[sig] = (
                f"Intermediate {i}" if lang == "en" else f"промежуточный продукт {i}"
            )
    shared_sigs = {
        fact_signature(step.text_ru)
        for step in dataset.shared_intermediates
        if fact_signature(step.text_ru)
    }
    step_labels: Dict[int, Dict[int, str]] = {}
    for c in dataset.compounds:
        if not c.synthesis:
            continue
        printed = {id(st) for st in _own_steps(c.synthesis, shared_sigs)}
        mapping: Dict[int, str] = {}
        own_no = 0
        for st in c.synthesis.steps:
            sig = fact_signature(st.text_ru)
            label = shared_label_by_sig.get(sig)
            if label is None:
                if id(st) not in printed:
                    continue
                own_no += 1
                label = f"Step {own_no}" if lang == "en" else f"Стадия {own_no}"
            src = _source_step_number(st.text_ru, "ru")
            if src is not None:
                mapping[src] = label
        step_labels[c.number] = mapping
    # Общий список один на всю заявку, и нумерация стадий в нём своя. Ссылка
    # внутри общей стадии разрешается по той записке, откуда эта стадия взята,
    # и только если ведёт на другой общий промежуточный продукт: метка «Step 2»
    # вне примера смысла не имеет.
    shared_prefix = "Intermediate" if lang == "en" else "промежуточный продукт"
    owner_mapping: Dict[tuple, Dict[int, str]] = {}
    for c in dataset.compounds:
        if not c.synthesis:
            continue
        mapping = step_labels.get(c.number, {})
        only_shared = {
            k: v for k, v in mapping.items() if v.startswith(shared_prefix)
        }
        for st in c.synthesis.steps:
            sig = fact_signature(st.text_ru)
            if sig in shared_label_by_sig:
                owner_mapping.setdefault(sig, only_shared)

    if dataset.shared_intermediates:
        s.sub("General synthetic scheme and common intermediates" if lang == "en" else "Общая схема синтеза и общие промежуточные продукты")
        intro = (
            f"The following {len(dataset.shared_intermediates)} stages are common to several of "
            f"the exemplified compounds and are therefore described once below and referenced "
            f"from the individual examples."
            if lang == "en"
            else f"Приведённые ниже {len(dataset.shared_intermediates)} стадии являются общими для "
            f"нескольких примеров, поэтому описаны один раз, а в примерах на них даётся ссылка."
        )
        s.para(intro)
        for i, step in enumerate(dataset.shared_intermediates, start=1):
            sig = fact_signature(step.text_ru)
            text = _relabel_steps(
                _convert(step.text_ru), owner_mapping.get(sig, {}), "", lang
            )
            s.para(f"Intermediate {i}. {text}" if lang == "en" else f"Промежуточный продукт {i}. {text}")
    shared_signatures = {
        fact_signature(step.text_ru)
        for step in dataset.shared_intermediates
        if fact_signature(step.text_ru)
    }

    # Примеры синтеза по соединениям.
    s.sub("Synthetic examples" if lang == "en" else "Примеры синтеза")
    for c in dataset.compounds:
        # Соединение без методики и без результатов испытаний примером
        # осуществления не является: его место — в описании химического
        # пространства (Prompt.pdf §1.4).
        if not c.has_synthesis and not c.has_any_activity:
            continue
        label = f"Example {c.number}" if lang == "en" else f"Пример {c.number}"
        mw_label = "MW" if lang == "en" else "М.м."
        # Название по ИЮПАК инструмент не строит, но если оно есть в записке
        # («Название: …»), заголовок примера берёт его: в заявке положено
        # называть соединение, а не только брутто-формулу.
        name = _convert(c.iupac_name) if c.iupac_name else ""
        heading = f"{label}. {_formula_subscripts(c.formula)}, {mw_label} {c.mol_weight:.2f}"
        if name:
            heading = f"{label}. {name}"
            s.sub(heading)
            s.para(
                f"{_formula_subscripts(c.formula)}, {mw_label} {c.mol_weight:.2f}"
            )
        else:
            s.sub(heading)
        s.structure(c.smiles, f"{label}: compound {c.number}" if lang == "en" else f"{label}: соединение {c.number}")
        if not c.has_synthesis:
            s.note(
                f"No synthetic procedure is reported herein for compound {c.number}. The "
                f"compound is included as falling within the chemical space of Formula (I), "
                f"and not as a worked example."
                if lang == "en"
                else f"Методика синтеза для соединения {c.number} в исходных материалах не "
                f"приводится. Соединение включено как входящее в химическое пространство "
                f"формулы (I), но не как подтверждённый пример осуществления."
            )
            continue
        proc = c.synthesis
        # Пересказ общей стадии другими словами в примере не повторяем:
        # она уже описана выше в разделе общих промежуточных продуктов.
        own_steps = _own_steps(proc, shared_signatures)
        if dataset.shared_intermediates and len(own_steps) < len(proc.steps):
            s.para(
                "The common intermediates described above were used."
                if lang == "en"
                else "Использованы описанные выше общие промежуточные продукты."
            )
        mapping = step_labels.get(c.number, {})
        for st in own_steps:
            src = _source_step_number(st.text_ru, "ru")
            label = mapping.get(src, "") if src is not None else ""
            s.para(_relabel_steps(_convert(st.text_ru), mapping, label, lang))
        an = proc.final_analytics
        bits = []
        if an.mass_text:
            bits.append(f"{an.mass_text}")
        if an.yield_text:
            bits.append(("yield " if lang == "en" else "выход ") + an.yield_text)
        if an.lcms:
            bits.append(f"LC-MS: {an.lcms}")
        if an.nmr:
            bits.append(an.nmr.replace("ЯМР", "NMR") if lang == "en" else an.nmr)
        printed = " ".join(st.text_ru for st in own_steps)
        already_reported = bool(
            (an.lcms and an.lcms in printed) or (an.nmr and an.nmr in printed)
        )
        if bits and not already_reported:
            s.para("; ".join(bits))
        elif not bits:
            s.note(
                f"No analytical data are reported herein for compound {c.number}."
                if lang == "en"
                else f"Аналитические данные для соединения {c.number} не приводятся."
            )

    # Протоколы биологических испытаний.
    s.sub("Biological examples" if lang == "en" else "Биологические примеры")
    # Отдельные показатели фармакокинетики («Cmax», «AUC0–24») — не испытания:
    # методика у них одна, и для каждого печатался собственный биологический
    # пример с пометкой «протокол не приводится».
    described = [
        a for a in dataset.assays
        if a.role != "pk" or a.protocol_ru.strip()
    ]
    for i, assay in enumerate(described, start=1):
        s.sub(
            f"Biological Example {i}. {assay.title_en}"
            if lang == "en"
            else f"Биологический пример {i}. {assay.title_ru}"
        )
        if not assay.protocol_ru.strip():
            s.note(
                f"No protocol for the {assay.assay_id} assay is reported herein."
                if lang == "en"
                else f"Протокол испытания «{assay.assay_id}» не приводится."
            )
            continue
        s.para(_convert(assay.protocol_ru))
        # Контрольные образцы: по требованиям заказчика цифры по
        # ним не скрываются, в отличие от значений по самой серии.
        if assay.references:
            unit = (assay.unit or "")
            unit = "µM" if unit.lower() in ("um", "µm", "мкм") else _PK_UNITS_EN.get(unit.lower(), unit)
            items = ", ".join(
                f"{name} {value}" + (f" {unit}" if unit else "")
                for name, value in assay.references.items()
            )
            s.para(
                f"Reference compounds, IC₅₀: {items}."
                if lang == "en"
                else f"Контрольные образцы, IC₅₀: {items}."
            )

    # Таблица результатов в категориях: только показатели активности.
    # Фармакокинетика и безопасность выводятся отдельными таблицами — у них
    # другие единицы и другая шкала, и в общей таблице «Cmax, нг/мл»
    # печатался как категория IC50.
    assay_ids = []
    for c in dataset.compounds:
        for r in c.results:
            if r.role == "efficacy" and r.assay_id not in assay_ids:
                assay_ids.append(r.assay_id)
    if assay_ids:
        headers = (["Example No."] if lang == "en" else ["№ примера"]) + [
            f"{a} IC\u2085\u2080" for a in assay_ids
        ]
        rows: List[List[str]] = []
        for c in dataset.compounds:
            row = [str(c.number)]
            for a in assay_ids:
                r = c.result_for(a)
                row.append(r.category if (r and r.category) else "")
            rows.append(row)
        caption = (
            "Table 2. Biological activity of the exemplified compounds, by category"
            if lang == "en"
            else "Таблица 2. Биологическая активность приведённых соединений (категории)"
        )
        s.table(
            TableBlock(
                caption=caption,
                headers=headers,
                rows=rows,
                note=scale.legend(),
            )
        )
        s.para(
            "An empty cell means that the compound was not tested in that assay; no value has "
            "been inferred."
            if lang == "en"
            else "Пустая ячейка означает, что соединение в этом тесте не испытывали; значение не "
            "домысливалось."
        )

    _safety_table(s, dataset, lang, table_no=3 if assay_ids else 2)
    _pk_table(s, dataset, lang)

    if residuals:
        avg = round(sum(residuals) / len(residuals), 1)
        worst = round(max(residuals), 1)
        draft.notes.append(
            f"Методики и протоколы переведены на английский по правилам (без LLM). "
            f"Средняя доля непереведённой кириллицы — {avg}%, максимум по фрагменту — {worst}%. "
            f"Фрагментов, требующих ручной правки: {len(review_needed)}. "
            f"Непереведённое — это, как правило, систематические химические названия; "
            f"факты, числа, выходы и аналитика сохранены без изменений."
        )
        draft.translation_stats = {
            "средняя_остаточная_кириллица_процент": avg,
            "максимум_по_фрагменту_процент": worst,
            "фрагментов_на_ручную_правку": len(review_needed),
            "всего_фрагментов": len(residuals),
        }
    draft.sections.append(s)


def _role_assay_ids(dataset: Dataset, role: str) -> List[str]:
    """Идентификаторы показателей одной роли в порядке появления."""
    out: List[str] = []
    for c in dataset.compounds:
        for r in c.results:
            if r.role == role and r.assay_id not in out:
                out.append(r.assay_id)
    return out


def _safety_table(section, dataset: Dataset, lang: str, table_no: int) -> None:
    """Таблица испытаний безопасности (hERG): своя шкала и свои единицы."""
    ids = _role_assay_ids(dataset, "safety")
    if not ids:
        return
    scale = CategoryScale.safety_default()
    headers = (["Example No."] if lang == "en" else ["№ примера"]) + [
        f"{a} IC₅₀" for a in ids
    ]
    rows: List[List[str]] = []
    for c in dataset.compounds:
        if not any(c.result_for(a) and c.result_for(a).value is not None for a in ids):
            continue
        row = [str(c.number)]
        for a in ids:
            r = c.result_for(a)
            row.append(r.category if (r and r.category) else "")
        rows.append(row)
    if not rows:
        return
    caption = (
        f"Table {table_no}. Safety profiling of selected compounds, by category"
        if lang == "en"
        else f"Таблица {table_no}. Профиль безопасности отдельных соединений (категории)"
    )
    section.table(
        TableBlock(caption=caption, headers=headers, rows=rows, note=scale.legend())
    )
    section.para(
        "Compounds not listed in this table were not profiled in the assay."
        if lang == "en"
        else "Соединения, не указанные в таблице, в этом испытании не оценивались."
    )


# Названия и единицы фармакокинетических показателей. В заголовках таблицы
# перевод по общим правилам не применяется, и в английском документе
# оставались «Доза, мг/кг» и «Мозг/плазма, мл/г».
_PK_LABELS_EN = {
    "доза": "Dose",
    "мозг/плазма": "Brain/plasma",
    "введение": "Route",
}
_PK_UNITS_EN = {
    "мг/кг": "mg/kg",
    "нг/мл": "ng/mL",
    "ч": "h",
    "нг·ч/мл": "ng·h/mL",
    "мл/г": "mL/g",
    "нг/г": "ng/g",
    "мкм": "µM",
    "нм": "nM",
}


def _pk_header(name: str, unit: str, lang: str) -> str:
    if lang == "en":
        name = _PK_LABELS_EN.get(name.strip().lower(), name)
        unit = _PK_UNITS_EN.get(unit.strip().lower(), unit)
    return f"{name}, {unit}" if unit else name


def _pk_table(section, dataset: Dataset, lang: str) -> None:
    """Таблица фармакокинетики: цифры с единицами, без перевода в категории."""
    ids = _role_assay_ids(dataset, "pk")
    if not ids:
        return
    units = {}
    for c in dataset.compounds:
        for r in c.results:
            if r.role == "pk" and r.unit:
                units.setdefault(r.assay_id, r.unit)
    headers = (["Example No."] if lang == "en" else ["№ примера"]) + [
        _pk_header(a, units.get(a, ""), lang) for a in ids
    ]
    rows: List[List[str]] = []
    for c in dataset.compounds:
        if not any(c.result_for(a) and c.result_for(a).value is not None for a in ids):
            continue
        row = [str(c.number)]
        for a in ids:
            r = c.result_for(a)
            if r is None or r.value is None:
                row.append("")
            elif float(r.value).is_integer():
                row.append(str(int(r.value)))
            else:
                row.append(str(r.value))
        rows.append(row)
    if not rows:
        return
    caption = (
        "Table 4. Pharmacokinetic parameters of selected compounds"
        if lang == "en"
        else "Таблица 4. Фармакокинетические параметры отдельных соединений"
    )
    section.table(TableBlock(caption=caption, headers=headers, rows=rows))
    section.para(
        "Pharmacokinetic parameters are reported as measured values; they are not "
        "converted into categories."
        if lang == "en"
        else "Фармакокинетические параметры приведены измеренными значениями и в "
        "категории не переводятся."
    )


def _compound_list_text(dataset: Dataset, lang: str, excluded: Sequence[int] = ()) -> str:
    """Пункт-перечень конкретных соединений.

    В него входят только соединения, которые действительно подпадают под
    пункт 1: зависимый пункт не может выходить за пределы независимого
    (Правило 6.4 PCT). Соединения с каркасной вариацией заявлены отдельно.
    """
    skip = set(excluded)
    numbers = _number_ranges(
        [c.number for c in dataset.compounds if c.has_synthesis and c.number not in skip], lang
    )
    if lang == "en":
        return (
            f"The compound of claim 1, or a pharmaceutically acceptable salt thereof, "
            f"wherein the compound is any one of compounds {numbers} as set out in Table 1."
        )
    return (
        f"Соединение по п. 1 или его фармацевтически приемлемая соль, где соединение представляет "
        f"собой любое из соединений {numbers}, приведённых в таблице 1."
    )


def _close(text: str) -> str:
    """Закрывает перечень определений точкой вместо висящей точки с запятой."""
    return text.rstrip().rstrip(";").rstrip() + "."


def _build_claims(
    draft: PatentDraft, dataset: Dataset, markush: MarkushModel, variant: MarkushVariant,
    scale: CategoryScale, assay_id: Optional[str], leads: Sequence[Compound],
    target: str, indication: str, lang: str,
) -> None:
    claims: List[ClaimItem] = []
    num = 1

    # П. 1 — независимый, на соединение. Без деления на части («отличающийся тем, что»
    # для индивидуального соединения и группы соединений не применяется).
    if lang == "en":
        text = (
            "A compound having the structure of Formula (I), or a pharmaceutically acceptable "
            "salt or solvate thereof, wherein: "
            + _close(" ".join(variant.definition_lines_en()))
        )
    else:
        text = (
            "Соединение общей формулы (I) или его фармацевтически приемлемая соль либо сольват, "
            "где: " + _close(" ".join(variant.definition_lines_ru()))
        )
    claims.append(
        ClaimItem(
            num, text, independent=True, object_type="compound",
            structures=_definition_structures(variant, markush, lang),
        )
    )
    num += 1

    # Зависимые пункты — ступенчатое сужение по реально подтверждённым значениям.
    # Сужающий пункт имеет смысл только если в п. 1 заявлено больше альтернатив,
    # чем подтверждено примерами (иначе пункт дублировал бы п. 1 и лишь увеличил пошлину).
    supported_rings = [
        rp
        for rp in variant.ring_positions
        if any(not rp.observed.get(v) for v in rp.options)
    ]
    if supported_rings:
        if lang == "en":
            inner = "; ".join(
                f"{rp.label} is {_enumerate(sorted(rp.observed.keys()), lang)}"
                for rp in supported_rings[:5]
            )
            text = (
                f"The compound of claim 1, or a pharmaceutically acceptable salt thereof, wherein "
                f"{inner}."
            )
        else:
            inner = "; ".join(
                f"{rp.label} представляет собой {_enumerate(sorted(rp.observed.keys()), lang)}"
                for rp in supported_rings[:5]
            )
            text = f"Соединение по п. 1 или его фармацевтически приемлемая соль, где {inner}."
        claims.append(ClaimItem(num, text, depends_on=[1], independent=False, object_type="compound"))
        num += 1

    # Сужение по переменному кольцу: именно оно отделяет каркасные
    # биоизостеры, среди которых самые активные соединения.
    for rv in variant.ring_variations:
        if len(rv.alternatives) < 2:
            continue
        # Сужаем до той альтернативы, которая содержит самое активное
        # соединение: ступенчатое сужение должно охватывать лидеров, а не
        # отсекать их (Prompt.pdf §4). Раньше названия альтернатив и сами
        # фрагменты сопоставлялись через zip двух по-разному упорядоченных
        # списков, и пункт мог назвать не то кольцо.
        best = leads[0].number if leads else None
        ordered = sorted(
            rv.ordered(), key=lambda frag: 0 if best in rv.alternatives[frag] else 1
        )
        for fragment in ordered:
            comps = sorted(set(rv.alternatives[fragment]))
            if not comps:
                continue
            tag = rv.tag(fragment)
            name = rv.name(fragment, lang)
            if lang == "en":
                text = (
                    f"The compound of claim 1, or a pharmaceutically acceptable salt thereof, "
                    f"wherein {rv.label} is the group of formula ({tag})"
                    + (f", {name}" if name else "") + "."
                )
            else:
                text = (
                    f"Соединение по п. 1 или его фармацевтически приемлемая соль, где "
                    f"{rv.label} представляет собой группу формулы ({tag})"
                    + (f", {name}" if name else "") + "."
                )
            claims.append(
                ClaimItem(num, text, depends_on=[1], independent=False, object_type="compound")
            )
            num += 1
            break

    for sp in variant.substituent_positions[:3]:
        names = [cls.name_en if lang == "en" else cls.name_ru for cls in sp.allowed]
        if not names:
            continue
        if lang == "en":
            text = (
                f"The compound of claim 1, or a pharmaceutically acceptable salt thereof, wherein "
                f"{sp.label} is {_enumerate(names, lang)}."
            )
        else:
            text = (
                f"Соединение по п. 1 или его фармацевтически приемлемая соль, где {sp.label} "
                f"представляет собой {_enumerate(names, lang)}."
            )
        claims.append(ClaimItem(num, text, depends_on=[1], independent=False, object_type="compound"))
        num += 1

    # Пункт с перечнем всех конкретных соединений (экономия пошлин, образец п. 8 EA 033923).
    claims.append(
        ClaimItem(
            num,
            _compound_list_text(dataset, lang, variant.metrics.uncovered),
            depends_on=[1],
            independent=False,
            object_type="compound",
        )
    )
    num += 1

    # Пункт на лидеров. Лидеры берутся только из соединений, подпадающих под
    # пункт 1: иначе зависимый пункт выходит за пределы независимого. Указание
    # категории активности из текста пункта убрано — в пункте на вещество это
    # характеристика результата, а не признак (внешний разбор, п. 2).
    # Непокрытые берутся из измеренного покрытия: каркасная вариация, описанная
    # переменным кольцом Y_i, больше из пункта 1 не выпадает.
    excluded_numbers = set(variant.metrics.uncovered)
    covered = [c for c in dataset.compounds if c.number not in excluded_numbers]
    covered_leads = _leads(
        Dataset(compounds=covered, assays=dataset.assays), assay_id, scale
    )
    if covered_leads and assay_id:
        nums = _enumerate_and(sorted((str(c.number) for c in covered_leads), key=int), lang)
        single = len(covered_leads) == 1
        if lang == "en":
            text = (
                f"The compound of claim 1, or a pharmaceutically acceptable salt thereof, "
                f"wherein the compound is {'compound' if single else 'any one of compounds'} "
                f"{nums} as set out in Table 1."
            )
        else:
            text = (
                f"Соединение по п. 1 или его фармацевтически приемлемая соль, где соединение "
                f"представляет собой {'соединение' if single else 'любое из соединений'} "
                f"{nums}, приведённое в таблице 1."
            )
        # У короткого перечня лидеров структуры печатаются прямо в пункте:
        # так пункт читается без обращения к описанию. Для длинного перечня
        # ссылка на таблицу сохранена — так построен и п. 97 эталонного
        # WO 2023/083285 («wherein the compound is a compound of Table 1»).
        lead_structures = [
            (f"Compound {c.number}" if lang == "en" else f"Соединение {c.number}", c.smiles)
            for c in sorted(covered_leads, key=lambda x: x.number)
            if c.smiles
        ]
        claims.append(
            ClaimItem(
                num, text, depends_on=[1], independent=False, object_type="compound",
                structures=lead_structures,
            )
        )
        num += 1

    # Каркасная вариация: соединения с мостиковым биоизостером вместо кольца
    # не описываются R-группами, поэтому валидатор требует для них отдельный
    # зависимый пункт. Раньше он обещался в тексте предупреждения, но не выпускался.
    # В независимый пункт попадают только те каркасные соединения, у которых
    # есть методика или результат испытания: пункт, целиком опирающийся на
    # неподтверждённую структуру, уязвим по достаточности раскрытия.
    supported_uncovered = [
        c.number
        for c in dataset.compounds
        if c.number in excluded_numbers and (c.has_synthesis or c.has_any_activity)
    ]
    # Признак «несёт мостиковый полицикл» и признак «не описано определениями
    # переменных» — разные списки, и смешивать их нельзя. На наборе экспертной
    # сессии кубан несёт соединение 12 (и оно как раз покрыто через Y1), а вне
    # определений оказалось соединение 7 с фтором в неучтённом положении.
    # Пункт утверждал про соединение 7, что у него кольцо заменено мостиковым
    # полициклом, — то есть приписывал ему чужую структуру.
    scaffold_set = set(markush.scaffold_compounds)
    bridged = [n for n in supported_uncovered if n in scaffold_set]
    plain = [n for n in supported_uncovered if n not in scaffold_set]
    scaffold_claim_number = 0
    scaffold_claim_numbers: List[int] = []

    # Эти соединения не подпадают под пункт 1: определения переменных их не
    # описывают (именно поэтому покрытие пункта 1 неполное). Зависимый пункт
    # здесь был бы противоречив — он обязан быть уже родительского. Поэтому
    # выпускается независимый пункт на выбор из конкретных соединений.
    for numbers, bridged_flag in ((bridged, True), (plain, False)):
        if not numbers:
            continue
        nums = _number_ranges(numbers, lang)
        if len(numbers) == 1:
            head_en = (
                f"A compound which is compound {nums} as set out in Table 1, or a "
                f"pharmaceutically acceptable salt or solvate thereof"
            )
            head_ru = (
                f"Соединение {nums}, приведённое в таблице 1, или его "
                f"фармацевтически приемлемая соль либо сольват"
            )
        else:
            head_en = (
                f"A compound selected from compounds {nums} as set out in Table 1, or a "
                f"pharmaceutically acceptable salt or solvate thereof"
            )
            head_ru = (
                f"Соединение, выбранное из соединений {nums}, приведённых в таблице 1, или его "
                f"фармацевтически приемлемая соль либо сольват"
            )
        if bridged_flag:
            text = (
                f"{head_en}, wherein a ring of Formula (I) is replaced by a bridged "
                f"polycyclic carbocyclic linker."
                if lang == "en"
                else f"{head_ru}, в котором кольцо формулы (I) заменено мостиковым "
                f"полициклическим углеродным линкером."
            )
        else:
            text = f"{head_en}." if lang == "en" else f"{head_ru}."
        claims.append(ClaimItem(num, text, independent=True, object_type="compound"))
        scaffold_claim_numbers.append(num)
        scaffold_claim_number = num
        num += 1

    # Композиция и применение ссылаются на все предшествующие пункты на
    # соединение, включая пункт на каркасную вариацию: иначе самые активные
    # соединения остаются без защиты по применению (внешний разбор, п. 2).
    compound_claims = [c.number for c in claims if c.object_type == "compound"]
    if scaffold_claim_numbers:
        listed_en = _enumerate_and([f"claim {n}" for n in scaffold_claim_numbers], lang)
        listed_ru = _enumerate_and([f"п. {n}" for n in scaffold_claim_numbers], "ru")
        ref_en = f"any one of claims 1 to {scaffold_claim_number}"
        ref_ru = f"любому из пп. 1-{scaffold_claim_number}"
        use_ref_en = f"claim 1 or {listed_en}"
        use_ref_ru = f"п. 1 или {listed_ru}"
    else:
        ref_en = "any one of the preceding claims"
        ref_ru = "любому из предшествующих пунктов"
        use_ref_en = "claim 1"
        use_ref_ru = "п. 1"

    if lang == "en":
        comp_text = (
            f"A pharmaceutical composition comprising a compound according to {ref_en}, or a "
            f"pharmaceutically acceptable salt or solvate thereof, and a pharmaceutically "
            f"acceptable carrier or excipient."
        )
    else:
        comp_text = (
            f"Фармацевтическая композиция, содержащая соединение по {ref_ru} или его "
            f"фармацевтически приемлемую соль либо сольват и фармацевтически приемлемый "
            f"носитель или вспомогательное вещество."
        )
    claims.append(
        ClaimItem(
            num, comp_text, depends_on=compound_claims, independent=False, object_type="composition"
        )
    )
    num += 1

    # Применение в формате EPC 2000: «соединение ... для применения в лечении».
    # Формулировка «Use of a compound for the treatment of» не принимается
    # рядом ведомств, поэтому ниже дополнительно даётся пункт на способ лечения.
    if lang == "en":
        use_text = (
            f"A compound according to {use_ref_en}, or a pharmaceutically acceptable salt or "
            f"solvate thereof, for use in the treatment of {indication}."
        )
    else:
        use_text = (
            f"Соединение по {use_ref_ru} или его фармацевтически приемлемая соль либо сольват "
            f"для применения в лечении {indication}."
        )
    claims.append(
        ClaimItem(num, use_text, depends_on=compound_claims, independent=False, object_type="use")
    )
    num += 1

    if lang == "en":
        method_text = (
            f"A method of treating {indication}, the method comprising administering to a "
            f"subject in need thereof a therapeutically effective amount of a compound "
            f"according to {use_ref_en}, or of a pharmaceutically acceptable salt or solvate "
            f"thereof."
        )
    else:
        method_text = (
            f"Способ лечения {indication}, включающий введение нуждающемуся в этом субъекту "
            f"терапевтически эффективного количества соединения по {use_ref_ru} или его "
            f"фармацевтически приемлемой соли либо сольвата."
        )
    claims.append(
        ClaimItem(num, method_text, depends_on=compound_claims, independent=False, object_type="use")
    )

    draft.claims = claims


def lint_claims(draft: PatentDraft) -> List[str]:
    """Проверка формулы на формальные запреты Роспатента."""
    problems: List[str] = []
    for claim in draft.claims:
        low = claim.text.lower()
        if claim.object_type in ("compound", "use") and (
            "отличающийся тем, что" in low or "characterised in that" in low
        ):
            problems.append(
                f"П. {claim.number}: для соединения и применения формула составляется без "
                f"деления на ограничительную и отличительную части."
            )
        if claim.object_type == "composition":
            for token in FORBIDDEN_IN_COMPOSITION:
                if token in low:
                    problems.append(
                        f"П. {claim.number}: в пункте на композицию недопустим признак «{token}» "
                        f"(п. 46(3) Требований, действует с 29.04.2023)."
                    )
    independents = len(draft.independent_claims)
    if independents > 4:
        problems.append(
            f"Независимых пунктов {independents}: при подаче в Роспатент и ЕАПВ это повышает "
            f"пошлины и риск запроса по единству изобретения (практический ориентир — 1-3)."
        )
    if len(draft.claims) > 15:
        problems.append(
            f"Всего пунктов {len(draft.claims)}: выше практического ориентира 8-15 для "
            f"фармацевтической заявки."
        )
    return problems


def _build_abstract(
    draft: PatentDraft, dataset: Dataset, target: str, indication: str,
    variant: MarkushVariant, lang: str,
) -> None:
    """Реферат. Числа берутся из данных, а не из охвата формулы.

    Раньше здесь стояло «each characterised by synthetic and biological data»
    для всех соединений сразу. Это неправда, когда часть соединений заявлена
    только структурой: в наборе организаторов у 13-15 нет ни синтеза, ни
    активности. Реферат не должен утверждать больше, чем подтверждено.
    """
    total = len(dataset.compounds)
    with_synthesis = sum(1 for c in dataset.compounds if c.has_synthesis)
    with_activity = sum(
        1 for c in dataset.compounds if any(r.value is not None for r in c.results)
    )
    # Реферат описывает техническую сущность, а не статистику набора данных:
    # сводка «15 exemplified, of which 12 ...» для реферата нетипична
    # (Правило 8 PCT, внешний разбор, п. 3). Сами числа остаются в описании.
    if lang == "en":
        draft.abstract = (
            f"Small molecule compounds of Formula (I), and pharmaceutically acceptable salts "
            f"and solvates thereof, are provided. "
            + (f"The compounds inhibit {target}. " if target else "")
            + f"Also provided "
            f"are pharmaceutical compositions comprising a compound of Formula (I) together "
            f"with a pharmaceutically acceptable carrier or excipient, and the use of such "
            f"compounds in the treatment of {indication}. "
            + (
                "Representative compounds, their preparation and their activity in the assays "
                "described herein are reported."
                if with_activity
                else "Representative compounds and their preparation are reported; no assay "
                "result is reported herein."
            )
        )
    else:
        draft.abstract = (
            f"Предложены низкомолекулярные соединения общей формулы (I), их фармацевтически "
            f"приемлемые соли и сольваты"
            + (f", ингибирующие {target}" if target else "")
            + f". Предложены также "
            f"фармацевтические композиции, содержащие соединение формулы (I) и фармацевтически "
            f"приемлемый носитель или вспомогательное вещество, и применение таких соединений "
            f"для лечения {indication}. "
            + (
                "Описаны характерные соединения, их получение и активность в приведённых "
                "испытаниях."
                if with_activity
                else "Описаны характерные соединения и их получение; результаты испытаний в "
                "настоящем описании не приводятся."
            )
        )


def _build_reports(draft: PatentDraft, dataset: Dataset, markush: MarkushModel) -> None:
    """Таблицы для приложения: сравнение вариантов формулы и карта перенумерации."""
    draft.markush_report_rows = []
    for level, variant in markush.variants.items():
        m = variant.metrics
        draft.markush_report_rows.append(
            [
                variant.title_ru,
                f"{m.coverage_matched}/{m.coverage_total} ({m.coverage_pct}%)",
                f"{m.space_size:,}".replace(",", " "),
                f"{m.space_per_example:.0f}x",
                f"{len(m.empty_alternatives)}/{len(m.support)} ({m.empty_fraction_pct}%)",
                "—" if m.validity_pct is None else f"{m.validity_pct}%",
            ]
        )
    draft.renumbering_rows = []
    for c in dataset.compounds:
        original = c.source_labels.get("исходный номер", "—")
        extra = c.source_labels.get("метка в файле", "")
        draft.renumbering_rows.append(
            [str(c.number), original, extra or "—", ", ".join(s.file for s in c.sources)]
        )
