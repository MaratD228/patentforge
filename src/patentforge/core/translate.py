"""Перевод лабораторных записок в патентный стиль.

Записка синтетика в кейсе написана от первого лица по-русски («добавил»,
«перемешивал»), а международная заявка требует безличных пассивных формулировок
по-английски («was added», «was stirred»). Преобразование детерминировано:
словари терминов, связок и глаголов. Химические названия и локанты защищаются
от изменений (например, пиразоло[4,3-c] не должен превратиться в [4.3-c]).

Ограничение, которое важно понимать: это конвертер по правилам, а не
переводчик. Он даёт корректный по фактам черновик, но не литературный
английский. Доля остаточной кириллицы измеряется и попадает в отчёт, а
соответствующие абзацы помечаются для правки патентным поверенным. Для
гладкого текста предусмотрен необязательный проход через LLM.
"""

from __future__ import annotations

from patentforge.core.translate_pre import (
    apply_post_pass,
    apply_pre_pass,
    strip_russian_adjective_tails,
)

import re
from dataclasses import dataclass, field
from typing import Dict, List, Tuple

_CYRILLIC = re.compile(r"[А-Яа-яЁё]")

# --- защита химических названий и локантов ---------------------------------

# Запятые внутри квадратных скобок (локанты вида [4,3-c]) и внутри
# буквенно-цифровых названий менять нельзя.
_BRACKETS = re.compile(r"\[[^\[\]]{0,40}\]")


def _protect(text: str) -> Tuple[str, List[str]]:
    """Прячет от перевода то, что переводить нельзя: локанты [4,3-c], [M+H].

    Скобка с кириллицей внутри — это часть систематического названия
    («[5-метил-3-(трифторметил)пиразол-1-ил]»), и её переводить надо:
    раньше такие фрагменты уходили в заявку по-русски целиком.
    """
    stash: List[str] = []

    def _sub(m: re.Match[str]) -> str:
        if _CYRILLIC.search(m.group(0)):
            return m.group(0)
        stash.append(m.group(0))
        return f"\u0001{len(stash) - 1}\u0001"

    return _BRACKETS.sub(_sub, text), stash


def _restore(text: str, stash: List[str]) -> str:
    for i, value in enumerate(stash):
        text = text.replace(f"\u0001{i}\u0001", value)
    return text


# --- словари ---------------------------------------------------------------

# Связки и служебные обороты. Порядок важен: длинные раньше коротких.
PHRASES: Dict[str, str] = {
    "Для получения соединения": "To prepare compound",
    "Для сборки молекулы": "To assemble the molecule",
    "На заключительную реакцию": "For the final step",
    "Для построения пиразольного цикла": "To construct the pyrazole ring",
    "к раствору": "to a solution of",
    "К раствору": "To a solution of",
    "к суспензии": "to a suspension of",
    "К его суспензии": "To a suspension thereof",
    "в атмосфере": "under an atmosphere of",
    "под аргоном": "under argon",
    "под азотом": "under nitrogen",
    "в течение": "for",
    "при пониженном давлении": "under reduced pressure",
    "при комнатной температуре": "at room temperature",
    "до комнатной температуры": "to room temperature",
    "После охлаждения": "After cooling",
    "после охлаждения": "after cooling",
    "Объединённые органические фазы": "The combined organic layers",
    "Объединённую органическую фазу": "The combined organic layer",
    "Объединённая органическая фаза": "The combined organic layer",
    "Органические фазы": "The organic layers",
    "три раза по": "three times with",
    "два раза по": "twice with",
    "одной порцией": "in one portion",
    "по каплям": "dropwise",
    "Выпавший осадок": "The resulting precipitate",
    "Осадок": "The precipitate",
    "Остаток": "The residue",
    "остаток": "the residue",
    "Фильтрат": "The filtrate",
    "Смесь": "The mixture",
    "смесь": "the mixture",
    "Затем": "Then",
    "затем": "then",
    "Далее": "Next",
    "Из полученного материала": "From the material thus obtained",
    "Полученный спирт": "The alcohol thus obtained",
    "Часть полученного эфира": "A portion of the ester thus obtained",
    "Второй фрагмент": "The second fragment",
    "Пиримидиновый фрагмент": "The pyrimidine fragment",
    "Дополнительно не очищал": "The material was used without further purification",
    "дополнительно не очищал": "was used without further purification",
    "использовал в следующей реакции": "was used in the next step",
    "не указан": "not specified",
    "не указана": "not specified",
    "в исходной записи": "in the original record",
    "указанного в исходной записи как": "recorded in the original note as",
    "указанный в исходной записи как": "recorded in the original note as",
    "приведённый выход": "the yield as recorded",
    "температура гашения": "the quench temperature",
    "колоночной хроматографией на силикагеле": "by column chromatography on silica gel",
    "на силикагеле": "on silica gel",
    "препаративной ТСХ": "by preparative TLC",
    "в виде": "as",
    "ранее полученного": "the previously obtained",
    "ранее полученный": "the previously obtained",
    "полученного": "the obtained",
    "полученный": "the obtained",
    "полученную": "the obtained",
    "полученной": "the obtained",
    "Полученный": "The obtained",
    "Полученную": "The obtained",
    "и высушил": "and dried",
    "выход": "yield",
}

# Существительные, реагенты, растворители, единицы — со словоформами.
TERMS: Dict[str, str] = {
    "диоксане": "dioxane",
    "диоксан": "dioxane",
    "этилацетатом": "ethyl acetate",
    "этилацетата": "ethyl acetate",
    "этилацетат": "ethyl acetate",
    "петролейный эфир": "petroleum ether",
    "петролейном эфире": "petroleum ether",
    "петролейного эфира": "petroleum ether",
    "дихлорметаном": "dichloromethane",
    "дихлорметане": "dichloromethane",
    "дихлорметан": "dichloromethane",
    "диэтиловым эфиром": "diethyl ether",
    "диэтилового эфира": "diethyl ether",
    "гексафторизопропаноле": "hexafluoroisopropanol",
    "гексафторизопропанол": "hexafluoroisopropanol",
    "этаноле": "ethanol",
    "этанол": "ethanol",
    "метанолом": "methanol",
    "метаноле": "methanol",
    "метанол": "methanol",
    "сухом ТГФ": "dry THF",
    "ДМСО": "DMSO",
    "ДМФА": "DMF",
    "ТГФ": "THF",
    "триэтиламин": "triethylamine",
    "насыщенным раствором NaCl": "brine",
    "насыщенный раствор NaCl": "brine",
    "насыщенного раствора NaCl": "brine",
    "насыщенным раствором NaHCO₃": "saturated aqueous NaHCO3",
    "насыщенный раствор NaHCO₃": "saturated aqueous NaHCO3",
    "насыщенным раствором NH₄Cl": "saturated aqueous NH4Cl",
    "насыщенный раствор NH₄Cl": "saturated aqueous NH4Cl",
    "концентрированной HCl": "concentrated HCl",
    "бис(пинаколато)дибор": "bis(pinacolato)diboron",
    "циклопропилбороновую кислоту": "cyclopropylboronic acid",
    "пинаколового эфира": "pinacol ester",
    "пинаколовый эфир": "pinacol ester",
    "пинаколового бороната": "pinacol boronate",
    "пиримидинового бороната": "pyrimidine boronate",
    "бороновой кислоты": "boronic acid",
    "силикагеле": "silica gel",
    "силикагель": "silica gel",
    "элюент": "eluent",
    "аргоном": "argon",
    "аргона": "argon",
    "азотом": "nitrogen",
    "азота": "nitrogen",
    "водой": "water",
    "воды": "water",
    "воде": "water",
    "воду": "water",
    "вода": "water",
    "гидрохлорид": "hydrochloride",
    "гидразинового производного": "hydrazine derivative",
    "хлорпроизводного": "chloro derivative",
    "раствора": "a solution",
    "раствор": "a solution",
    "растворе": "solution",
    "фазы": "layers",
    "фаза": "layer",
    "масла": "an oil",
    "белого твёрдого вещества": "a white solid",
    "белого твердого вещества": "a white solid",
    "жёлтого твёрдого вещества": "a yellow solid",
    "желтого твердого вещества": "a yellow solid",
    "жёлтого масла": "a yellow oil",
    "желтого масла": "a yellow oil",
    "коричневого масла": "a brown oil",
    "бесцветного масла": "a colourless oil",
    "твёрдого вещества": "a solid",
    "ЯМР": "NMR",
    "МГц": "MHz",
    "мл": "mL",
    "мм": "mm",
    "мг": "mg",
    "ммоль": "mmol",
    "мкмоль": "umol",
    "моль": "mol",
    "экв": "equiv",
    "комнатной температуре": "room temperature",
    "кислоты": "acid",
    "кислоту": "acid",
}

# Глаголы первого лица -> пассив.
VERBS: List[Tuple[str, str]] = [
    ("добавлял", "was added"),
    ("удалил", "was removed"),
    ("вылил", "was poured"),
    ("довёл", "was adjusted"),
    ("довел", "was adjusted"),
    ("собирал", "was assembled"),
    ("присоединял", "was coupled"),
    ("снял", "was removed"),
    ("позволяя", "allowing"),
    ("смеша", "was combined"),
    ("соединил", "was coupled"),
    ("ввёл", "was introduced"),
    ("ввел", "was introduced"),
    ("нагреться", "to warm"),
    ("по каплям добавил", "was added dropwise"),
    ("добавил по каплям", "was added dropwise"),
    ("медленно добавил", "was added slowly"),
    ("добавил", "was added"),
    ("перемешивал", "was stirred"),
    ("растворил", "was dissolved"),
    ("нагрел", "was heated"),
    ("охладил", "was cooled"),
    ("отфильтровал", "was filtered"),
    ("промыл", "was washed with"),
    ("высушил", "was dried"),
    ("упарил", "was concentrated"),
    ("очистил", "was purified"),
    ("экстрагировал", "was extracted with"),
    ("объединил", "were combined"),
    ("получил", "this afforded"),
    ("получал", "was prepared"),
    ("выдержал", "was held"),
    ("погасил", "was quenched with"),
    ("разбавил", "was diluted with"),
    ("нейтрализовал", "was neutralised with"),
    ("использовал", "was used"),
    ("взял", "was taken"),
    ("подготовил", "was prepared"),
    ("проводил", "was carried out"),
    ("готовил", "was prepared"),
    ("присоединил", "was coupled"),
    ("замкнул", "was cyclised"),
    ("отделяя", "detaching"),
    ("довед", "adjusting"),
    ("дал", "was allowed"),
]

# Предлоги и короткие слова — последними, только как отдельные слова.
# Оборот «ранее приготовленный X» в записке встречается в десятке падежных форм.
PHRASES_EXTRA: Dict[str, str] = {
    "без дополнительной очистки": "without further purification",
    "Дополнительно не очищал": "The product was not purified further",
    "дополнительной очистки": "further purification",
    "с градиентом": "eluting with a gradient of",
    "градиентом": "a gradient of",
    "ранее приготовленного": "the previously prepared",
    "ранее приготовленный": "the previously prepared",
    "ранее приготовленным": "the previously prepared",
    "ранее приготовленную": "the previously prepared",
    "При той же температуре": "At the same temperature",
    "при той же температуре": "at the same temperature",
    "с помощью": "using",
    "при помощи": "using",
    "в вакууме": "in vacuo",
    "в виде": "as",
    "по каплям": "dropwise",
    "Для получения": "To prepare",
    "для получения": "to prepare",
    "Для присоединения": "To couple",
    "для присоединения": "for the coupling of",
    "Для замыкания цикла": "To close the ring",
    "Для построения": "To construct",
    "Для сборки": "To assemble",
    "Для восстановления": "To reduce",
    "Для окисления": "To oxidise",
    "Для снятия защиты": "To remove the protecting group",
    "Для снятия защитной группы": "To remove the protecting group",
    "Для введения": "To introduce",
    "Для замены": "To replace",
    "Для соединения фрагментов": "To couple the fragments",
    "Из полученного материала": "Of the material thus obtained",
    "исходного вещества": "the starting material",
    "исходной кислоты": "the starting acid",
    "полученной кислоты": "the acid thus obtained",
    "полученного спирта": "the alcohol thus obtained",
    "полученный спирт": "the alcohol thus obtained",
    "Полученный спирт": "The alcohol thus obtained",
    "полученного продукта": "the product thus obtained",
    "полученного амида": "the amide thus obtained",
    "полученного гидразида": "the hydrazide thus obtained",
    "полученное хлорпроизводное": "the chloro derivative thus obtained",
    "Полученное хлорпроизводное": "The chloro derivative thus obtained",
    "полученного хлорпроизводного": "the chloro derivative thus obtained",
    "полученного вещества": "the material thus obtained",
    "полученного гетероцикла": "the heterocycle thus obtained",
    "полученного карбоксамида": "the carboxamide thus obtained",
    "полученного метилового эфира": "the methyl ester thus obtained",
    "Полученный метиловый эфир": "The methyl ester thus obtained",
    "полученного мезилата": "the mesylate thus obtained",
    "полученный кубановый мезилат": "the cubane mesylate thus obtained",
    "полученного диамина": "the diamine thus obtained",
    "Полученный диамин": "The diamine thus obtained",
    "полученного нитропроизводного": "the nitro derivative thus obtained",
    "Полученный гидрохлорид": "The hydrochloride thus obtained",
    "полученного кубанового альдегида": "the cubane aldehyde thus obtained",
    "полученного метоксипроизводного": "the methoxy derivative thus obtained",
    "Полученное метоксипроизводное": "The methoxy derivative thus obtained",
    "полученного гидроксипроизводного": "the hydroxy derivative thus obtained",
    "полученного метилгидразинового производного": "the methylhydrazinyl derivative thus obtained",
    "полученного гидразинового производного": "the hydrazinyl derivative thus obtained",
    "полученного пиразолона": "the pyrazolone thus obtained",
    "полученного бензиламина": "the benzylamine thus obtained",
    "полученного аминоспирта": "the amino alcohol thus obtained",
    "полученного бензилхлорида": "the benzyl chloride thus obtained",
    "полученное хлорметильное производное": "the chloromethyl derivative thus obtained",
    "Часть полученного": "A portion of the",
    "Часть защищённого": "A portion of the protected",
    "Часть полученной": "A portion of the",
    "После добавления": "After the addition",
    "после добавления": "after the addition",
    "Выпавший осадок": "The precipitate",
    "Реакционную смесь": "The reaction mixture",
    "реакционную смесь": "the reaction mixture",
    "Реакцию погасил": "The reaction was quenched",
    "последовательно": "sequentially",
    "по возрастанию": "in ascending order",
    "в следующей реакции": "in the next step",
    "на следующую стадию": "to the next step",
    "на масляной бане": "on an oil bath",
    "используя": "using",
    "%-ная дисперсия": "% dispersion",
    "-ная дисперсия": " dispersion",
    "снял защиту": "the protecting group was removed",
    "органическую фазу": "the organic layer",
    "органическую фазы": "the organic layers",
    "на последней стадии": "in the final step",
    "последней стадии": "the final step",
    "трет-бутоксикарбонил": "tert-butoxycarbonyl",
    "два фрагмента": "two fragments",
    "этой кислоты": "this acid",
    "водного раствора аммиака": "aqueous ammonia",
}

SHORT: Dict[str, str] = {
    # Только как отдельное слово: «КТ» подстрокой попадала внутрь «продукт»,
    # и «продукт стадии 7» превращался в «продуroom temperature step 7».
    "КТ": "room temperature",
    "от": "from",
    "на": "on",
    "для": "for",
    "чего": "which",
    "отдельно": "separately",
    "блок": "fragment",
    "блока": "fragment",
    "стадии": "step",
    "стадию": "step",
    "водный": "aqueous",
    "водного": "aqueous",
    "второго": "the second",
    "масле": "oil",
    "масла": "oil",
    "чистотой": "purity",
    "чистоты": "purity",
    "дисперсия": "dispersion",
    "при": "at",
    "над": "over",
    "через": "via",
    "после": "after",
    "затем": "then",
    "и": "and",
    "или": "or",
    "в": "in",
    "с": "with",
    "до": "to",
    "по": "of",
    "из": "from",
    "к": "to",
    "ч": "h",
    "г": "g",
    "этого": "this",
    "его": "its",
    "их": "them",
    "также": "also",
    "ещё": "further",
    "еще": "further",
    "около": "approximately",
}

# Мультиплетность в описании ЯМР: «с» здесь синглет, а не предлог «с».
# Корни и отдельные слова, которые дальше дочищает _strip_case_endings.
TERMS_EXTRA: Dict[str, str] = {
    "фрагмент": "fragment",
    "ядро": "core",
    "ядра": "core",
    "цикл": "ring",
    "цикла": "ring",
    "группой": "group",
    "группы": "group",
    "группу": "group",
    "смеси": "the mixture",
    "смесь": "the mixture",
    "суспензию": "the suspension",
    "суспензии": "the suspension",
    "остатку": "the residue",
    "остаток": "the residue",
    "вещества": "material",
    "вещество": "material",
    "продукт": "product",
    "спирт": "alcohol",
    "амид": "amide",
    "кислот": "acid",
    "соединения": "compound",
    "соединение": "compound",
    "соединений": "compounds",
    "неочищенн": "crude",
    "добавления": "the addition",
    "присоединения": "the coupling",
    "приготовленн": "prepared",
    "полученн": "obtained",
    "исходн": "starting",
    "который": "which",
    "которое": "which",
    "клетки": "cells",
    "клеток": "cells",
    "натрия": "sodium",
    "калия": "potassium",
    "комплекса": "complex",
    "температуре": "temperature",
    "часть": "a portion of",
    "сначала": "first",
    "арилуксусн": "arylacetic",
    "карбоксилат": "carboxylate",
    "карбоксамид": "carboxamide",
    "карбонов": "carboxylic",
    "кубанов": "cubane",
    "кубан": "cuban",
    "пиразин": "pyrazin",
    "пиридазин": "pyridazin",
    "бипиримидин": "bipyrimidin",
    "метан": "methane",
    "этанол": "ethanol",
    "этана": "ethane",
    "минеральном масле": "mineral oil",
    "минеральном": "mineral",
    "безводным": "anhydrous",
    "безводного": "anhydrous",
    "ледяную": "ice-cold",
    "холодную": "cold",
    "оранжевого": "orange",
    "бледно-": "pale ",
    "заместителем": "substituent",
    "алкилированием": "by alkylation",
    "атома": "atom",
    "второй": "the second",
    "основное": "the main",
    "основного": "the main",
    "подготовки": "the preparation",
    "постепенно": "gradually",
    "медленно": "slowly",
    "шесть раз по": "six times with",
    "ацетат": "acetate",
    "карбоната": "carbonate",
    "боран": "borane",
    "формил": "formyl",
    "периодинан Десса—Мартина": "Dess-Martin periodinane",
    "периодинан Десса-Мартина": "Dess-Martin periodinane",
    "п-толуолсульфонат пиридиния": "pyridinium p-toluenesulfonate",
    "п-толуолсульфонат": "p-toluenesulfonate",
    "трет-бутил": "tert-butyl",
    "трет-": "tert-",
    "веществу": "the material",
    "к нему": "thereto",
    "бензилхлорид": "benzyl chloride",
    "бензилхлорида": "benzyl chloride",
    "бензилхлоридом": "benzyl chloride",
    "тиокарбонил": "thiocarbonyl",
    "карбонил": "carbonyl",
    "этан": "ethane",
    "мезилат": "mesylate",
    "альдегид": "aldehyde",
    "диамин": "diamine",
    "пиразолон": "pyrazolone",
    "гидразид": "hydrazide",
    "гидрохлорид": "hydrochloride",
    "производн": "derivative",
    "защищённ": "protected",
    "защиты": "the protecting group",
}

# Приставки и корни систематических названий. Длинные раньше коротких:
# «тетрагидро» должно сработать до «гидро», «дигидро» — до «ди».
CHEM_PREFIXES: Dict[str, str] = {
    "тетрагидро": "tetrahydro",
    "дигидро": "dihydro",
    "гидрат": "hydrate",
    "гидразин": "hydrazin",
    "гетеро": "hetero",
    "аммиак": "ammonia",
    "пиран": "pyran",
    "ацетонитрилом": "acetonitrile",
    "ацетонитриле": "acetonitrile",
    "ацетонитрил": "acetonitrile",
    "бензонитрил": "benzonitrile",
    "нитрила": "nitrile",
    "нитрил": "nitrile",
    "метансульфонилхлорид": "methanesulfonyl chloride",
    "сульфонил": "sulfonyl",
    "изопропил": "isopropyl",
    "триэтиламин": "triethylamine",
    "диметилсульфид": "dimethyl sulfide",
    "дибор": "diboron",
    "дигидропиран": "dihydropyran",
    "дихлорэтан": "dichloroethane",
    "диизопропилэтиламин": "diisopropylethylamine",
    "бипиридин": "bipyridine",
    "изопропанол": "isopropanol",
}

# Лексика биологических протоколов: словарь собирался под синтетические
# методики, и в протоколах испытаний оставалась почти вся кириллица.
BIO_PHRASES: Dict[str, str] = {
    # «растворитель» разбирался как «раствор» + «итель» и давал в заявке
    # «a solutionитель»: правило для «раствор» срабатывало на подстроке.
    # «орбитальный шейкер 2 мин (400 g в записи)» — биолог сам сомневается в
    # величине. Удалять оговорку нельзя: тогда сомнительное значение становится
    # утверждением, а скобка остаётся незакрытой.
    "в записи": "as recorded",
    "в записях": "as recorded",
    "мг/кг": "mg/kg",
    "мкг/мл": "ug/mL",
    "нг/мл": "ng/mL",
    "нг/г": "ng/g",
    "крысы": "rats",
    "крыс": "rats",
    "в водном растворе": "in an aqueous solution of",
    "водном растворе": "aqueous solution of",
    "водном": "aqueous",
    "на каждое": "for each",
    "для обоих соединений": "for both compounds",
    "обоих": "both",
    "одна и та же доза": "the same dose",
    "доза": "dose",
    "растворителе": "the solvent",
    "растворителем": "the solvent",
    "растворителя": "the solvent",
    "растворитель": "solvent",
    # Протоколы испытаний написаны телеграфным стилем рабочих записей.
    "Культура — ": "Cell culture: ",
    "добавки:": "supplements:",
    "инсулин": "insulin",
    "глутатион": "glutathione",
    "трипсин": "trypsin",
    "Пассировали при субконфлюэнтности": "Cells were passaged at subconfluence",
    "субконфлюэнтности": "subconfluence",
    "Инкубатор": "Incubator",
    "влажная атмосфера": "humidified atmosphere",
    "влажный": "humidified",
    "влажной": "humidified",
    "К клеткам": "To the cells",
    "условия такие же, как при постановке теста": (
        "the conditions were the same as in the assay"
    ),
    "Тест с соединением": "Compound assay",
    "лунки": "wells",
    "First посев": "First seeding",
    "посев": "seeding",
    "на прикрепление": "for attachment",
    "прикрепление": "attachment",
    "Инкубировали": "Incubated",
    "сутки": "24 h",
    "в момент посева": "at the time of seeding",
    "По окончании": "At the end",
    "орбитальный шейкер": "orbital shaker",
    "центрифуга": "centrifuge",
    "считывание люминесценции": "luminescence reading",
    "самцов крыс": "male rats",
    "однократно": "as a single dose",
    "Плазма": "Plasma",
    "в плазме": "in plasma",
    "плазме": "plasma",
    "плазма": "plasma",
    "ткани мозга": "brain tissue",
    "Мозг брали": "Brain was sampled",
    "Мозг": "Brain",
    "мозга": "brain",
    "мозг": "brain",
    "после введения": "after administration",
    "введения": "administration",
    "сводные параметры": "summary parameters",
    "Это отношение концентраций": "This is a concentration ratio",
    "отношение концентраций": "concentration ratio",
    "не процент": "not a percentage",
    "Белок / реактивы": "Protein and reagents",
    "бакуловирус": "baculovirus",
    "тот же поставщик": "same supplier",
    "Концентрации рабочие": "Working concentrations",
    "рабочие": "working",
    "белком": "the protein",
    "белок": "protein",
    "модиф.": "modified",
    "Как ставили тест": "Assay procedure",
    "начинали кинетическое считывание": "kinetic reading was started",
    "кинетическое считывание": "kinetic reading",
    "Каналы": "Channels",
    "возб./эм.": "ex./em.",
    "наклон кривой": "the slope of the curve",
    "конечную интенсивность": "the final intensity",
    "референс": "the reference compound",
    "нелинейной регрессией": "by non-linear regression",
    "обрабатывали": "were processed",
    "Импульсы": "Pulses",
    "держали мембрану": "the membrane was held",
    "утечки": "leak",
    "утечка": "leak",
    "обратно": "back",
    "Последний участок": "The last segment",
    "Не путать": "Not to be confused",
    "первый короткий шаг": "the first short step",
    "последним": "the last one",
    "отношение пика": "the ratio of the peak",
    "Считали среднее и стандартную ошибку": (
        "The mean and the standard error were calculated"
    ),
    "стандартную ошибку": "the standard error",
    "среднее": "the mean",
    "Аппроксимация": "Curve fitting",
    # Телеграфный стиль рабочих записей химика: «Препаративная ТСХ, PE/EtOAc
    # 3:2», «Вода, экстракция EtOAc, промывка brine, сушка Na2SO4, фильтрация,
    # упаривание». Без этих оборотов остаточная кириллица держалась на 4 %.
    "Перекристаллизовали": "Recrystallised",
    "перекристаллизовали": "recrystallised",
    "Перекристаллизация": "Recrystallisation",
    "Нагрев": "Heating",
    "нагрев": "heating",
    "режим аналогичной реакции": "conditions of the analogous reaction",
    "аналогичной": "analogous",
    "перемешивания": "of stirring",
    "в микроволновом реакторе": "in a microwave reactor",
    "микроволновом": "microwave",
    "реакторе": "reactor",
    "следующей": "of the following",
    "Препаративная ТСХ": "Preparative TLC",
    "препаративная ТСХ": "preparative TLC",
    "препаративной ТСХ": "by preparative TLC",
    "препаративную ТСХ": "preparative TLC",
    "Препаративная ВЭЖХ": "Preparative HPLC",
    "препаративная ВЭЖХ": "preparative HPLC",
    "препаративной ВЭЖХ": "by preparative HPLC",
    "обращённо-фазовая хроматография": "reverse-phase chromatography",
    "обращённо-фазовой хроматографией": "by reverse-phase chromatography",
    "обращённо-фазовая": "reverse-phase",
    "Упаривание": "Concentration",
    "упаривание": "concentration",
    "упариванием": "by concentration",
    "Фильтрация": "Filtration",
    "фильтрация": "filtration",
    "Промывка": "Washing",
    "промывка": "washing",
    "Сушка": "Drying",
    "сушка": "drying",
    "Очистка": "Purification",
    "очистка": "purification",
    "Количества реагентов": "Amounts of reagents",
    "Количества": "Amounts",
    "реагентов": "of reagents",
    "непосредственно": "directly",
    "в толуоле": "in toluene",
    "толуоле": "toluene",
    "толуол": "toluene",
    "в сухом": "in dry",
    "сухом": "dry",
    "Аналитика": "Analytical data",
    "аналитика": "analytical data",
    "насыщенный": "saturated",
    "водным": "aqueous",
    "под вакуумом": "under vacuum",
    "добавить": "add",
    # Материалы экспертной сессии: документ на каждое соединение, заголовки
    # стадий, рабочие записи по hERG и фармакокинетике.
    "Стадия": "Step",
    "стадия": "step",
    "Получение ": "Preparation of ",
    "По аналогии": "By analogy with",
    # Настройки хроматографии из отдельного документа с аналитикой.
    "муравьиной кислоты": "formic acid",
    "муравьиной кислотой": "formic acid",
    "в обеих фазах, не только в воде": "in both mobile phases, not in water alone",
    "Колонка": "Column",
    "частицы": "particle size",
    "Температура": "Temperature",
    "расход": "flow rate",
    "Прибор": "Instrument",
    "Старт": "Starting composition",
    "воды с кислотой": "water with acid",
    "Первые": "For the first",
    "держим состав": "the composition was held",
    "без изменения": "the composition was held unchanged",
    "потом за": "then over",
    "ещё": "then for a further",
    "держим": "the composition was held at",
    "по аналогии": "by analogy with",
    "продукт стадии": "the product of step",
    "продукта стадии": "the product of step",
    "бороновая кислота": "boronic acid",
    "бороновой кислоты": "boronic acid",
    "точных навесок и выходов нет": "exact charges and yields are not reported",
    "По некоторым стадиям остались записи о синтезе по аналогии": "For some steps the records describe the synthesis by analogy only",
    "Разбавление водой": "Dilution with water",
    "экстракция": "extraction",
    "Экстракция": "Extraction",
    "сульфонат": "sulfonate",
    "сульфоновый ангидрид": "sulfonic anhydride",
    "сульфоновой кислоты": "sulfonic acid",
    "ангидрид": "anhydride",
    "рассолом": "brine",
    "рассол": "brine",
    "Органический слой": "The organic layer",
    "органический слой": "the organic layer",
    "органические слои": "the organic layers",
    "органические фракции": "the organic fractions",
    "жёлтое масло": "a yellow oil",
    "желтое масло": "a yellow oil",
    "коричневое масло": "a brown oil",
    "бесцветное масло": "a colourless oil",
    "белое твёрдое вещество": "a white solid",
    "жёлтое твёрдое вещество": "a yellow solid",
    "твёрдое вещество": "a solid",
    "насыщенным водным": "saturated aqueous",
    "насыщенный водный": "saturated aqueous",
    "насыщенным раствором": "a saturated solution of",
    "ледяной водой": "ice water",
    "под Ar": "under argon",
    "при КТ": "at room temperature",
    "до КТ": "to room temperature",
    "Аналитика:": "Analytical data:",
    "Получено ": "Yield: ",
    "бледно-жёлтое масло": "a pale yellow oil",
    "бледно-желтое масло": "a pale yellow oil",
    "Сырой продукт": "The crude product",
    "Чистый продукт": "The pure product",
    "старт градиента": "gradient start",
    "водной фазы": "the aqueous phase",
    "водной фазе": "the aqueous phase",
    "водную фазу": "the aqueous phase",
    "по этому поводу": "in this regard",
    "Цикл каждые": "The cycle was repeated every",
    "рабочая запись": "working record",
    "пероральное введение": "oral administration",
    "Перед введением голодание ночь": "The animals were fasted overnight before dosing",
    "через зонд": "by oral gavage",
    "Через зонд": "By oral gavage",
    "отношение концентраций": "a concentration ratio",
    "хвостового тока": "the tail current",
    "хвостовой ток": "the tail current",
    "контроле с растворителем": "the vehicle control",
    "контрольные соединения": "the reference compounds",
    "контрольные образцы": "the reference compounds",
    "Соединения проверял в двух экспериментах": "The compounds were evaluated in two assays",
    "в двух экспериментах": "in two assays",
    "оценивал ингибирование ферментативной активности": "the inhibition of the enzymatic activity of",
    "исследовал влияние на рост клеток": "the effect on the growth of the cells was examined",
    "рака молочной железы": "breast cancer",
    "Для ферментативного эксперимента": "For the biochemical assay",
    "для ферментативного эксперимента": "for the biochemical assay",
    "Клеточный эксперимент проводил на линии": "The cell assay was carried out on the cell line",
    "рекомбинантный человеческий комплекс": "recombinant human complex",
    "полученный в клетках": "expressed in",
    "с помощью бакуловирусной системы экспрессии": "using a baculovirus expression system",
    "бакуловирусной системы экспрессии": "a baculovirus expression system",
    "Реакцию проводил в модифицированном буфере": "The reaction was carried out in a modified buffer",
    "Исследуемое соединение или соответствующий растворитель": "The test compound or the corresponding vehicle",
    "предварительно инкубировал с ферментом": "was pre-incubated with the enzyme",
    "запуская реакцию": "to start the reaction",
    "Флуоресценцию регистрировал в кинетическом режиме": "Fluorescence was recorded in kinetic mode",
    "при длинах волн возбуждения": "at excitation wavelengths of",
    "длинах волн возбуждения": "excitation wavelengths of",
    "и эмиссии": "and emission of",
    "В качестве показателя активности использовал": "The activity was expressed as",
    "скорость изменения интенсивности флуоресценции": "the rate of change of fluorescence intensity",
    "Референсным ингибитором служил": "The reference inhibitor was",
    "строил зависимости эффекта от концентрации": "concentration-response curves were constructed",
    "обрабатывал их методом нелинейной регрессии": "and fitted by non-linear regression",
    "По результатам измерений": "From the measurements",
    "Клетки выращивал в среде": "The cells were grown in",
    "с добавлением инсулина": "supplemented with insulin",
    "эмбриональной бычьей сыворотки": "foetal bovine serum",
    "Культуру поддерживал при": "The culture was maintained at",
    "во влажной атмосфере": "in a humidified atmosphere",
    "Клетки пассировал до достижения полной конфлюэнтности": "The cells were passaged until full confluence",
    "отделяя их от поверхности трипсином": "and detached with trypsin",
    "Для оценки действия соединений клетки высевал в": "To assess the effect of the compounds the cells were seeded into",
    "для прикрепления": "to allow attachment",
    "оставлял на": "and left for",
    "вносил соединения с помощью дозатора": "the compounds were dispensed with",
    "инкубировал клетки ещё": "and the cells were incubated for a further",
    "Количество жизнеспособных клеток оценивал с помощью набора": "The number of viable cells was determined with the kit",
    "После добавления реагента планшеты перемешивал на орбитальном шейкере":
        "After the reagent had been added the plates were shaken on an orbital shaker",
    "затем центрифугировал": "and centrifuged",
    "Выдерживал": "The plates were held",
    "измерял люминесценцию на приборе": "and the luminescence was measured on",
    "384-луночные планшеты": "384-well plates",
    "луночные планшеты": "well plates",
    "жизнеспособных клеток": "viable cells",
}

BIO_TERMS: Dict[str, str] = {
    "ферментативной активности": "enzymatic activity",
    "ферментативного": "biochemical",
    "ферментом": "the enzyme",
    "фермент": "enzyme",
    "ингибирование": "inhibition",
    "ингибитор": "inhibitor",
    "субстрат": "substrate",
    "буфере": "buffer",
    "буфер": "buffer",
    "концентрации": "a concentration of",
    "концентрация": "the concentration",
    "составляла": "was",
    "эксперимента": "assay",
    "эксперименте": "assay",
    "эксперимент": "assay",
    "экспериментах": "assays",
    "клетках": "cells",
    "клетки": "cells",
    "клеток": "cells",
    "клеточный": "cell",
    "линии": "the cell line",
    "среде": "medium",
    "сыворотки": "serum",
    "инсулина": "insulin",
    "глутатиона": "glutathione",
    "культуру": "the culture",
    "планшеты": "plates",
    "планшетах": "plates",
    "люминесценцию": "luminescence",
    "флуоресценцию": "fluorescence",
    "флуоресценции": "fluorescence",
    "интенсивности": "intensity",
    "прикрепления": "attachment",
    "поверхности": "the surface",
    "трипсином": "trypsin",
    "конфлюэнтности": "confluence",
    "жизнеспособных": "viable",
    "количество": "the number of",
    "рост": "the growth of",
    "влияние": "the effect",
    "действия": "the effect of",
    "оценки": "assessment",
    "показателя": "readout",
    "активности": "activity",
    "реакцию": "the reaction",
    "соответствующий": "the corresponding",
    "исследуемое": "the test",
    "предварительно": "beforehand",
    "суток": "days",
    "атмосфере": "atmosphere",
    "влажной": "humidified",
    "модифицированном": "modified",
    "рекомбинантный": "recombinant",
    "человеческий": "human",
    "комплекс": "complex",
    "комплекса": "the complex",
    "системы": "system",
    "экспрессии": "expression",
    "бакуловирусной": "baculovirus",
    "эмбриональной": "foetal",
    "бычьей": "bovine",
    "орбитальном": "orbital",
    "шейкере": "shaker",
    "дозатора": "the dispenser",
    "набора": "the kit",
    "прибора": "the instrument",
    "приборе": "the instrument",
    "измерений": "the measurements",
    "зависимости": "curves",
    "нелинейной": "non-linear",
    "регрессии": "regression",
    "кинетическом": "kinetic",
    "режиме": "mode",
    "возбуждения": "excitation",
    "эмиссии": "emission",
    "молочной": "breast",
    "железы": "cancer",
    "рака": "cancer",
}

# Единицы, которые различаются только регистром. Подстановка без учёта
# регистра превращала «485 нм» (нанометры) в «485 nM» (наномоли).
UNITS_CASE_SENSITIVE: Dict[str, str] = {
    "нм": "nm",
    "мкм": "\u00b5m",
    "нМ": "nM",
    "мкМ": "\u00b5M",
    "мМ": "mM",
    "мкл": "\u00b5L",
    "мкг": "\u00b5g",
}

# Единицы измерения в аналитике.
UNITS: Dict[str, str] = {
    "МГц": "MHz",
    "Гц": "Hz",
    "мкг/мл": "\u00b5g/mL",
    "об/мин": "rpm",
    "МПа": "MPa",
    "сут": "days",
    "мин": "min",
}

NMR_MULTIPLICITY: Dict[str, str] = {
    "уш. с": "br s",
    "уш.с": "br s",
    "уш.с": "br s", "уш. с": "br s", "ш.с": "br s",
    "с": "s", "д": "d", "т": "t", "м": "m", "кв": "q", "к": "q",
    "дд": "dd", "дт": "dt", "тд": "td", "ддд": "ddd", "септ": "sept", "пент": "quint",
}
# Мультиплетность стоит в скобке перед числом протонов ИЛИ перед
# константой J: «(д, J = 5.4 Гц, 1H)». Старый шаблон требовал сразу
# числа с H, поэтому во всех спектрах с указанной J русская буква
# оставалась: в готовом документе — «δ 4.53 (т, J = 5.4 Hz, 1H)».
_NMR_TOKEN = re.compile(
    r"\(\s*([а-яё.\s]{1,6}?)\s*,\s*(?=\d+\s*H|J\s*=)", re.I
)

# Части химических названий: заменяются и внутри дефисных конструкций.
CHEM_NAMES: Dict[str, str] = {
    # Корни, стоящие в названии между латинской частью и локантом:
    # «1,1,1-trifluoroпропан-2-one», «1,3,2-диоксаборолан-2-yl». Правило для
    # приклеенных приставок их не ловит: после корня идёт дефис, а не латиница.
    # Концевое «e» ставится всегда («trifluoromethanesulfonate»), а перед
    # локантом снимается правилом _ALKANE_LOCANT («propan-2-one»). Без «e»
    # получалось «trifluoromethansulfonate» — название с ошибкой.
    "диоксаборолан": "dioxaborolane",
    "диоксолан": "dioxolane",
    "никотин": "nicotin",
    "пропан": "propane",
    "бутан": "butane",
    "пентан": "pentane",
    "гексан": "hexane",
    "этан": "ethane",
    "метан": "methane",
    "трифторметил": "trifluoromethyl",
    "трифторпентан": "trifluoropentane",
    "гидразинил": "hydrazinyl",
    "гидразинфенил": "hydrazinylphenyl",
    "циклопропил": "cyclopropyl",
    "пиразоло": "pyrazolo",
    "пиразол": "pyrazol",
    "пиримидин": "pyrimidin",
    "пиридин": "pyridin",
    # Корни гетероциклов. Был только «имидазо», поэтому «имидазол-2-ил»
    # терял «л» и в названии оказывался другой цикл: «imidazo-2-yl».
    "имидазолидин": "imidazolidin",
    "имидазол": "imidazol",
    "имидазо": "imidazo",
    "бензимидазол": "benzimidazol",
    "тетразол": "tetrazol",
    "тиазол": "thiazol",
    "оксазол": "oxazol",
    "пиррол": "pyrrol",
    "индазол": "indazol",
    "индол": "indol",
    "пиразин": "pyrazin",
    "пиридазин": "pyridazin",
    "пиперидин": "piperidin",
    "пиперазин": "piperazin",
    "морфолин": "morpholin",
    "хинолин": "quinolin",
    "хиназолин": "quinazolin",
    "триазол": "triazol",
    "изоксазол": "isoxazol",
    "бензоат": "benzoate",
    "бензил": "benzyl",
    "бензол": "benzene",
    "фенил": "phenyl",
    "метанол": "methanol",
    "метокси": "methoxy",
    "метил": "methyl",
    "этил": "ethyl",
    "пропил": "propyl",
    "бутил": "butyl",
    "амино": "amino",
    "хлорметил": "chloromethyl",
    "хлор": "chloro",
    "бром": "bromo",
    "фтор": "fluoro",
    "иод": "iodo",
    "нитро": "nitro",
    "гидрокси": "hydroxy",
    "бороновой": "boronic",
    "боронат": "boronate",
    "дион": "dione",
    "уксусной": "acetic",
    "уксусной кислоты": "acetic acid",
    "ядру": "core",
    "ядра": "core",
    "кислоты": "acid",
    "производное": "derivative",
    "производного": "derivative",
}

@dataclass
class TranslationResult:
    """Переведённый текст и показатели качества."""

    text: str
    needs_review: List[str] = field(default_factory=list)
    total_sentences: int = 0
    clean_sentences: int = 0
    residual_cyrillic_pct: float = 0.0

    @property
    def clean_pct(self) -> float:
        if not self.total_sentences:
            return 0.0
        return round(100.0 * self.clean_sentences / self.total_sentences, 1)


# Два словаря оборотов объединяются в один: _replace_map сортирует ключи по
# длине, и только в общем словаре длинный оборот («Для сборки молекулы»)
# гарантированно срабатывает раньше короткого («Для сборки»).
PHRASES_ALL: Dict[str, str] = {**PHRASES, **PHRASES_EXTRA}


def _replace_map(text: str, mapping: Dict[str, str], whole_word: bool = False) -> str:
    """Подстановка по словарю с сохранением регистра найденного фрагмента.

    Поиск идёт без учёта регистра, поэтому слово «затем» в середине
    предложения совпадало с ключом «Затем» и подставляло «Then» с заглавной
    буквы. Регистр замены приводится к регистру того, что реально нашлось.
    """
    out = text
    for ru in sorted(mapping, key=len, reverse=True):
        pattern = (r"\b" + re.escape(ru) + r"\b") if whole_word else re.escape(ru)
        replacement = mapping[ru]

        def _sub(m: "re.Match[str]", value: str = replacement) -> str:
            found = m.group(0)
            if found[:1].islower() and value[:1].isupper():
                return value[0].lower() + value[1:]
            if found[:1].isupper() and value[:1].islower():
                return value[0].upper() + value[1:]
            return value

        out = re.sub(pattern, _sub, out, flags=re.IGNORECASE)
    return out


def _apply_verbs(text: str) -> str:
    out = text
    for ru, en in VERBS:
        out = re.sub(r"\b" + re.escape(ru) + r"\w*", en, out, flags=re.IGNORECASE)
    return out


def _fix_nmr(text: str) -> str:
    """Переводит мультиплетность ЯМР: (с, 1H) -> (s, 1H), (м, 4H) -> (m, 4H)."""

    def _sub(m: re.Match[str]) -> str:
        token = m.group(1).strip().rstrip(".").lower()
        return "(" + NMR_MULTIPLICITY.get(token, m.group(1).strip()) + ", "

    out = _NMR_TOKEN.sub(_sub, text)
    # Та же замена для вариантов без открывающей скобки: «, м, 4H».
    out = re.sub(
        r"(?<=[,(]\s)([а-яё.]{1,4})(?=\s*,\s*\d+\s*H)",
        lambda m: NMR_MULTIPLICITY.get(m.group(1).rstrip(".").lower(), m.group(1)),
        out,
        flags=re.I,
    )
    return out


_LOCANT = re.compile(
    r"\b\d+[\u2032\u2033']?(?:,\d+[\u2032\u2033']?)+(?=\s*-\s*[A-Za-zА-Яа-я\[(])"
)


def _normalise_decimals(text: str) -> str:
    """Русский десятичный разделитель -> точка.

    Запятые в локантах систематических названий (1,2-дихлорэтан,
    1,1,1-трифторпентан-2,4-дион) десятичными не являются: раньше они
    превращались в точки и давали «1.2-dichloroethane».
    """
    saved: list[str] = []

    def _hide(m: "re.Match[str]") -> str:
        saved.append(m.group(0))
        return f"\u0002{len(saved) - 1}\u0002"

    text = _LOCANT.sub(_hide, text)
    text = re.sub(r"(?<=\d),(?=\d)", ".", text)
    for i, value in enumerate(saved):
        text = text.replace(f"\u0002{i}\u0002", value)
    return text


# Кириллическая приставка, приклеенная к уже переведённому корню:
# «диchloro», «биpyrimidin», «изоpropyl», «триfluoroacetic», «ацетamide».
GLUED_PREFIXES: Dict[str, str] = {
    # Корни, приклеенные к латинской части названия: «4-bromoбензaldehyde»,
    # «1,1,1-trifluoroпропан-2-one», «диоксаборолан».
    "бензальдегид": "benzaldehyde",
    "диоксаборолан": "dioxaborolane",
    "бензолсульфон": "benzenesulfon",
    "бенз": "benz",
    "пропан": "propane",
    "бутан": "butane",
    "этан": "ethane",
    "метан": "methane",
    "пентан": "pentane",
    "гексан": "hexane",
    "карб": "carb",
    "тетра": "tetra",
    "гидро": "hydro",
    "ацето": "aceto",
    "ацет": "acet",
    "моно": "mono",
    "поли": "poly",
    "бис": "bis",
    "изо": "iso",
    "три": "tri",
    "ди": "di",
    "би": "bi",
}

# Кириллическое окончание после латинского корня: «pyrimidin-4-амина».
GLUED_SUFFIXES: Dict[str, str] = {
    "амина": "amine",
    "амином": "amine",
    "амину": "amine",
    "амин": "amine",
    "ата": "ate",
    "ату": "ate",
    "ат": "ate",
    "она": "one",
    "он": "one",
    "ола": "ol",
    "ол": "ol",
    "овой": "ic",
    "овая": "ic",
    "ил": "yl",
    "ила": "yl",
}

_GLUED_PREFIX = re.compile(r"([А-Яа-яЁё]+)(?=[A-Za-z])")
_GLUED_SUFFIX = re.compile(r"(?<=[0-9A-Za-z\-\]\)])([а-яё]+)\b")


def _translate_glued(text: str) -> str:
    """Переводит кириллические приставки и окончания у латинских корней."""

    def _prefix(m: "re.Match[str]") -> str:
        word = m.group(1)
        low = word.lower()
        for ru in sorted(GLUED_PREFIXES, key=len, reverse=True):
            if low == ru:
                return GLUED_PREFIXES[ru]
        return word

    def _suffix(m: "re.Match[str]") -> str:
        return GLUED_SUFFIXES.get(m.group(1).lower(), m.group(1))

    text = _GLUED_PREFIX.sub(_prefix, text)
    return _GLUED_SUFFIX.sub(_suffix, text)


_YL = re.compile(r"(?<=[0-9A-Za-z\-])\u0438\u043b\b", re.I)
# Хвост срезается, только если он приклеен прямо к латинской букве.
# Через дефис стоит не окончание, а самостоятельная часть названия:
# «трет-бутил-3-йод-1-метил» терял «йод», и в заявку попадало вещество
# без атома иода.
_CASE_TAIL = re.compile(r"\b([A-Za-z][A-Za-z0-9\u2019'\-\[\]\(\),]*[A-Za-z])([\u0430-\u044f\u0451]{1,3})\b")


def _strip_case_endings(text: str) -> str:
    """Срезает русское падежное окончание, приклеенное к английскому корню.

    После подстановки корней остаются формы вида «carboxylateа», «pyrazineа»:
    корень уже английский, хвост — русская морфология.
    """
    return _CASE_TAIL.sub(lambda m: m.group(1), text)


_PLURAL_SUBJECTS = (
    "layers",
    "fragments",
    "phases",
    "compounds",
    "cells",
)


def _grammar(text: str) -> str:
    """Правит то, что переносится из русского строя предложения механически.

    Переводчик работает по правилам, порядок слов остаётся русским, но часть
    огрехов снимается детерминированно: регистр первой буквы, согласование
    сказуемого с множественным подлежащим, предлог перед длительностью.
    """
    # «at 100 °C 16 h» -> «at 100 °C for 16 h»
    text = re.sub(r"(\u00b0C)\s+(\d)", r"\1 for \2", text)
    text = re.sub(r"(at room temperature)\s+(\d)", r"\1 for \2", text, flags=re.I)
    # «The combined organic layers was washed» -> «were washed»
    for subject in _PLURAL_SUBJECTS:
        text = re.sub(rf"\b({subject})\s+was\b", r"\1 were", text, flags=re.I)
    # Повторный вспомогательный глагол внутри предложения убираем: подлежащее
    # переносится само. «was washed with brine, was dried over Na2SO4, was
    # filtered» -> «was washed with brine, dried over Na2SO4, filtered».
    first = re.search(r"\b(?:was|were)\b", text, flags=re.I)
    if first:
        head, tail = text[: first.end()], text[first.end() :]
        tail = re.sub(r"(,\s*|\s+and\s+)(?:was|were)\s+(?=\w+ed\b)", r"\1", tail, flags=re.I)
        text = head + tail

    # Предложение, начинающееся со сказуемого («was added water (500 mL)»),
    # восстанавливается в прямой порядок. Конструкция «There was added ...»
    # запрещена как калька, поэтому подлежащее ставится на своё место, а при
    # предложном дополнении добавляется подлежащее «The mixture».
    lead_adv = re.match(r"(?i)^(then|next|subsequently|afterwards)\s+(was|were)\s+(\w+ed)\s+(.+)$", text)
    if lead_adv:
        adv, aux, verb, rest = lead_adv.groups()
        rest, dot = (rest[:-1], rest[-1]) if rest[-1:] in ".;:" else (rest, "")
        if re.match(r"(?i)^(with|under|at|in|from|by|over|to|for|on|through|without)\b", rest):
            text = f"The mixture {aux.lower()} {adv.lower()} {verb} {rest}{dot}"
        else:
            split = re.search(r"\s+and\s+(?=\w+ed\b)", rest, flags=re.I)
            obj, tail = (rest[: split.start()], rest[split.end() :]) if split else (rest, "")
            text = f"{obj[:1].upper()}{obj[1:]} {aux.lower()} {adv.lower()} {verb}"
            text += f" and the mixture {aux.lower()} {tail}{dot}" if tail else dot

    lead = re.match(r"(?i)^(was|were)\s+(\w+ed)\s+(.+)$", text)
    if lead:
        aux, verb, rest = lead.group(1).lower(), lead.group(2), lead.group(3)
        rest, dot = (rest[:-1], rest[-1]) if rest[-1:] in ".;:" else (rest, "")
        if re.match(r"(?i)^(with|under|at|in|from|by|over|to|for|on|through|without)\b", rest):
            text = f"The mixture {aux} {verb} {rest}{dot}"
        else:
            # Переносим только первое дополнение: всё, что идёт после «and» с
            # новым сказуемым, — отдельное действие над смесью, а не объект.
            split = re.search(r"\s+and\s+(?=\w+ed\b)", rest, flags=re.I)
            if split:
                obj, tail = rest[: split.start()], rest[split.end() :]
                text = f"{obj[:1].upper()}{obj[1:]} {aux} {verb} and the mixture {aux} {tail}{dot}"
            else:
                text = f"{rest[:1].upper()}{rest[1:]} {aux} {verb}{dot}"
    if text[:1].islower():
        text = text[0].upper() + text[1:]
    return text


_AFFORDED = re.compile(
    r"(?i)\b(this afforded|afforded)\s+((?:\d[\d.,]*\s*(?:g|mg|kg|mL|L)\b)\s*)(?!of\b)"
)


def _afforded_of(text: str) -> str:
    """«this afforded 82.10 g product» -> «... 82.10 g of product»."""
    return _AFFORDED.sub(lambda m: f"{m.group(1)} {m.group(2).strip()} of ", text)


# Корни, которые в составе сращённого названия пишутся без конечной «e»
# («pyrazolo[4,3-c]pyridin-6-yl»), а самостоятельным словом — с ней.
_STEM_ENDINGS: Dict[str, str] = {
    "pyrimidin": "pyrimidine",
    "pyridin": "pyridine",
    "pyridazin": "pyridazine",
    "pyrazin": "pyrazine",
    "pyrazol": "pyrazole",
    "pyrazolo": "pyrazole",
    "imidazol": "imidazole",
    "imidazo": "imidazole",
    "triazol": "triazole",
    "isoxazol": "isoxazole",
    "indol": "indole",
    "piperidin": "piperidine",
    "piperazin": "piperazine",
    "morpholin": "morpholine",
    "pyrrolidin": "pyrrolidine",
    "hydrazin": "hydrazine",
    "cuban": "cubane",
    "amin": "amine",
    "nitril": "nitrile",
}
_STEM_RE = re.compile(
    # Кириллица после корня тоже запрещает дописывать окончание: иначе
    # «пиразиновый» давало «pyrazineового».
    r"(" + "|".join(sorted(_STEM_ENDINGS, key=len, reverse=True))
    + r")(?![A-Za-z\u0410-\u044f\u0401\u0451\-\[\u0001])",
    re.IGNORECASE,
)


def _stem_endings(text: str) -> str:
    """Дописывает окончание названию, стоящему самостоятельным словом."""

    def _sub(m: "re.Match[str]") -> str:
        value = _STEM_ENDINGS[m.group(1).lower()]
        return value[0].upper() + value[1:] if m.group(1)[:1].isupper() else value

    return _STEM_RE.sub(_sub, text)


# Название алкана теряет концевое «e» перед локантом: «propan-2-one», но
# «trifluoromethanesulfonate». Корни переводятся с «e», а здесь оно снимается.
_ALKANE_LOCANT = re.compile(
    # «e» выпадает только перед гласной суффикса: «propan-2-one»,
    # «dioxaborolan-2-yl», но «pentane-2,4-dione» — перед «d» остаётся.
    r"(propan|butan|ethan|methan|pentan|hexan|dioxaborolan|dioxolan)e"
    r"(?=-[\d,]+-[aeiouy])"
)


def _cleanup(text: str) -> str:
    """Снимает артефакты: кириллические окончания у латинских слов, двойные пробелы."""
    text = _ALKANE_LOCANT.sub(r"\1", text)
    # Снимается только короткий кириллический хвост — падежное окончание,
    # приклеившееся к переведённому слову («dioxaneом»). Длинный хвост — это
    # непереведённая часть названия, и удалять её нельзя: «трифторметансульфонат»
    # превращался в «trifluoromethane», то есть в заявку попадало другое
    # вещество. Непереведённое лучше оставить кириллицей и увидеть в метрике.
    text = re.sub(r"(?<=[A-Za-z])[а-яё]{1,3}\b", "", text)
    text = re.sub(r"\s+([,.;:)])", r"\1", text)
    text = re.sub(r"\(\s+", "(", text)
    text = re.sub(r"\s{2,}", " ", text)
    text = re.sub(r"\bof\s+of\b", "of", text, flags=re.I)
    # «to 5% the aqueous phase» — артикль после процента лишний.
    text = re.sub(r"(%\s+)the\s+", r"\1", text)
    text = re.sub(r"\bwas\s+was\b", "was", text, flags=re.I)
    text = re.sub(r",\s+(as a|as an)\b", r" \1", text)
    return text.strip()


_PRE_NMR = {
    "уш. с": "br s",
    "уш.с": "br s",
    "уш. д": "br d",
    "уш. т": "br t",
}


# Пометки лабораторного журнала: в теле заявки им не место (Prompt.pdf §0.4),
# сам факт сохраняется в протоколе проверок как находка SOURCE_NOTE_HEDGE.
_HEDGE_CLEANUP = [
    (re.compile(r"продукта,\s*указанн\w+\s+в исходной записи как\s+", re.I), ""),
    (re.compile(r";\s*приведённ?ый выход\s*[—-]\s*", re.I), ", выход "),
    (re.compile(r"[;,]\s*[^;.]{0,60}в исходной записи не указан[аоы]?", re.I), ""),
    (re.compile(r"[;,]\s*в исходной записи[^;.]{0,60}описан[^;.]{0,40}", re.I), ""),
    (re.compile(r"\s*,?\s*приведённ?ый выход\s*", re.I), ", выход "),
    # Рабочие ремарки биолога команде: «в этом плане ничего менять не надо»,
    # «не на каждой точке». Факт, к которому они относятся, остаётся; сама
    # ремарка в тело заявки не идёт.
    (re.compile(r"[,;]?\s*в эт\w+ плане ничего менять не надо\.?", re.I), "."),
    (re.compile(r"[,;]\s*не на кажд\w+ точке", re.I), ""),
]


def strip_source_hedges(text: str) -> str:
    """Убирает из текста методики ссылки на исходную лабораторную запись."""
    for pattern, repl in _HEDGE_CLEANUP:
        text = pattern.sub(repl, text)
    return re.sub(r"\s{2,}", " ", text).replace(" ,", ",")


# Кириллическая «С» в «°С» — это не предлог «с»: словарь коротких слов
# превращал «90 °С» в «90 °With». И «Т. пл.» разрывается разбиением на
# предложения по точке, поэтому обе замены делаются до разбиения.
_DEGREE_C = re.compile(r"°\s*[СC]")
_MELTING = re.compile(r"\bТ\.?\s*пл\.?", re.IGNORECASE)


def _pre_split(text: str) -> str:
    """Готовит текст до разбиения на предложения.

    «(уш. с, 1H)» содержит точку, и разбиение по точке разрывало токен
    мультиплетности пополам, после чего «с» переводилось как предлог «with».
    """
    text = _DEGREE_C.sub("°C", text)
    text = _MELTING.sub("m.p.", text)
    for ru, en in _PRE_NMR.items():
        text = re.sub(re.escape(ru) + r"(?=\s*,)", en, text, flags=re.I)
    for ru, en in UNITS_CASE_SENSITIVE.items():
        text = re.sub(r"(?<=[\d\s])" + re.escape(ru) + r"\b", en, text)
    return text


# Единицы, записанные одной буквой: после числа это единица, а не предлог.
# Без этого «0,5 с» (полсекунды) превращалось в «0.5 with», а «на 4 ч» —
# в «on 4 h» только по счастливому совпадению: «ч» уже была в словаре.
_UNITS_AFTER_NUMBER = [
    (re.compile(r"(?<=\d)\s*с\b(?!\s*[.,]?\s*[а-яё])", re.I), " s"),
    (re.compile(r"(?<=\d)\s*мин\b", re.I), " min"),
    (re.compile(r"(?<=\d)\s*сут\b", re.I), " days"),
    (re.compile(r"(?<=\d)\s*мВ\b"), " mV"),
    (re.compile(r"(?<=\d)\s*мкг\b", re.I), " µg"),
    (re.compile(r"(?<=\d)\s*нг\b", re.I), " ng"),
    (re.compile(r"(?<=\d)\s*об/мин\b", re.I), " rpm"),
]


# Кириллические приставки, приклеенные к переведённой части названия:
# «илтри» + «fluoromethanesulfonate». Без этого в названии оставался
# кириллический огрызок посреди латинского слова.
_MORPHEMES = {
    "тетрагидро": "tetrahydro", "гидрокси": "hydroxy", "тетра": "tetra",
    "метил": "methyl", "этил": "ethyl", "амино": "amino", "нитро": "nitro",
    "циано": "cyano", "окси": "oxy", "фтор": "fluoro", "хлор": "chloro",
    "бром": "bromo", "йод": "iodo", "три": "tri", "ди": "di", "ил": "yl",
}
_GLUED_RUN = re.compile(r"([А-Яа-яЁё]+)(?=[-A-Za-z])|(?<=[-A-Za-z])([А-Яа-яЁё]+)")


def _transliterate_run(run: str) -> str:
    """Разбирает кириллический огрызок на известные морфемы.

    «илтри» перед латинской частью названия — это «yl» + «tri». Если хоть
    одна морфема не опознана, огрызок остаётся как есть: лучше видимая
    кириллица, чем выдуманное название.
    """
    out, i = [], 0
    low = run.lower()
    while i < len(low):
        for morph, en in _MORPHEMES.items():
            if low.startswith(morph, i):
                out.append(en)
                i += len(morph)
                break
        else:
            return run
    return "".join(out)


def _glued_prefixes(text: str) -> str:
    def repl(m: "re.Match[str]") -> str:
        run = m.group(1) or m.group(2)
        return _transliterate_run(run)

    return _GLUED_RUN.sub(repl, text)


def _units_after_number(text: str) -> str:
    for pattern, repl in _UNITS_AFTER_NUMBER:
        text = pattern.sub(repl, text)
    return text


def to_patent_english(text: str) -> TranslationResult:
    """Переводит фрагмент лабораторной методики в патентный английский."""
    text = _pre_split(text)
    sentences = [s.strip() for s in re.split(r"(?<=[.!?])\s+", text) if s.strip()]
    result = TranslationResult(text="", total_sentences=len(sentences))
    out: List[str] = []

    for sentence in sentences:
        protected, stash = _protect(sentence)
        work = apply_pre_pass(protected)
        work = _normalise_decimals(work)
        work = _units_after_number(work)
        work = _fix_nmr(work)
        work = _replace_map(work, BIO_PHRASES)
        work = _replace_map(work, PHRASES_ALL)
        work = _apply_verbs(work)
        work = _replace_map(work, TERMS)
        work = _replace_map(work, CHEM_NAMES)
        work = _replace_map(work, TERMS_EXTRA)
        work = _replace_map(work, BIO_TERMS)
        work = _replace_map(work, CHEM_PREFIXES)
        work = _replace_map(work, UNITS, whole_word=True)
        work = _YL.sub("yl", work)
        work = _translate_glued(work)
        work = _replace_map(work, SHORT, whole_word=True)
        work = apply_post_pass(work)
        work = _strip_case_endings(work)
        work = strip_russian_adjective_tails(work)
        work = _cleanup(work)
        work = _stem_endings(work)
        work = _afforded_of(work)
        work = _glued_prefixes(work)
        work = _grammar(work)
        work = _restore(work, stash)
        leftover = len(_CYRILLIC.findall(work))
        if leftover == 0:
            result.clean_sentences += 1
        elif leftover > 12:
            result.needs_review.append(sentence)
        out.append(work)

    result.text = " ".join(out)
    result.residual_cyrillic_pct = residual_russian(result.text)
    return result


def residual_russian(text: str) -> float:
    """Доля кириллических символов в тексте — индикатор качества перевода."""
    if not text:
        return 0.0
    return round(100.0 * len(_CYRILLIC.findall(text)) / len(text), 1)
