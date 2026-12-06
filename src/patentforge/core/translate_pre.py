"""Словарь первого прохода перевода: основы слов вместо точных форм.

Зачем отдельный проход. Основной перевод идёт словарями подстрок, и у него
два системных дефекта, которые видны по остаточной кириллице в готовых
заявках:

1. Короткий ключ срабатывает внутри длинного слова. «безводным» превращалось
   в «безaqueous», потому что внутри нашлось «водным»; «равновесие» —
   в «равноaqueous». Проход по основам ловит слово целиком и выполняется до
   словарей подстрок.
2. Падежные формы приходится перечислять руками, и перечислены не все:
   «охлаждённой», «перемешиваемой», «содержащей» оставались кириллицей.
   Здесь основа записана один раз, окончание добирается шаблоном.

Набор составлен по реально оставшейся кириллице четырёх наборов данных:
данные компании (USP1), экспертная сессия (32 соединения), RU 2704967
(биологическая часть целиком по-русски) и WO 2023/085367.

Порядок важен: пары применяются сверху вниз, поэтому более длинное
словосочетание стоит выше входящего в него слова.
"""

from __future__ import annotations

import re
from typing import List, Tuple

_W = r"[а-яё]*"

PRE_PASS_RAW: List[Tuple[str, str]] = [
    (r"\bТ\.?\s*пл\.?", "m.p."),
    (r"\bт\.\s*пл\.?", "m.p."),
    (r"\bэквивалентн" + _W, "an equivalent"),
    (r"\bарил" + _W + r"(?=уксусн)", "aryl"),
    # «линии Wistar» — это линия животных, а не клеточная линия: шаблон
    # клеточных линий в основном словаре давал «the cell line Wistar».
    (r"\bлини" + _W + r"\s+(?=Wistar|Lewis|Sprague|SD\b)", "of the "),
    (r"(?<=Wistar)(?!\s+strain)\b|(?<=Lewis)(?!\s+strain)\b", " strain"),

    # --- химические реактивы и названия, которые ломались подстрокой ---
    (r"\bбезводн" + _W, "anhydrous"),
    (r"\bпериодинан" + _W + r"\s+Десса\s*[—–-]\s*Мартина", "Dess-Martin periodinane"),
    (r"\bп-толуолсульфонат" + _W + r"\s+пиридин" + _W, "pyridinium p-toluenesulfonate"),
    (r"\bп-толуолсульфонат" + _W, "p-toluenesulfonate"),
    (r"\bдиметилсульфид" + _W, "dimethyl sulfide"),
    (r"\bвлажн" + _W + r"\s+никел" + _W + r"\s+Рене" + _W, "wet Raney nickel"),
    (r"\bникел" + _W + r"\s+Рене" + _W, "Raney nickel"),
    (r"\bводн" + _W + r"\s+раствор" + _W + r"\s+аммиака", "aqueous ammonia"),
    (r"\bаммиак" + _W, "ammonia"),
    (r"\bизомасля" + _W, "isobutyric"),
    (r"\bарилуксусн" + _W, "arylacetic"),
    (r"\bуксусн" + _W, "acetic"),

    # --- очистка и анализ ---
    (r"\bобращённо-фазов" + _W + r"|обращенно-фазов" + _W, "reversed-phase"),
    (r"\bадъювант-индуцированн" + _W + r"|адьювант-индуцированн" + _W,
     "adjuvant-induced"),
    (r"\bколлаген[- ]индуцированн" + _W, "collagen-induced"),
]

# Второй проход: идёт ПОСЛЕ словарей фраз и терминов.
# Если пустить эти правила первыми, предлог «при»/«в» переводится раньше,
# чем словарь успевает узнать фразу целиком («при пониженном давлении»,
# «в виде жёлтого твёрдого вещества»), и кириллицы становится БОЛЬШЕ:
# на данных компании замер показал рост 1,3 % -> 6,0 %.
POST_PASS_RAW: List[Tuple[str, str]] = [
    (r"\bсочета" + _W + r"|сочетал" + _W, "coupled"),
    (r"\bкольц" + _W, "ring"),
    (r"\bкаплям" + _W, "dropwise"),
    (r"\bпо каплям", "dropwise"),
    (r"\bс помощью|при помощи", "using"),
    (r"\bзаключительн" + _W + r"|завершающ" + _W, "final"),
    (r"\bсборк" + _W, "assembly"),
    (r"\bпостроени" + _W, "construction of"),
    (r"\bвосстановлени" + _W, "reduction"),
    (r"\bокислени" + _W, "oxidation"),
    (r"\bтечени" + _W, "the course of"),
    (r"\bмолекул" + _W, "molecule"),
    (r"\bаналоги" + _W + r"|аналог" + _W, "analogue"),
    (r"\bпо аналогии", "by analogy with"),
    (r"\bмикроволнов" + _W, "microwave"),
    (r"\bзамен" + _W, "replacement of"),
    (r"\bрежим" + _W, "mode"),
    (r"\bсчитывани" + _W, "readout"),
    (r"\bобеих|обоих", "both"),
    (r"\bтолько", "only"),
    (r"\bфосфонат" + _W, "phosphonate"),
    (r"\bнекотор" + _W, "some"),
    (r"\bостал" + _W + r"|остат" + _W, "remained"),
    (r"\bсинтез" + _W, "synthesis"),
    (r"\bточн" + _W, "exact"),
    (r"\bнавес" + _W, "weighed amounts"),
    (r"\bмуравьин" + _W, "formic"),
    (r"\bсогласуетс" + _W, "is consistent"),
    (r"\bоставлен" + _W, "left"),
    (r"\bразрушени" + _W, "destruction of"),
    (r"\bопределени" + _W, "determination of"),
    (r"\bстолбец|столбца", "column"),
    (r"\bэтапе\b|\bэтап\b", "step"),
    (r"\bвыше\b", "above"),
    (r"\bтам\b", "there"),
    (r"\bуже\b", "already"),
    (r"\bнаших\b|\bнаш" + _W, "our"),
    (r"\bнему\b|\bнего\b", "it"),
    (r"\bбыли\b|\bбыл\b|\bбыло\b", "were"),
    (r"\bкак\b", "as"),
    (r"\bчтобы\b", "so that"),
    (r"\bкроме\b", "besides"),
    (r"\bбольше\b", "greater than"),
    (r"\bтипа\b", "type"),
    (r"\bхвоста\b|\bхвост\b", "tail"),
    (r"\bинъекци" + _W, "injection"),
    (r"\bсравнени" + _W, "comparison"),
    (r"\bиспользовани" + _W, "the use of"),
    (r"\bтела\b", "body"),
    (r"\bкачестве", "as"),
    (r"\bсвязи с тем", "since"),
    (r"\bпроявлени" + _W, "the appearance of"),
    (r"\bначинали", "was started"),
    (r"\bсоддержащ" + _W, "containing"),
    (r"\bреакии", "reaction"),

    (r"\bобщ" + _W + r"\s+методик" + _W, "the general procedure"),
    (r"\bснова\b|\bвновь\b", "again"),
    (r"\bконцентрир" + _W + r"|упарива" + _W + r"|упарил" + _W, "was concentrated"),
    (r"\bэкстрагир" + _W, "was extracted"),
    (r"\bпромывал" + _W + r"|промыл" + _W, "was washed"),
    (r"\bвысушил" + _W + r"|сушил" + _W, "was dried"),
    (r"\bфильтровал" + _W + r"|отфильтров" + _W, "was filtered"),
    (r"\bрастворял" + _W + r"|растворил" + _W, "was dissolved"),
    (r"\bочищал" + _W + r"|очистил" + _W, "was purified"),
    (r"\bнагревал" + _W, "was heated"),
    (r"\bвыделил" + _W, "was isolated"),
    (r"\bполучил" + _W, "this afforded"),
    (r"\bжелезо|железа", "iron"),
    (r"\bкатализатор" + _W, "the catalyst"),
    (r"\bкарбоксильн" + _W, "carboxyl"),
    (r"\bзащит" + _W, "protecting group"),
    (r"\bТФУ", "TFA"),

    # --- операции и условия ---
    (r"\bпод давлением водорода", "under a hydrogen pressure of"),
    (r"\bпод\s+(?=N2|N₂|H2|H₂|аргон|азот)", "under "),
    (r"\bпри перемешивании", "with stirring"),
    (r"\bперемешиваем" + _W, "stirred"),
    (r"\bохлаждённ" + _W + r"|охлажденн" + _W, "cooled"),
    (r"\bохлаждени" + _W, "cooling"),
    (r"\bподдерживая температуру ниже", "keeping the temperature below"),
    (r"\bподдерживая температуру", "keeping the temperature"),
    (r"\bтрижды\s+дегазировали", "degassed three times with"),
    (r"\bдегазировали", "degassed with"),
    (r"\bдегазаци" + _W, "degassing with"),
    (r"\bтрижды", "three times"),
    (r"\bбез обработки", "without work-up"),
    (r"\bбез очистки", "without purification"),
    (r"\bдля разрушения эмульсии", "to break the emulsion"),
    (r"\bпо аналогичной методике", "by an analogous procedure"),
    (r"\bобработк" + _W, "work-up"),
    (r"\bудалени" + _W, "removal of"),
    (r"\bразделени" + _W, "separation of"),
    (r"\bразделили", "were separated"),
    (r"\bвосстановил" + _W, "reduced"),
    (r"\bдосуха", "to dryness"),
    (r"\bколоночн" + _W + r"\s+хроматографи" + _W, "column chromatography"),
    (r"\bфлэш-хроматографи" + _W + r"|флеш-хроматографи" + _W, "flash chromatography"),
    (r"\bхроматографи" + _W, "chromatography"),
    (r"\bподвижн" + _W + r"\s+фаз" + _W, "mobile phase"),
    (r"\bна колонке", "on a"),
    (r"\bколонк" + _W, "column"),
    (r"\bсодержащ" + _W, "containing"),
    (r"\bчистот" + _W, "purity"),
    (r"\bс учётом чистоты|с учетом чистоты", "corrected for purity"),
    (r"\bт\.?\s*пл\.?", "m.p."),

    # --- вещества и их вид ---
    (r"\bсыр(?:ого|ой|ый|ым|ая|ом)", "crude"),
    (r"\bтвёрд" + _W + r"|тверд" + _W, "solid"),
    (r"\bпорошк" + _W + r"|порошок", "powdered"),
    (r"\bсветло-", "pale "),
    (r"\bтёмно-|темно-", "dark "),
    (r"\bпартию", "a batch of"),
    (r"\bмассой", "weighing"),
    (r"\bизбыт(?:ок|ка|ком)", "an excess of"),

    # --- структура текста ---
    (r"\bрегиоизомер" + _W, "regioisomers"),
    (r"\bизомер" + _W, "isomers"),
    (r"\bобъединённ" + _W + r"|объединенн" + _W, "the combined"),
    (r"\bследующ" + _W + r"\s+(?:реакци|стади|этап)" + _W, "the next step"),
    (r"\bреакци" + _W, "reaction"),
    (r"\bбоков" + _W, "side"),
    (r"\bранее", "previously"),
    (r"\bвместо", "instead of"),
    (r"\bиспользованн" + _W, "used"),
    (r"\bчто соответствует", "corresponding to"),
    (r"\bфактическ" + _W + r"\s+время", "the actual time"),
    (r"\bобъём" + _W + r"|объем" + _W + r"|обьем" + _W, "volume"),
    (r"\bопыта|опыте", "experiment"),
    (r"\bэтой|этом|этого|этих", "this"),
    (r"\bдва\b|\bдве\b", "two"),
    (r"\bей\b", "it"),
    (r"\bеё\b|\bее\b", "its"),

    # --- единицы, записанные по-русски ---
    (r"(?<=\d)\s*н\.(?=\s|$)", " N"),
    (r"(?<=\d)\s*М(?=\s)", " M"),
    (r"(?<=\d)\s*Гц", " Hz"),
    (r"(?<=\d)%-н(?:ый|ого|ым|ая|ой)", "%"),
    (r"\bнг·", "ng·"),
    (r"(?<=\d)\s*мкМ", " µM"),

    # --- биология и фармакология (RU 2704967, экспертная сессия) ---
    (r"\bпротивоартритн" + _W, "antiarthritic"),
    (r"\bпротивовоспалительн" + _W, "anti-inflammatory"),
    (r"\bпротивоспалительн" + _W, "anti-inflammatory"),
    (r"\bполн" + _W + r"\s+адъюван" + _W + r"\s+Фрейнда", "complete Freund's adjuvant"),
    (r"\bполнй\s+адъювант\s+Фрейнда", "complete Freund's adjuvant"),
    (r"\bадъюван" + _W + r"\s+Фрейнда", "Freund's adjuvant"),
    (r"\bадъюван" + _W + r"|адьюван" + _W, "adjuvant"),
    (r"\bполиартрит" + _W, "polyarthritis"),
    (r"\bартрит" + _W, "arthritis"),
    (r"\bколлаген" + _W + r"\s+втор" + _W + r"\s+типа", "type II collagen"),
    (r"\bколлален" + _W + r"|коллаген" + _W, "collagen"),
    (r"\bвнутрижелудочно", "intragastrically"),
    (r"\bвнутрикожно|внтурикожно", "intradermally"),
    (r"\bсубплантарно", "subplantarly"),
    (r"\bперорально", "orally"),
    (r"\bпероральн" + _W, "oral"),
    (r"\bрандомизаци" + _W, "randomisation"),
    (r"\bрандомизирован" + _W, "randomised"),
    (r"\bиндометацин" + _W, "indomethacin"),
    (r"\bтвин\s*80|Твин\s*80", "Tween 80"),
    (r"\bжизнеспособност" + _W, "viability"),
    (r"\bпролифераци" + _W, "proliferation"),
    (r"\bвнутриглазн" + _W, "intraocular"),
    (r"\bгипотензивн" + _W, "hypotensive"),
    (r"\bлапк" + _W + r"|лап(?:е|у|ы|ам|ами|ах)\b", "paw"),
    (r"\bушей", "ears"),
    (r"\bотёк" + _W + r"|отек" + _W, "oedema"),
    (r"\bсмертност" + _W + r"|гибел" + _W, "mortality"),
    (r"\bмассы тела|массой тела|масса тела", "body weight"),
    (r"\bснижение массы", "weight loss"),
    (r"\bбалл(?:ов|ам|ы|а|е)?\b", "score"),
    (r"\bшкал" + _W, "scale"),
    (r"\bвыраженност" + _W, "severity"),
    (r"\bплощад" + _W + r"\s+под\s+кривой", "area under the curve"),
    (r"\bплощад" + _W + r"\s+кривой", "area under the curve"),
    (r"\bонкометрическ" + _W, "by plethysmometry"),
    (r"\bвизуально", "visually"),
    (r"\bгенерализированн" + _W + r"|генерализованн" + _W, "generalised"),
    (r"\bиммунологическ" + _W + r"|иmmунологическ" + _W, "immunological"),
    (r"\bвоспалительн" + _W, "inflammatory"),
    (r"\bсимптом" + _W, "symptoms"),
    (r"\bухудшение общего состояния", "deterioration of the general condition"),
    (r"\bклиническ" + _W + r"\s+практик" + _W, "clinical practice"),
    (r"\bзонд" + _W, "a gavage needle"),
    (r"\bэмульси" + _W, "emulsion"),
    (r"\bплазм" + _W, "plasma"),
    (r"\bткан" + _W + r"\s+мозга|мозга", "brain tissue"),
    (r"\bконцентраци" + _W, "concentration"),
    (r"\bмембран" + _W, "membrane"),
    (r"\bхвостов" + _W + r"\s+ток" + _W, "tail current"),
    (r"\bпик" + _W + r"\b", "peak"),
    (r"\bутечк" + _W, "leak"),
    (r"\bингибировани" + _W, "inhibition"),
    (r"\bклеточн" + _W + r"\s+культур" + _W, "cell culture"),
    (r"\bклетк" + _W, "cells"),
    (r"\bсубстрат" + _W, "substrate"),
    (r"\bбелк" + _W + r"|белок", "protein"),
    (r"\bкинетическ" + _W, "kinetic"),
    (r"\bфлуоресценци" + _W, "fluorescence"),
    (r"\bнаклон кривой", "the slope of the curve"),
    (r"\bнелинейн" + _W + r"\s+регресси" + _W, "non-linear regression"),
    (r"\bсводк" + _W, "the summary"),
    (r"\bсоседн" + _W + r"\s+лист" + _W, "the adjacent sheet"),
    (r"\bвтор" + _W + r"\s+лист" + _W, "the second sheet"),
    (r"\bотдельн" + _W + r"\s+лист" + _W, "a separate sheet"),
    (r"\bотдельн" + _W, "a separate"),
    (r"\bконечн" + _W, "final"),
    (r"\bрезультат" + _W, "result"),
    (r"\bпосев" + _W + r"|высев" + _W, "seeding"),
    (r"\bлюминесценци" + _W, "luminescence"),
    (r"\bисследовани" + _W, "study"),
    (r"\bисследуем" + _W + r"|исследдуем" + _W + r"|исследуемы" + _W, "the test"),
    (r"\bисследован" + _W + r"|исследованил" + _W, "were studied"),
    (r"\bвыполнен" + _W, "was carried out"),
    (r"\bпровод" + _W + r"|проведен" + _W, "was carried out"),
    (r"\bсамц" + _W, "male"),
    (r"\bсамк" + _W, "female"),
    (r"\bживотн" + _W, "animals"),
    (r"\bприбавил" + _W + r"|добавил" + _W, "was added"),
    (r"\bактивност" + _W, "activity"),
    (r"\bпрепарат" + _W + r"\s+сравнени" + _W, "the reference drug"),
    (r"\bпрепарат" + _W, "the test compounds"),
    (r"\bоценивал" + _W + r"|оценк" + _W + r"|оцентк" + _W + r"|оценива" + _W, "assessed"),
    (r"\bучитывал" + _W + r"|учитываои", "recorded"),
    (r"\bпризнак" + _W, "signs"),
    (r"\bразвити" + _W, "development"),
    (r"\bследил" + _W + r"\s+за", "monitored"),
    (r"\bизменени" + _W, "the change in"),
    (r"\bконтрольн" + _W + r"|контроьн" + _W + r"|контроль", "control"),
    (r"\bрастворител" + _W, "the vehicle"),
    (r"\bэквивалентн" + _W, "an equivalent"),
    (r"\bдополнительно", "in addition"),
    (r"\bчисленн" + _W + r"\s+значени" + _W, "numerical values"),
    (r"\bзначени" + _W, "values"),
    (r"\bвелас" + _W + r"|вели\b", "was carried out"),
    (r"\bпланируетс" + _W, "is intended"),
    (r"\bчеловек" + _W, "humans"),
    (r"\bв связи с тем, что", "since"),
    (r"\bв качестве", "as"),
    (r"\bпервичн" + _W, "the primary"),
    (r"\bвторичн" + _W, "the secondary"),
    (r"\bправ" + _W + r"\s+задн" + _W, "the right hind"),
    (r"\bправ(?:ой|ая|ую)\b", "the right"),
    (r"\bлев(?:ой|ая|ую)\b", "the left"),
    (r"\bдень\b|\bдня\b|\bдней\b", "day"),
    (r"\bпосле\b", "after"),
    (r"\bперед\b", "before"),
    (r"\bпотом\b|\bзатем\b", "then"),
    (r"\bвсё\b|\bвсе\b", "all"),
    (r"\bнет\b", "not reported"),
    (r"\bтак\b", "thus"),
    (r"\bтот же\b|\bта же\b|\bто же\b", "the same"),
    (r"\bнужен\b|\bнужна\b|\bнужно\b", "is required"),
    (r"\bбрали\b|\bвзяли\b", "was taken"),
    (r"\bсмотрим\b", "the readout is"),
    (r"\bсчитаем\b", "is calculated"),
    (r"\bвыгрузил\b|\bвыгрузк" + _W, "the export"),
    (r"\bкаждой\b|\bкаждом\b|\bкаждый\b", "each"),
    (r"\bсразу\b", "immediately"),
    (r"\bпервый\b|\bпервая\b", "the first"),
    (r"\bпоследн" + _W, "the last"),
    (r"\bотношени" + _W, "the ratio of"),
    (r"\bне\b", "not"),
    (r"\bа\b", "but"),
    (r"\bи\b", "and"),
    (r"\bили\b", "or"),
    (r"\bс\b", "with"),
    (r"\bк\b", "to"),
    (r"\bв\b", "in"),
    (r"\bна\b", "on"),
    (r"\bпо\b", "according to"),
    (r"\bдля\b", "for"),
    (r"\bиз\b", "from"),
    (r"\bот\b", "from"),
    (r"\bдо\b", "to"),
    (r"\bза\b", "over"),
    (r"\bбез\b", "without"),
    (r"\bэто\b", "this"),
    (r"\bчто\b", "that"),
    (r"\bмодел" + _W, "model"),
    (r"\bтерапевтическ" + _W, "therapeutic"),
    (r"\bфинальн" + _W, "final"),
    (r"\bинтенсивност" + _W, "intensity"),
    (r"\bвводил" + _W + r"|введени" + _W + r"|ввдени" + _W + r"|ведени" + _W, "administered"),
    (r"\bвведение начинали", "dosing was started"),
    (r"\bдозе|дозу|дозы|доза", "a dose of"),
    (r"\bгрупп" + _W, "group"),
    (r"\bсредн" + _W + r"\s+счёт|средн" + _W + r"\s+счет", "the mean score"),
    (r"\bсуспензи" + _W, "suspension"),
    (r"\bэффективност" + _W, "efficacy"),
    (r"\bпотенциальн" + _W, "potential"),
    (r"\bпрофилактическ" + _W + r"|потенциальнуюпрофилактическ" + _W, "prophylactic"),
    (r"\bиндивидуальн" + _W, "individual"),
    (r"\bмомент", "the time of"),
    (r"\bоснове|основании", "the basis of"),
    (r"\bпостроенн" + _W, "constructed"),
    (r"\bизмерени" + _W, "measurement"),
    (r"\bреакци" + _W + r"\s+организма", "systemic reaction"),
    (r"\bорганизма", "the organism"),
    (r"\bдействие", "effect"),
    (r"\bдавлени" + _W, "pressure"),
    (r"\bпонижение", "reduction"),
    (r"\bтест\b|теста|тесте", "assay"),
    (r"\bметодик" + _W, "procedure"),
    (r"\bпример" + _W, "Example"),
    (r"\bсоответствующ" + _W, "the corresponding"),
    (r"\bамин" + _W + r"\b", "amine"),
    (r"\bкислот" + _W, "acid"),
    (r"\bмезитил" + _W, "mesityl"),
    (r"\bизопроп" + _W, "isoprop"),
    (r"\bзаписк" + _W + r"|запись|записи", "note"),
    (r"\bбиологи" + _W, "biology"),
    (r"\bцелевого|целевой|целевое", "the title"),
    (r"\bвыход" + _W, "yield"),
    (r"\bполучени" + _W, "preparation of"),
    (r"\bтемператур" + _W, "temperature"),
    (r"\bотдельно", "separately"),
    (r"\bуказан" + _W, "specified"),
    (r"\bколичеств" + _W, "amounts"),
    (r"\bреагент" + _W, "reagents"),
    (r"\bрастворител" + _W, "the solvent"),
    (r"\bдалее|следующ" + _W, "next"),
    (r"\bмышц" + _W, "muscle"),
    (r"\bсерии|серия", "series"),
    (r"\bшаг" + _W + r"|ступен" + _W, "step"),
    (r"\bсегмент" + _W, "segment"),
    (r"\bцелую клетку|цельноклеточн" + _W, "whole-cell"),
    (r"\bпостановк" + _W, "run"),
    (r"\bменять не надо", "no change is required"),
    (r"\bничего", "nothing"),
    (r"\bсоединени" + _W, "compound"),
]

PRE_PASS: List[Tuple["re.Pattern[str]", str]] = [
    (re.compile(pattern, re.IGNORECASE), repl) for pattern, repl in PRE_PASS_RAW
]


POST_PASS: List[Tuple["re.Pattern[str]", str]] = [
    (re.compile(pattern, re.IGNORECASE), repl) for pattern, repl in POST_PASS_RAW
]


def _apply(text: str, rules) -> str:
    for pattern, repl in rules:
        def _sub(m: "re.Match[str]", value: str = repl) -> str:
            found = m.group(0)
            if found[:1].isupper() and value[:1].islower():
                return value[0].upper() + value[1:]
            return value

        text = pattern.sub(_sub, text)
    return text


def apply_pre_pass(text: str) -> str:
    """Правила, которые обязаны идти до словарей подстрок."""
    return _apply(text, PRE_PASS)


def apply_post_pass(text: str) -> str:
    """Остальные правила по основам слов — после словарей."""
    return _apply(text, POST_PASS)


# Русское прилагательное, приклеенное к переведённой основе:
# «pyrimidinовый boronate», «trifluoromethylpyrazolьной группой». Основа уже
# английская, хвост — русская морфология, и в английском тексте он лишний.
# Длина хвоста ограничена пятью буквами: более длинный хвост — это
# непереведённая часть названия, и срезать её нельзя.
_ADJ_TAIL = re.compile(
    r"(?<=[A-Za-z]{4})"
    r"(?:ьн|ов|ев|н)?"
    r"(?:ый|ого|ому|ым|ом|ое|ая|ой|ую|ые|ых|ыми|ий|ей|ом)\b",
    re.IGNORECASE,
)
# Падежное окончание существительного на латинской основе: «chlorideидом»,
# «boronateа». Набор закрыт: произвольный кириллический хвост срезать нельзя,
# иначе «трифторметансульфонат» превратится в другое вещество.
_NOUN_TAIL = re.compile(
    r"(?<=[A-Za-z]{4})(?:идом|ида|иде|иды|идов|ом|ами|ах|ов|ами)\b",
    re.IGNORECASE,
)
_SOFT_TAIL = re.compile(r"(?<=[A-Za-z])[ьъ](?=[а-яё])", re.IGNORECASE)


def strip_russian_adjective_tails(text: str) -> str:
    """Срезает русское окончание, приклеенное к английской основе."""
    text = _ADJ_TAIL.sub("", text)
    text = _NOUN_TAIL.sub("", text)
    return _SOFT_TAIL.sub("", text)
