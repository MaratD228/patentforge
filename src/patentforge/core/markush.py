"""Построение формулы Маркуша из набора соединений и оценка её метрик.

Как это работает:
  1. находим максимальную общую подструктуру (MCS). Сначала строгую (по
     элементам и кратностям связей), затем топологическую (CompareAny).
     Берём ту, что даёт больше атомов при 100% покрытии входных структур;
  2. накладываем каждое соединение на ядро и собираем для каждой позиции ядра
     наблюдавшиеся элементы (позиции с несколькими элементами становятся
     переменными атомами X1, X2, ...) и внешние заместители (позиции R1, R2, ...);
  3. строим три варианта формулы — узкий, средний и широкий — различающиеся
     степенью обобщения;
  4. для каждого варианта считаем пять метрик, включая реальную сборку молекул
     и их санитизацию для оценки химической валидности.
"""

from __future__ import annotations

import itertools
import random
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

from rdkit import Chem, RDLogger
from rdkit.Chem import rdCIPLabeler, rdFMCS

from patentforge.core.substituents import (
    DRAWN_GROUPS,
    SubstituentClass,
    canonical_fragment,
    describe_fragment,
    generalize,
    register_stereo,
    reset_registries,
)
from patentforge.models import Compound

RDLogger.DisableLog("rdApp.*")

VARIANT_LEVELS = ("narrow", "medium", "broad")
VARIANT_TITLES_RU = {
    "narrow": "Узкий (консервативный)",
    "medium": "Средний (сбалансированный)",
    "broad": "Широкий (агрессивный)",
}
VARIANT_TITLES_EN = {
    "narrow": "Narrow (conservative)",
    "medium": "Medium (balanced)",
    "broad": "Broad (aggressive)",
}


@dataclass
class RingPosition:
    """Переменный атом кольца: X_i = N или CR_i."""

    label: str
    core_index: int
    observed: Dict[str, List[int]] = field(default_factory=dict)  # элемент -> номера соединений
    allowed: List[str] = field(default_factory=list)
    # Минимальное число атомов H на углероде в этой позиции по всем примерам:
    # 0 — узловой атом конденсированной системы (пишется «C»), иначе «CH».
    carbon_min_h: Optional[int] = None
    # Метка заместителя R_j, если на этом же атоме ядра есть позиция заместителя.
    bears: str = ""

    @property
    def options(self) -> List[str]:
        return list(self.allowed or self.observed.keys())


@dataclass
class SubstituentPosition:
    """Позиция заместителя R_j на ядре."""

    label: str
    core_index: int
    observed: Dict[str, List[int]] = field(default_factory=dict)  # SMILES фрагмента -> номера
    allowed: List[SubstituentClass] = field(default_factory=list)
    optional: bool = False  # встречалось и отсутствие заместителя
    # Наибольшее число групп R_j на этом атоме в одном соединении
    # (2 — gem-замещение, например изопропил на месте метильного углерода).
    max_count: int = 1

    @property
    def enumerated(self) -> List[str]:
        out: List[str] = []
        for cls in self.allowed:
            out.extend(cls.members)
        if self.optional:
            out.append("[*][H]")
        return list(dict.fromkeys(out))

    @property
    def choices(self) -> List[Tuple[str, ...]]:
        """Все допустимые наборы групп на атоме: для перебора и подсчёта пространства.

        При max_count == 1 это по одному заместителю (или H). При gem-замещении —
        мультимножества размером от 1 до max_count плюс пустой набор, если
        заместитель необязателен: так размер пространства и валидность
        считаются для того, что формула действительно охватывает.
        """
        if self.max_count <= 1:
            return [(m,) for m in self.enumerated]
        members = list(dict.fromkeys(m for cls in self.allowed for m in cls.members))
        out: List[Tuple[str, ...]] = [()] if self.optional else []
        for k in range(1, self.max_count + 1):
            out.extend(itertools.combinations_with_replacement(members, k))
        return out

    def count_range(self) -> Tuple[int, int]:
        return (0 if self.optional else 1), self.max_count


@dataclass
class ValueSupport:
    """Экспериментальная поддержка одного значения одной переменной."""

    position: str
    value: str
    compounds: List[int]
    categories: Dict[str, int] = field(default_factory=dict)

    @property
    def supported(self) -> bool:
        return bool(self.compounds)


@dataclass
class MarkushMetrics:
    """Пять метрик из методики кейса."""

    coverage_matched: int   # соединений, полностью описанных определениями переменных
    coverage_total: int
    space_size: int
    examples: int
    support: List[ValueSupport] = field(default_factory=list)
    empty_alternatives: List[str] = field(default_factory=list)
    validity_sampled: int = 0
    validity_valid: int = 0
    validity_exhaustive: bool = False
    # Соединений, совпавших со скелетом. Всегда >= coverage_matched: скелет
    # описывает меньше, чем определения переменных, поэтому разрыв показывает,
    # сколько примеров формула текстом не описывает.
    core_matched: int = 0
    # Номера соединений, которых определения переменных не описывают.
    uncovered: List[int] = field(default_factory=list)

    @property
    def coverage_pct(self) -> float:
        if not self.coverage_total:
            return 0.0
        return round(100.0 * self.coverage_matched / self.coverage_total, 2)

    @property
    def space_per_example(self) -> float:
        if not self.examples:
            return float(self.space_size)
        return round(self.space_size / self.examples, 1)

    @property
    def empty_fraction_pct(self) -> float:
        total = len(self.support)
        if not total:
            return 0.0
        return round(100.0 * len(self.empty_alternatives) / total, 2)

    @property
    def validity_pct(self) -> Optional[float]:
        if not self.validity_sampled:
            return None
        return round(100.0 * self.validity_valid / self.validity_sampled, 2)


@dataclass
class MarkushVariant:
    """Один вариант формулы Маркуша."""

    level: str
    ring_positions: List[RingPosition]
    substituent_positions: List[SubstituentPosition]
    metrics: MarkushMetrics
    core_smiles: str
    core_smarts: str
    enumerated_only: bool = False
    ring_variations: List[RingVariation] = field(default_factory=list)
    provisos: List["Proviso"] = field(default_factory=list)

    @property
    def title_ru(self) -> str:
        return VARIANT_TITLES_RU[self.level]

    @property
    def title_en(self) -> str:
        return VARIANT_TITLES_EN[self.level]

    def definition_lines_en(self) -> List[str]:
        """Текстовые определения переменных для раздела DETAILED DESCRIPTION."""
        lines: List[str] = []
        for rv in self.ring_variations:
            lines.append(rv.definition("en"))
        for rp in self.ring_positions:
            opts = _ring_options(rp)
            tail = f", optionally bearing {rp.bears}" if rp.bears else ""
            lines.append(f"{rp.label} is {_join_or(opts)}{tail};")
        for sp in self.substituent_positions:
            names = [cls.name_en for cls in sp.allowed] or ["as drawn"]
            if sp.max_count > 1:
                lo, hi = sp.count_range()
                lines.append(
                    f"each {sp.label} is independently {_join_or(names)}, and the atom "
                    f"bearing {sp.label} carries from {lo} to {hi} {sp.label} groups;"
                )
                continue
            if sp.optional:
                names = ["absent"] + names
            lines.append(f"{sp.label} is {_join_or(names)};")
        grouped = _group_provisos(self, "en")
        if grouped:
            lines.append("provided that " + "; and ".join(grouped) + ";")
        if self.enumerated_only:
            lines.append(_enumeration_clause(self, "en"))
        # Стандартная оговорка о валентности: формула читается так, что
        # переменные выбираются до химически устойчивой структуры.
        lines.append(
            "and provided that the variables are in each case selected so as to give a "
            "chemically stable structure satisfying normal rules of valence"
        )
        return lines

    def definition_lines_ru(self) -> List[str]:
        lines: List[str] = []
        for rv in self.ring_variations:
            lines.append(rv.definition("ru"))
        for rp in self.ring_positions:
            opts = _ring_options(rp)
            tail = f" и может нести {rp.bears}" if rp.bears else ""
            lines.append(f"{rp.label} представляет собой {_join_or_ru(opts)}{tail};")
        for sp in self.substituent_positions:
            names = [cls.name_ru for cls in sp.allowed] or ["как изображено"]
            if sp.max_count > 1:
                lo, hi = sp.count_range()
                lines.append(
                    f"каждый {sp.label} независимо представляет собой {_join_or_ru(names)}, "
                    f"а атом, несущий {sp.label}, содержит от {lo} до {hi} групп {sp.label};"
                )
                continue
            if sp.optional:
                # «R1 отсутствует или представляет собой оксо», а не
                # «R1 представляет собой отсутствует или оксо».
                lines.append(f"{sp.label} отсутствует или представляет собой {_join_or_ru(names)};")
            else:
                lines.append(f"{sp.label} представляет собой {_join_or_ru(names)};")
        grouped = _group_provisos(self, "ru")
        if grouped:
            lines.append("при условии, что " + "; и ".join(grouped) + ";")
        if self.enumerated_only:
            lines.append(_enumeration_clause(self, "ru"))
        lines.append(
            "и при условии, что значения переменных в каждом случае выбираются так, чтобы "
            "структура была химически устойчивой и отвечала обычным правилам валентности"
        )
        return lines


def _group_provisos(variant: "MarkushVariant", lang: str) -> List[str]:
    """Оговорки, сгруппированные по паре «значение X — позиция R».

    Если при данном значении X несовместимы все варианты заместителя, это
    записывается одной оговоркой «R отсутствует», а не перечнем на десятки
    строк («R6 не метил; R6 не этил; …» — 51 оговорка на RU 2704967).
    """
    groups: Dict[Tuple[str, str, str], List[str]] = {}
    for p in variant.provisos:
        groups.setdefault((p.ring_label, p.ring_value, p.sub_label), []).append(p.sub_option)
    out: List[str] = []
    for (xl, xv, sl), banned in groups.items():
        sp = next((x for x in variant.substituent_positions if x.label == sl), None)
        present = [
            describe_fragment_choice(c) for c in (sp.choices if sp else []) if c and c != ("[*][H]",)
        ]
        everything = sp is not None and set(present) <= set(banned)
        if lang == "ru":
            if everything:
                out.append(f"если {xl} представляет собой {xv}, то {sl} отсутствует")
            else:
                names = [_ru_option(b) for b in banned]
                out.append(f"если {xl} представляет собой {xv}, то {sl} не является {_join_or_ru(names)}")
        else:
            if everything:
                out.append(f"when {xl} is {xv}, {sl} is absent")
            else:
                out.append(f"when {xl} is {xv}, {sl} is not {_join_or(banned)}")
    return out


def _ru_option(text_en: str) -> str:
    from patentforge.core.substituents import _NAMES_RU

    return _NAMES_RU.get(text_en, text_en)


def _enumeration_clause(variant: "MarkushVariant", lang: str) -> str:
    """Оговорка узкого варианта: допускаются только сочетания из примеров."""
    labels = (
        [rv.label for rv in variant.ring_variations]
        + [rp.label for rp in variant.ring_positions]
        + [sp.label for sp in variant.substituent_positions]
    )
    if len(labels) < 2:
        return ""
    listed = ", ".join(labels)
    if lang == "ru":
        return (
            f"при этом сочетание значений {listed} совпадает с сочетанием в одном из "
            "соединений, приведённых в таблице 1;"
        )
    return (
        f"wherein the combination of {listed} is one of the combinations present in the "
        "compounds listed in Table 1;"
    )


@dataclass
class MarkushModel:
    """Результат разбора серии: ядро, позиции и три варианта формулы."""

    core_smarts: str
    core_smiles: str
    mcs_mode: str
    mcs_atoms: int
    exemplar_number: int
    ring_positions: List[RingPosition]
    substituent_positions: List[SubstituentPosition]
    variants: Dict[str, MarkushVariant] = field(default_factory=dict)
    warnings: List[str] = field(default_factory=list)
    scaffold_clusters: int = 1
    # CXSMILES общей формулы для рисунка «Formula (I)»: атомы в переменных
    # позициях заменены на метки X_i, к позициям заместителей пристроены R_j.
    formula_smiles: str = ""
    # Номера соединений, у которых вместо простого заместителя стоит мостиковый
    # фрагмент (замена кольца на биоизостер). Такие соединения не описываются
    # R-группами и требуют отдельного зависимого пункта формулы.
    scaffold_compounds: List[int] = field(default_factory=list)
    # Переменные кольца и линкеры (каркасные вариации, биоизостеры).
    ring_variations: List[RingVariation] = field(default_factory=list)
    # Группы без систематического названия: фрагмент -> метка рисунка «S1».
    drawn_groups: Dict[str, str] = field(default_factory=dict)


# Известные каркасные биоизостеры: название по фрагменту с точками присоединения.
_RING_NAMES: Dict[str, str] = {
    "*c1ccc(*)cc1": "1,4-phenylene",
    "*c1ccccc1*": "1,2-phenylene",
    "*c1cccc(*)c1": "1,3-phenylene",
    "*C12C3C4C1C1C2C3C41*": "cubane-1,4-diyl",
    "*C1CC2CCC1CC2*": "bicyclo[2.2.2]octane-1,4-diyl",
    "*C12CC(*)(C1)C2": "bicyclo[1.1.1]pentane-1,3-diyl",
    "*c1ccc(*)nc1": "pyridine-2,5-diyl",
    "*c1ccc(*)cn1": "pyridine-2,5-diyl",
    "*c1cnc(*)cc1": "pyridine-2,5-diyl",
    "*c1ccc(*)nn1": "pyridazine-3,6-diyl",
    "*c1ncc(*)cn1": "pyrimidine-2,5-diyl",
    "*c1cnc(*)cn1": "pyrazine-2,5-diyl",
    "*c1cnc(*)nc1": "pyrimidine-2,5-diyl",
    "*C1CCC(*)CC1": "cyclohexane-1,4-diyl",
}


def _ring_system_atoms(mol: Chem.Mol, seed: int) -> set:
    """Все атомы конденсированной кольцевой системы, содержащей атом seed."""
    rings = mol.GetRingInfo().AtomRings()
    atoms = {a for ring in rings if seed in ring for a in ring}
    if not atoms:
        return {seed}
    changed = True
    while changed:
        changed = False
        for ring in rings:
            if set(ring) & atoms and not set(ring) <= atoms:
                atoms |= set(ring)
                changed = True
    return atoms


def ring_substituents(
    mol: Chem.Mol,
    seed: int,
    core_atoms: Sequence[int],
    declared_atoms: Sequence[int] = (),
) -> List[str]:
    """Заместители на переменном кольце — то, что не ведёт в остальное ядро.

    Фтор на фенильном кольце Y1 (соединения 7, 8, 30) раньше становился третьей
    точкой присоединения самого кольца: фрагмент получался другой, кольцо
    описывалось безымянно («a carbocyclic ring of 6 atoms»), а соединение 7
    выпадало из покрытия пункта 1. Теперь точка присоединения — только связь с
    остальным ядром, а заместитель на кольце учитывается отдельно.
    """
    atoms = _ring_system_atoms(mol, seed)
    core = set(core_atoms)
    # Атом, для которого уже объявлена R-позиция, здесь не учитывается: иначе
    # один и тот же фтор описан дважды — и как R4, и как заместитель на Y1, а
    # пункт 1 начинает покрывать два атома фтора на кольце, чего нет ни в одном
    # примере, и размер пространства завышается.
    declared = set(declared_atoms)
    out: List[str] = []
    for ai in sorted(atoms):
        if ai in declared:
            continue
        for nb in mol.GetAtomWithIdx(ai).GetNeighbors():
            if nb.GetIdx() in atoms or nb.GetIdx() in core:
                continue
            frags, is_bridge = _exo_fragment(mol, ai, atoms | core)
            if is_bridge:
                continue
            out.extend(frags)
            break
    return out


def ring_system_fragment(
    mol: Chem.Mol, seed: int, core_atoms: Sequence[int] = ()
) -> str:
    """Кольцевая система вокруг seed как фрагмент с точками присоединения.

    Точка присоединения ставится там, где кольцо связано с остальным ядром.
    Если ядро не передано, точки ставятся на каждую внешнюю связь — прежнее
    поведение.
    """
    atoms = _ring_system_atoms(mol, seed)
    core = set(core_atoms)
    em = Chem.RWMol(mol)
    dummies: List[int] = []
    for ai in sorted(atoms):
        for nb in mol.GetAtomWithIdx(ai).GetNeighbors():
            if nb.GetIdx() in atoms:
                continue
            if core and nb.GetIdx() not in core:
                continue
            d = em.AddAtom(Chem.Atom(0))
            em.AddBond(d, ai, Chem.BondType.SINGLE)
            dummies.append(d)
    keep = set(atoms) | set(dummies)
    for ai in sorted(
        [a.GetIdx() for a in mol.GetAtoms() if a.GetIdx() not in keep], reverse=True
    ):
        em.RemoveAtom(ai)
    frag = em.GetMol()
    try:
        Chem.SanitizeMol(frag)
    except Exception:  # noqa: BLE001
        return ""
    return Chem.MolToSmiles(frag)


def _canonical_ring_names() -> Dict[str, str]:
    """Таблица названий колец с канонизированными ключами.

    `ring_system_fragment` возвращает канонический SMILES, а ключи в таблице
    записаны «как удобно читать». Из-за этого пиримидин-2,5-диил в таблице был,
    но не находился: ключ «*c1ncc(*)cn1» канонизируется в «*c1cnc(*)nc1». В
    заявку уходило безымянное «a heterocyclic ring of 6 atoms», причём сразу для
    двух разных колец — в пункте 1 получалась дублирующаяся альтернатива.
    """
    out: Dict[str, str] = {}
    for frag, name in _RING_NAMES.items():
        out[frag] = name
        mol = Chem.MolFromSmiles(frag)
        if mol is not None:
            out.setdefault(Chem.MolToSmiles(mol), name)
    return out


_RING_NAMES_CANONICAL: Dict[str, str] = {}


def describe_ring(fragment: str) -> str:
    """Название кольцевой системы; для неизвестной — честное описание."""
    global _RING_NAMES_CANONICAL
    if not _RING_NAMES_CANONICAL:
        _RING_NAMES_CANONICAL = _canonical_ring_names()
    if fragment in _RING_NAMES_CANONICAL:
        return _RING_NAMES_CANONICAL[fragment]
    mol = Chem.MolFromSmiles(fragment) if fragment else None
    if mol is None:
        return "as drawn"
    heavy = sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() > 0)
    rings = mol.GetRingInfo().NumRings()
    carbocyclic = all(
        a.GetSymbol() == "C" for a in mol.GetAtoms() if a.GetAtomicNum() > 0
    )
    kind = "carbocyclic" if carbocyclic else "heterocyclic"
    if rings > 1:
        return f"a saturated bridged polycyclic {kind} group of {heavy} ring atoms"
    return f"a {kind} ring of {heavy} atoms"


@dataclass
class RingVariation:
    """Кольцевая система, заменяемая целиком: «Y1 — группа формулы (Y1-a)…».

    Два источника таких переменных.

    1. Каркасная вариация (reason="bridge"): у части соединений на месте
       кольца стоит другой каркас — кубан вместо фенилена. R-группами это не
       описывается.
    2. Переменные атомы кольца, которые нельзя записать поатомно
       (reason="ring_atoms"). Раньше каждый такой атом становился независимой
       переменной X («X5 is C, N or O»), и их произведение давало в основном
       несуществующие кольца: на данных USP1 химически корректной оказывалась
       18 % структур среднего варианта. Химик в такой серии пишет «кольцо A
       выбрано из перечня», и именно так кольцо теперь и описывается.

    Альтернативы — реально наблюдавшиеся кольцевые системы вместе со всеми
    заместителями на них (оксо, тиоксо, N-метил входят в идентичность
    кольца). Точки присоединения ориентированы: атом-заглушка несёт номер
    атома ядра, к которому он присоединён, поэтому «пиридин-2,5-диил»
    не может быть подставлен развёрнутым.
    """

    label: str
    seed_core_index: int
    alternatives: Dict[str, List[int]] = field(default_factory=dict)
    # Оставлено для совместимости: заместители теперь входят в альтернативу.
    substituents: Dict[str, Dict[str, List[int]]] = field(default_factory=dict)
    system_core_indices: List[int] = field(default_factory=list)
    # Номер точки присоединения (= индекс атома ядра + 1) -> описание соседа
    # (англ., рус. в творительном падеже).
    attachments: Dict[int, Tuple[str, str]] = field(default_factory=dict)
    reason: str = "bridge"

    def ordered(self) -> List[str]:
        return sorted(self.alternatives, key=lambda f: (min(self.alternatives[f]), f))

    def tag(self, fragment: str) -> str:
        idx = self.ordered().index(fragment)
        letters = "abcdefghijklmnopqrstuvwxyz"
        suffix = letters[idx] if idx < 26 else f"{letters[idx // 26 - 1]}{letters[idx % 26]}"
        return f"{self.label}-{suffix}"

    def name(self, fragment: str, lang: str = "en") -> str:
        """Название альтернативы, если оно известно и однозначно; иначе ""."""
        plain = _strip_maps(fragment)
        names = _canonical_ring_names_cached()
        if plain in names and lang != "ru":
            return names[plain]
        if plain in names and lang == "ru":
            return _RING_NAMES_RU.get(names[plain], "")
        return ""

    def options(self, lang: str = "en") -> List[str]:
        """Альтернативы как «(Y1-a) 1,4-phenylene» — для таблиц и описания."""
        out = []
        for frag in self.ordered():
            name = self.name(frag, lang)
            out.append(f"({self.tag(frag)})" + (f" {name}" if name else ""))
        return out

    def attachment_symbols(self) -> Dict[int, str]:
        return {m: "*" * (i + 1) for i, m in enumerate(sorted(self.attachments))}

    def attachment_clause(self, lang: str = "en") -> str:
        symbols = self.attachment_symbols()
        parts = []
        for m in sorted(self.attachments):
            en, ru = self.attachments[m]
            parts.append((symbols[m], en, ru))
        if not parts:
            return ""
        if lang == "ru":
            items = [f"{sym} — связь с {ru}" for sym, _, ru in parts]
            body = items[0] if len(items) == 1 else ", ".join(items[:-1]) + ", а " + items[-1]
            return f"где {body}"
        items = [f"{sym} denotes the bond to {en}" for sym, en, _ in parts]
        body = items[0] if len(items) == 1 else ", ".join(items[:-1]) + " and " + items[-1]
        return f"wherein {body}"

    def definition(self, lang: str = "en") -> str:
        tags = [f"({self.tag(f)})" for f in self.ordered()]
        clause = self.attachment_clause(lang)
        if lang == "ru":
            listed = _join_or_ru(tags)
            text = f"{self.label} представляет собой группу формулы {listed}, изображённой ниже"
            return text + (f", {clause}" if clause else "") + ";"
        listed = _join_or(tags)
        text = f"{self.label} is a group of formula {listed} as depicted below"
        return text + (f", {clause}" if clause else "") + ";"

    def structures(self, lang: str = "en") -> List[Tuple[str, str]]:
        """Рисунки альтернатив: (подпись, CXSMILES с метками * и **)."""
        out = []
        symbols = self.attachment_symbols()
        for frag in self.ordered():
            mol = Chem.MolFromSmiles(frag)
            if mol is None:
                continue
            em = Chem.RWMol(mol)
            for atom in em.GetAtoms():
                if atom.GetAtomicNum() == 0:
                    m = atom.GetAtomMapNum()
                    atom.SetProp("atomLabel", symbols.get(m, "*"))
                    atom.SetAtomMapNum(0)
            name = self.name(frag, lang)
            caption = f"({self.tag(frag)})" + (f" {name}" if name else "")
            out.append((caption, Chem.MolToCXSmiles(em.GetMol())))
        return out

    def all_substituents(self) -> List[str]:
        return []


_RING_NAMES_RU = {
    "1,4-phenylene": "1,4-фенилен",
    "1,2-phenylene": "1,2-фенилен",
    "1,3-phenylene": "1,3-фенилен",
    "cubane-1,4-diyl": "кубан-1,4-диил",
    "bicyclo[2.2.2]octane-1,4-diyl": "бицикло[2.2.2]октан-1,4-диил",
    "bicyclo[1.1.1]pentane-1,3-diyl": "бицикло[1.1.1]пентан-1,3-диил",
    "pyridine-2,5-diyl": "пиридин-2,5-диил",
    "pyridazine-3,6-diyl": "пиридазин-3,6-диил",
    "pyrimidine-2,5-diyl": "пиримидин-2,5-диил",
    "pyrazine-2,5-diyl": "пиразин-2,5-диил",
    "cyclohexane-1,4-diyl": "циклогексан-1,4-диил",
}


def _strip_maps(fragment: str) -> str:
    mol = Chem.MolFromSmiles(fragment)
    if mol is None:
        return fragment
    for atom in mol.GetAtoms():
        atom.SetAtomMapNum(0)
    return Chem.MolToSmiles(mol)


def _canonical_ring_names_cached() -> Dict[str, str]:
    global _RING_NAMES_CANONICAL
    if not _RING_NAMES_CANONICAL:
        _RING_NAMES_CANONICAL = _canonical_ring_names()
    return _RING_NAMES_CANONICAL


def _ring_options(rp: "RingPosition") -> List[str]:
    """Значения переменного атома кольца в патентной записи.

    Углерод записывается как «CH», а в узловой позиции конденсированной системы
    (во всех примерах без водорода) — как «C». Если на атоме есть позиция
    заместителя, это оговаривается отдельно через rp.bears, а не через «CR_i»:
    прежняя запись «X_i is CR_i» ссылалась на R-группы, которые либо не
    определены, либо определены для другого атома.
    """
    out: List[str] = []
    for el in rp.options:
        if el == "C":
            out.append("C" if rp.bears or rp.carbon_min_h == 0 else "CH")
        else:
            out.append(el)
    order = {"CH": 0, "C": 0, "N": 1, "O": 2, "S": 3}
    return sorted(dict.fromkeys(out), key=lambda v: (order.get(v, 9), v))


def _join_or(items: Sequence[str]) -> str:
    items = [i for i in items if i]
    if len(items) <= 1:
        return items[0] if items else "—"
    return ", ".join(items[:-1]) + " or " + items[-1]


def _join_or_ru(items: Sequence[str]) -> str:
    items = [i for i in items if i]
    if len(items) <= 1:
        return items[0] if items else "—"
    return ", ".join(items[:-1]) + " или " + items[-1]


# --- выделение ядра --------------------------------------------------------


def _best_mcs(mols: Sequence[Chem.Mol], timeout: int) -> Tuple[Chem.Mol, str, int, str]:
    """Выбирает ядро: предпочитается более информативное при 100% покрытии."""
    attempts = [
        (
            "строгий (элементы и кратности связей)",
            dict(
                atomCompare=rdFMCS.AtomCompare.CompareElements,
                bondCompare=rdFMCS.BondCompare.CompareOrderExact,
            ),
        ),
        (
            "топологический (переменные атомы кольца)",
            dict(
                atomCompare=rdFMCS.AtomCompare.CompareAny,
                bondCompare=rdFMCS.BondCompare.CompareAny,
            ),
        ),
    ]
    best: Optional[Tuple[Chem.Mol, str, int, str]] = None
    for mode, kwargs in attempts:
        res = rdFMCS.FindMCS(
            list(mols),
            timeout=timeout,
            ringMatchesRingOnly=True,
            completeRingsOnly=True,
            **kwargs,
        )
        if res.canceled or not res.smartsString:
            continue
        core = Chem.MolFromSmarts(res.smartsString)
        if core is None:
            continue
        matched = sum(1 for m in mols if m.HasSubstructMatch(core))
        if matched < len(mols):
            continue
        if best is None or res.numAtoms > best[2]:
            best = (core, mode, res.numAtoms, res.smartsString)
    if best is None:
        raise ValueError(
            "Не удалось найти общую подструктуру, покрывающую все соединения. "
            "Вероятно, во входных данных несколько несовместимых скаффолдов."
        )
    return best


def _exo_fragment(
    mol: Chem.Mol, anchor: int, core_atoms: set[int]
) -> Tuple[List[str], bool]:
    """Ветви, отходящие от атома anchor за пределы ядра.

    Возвращает (список SMILES с точкой присоединения [*], признак мостика).
    Каждая независимая ветвь выдаётся отдельным фрагментом, поэтому на одной
    позиции корректно описывается и несколько заместителей (gem-замещение).
    Мостик — ветвь, возвращающаяся к другому атому ядра: такая вариация
    описывает изменение каркаса или линкера и в R-группы не выносится.
    """
    first_shell = [
        nb.GetIdx()
        for nb in mol.GetAtomWithIdx(anchor).GetNeighbors()
        if nb.GetIdx() not in core_atoms
    ]
    if not first_shell:
        return [], False
    _ensure_cip(mol)

    fragments: List[str] = []
    for attach in first_shell:
        branch: set[int] = set()
        stack = [attach]
        bridged = False
        while stack:
            idx = stack.pop()
            if idx in branch:
                continue
            branch.add(idx)
            for nb in mol.GetAtomWithIdx(idx).GetNeighbors():
                if nb.GetIdx() in core_atoms:
                    if nb.GetIdx() != anchor:
                        bridged = True
                    continue
                if nb.GetIdx() not in branch:
                    stack.append(nb.GetIdx())
        if bridged:
            return [], True

        bond = mol.GetBondBetweenAtoms(anchor, attach)
        bond_type = bond.GetBondType() if bond is not None else Chem.BondType.SINGLE

        em = Chem.RWMol(mol)
        dummy = em.AddAtom(Chem.Atom(0))
        em.AddBond(dummy, attach, bond_type)
        keep = branch | {dummy}
        for ai in sorted(
            [a.GetIdx() for a in mol.GetAtoms() if a.GetIdx() not in keep], reverse=True
        ):
            em.RemoveAtom(ai)
        frag = em.GetMol()
        try:
            Chem.SanitizeMol(frag, catchErrors=True)
            smiles = Chem.MolToSmiles(frag)
        except Exception:
            continue
        if "." in smiles:
            continue
        _register_fragment_stereo(frag, smiles)
        fragments.append(smiles)

    return fragments, False


def _ensure_cip(mol: Chem.Mol) -> None:
    """Дескрипторы CIP в контексте целой молекулы (один раз на молекулу)."""
    if mol.HasProp("_pf_cip_done"):
        return
    try:
        rdCIPLabeler.AssignCIPLabels(mol)
    except Exception:  # noqa: BLE001
        pass
    for atom in mol.GetAtoms():
        if atom.HasProp("_CIPCode"):
            atom.SetProp("pf_cip", atom.GetProp("_CIPCode"))
    mol.SetBoolProp("_pf_cip_done", True)


def _output_order(mol: Chem.Mol) -> List[int]:
    raw = mol.GetProp("_smilesAtomOutputOrder")
    return [int(x) for x in raw.strip("[]").split(",") if x.strip()]


def _register_fragment_stereo(frag: Chem.Mol, smiles: str) -> None:
    """Запоминает R/S атомов фрагмента по индексам его канонического SMILES.

    Дескриптор зависит от всей молекулы, а не только от фрагмента, поэтому
    берётся из исходного соединения. Без этого два энантиомера
    2,2,2-трифтор-1-гидроксиэтила (WO 2023/085367) получали одно имя, и в
    перечне R1 стояли дубли.
    """
    if not any(a.HasProp("pf_cip") for a in frag.GetAtoms()):
        return
    order = _output_order(frag)
    parsed = Chem.MolFromSmiles(smiles)
    if parsed is None:
        return
    canon = Chem.MolToSmiles(parsed)
    order2 = _output_order(parsed)
    labels: Dict[int, str] = {}
    for k, i_parsed in enumerate(order2):
        atom = frag.GetAtomWithIdx(order[i_parsed])
        if atom.HasProp("pf_cip"):
            labels[k] = atom.GetProp("pf_cip")
    register_stereo(canon, labels)


def _bare_core(exemplar: Chem.Mol, match: Sequence[int]) -> Optional[Chem.Mol]:
    """Ядро, вырезанное из эталонной молекулы (без внешних заместителей)."""
    em = Chem.RWMol(exemplar)
    keep = set(match)
    # Ароматический азот, у которого срезается заместитель (N-метил пиразола),
    # должен получить водород: иначе кольцо не кекулизуется, и запасной путь
    # ниже превращал ароматический пиразол в насыщенный цикл. На наборе
    # экспертной сессии из-за этого ни одно соединение не собиралось обратно.
    for ai in keep:
        atom = exemplar.GetAtomWithIdx(ai)
        if not (atom.GetIsAromatic() and atom.GetSymbol() == "N"):
            continue
        lost = sum(
            1 for b in atom.GetBonds()
            if b.GetOtherAtomIdx(ai) not in keep and b.GetBondType() == Chem.BondType.SINGLE
        )
        if lost:
            target = em.GetAtomWithIdx(ai)
            target.SetNumExplicitHs(target.GetNumExplicitHs() + lost)
            target.SetNoImplicit(True)
    for ai in sorted([a.GetIdx() for a in exemplar.GetAtoms() if a.GetIdx() not in keep], reverse=True):
        em.RemoveAtom(ai)
    core = em.GetMol()
    try:
        Chem.SanitizeMol(core)
        return core
    except Exception:
        pass

    # Срез по общей части может рассечь ароматический цикл: у оставшихся атомов
    # ароматичность объявлена, но кольца больше нет, и кекулизация падает
    # («Can't kekulize mol»). Ядро тогда не строилось вовсе, а вместе с ним
    # пропадали рисунок формулы (I) и метрика химической валидности.
    # Снимаем ароматичность с того, что перестало быть кольцом, и пробуем снова.
    fixed = Chem.RWMol(core)
    for atom in fixed.GetAtoms():
        if atom.GetIsAromatic() and not atom.IsInRing():
            atom.SetIsAromatic(False)
        atom.SetNoImplicit(False)
        atom.SetNumRadicalElectrons(0)
    for bond in fixed.GetBonds():
        if bond.GetIsAromatic() and not bond.IsInRing():
            bond.SetIsAromatic(False)
            bond.SetBondType(Chem.BondType.SINGLE)
    candidate = fixed.GetMol()
    try:
        Chem.SanitizeMol(candidate)
        return candidate
    except Exception:
        pass

    # Остался рассечённый ароматический цикл: кекулизовать его нельзя в
    # принципе, но без кекулизации молекула пригодна и для рисунка, и для
    # подстановки заместителей.
    try:
        Chem.SanitizeMol(
            candidate,
            sanitizeOps=Chem.SanitizeFlags.SANITIZE_ALL
            ^ Chem.SanitizeFlags.SANITIZE_KEKULIZE,
        )
        return candidate
    except Exception:
        return None


# --- кольцевые системы как переменные ---------------------------------------


def _system_core_indices(
    mols: Sequence[Chem.Mol], matches: Sequence[Sequence[int]], seed_cis: Sequence[int]
) -> List[int]:
    """Индексы ядра, входящие в кольцевую систему, — с замыканием по всем соединениям.

    В одном соединении система может захватывать атомы ядра, которые в другом
    принадлежат иной системе; тогда переменной становится их объединение.
    """
    cis = set(seed_cis)
    changed = True
    while changed:
        changed = False
        for mol, match in zip(mols, matches):
            if not match:
                continue
            atoms = set()
            for ci in cis:
                atoms |= _ring_system_atoms(mol, match[ci])
            extra = {ci for ci, ai in enumerate(match) if ai in atoms} - cis
            if extra:
                cis |= extra
                changed = True
    return sorted(cis)


_ATTACH_BASE = 1000


def _attach_target(map_number: int) -> int:
    """Индекс атома ядра, к которому ведёт точка присоединения."""
    return map_number % _ATTACH_BASE - 1


def _attach_source(map_number: int) -> int:
    """Индекс атома ядра на стороне кольца (или -1, если он вне ядра)."""
    return map_number // _ATTACH_BASE - 1


def _system_fragment(mol: Chem.Mol, match: Sequence[int], system_cis: Sequence[int]) -> str:
    """Кольцевая система соединения вместе с её заместителями, с ориентированными связями.

    Атом-заглушка на каждой связи с остальным ядром несёт номер атома ядра + 1
    (atom map). Заместители на кольце (не ведущие в ядро) входят во фрагмент.
    Пустая строка — если фрагмент не собрать.
    """
    core = set(match)
    inv = {ai: ci for ci, ai in enumerate(match)}
    system_ai = set()
    for ci in system_cis:
        system_ai |= _ring_system_atoms(mol, match[ci])
    system_core = {match[ci] for ci in system_cis}
    keep = set(system_ai)
    stack = [nb.GetIdx() for ai in system_ai for nb in mol.GetAtomWithIdx(ai).GetNeighbors()
             if nb.GetIdx() not in core and nb.GetIdx() not in system_ai]
    while stack:
        i = stack.pop()
        if i in keep:
            continue
        keep.add(i)
        for nb in mol.GetAtomWithIdx(i).GetNeighbors():
            j = nb.GetIdx()
            if j not in keep and j not in core:
                stack.append(j)
    em = Chem.RWMol(mol)
    for ai in sorted(keep):
        for nb in mol.GetAtomWithIdx(ai).GetNeighbors():
            j = nb.GetIdx()
            if j in keep or j not in core or j in system_core:
                continue
            bond = mol.GetBondBetweenAtoms(ai, j)
            d = em.AddAtom(Chem.Atom(0))
            # Номер точки присоединения кодирует обе стороны связи: атом ядра
            # снаружи (q) и, если атом кольца сам входит в ядро, его индекс (p).
            # По паре (p, q) сшиваются два соседних переменных кольца.
            p_ci = inv.get(ai, -1)
            em.GetAtomWithIdx(d).SetAtomMapNum(_ATTACH_BASE * (p_ci + 1) + inv[j] + 1)
            bt = bond.GetBondType()
            if bt == Chem.BondType.AROMATIC:
                bt = Chem.BondType.SINGLE
            em.AddBond(ai, d, bt)
    n_orig = mol.GetNumAtoms()
    remove = [i for i in range(n_orig) if i not in keep]
    for i in sorted(remove, reverse=True):
        em.RemoveAtom(i)
    frag = em.GetMol()
    try:
        Chem.SanitizeMol(frag)
    except Exception:  # noqa: BLE001
        return ""
    return Chem.MolToSmiles(frag)


_RING_KIND = {
    # (размер, ароматичность, число N, число O, число S) -> (англ., рус. творит.)
    (6, True, 0, 0, 0): ("the benzene ring", "бензольным кольцом"),
    (6, True, 1, 0, 0): ("the pyridine ring", "пиридиновым кольцом"),
    (5, True, 0, 0, 1): ("the thiophene ring", "тиофеновым кольцом"),
    (5, True, 0, 1, 0): ("the furan ring", "фурановым кольцом"),
    (5, True, 3, 0, 0): ("the triazole ring", "триазольным кольцом"),
    (5, True, 4, 0, 0): ("the tetrazole ring", "тетразольным кольцом"),
    (5, True, 1, 1, 0): ("the oxazole ring", "оксазольным кольцом"),
    (5, True, 1, 0, 1): ("the thiazole ring", "тиазольным кольцом"),
    (5, False, 1, 1, 0): ("the isoxazoline ring", "изоксазолиновым кольцом"),
}


def _ring_phrase(mol: Chem.Mol, ring: Sequence[int]) -> Tuple[str, str]:
    atoms = [mol.GetAtomWithIdx(i) for i in ring]
    n = len(ring)
    aromatic = all(a.GetIsAromatic() for a in atoms)
    cnt = {el: sum(1 for a in atoms if a.GetSymbol() == el) for el in ("N", "O", "S")}
    if aromatic and n == 6 and cnt["N"] == 2 and not cnt["O"] and not cnt["S"]:
        n_pos = [k for k, a in enumerate(atoms) if a.GetSymbol() == "N"]
        # Порядок в AtomRings идёт по циклу: расстояние между азотами по кольцу.
        d = abs(n_pos[0] - n_pos[1])
        d = min(d, n - d)
        return {
            1: ("the pyridazine ring", "пиридазиновым кольцом"),
            2: ("the pyrimidine ring", "пиримидиновым кольцом"),
            3: ("the pyrazine ring", "пиразиновым кольцом"),
        }[d]
    if aromatic and n == 5 and cnt["N"] == 2 and not cnt["O"] and not cnt["S"]:
        n_pos = [k for k, a in enumerate(atoms) if a.GetSymbol() == "N"]
        d = abs(n_pos[0] - n_pos[1])
        d = min(d, n - d)
        return (
            ("the pyrazole ring", "пиразольным кольцом")
            if d == 1
            else ("the imidazole ring", "имидазольным кольцом")
        )
    key = (n, aromatic, cnt["N"], cnt["O"], cnt["S"])
    if key in _RING_KIND:
        return _RING_KIND[key]
    if not aromatic and all(a.GetSymbol() == "C" for a in atoms):
        names = {3: ("the cyclopropane ring", "циклопропановым кольцом"),
                 4: ("the cyclobutane ring", "циклобутановым кольцом"),
                 5: ("the cyclopentane ring", "циклопентановым кольцом"),
                 6: ("the cyclohexane ring", "циклогексановым кольцом")}
        if n in names:
            return names[n]
    return (f"the {n}-membered ring", f"{n}-членным циклом")


def _dedupe_attachments(rv: "RingVariation") -> None:
    """Одинаковые описания двух точек присоединения уточняются номером атома ядра."""
    seen: Dict[Tuple[str, str], List[int]] = {}
    for m, desc in rv.attachments.items():
        seen.setdefault(desc, []).append(m)
    for desc, ms in seen.items():
        if len(ms) < 2:
            continue
        for k, m in enumerate(sorted(ms), start=1):
            en, ru = desc
            rv.attachments[m] = (f"{en} (attachment {k} in Formula (I))", f"{ru} (связь {k} в формуле (I))")


def _describe_core_atom(
    exemplar: Chem.Mol,
    match: Sequence[int],
    ci: int,
    ring_positions: Sequence["RingPosition"],
    variations: Sequence[Tuple[str, Sequence[int]]],
    sub_positions: Sequence["SubstituentPosition"] = (),
) -> Tuple[str, str]:
    """Как назвать атом ядра в описании точки присоединения кольца Y."""
    for label, cis in variations:
        if ci in cis:
            return (f"ring {label}", f"кольцом {label}")
    for rp in ring_positions:
        if rp.core_index == ci:
            return (f"the atom {rp.label}", f"атомом {rp.label}")
    atom = exemplar.GetAtomWithIdx(match[ci])
    if atom.IsInRing():
        rings = [r for r in exemplar.GetRingInfo().AtomRings() if match[ci] in r]
        ring = min(rings, key=len)
        x_in_ring = [rp.label for rp in ring_positions if match[rp.core_index] in ring]
        if x_in_ring:
            return (f"the ring containing {x_in_ring[0]}", f"кольцом, содержащим {x_in_ring[0]}")
        en, ru = _ring_phrase(exemplar, ring)
        if atom.GetSymbol() == "N" and "-membered" in en:
            # «6-членный цикл» без указания атома неоднозначен; уточняем,
            # что связь идёт к атому азота этого цикла.
            return (f"the nitrogen atom of {en}", f"атомом азота ({ru.replace('циклом', 'цикл')})")
        return en, ru
    sym = atom.GetSymbol()
    bearing = [sp.label for sp in sub_positions if sp.core_index == ci]
    if sym == "C":
        fluorines = sum(1 for nb in atom.GetNeighbors() if nb.GetSymbol() == "F")
        if fluorines == 3:
            return ("the trifluoromethyl group", "трифторметильной группой")
        if any(b.GetBondType() == Chem.BondType.DOUBLE and b.GetOtherAtom(atom).GetSymbol() == "O"
               for b in atom.GetBonds()):
            return ("the carbonyl group", "карбонильной группой")
        if bearing:
            return (f"the carbon atom bearing {bearing[0]}", f"атомом углерода, несущим {bearing[0]}")
        heavy = [nb for nb in atom.GetNeighbors() if nb.GetAtomicNum() > 1]
        if len(heavy) == 1:
            return ("the methyl group", "метильной группой")
        if atom.GetTotalNumHs() == 2:
            return ("the methylene group", "метиленовой группой")
        return ("the carbon atom", "атомом углерода")
    if sym == "N" and bearing:
        return (f"the nitrogen atom bearing {bearing[0]}", f"атомом азота, несущим {bearing[0]}")
    return {
        "N": ("the nitrogen atom", "атомом азота"),
        "O": ("the oxygen atom", "атомом кислорода"),
        "S": ("the sulfur atom", "атомом серы"),
    }.get(sym, (f"the {sym} atom", f"атомом {sym}"))


# --- рисунок общей формулы -------------------------------------------------


def formula_cxsmiles(
    bare_core: Chem.Mol,
    core_index_map: Dict[int, int],
    ring_positions: Sequence[RingPosition],
    sub_positions: Sequence[SubstituentPosition],
    ring_variations: Sequence["RingVariation"] = (),
    variation_core_indices: Sequence[int] = (),
) -> str:
    """CXSMILES общей формулы (I) с метками X_i и R_j на скелете.

    Атомы в переменных позициях кольца заменяются фиктивными атомами с подписью
    X_i; к атомам с позицией заместителя пристраивается фиктивный атом R_j.
    Ядро предварительно переводится в кекулеву форму: ароматичность с
    фиктивными атомами не определена, а явные двойные связи рисуются однозначно.
    Подписи хранятся в CXSMILES-расширении (|$...$|), поэтому строка
    отрисовывается тем же путём, что и обычные структуры, и остаётся
    машиночитаемой. Пустая строка — если собрать рисунок не удалось.
    """
    try:
        mol = Chem.RWMol(bare_core)
        try:
            Chem.Kekulize(mol, clearAromaticFlags=True)
        except Exception:
            # Ядро с рассечённым ароматическим циклом кекулизовать нельзя.
            # Рисунок всё равно строится: ароматические связи рисуются как
            # есть. Без этого запаса формула (I) оставалась без изображения.
            mol = Chem.RWMol(bare_core)
        # Переменное кольцо рисуется одной вершиной с подписью Y_i: показать на
        # одном рисунке и бензольное кольцо, и кубановый каркас нельзя, а
        # определение «Y1 is 1,4-phenylene or cubane-1,4-diyl» задаёт их точно.
        collapsed: Dict[str, int] = {}
        absorbed: Dict[int, str] = {}
        for rv in ring_variations:
            # Набор атомов — у каждой переменной свой. Раньше бралось
            # объединение всех колец: первое кольцо поглощало и второе, второе
            # оставалось без атомов, проверка подписей не проходила, и рисунок
            # формулы (I) молча пропадал.
            members = sorted(
                core_index_map[ci] for ci in (rv.system_core_indices or variation_core_indices)
                if ci in core_index_map
            )
            if not members:
                continue
            member_set = set(members)
            attachments = sorted(
                {
                    nb.GetIdx()
                    for idx in member_set
                    for nb in mol.GetAtomWithIdx(idx).GetNeighbors()
                    if nb.GetIdx() not in member_set
                }
            )
            y_idx = mol.AddAtom(Chem.Atom(0))
            y_atom = mol.GetAtomWithIdx(y_idx)
            y_atom.SetNoImplicit(True)
            y_atom.SetProp("atomLabel", rv.label)
            for anchor in attachments:
                mol.AddBond(anchor, y_idx, Chem.BondType.SINGLE)
            # Позиции заместителей, чей опорный атом поглощён переменным
            # кольцом: их R-группа вешается на вершину Y_i. Без этого R4
            # (фтор на кольце Y1) в рисунок не попадал, проверка подписей
            # не проходила, и формула (I) оставалась вовсе без изображения.
            for ci, old in core_index_map.items():
                if old in member_set:
                    absorbed[ci] = rv.label
            for idx in sorted(member_set, reverse=True):
                mol.RemoveAtom(idx)
            # Индексы после удаления смещаются — пересчитываем отображение.
            shift = {}
            removed = sorted(member_set)
            for ci, old in list(core_index_map.items()):
                if old in member_set:
                    core_index_map.pop(ci)
                    continue
                shift[ci] = old - sum(1 for r in removed if r < old)
            core_index_map = shift
            for label, old in list(collapsed.items()):
                collapsed[label] = old - sum(1 for r in removed if r < old)
            collapsed[rv.label] = y_idx - sum(1 for r in removed if r < y_idx)
        for rp in ring_positions:
            idx = core_index_map.get(rp.core_index)
            if idx is None:
                continue
            atom = mol.GetAtomWithIdx(idx)
            atom.SetAtomicNum(0)
            atom.SetFormalCharge(0)
            atom.SetNumExplicitHs(0)
            atom.SetNoImplicit(True)
            atom.SetIsotope(0)
            atom.SetProp("atomLabel", rp.label)
        for sp in sub_positions:
            idx = core_index_map.get(sp.core_index)
            if idx is None:
                # Опорный атом поглощён переменным кольцом: вешаем R-группу
                # на вершину Y_i — именно так она и описана в пункте 1.
                label = absorbed.get(sp.core_index)
                idx = collapsed.get(label) if label else None
            if idx is None:
                continue
            r_idx = mol.AddAtom(Chem.Atom(0))
            r_atom = mol.GetAtomWithIdx(r_idx)
            r_atom.SetNoImplicit(True)
            r_atom.SetProp("atomLabel", sp.label)
            mol.AddBond(idx, r_idx, Chem.BondType.SINGLE)
            anchor = mol.GetAtomWithIdx(idx)
            if anchor.GetAtomicNum() != 0:
                anchor.SetNumExplicitHs(0)
                anchor.SetNoImplicit(False)
        out = mol.GetMol()
        for atom in out.GetAtoms():
            # Служебные свойства (дескрипторы CIP для названий) в машинную
            # запись формулы не попадают.
            for prop in ("pf_cip", "pf_ci", "_CIPCode"):
                if atom.HasProp(prop):
                    atom.ClearProp(prop)
        Chem.SanitizeMol(
            out,
            Chem.SanitizeFlags.SANITIZE_ALL
            ^ Chem.SanitizeFlags.SANITIZE_KEKULIZE
            ^ Chem.SanitizeFlags.SANITIZE_SETAROMATICITY,
        )
        smiles = Chem.MolToCXSmiles(out, kekuleSmiles=True)
        # Если ядро кекулизовать не удалось, кекулева запись не читается
        # обратно, и рисунок формулы (I) пропадал целиком. Тогда выводим
        # ароматическую запись: она разбирается и рисуется.
        if Chem.MolFromSmiles(smiles) is None:
            smiles = Chem.MolToCXSmiles(out)
    except Exception:
        return ""
    # Проверка: строка должна читаться обратно с теми же подписями.
    back = Chem.MolFromSmiles(smiles)
    if back is None:
        return ""
    labels = {a.GetProp("atomLabel") for a in back.GetAtoms() if a.HasProp("atomLabel")}
    expected = (
        {rp.label for rp in ring_positions}
        | {sp.label for sp in sub_positions}
        | {rv.label for rv in ring_variations}
    )
    return smiles if expected <= labels else ""


# --- сборка молекул для метрики валидности ---------------------------------


def _assemble(
    bare_core: Chem.Mol,
    core_index_map: Dict[int, int],
    ring_choice: Dict[str, str],
    sub_choice: Dict[str, "str | Tuple[str, ...]"],
    ring_positions: Sequence[RingPosition],
    sub_positions: Sequence[SubstituentPosition],
    var_choice: Optional[Dict[str, str]] = None,
    variations: Sequence["RingVariation"] = (),
) -> Optional[Chem.Mol]:
    """Собирает конкретную молекулу по выбранным значениям переменных.

    Переменные кольца Y подставляются целиком: атомы системы в ядре удаляются,
    на их место ставится выбранная альтернатива, и каждая её точка
    присоединения связывается именно с тем атомом ядра, номер которого она
    несёт. Раньше кольца Y при сборке не подставлялись вовсе, и метрика
    химической валидности их не проверяла.
    """
    em = Chem.RWMol(bare_core)
    for ci, idx in core_index_map.items():
        em.GetAtomWithIdx(idx).SetIntProp("pf_ci", ci)
    symbol_to_num = {"C": 6, "N": 7, "O": 8, "S": 16}

    for rp in ring_positions:
        target = ring_choice.get(rp.label)
        if target is None:
            continue
        idx = core_index_map.get(rp.core_index)
        if idx is None:
            continue
        atom = em.GetAtomWithIdx(idx)
        atom.SetAtomicNum(symbol_to_num.get(target, atom.GetAtomicNum()))
        atom.SetNumExplicitHs(0)
        atom.SetNoImplicit(False)
        atom.SetFormalCharge(0)

    attachments: List[Tuple[int, str]] = []
    for sp in sub_positions:
        chosen = sub_choice.get(sp.label)
        if not chosen:
            continue
        idx = core_index_map.get(sp.core_index)
        if idx is None:
            continue
        for frag_smiles in (chosen,) if isinstance(chosen, str) else chosen:
            if frag_smiles and frag_smiles != "[*][H]":
                attachments.append((idx, frag_smiles))

    for idx, frag_smiles in attachments:
        frag = Chem.MolFromSmiles(frag_smiles, sanitize=False)
        if frag is None:
            return None
        bond_type = Chem.BondType.SINGLE
        dummy_idx = None
        for atom in frag.GetAtoms():
            if atom.GetAtomicNum() == 0:
                dummy_idx = atom.GetIdx()
                break
        if dummy_idx is None:
            return None
        nbrs = frag.GetAtomWithIdx(dummy_idx).GetNeighbors()
        if not nbrs:
            return None
        attach_in_frag = nbrs[0].GetIdx()
        b = frag.GetBondBetweenAtoms(dummy_idx, attach_in_frag)
        if b is not None:
            bond_type = b.GetBondType()
        fe = Chem.RWMol(frag)
        fe.RemoveAtom(dummy_idx)
        frag_clean = fe.GetMol()
        offset = em.GetNumAtoms()
        combined = Chem.RWMol(Chem.CombineMols(em.GetMol(), frag_clean))
        new_attach = attach_in_frag - (1 if attach_in_frag > dummy_idx else 0)
        anchor = combined.GetAtomWithIdx(idx)
        anchor.SetNumExplicitHs(0)
        anchor.SetNoImplicit(False)
        combined.AddBond(idx, offset + new_attach, bond_type)
        em = combined

    chosen = [
        (rv, (var_choice or {}).get(rv.label)) for rv in variations
        if (var_choice or {}).get(rv.label)
    ]
    if chosen:
        # Сначала удаляются все заменяемые системы, затем добавляются все
        # альтернативы, и только потом расставляются связи. При поочерёдной
        # замене соседних колец (фенилен Y1 рядом с пиразолом Y3) второе
        # кольцо уже не находило атом, к которому должно присоединиться.
        replaced = {}
        for rv, _ in chosen:
            for ci in rv.system_core_indices:
                replaced[ci] = rv.label
        remove = [
            a.GetIdx() for a in em.GetAtoms()
            if a.HasProp("pf_ci") and a.GetIntProp("pf_ci") in replaced
        ]
        for i in sorted(remove, reverse=True):
            em.RemoveAtom(i)
        dummies: List[Tuple[str, int, int, int, int, "Chem.BondType"]] = []
        for rv, frag_smiles in chosen:
            frag = Chem.MolFromSmiles(frag_smiles)
            if frag is None:
                return None
            offset = em.GetNumAtoms()
            em = Chem.RWMol(Chem.CombineMols(em.GetMol(), frag))
            for atom in frag.GetAtoms():
                if atom.GetAtomicNum() != 0:
                    continue
                m = atom.GetAtomMapNum()
                nbrs = atom.GetNeighbors()
                if not m or len(nbrs) != 1:
                    return None
                bt = frag.GetBondBetweenAtoms(atom.GetIdx(), nbrs[0].GetIdx()).GetBondType()
                dummies.append(
                    (rv.label, offset + atom.GetIdx(), offset + nbrs[0].GetIdx(),
                     _attach_target(m), _attach_source(m), bt)
                )
        done = set()
        for k, (label, d_idx, nb_idx, q, p, bt) in enumerate(dummies):
            if k in done:
                continue
            other = replaced.get(q)
            if other is not None and other != label:
                partner = [
                    j for j, (l2, _, _, q2, p2, _) in enumerate(dummies)
                    if j not in done and j != k and l2 == other and q2 in {
                        ci for ci, lab in replaced.items() if lab == label
                    } and (p < 0 or p2 < 0 or (q2 == p and p2 == q))
                ]
                if len(partner) != 1:
                    return None
                j = partner[0]
                em.AddBond(nb_idx, dummies[j][2], bt)
                done |= {k, j}
                continue
            target = next(
                (a.GetIdx() for a in em.GetAtoms()
                 if a.HasProp("pf_ci") and a.GetIntProp("pf_ci") == q),
                None,
            )
            if target is None:
                return None
            em.AddBond(target, nb_idx, bt)
            t_atom = em.GetAtomWithIdx(target)
            if t_atom.GetNoImplicit() and t_atom.GetNumExplicitHs():
                t_atom.SetNumExplicitHs(max(0, t_atom.GetNumExplicitHs() - 1))
            done.add(k)
        for i in sorted((d[1] for d in dummies), reverse=True):
            em.RemoveAtom(i)

    mol = em.GetMol()
    for atom in mol.GetAtoms():
        atom.SetAtomMapNum(0)
    try:
        Chem.SanitizeMol(mol)
    except Exception:
        return None
    return mol


def _norm_choice(choice) -> Tuple[str, ...]:
    """Значение позиции заместителя в единой форме: кортеж групп без «H»."""
    if not choice:
        return ()
    items = (choice,) if isinstance(choice, str) else tuple(choice)
    return tuple(sorted(canonical_fragment(f) for f in items if f and f != "[*][H]"))


@dataclass
class Assignment:
    """Значения всех переменных формулы, реализованные в одном соединении."""

    number: int
    rings: Dict[str, str]
    subs: Dict[str, Tuple[str, ...]]
    variations: Dict[str, str]

    def key(self) -> Tuple:
        return (
            tuple(sorted(self.rings.items())),
            tuple(sorted(self.subs.items())),
            tuple(sorted(self.variations.items())),
        )


def _assignment_of(
    mol: Chem.Mol,
    number: int,
    core: Chem.Mol,
    ring_positions: Sequence[RingPosition],
    sub_positions: Sequence[SubstituentPosition],
    variations: Sequence["RingVariation"],
) -> Optional[Assignment]:
    match = mol.GetSubstructMatch(core)
    if not match:
        return None
    core_atoms = set(match)
    rings = {rp.label: mol.GetAtomWithIdx(match[rp.core_index]).GetSymbol() for rp in ring_positions}
    subs: Dict[str, Tuple[str, ...]] = {}
    for sp in sub_positions:
        frags, is_bridge = _exo_fragment(mol, match[sp.core_index], core_atoms)
        if is_bridge:
            return None
        subs[sp.label] = tuple(sorted(canonical_fragment(f) for f in frags))
    vars_: Dict[str, str] = {}
    for rv in variations:
        frag = _system_fragment(mol, match, rv.system_core_indices)
        if not frag:
            return None
        vars_[rv.label] = frag
    return Assignment(number, rings, subs, vars_)


def _rebuild(
    a: Assignment,
    bare: Chem.Mol,
    core_index_map: Dict[int, int],
    ring_positions: Sequence[RingPosition],
    sub_positions: Sequence[SubstituentPosition],
    variations: Sequence["RingVariation"],
) -> Optional[Chem.Mol]:
    return _assemble(
        bare, core_index_map, a.rings, {k: v for k, v in a.subs.items()},
        ring_positions, sub_positions, a.variations, variations,
    )


def _same_compound(rebuilt: Optional[Chem.Mol], original: Chem.Mol) -> bool:
    """Совпадает ли собранная по формуле молекула с исходным соединением.

    Сравнение по InChIKey со стереохимией. Стереоцентр, который формула
    оставляет открытым (в собранной молекуле конфигурация не задана), охватывает
    обе конфигурации, поэтому у исходного соединения он в сравнении не
    участвует: формула с незаданной конфигурацией серы сульфоксимина покрывает
    и [S@], и [S@@] (WO 2023/085367, соединения 14–18). Конфигурация, которую
    формула задаёт, сравнивается строго.
    """
    if rebuilt is None:
        return False
    try:
        k_rebuilt = Chem.MolToInchiKey(rebuilt)
        k_orig = Chem.MolToInchiKey(original)
    except Exception:  # noqa: BLE001
        return False
    if k_rebuilt == k_orig:
        return True
    if k_rebuilt[:14] != k_orig[:14]:
        return False
    match = original.GetSubstructMatch(rebuilt)
    if not match:
        return False
    relaxed = Chem.RWMol(original)
    for i, atom in enumerate(rebuilt.GetAtoms()):
        if atom.GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED:
            relaxed.GetAtomWithIdx(match[i]).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    for bond in rebuilt.GetBonds():
        if bond.GetStereo() == Chem.BondStereo.STEREONONE:
            ob = relaxed.GetBondBetweenAtoms(match[bond.GetBeginAtomIdx()], match[bond.GetEndAtomIdx()])
            if ob is not None:
                ob.SetStereo(Chem.BondStereo.STEREONONE)
    out = relaxed.GetMol()
    try:
        Chem.AssignStereochemistry(out, cleanIt=True, force=True)
        return Chem.MolToInchiKey(out) == k_rebuilt
    except Exception:  # noqa: BLE001
        return False


@dataclass
class Proviso:
    """Явное правило совместимости переменных формулы.

    Выводится не из предположений, а сборкой молекул: если позиция кольца с
    данным значением ни при одной реально наблюдавшейся комбинации остальных
    переменных не даёт химически корректной структуры с данным заместителем,
    такое сочетание из формулы исключается (Prompt.pdf §0.5).
    """

    ring_label: str
    ring_value: str
    sub_label: str
    sub_option: str

    def text_en(self) -> str:
        return f"when {self.ring_label} is {self.ring_value}, {self.sub_label} is not {self.sub_option}"

    def text_ru(self) -> str:
        return (
            f"если {self.ring_label} представляет собой {self.ring_value}, "
            f"то {self.sub_label} не является {self.sub_option}"
        )


def _incompatible_pairs(
    bare_core: Chem.Mol,
    core_index_map: Dict[int, int],
    ring_positions: Sequence[RingPosition],
    sub_positions: Sequence[SubstituentPosition],
    samples: int = 400,
    seed: int = 20260102,
    variations: Sequence["RingVariation"] = (),
) -> List[Proviso]:
    """Сочетания «значение атома кольца + заместитель», не дающие валидной структуры.

    Сначала подбираются заведомо валидные базовые комбинации остальных
    переменных, затем в каждой из них проверяется испытуемая пара. Пара
    объявляется несовместимой, только если не прошла ни с одной базой.
    """
    rnd = random.Random(seed)
    ring_opts = [(rp.label, rp.options) for rp in ring_positions]
    sub_opts = [(sp.label, sp.choices or [("[*][H]",)]) for sp in sub_positions]
    var_opts = [(rv.label, rv.ordered()) for rv in variations]
    baselines: List[Tuple[Dict[str, str], Dict[str, object], Dict[str, str]]] = []
    for _ in range(samples):
        ring_choice = {label: rnd.choice(opts) for label, opts in ring_opts if opts}
        sub_choice = {label: rnd.choice(opts) for label, opts in sub_opts if opts}
        var_choice = {label: rnd.choice(opts) for label, opts in var_opts if opts}
        if _assemble(
            bare_core, core_index_map, ring_choice, sub_choice, ring_positions, sub_positions,
            var_choice, variations,
        ) is not None:
            baselines.append((ring_choice, sub_choice, var_choice))
            if len(baselines) >= 12:
                break
    if not baselines:
        return []

    provisos: List[Proviso] = []
    for rp in ring_positions:
        sp = next((x for x in sub_positions if x.core_index == rp.core_index), None)
        if sp is None:
            continue
        for value in rp.options:
            for choice in sp.choices or []:
                ok = False
                for ring_base, sub_base, var_base in baselines:
                    ring_choice = dict(ring_base)
                    ring_choice[rp.label] = value
                    sub_choice = dict(sub_base)
                    sub_choice[sp.label] = choice
                    if _assemble(
                        bare_core, core_index_map, ring_choice, sub_choice,
                        ring_positions, sub_positions, var_base, variations,
                    ) is not None:
                        ok = True
                        break
                if not ok:
                    provisos.append(
                        Proviso(rp.label, value, sp.label, describe_fragment_choice(choice))
                    )
    return provisos


def describe_fragment_choice(choice) -> str:
    """Читаемое имя выбранного заместителя для текста оговорки."""
    if not choice:
        return "absent"
    parts = [describe_fragment(canonical_fragment(f), register=False) for f in choice]
    return " and ".join(parts)


def _estimate_validity(
    bare_core: Chem.Mol,
    core_index_map: Dict[int, int],
    ring_positions: Sequence[RingPosition],
    sub_positions: Sequence[SubstituentPosition],
    max_samples: int,
    seed: int = 20260101,
    provisos: Sequence["Proviso"] = (),
    variations: Sequence["RingVariation"] = (),
) -> Tuple[int, int, bool]:
    """Собирает молекулы по комбинациям переменных и считает долю валидных.

    Сочетания, запрещённые оговорками, в объём формулы не входят и в выборку
    не попадают: иначе метрика считалась бы по пространству, которое формула
    не заявляет.
    """
    banned = {
        (pr.ring_label, pr.ring_value, pr.sub_label, pr.sub_option) for pr in provisos
    }

    def _allowed(ring_choice: Dict[str, str], sub_choice: Dict[str, object]) -> bool:
        for rp in ring_positions:
            sp = next((x for x in sub_positions if x.core_index == rp.core_index), None)
            if sp is None:
                continue
            key = (
                rp.label,
                ring_choice.get(rp.label),
                sp.label,
                describe_fragment_choice(sub_choice.get(sp.label)),
            )
            if key in banned:
                return False
        return True

    ring_opts = [(rp.label, rp.options) for rp in ring_positions]
    sub_opts = [(sp.label, sp.choices or [("[*][H]",)]) for sp in sub_positions]
    var_opts = [(rv.label, rv.ordered()) for rv in variations]
    total = 1
    for _, opts in ring_opts + sub_opts + var_opts:
        total *= max(1, len(opts))

    exhaustive = total <= max_samples
    rnd = random.Random(seed)
    tried = 0
    valid = 0
    nr, ns = len(ring_opts), len(sub_opts)

    def _check(ring_choice, sub_choice, var_choice) -> None:
        nonlocal tried, valid
        if not _allowed(ring_choice, sub_choice):
            return
        mol = _assemble(
            bare_core, core_index_map, ring_choice, sub_choice, ring_positions, sub_positions,
            var_choice, variations,
        )
        tried += 1
        if mol is not None:
            valid += 1

    if exhaustive:
        pools = (
            [opts for _, opts in ring_opts]
            + [opts for _, opts in sub_opts]
            + [opts for _, opts in var_opts]
        )
        for combo in itertools.product(*pools) if pools else [()]:
            _check(
                {ring_opts[i][0]: combo[i] for i in range(nr)},
                {sub_opts[j][0]: combo[nr + j] for j in range(ns)},
                {var_opts[k][0]: combo[nr + ns + k] for k in range(len(var_opts))},
            )
        return tried, valid, True

    for _ in range(max_samples):
        _check(
            {label: rnd.choice(opts) for label, opts in ring_opts if opts},
            {label: rnd.choice(opts) for label, opts in sub_opts if opts},
            {label: rnd.choice(opts) for label, opts in var_opts if opts},
        )
    return tried, valid, False


# --- основной разбор -------------------------------------------------------


def build_markush(
    compounds: Sequence[Compound],
    primary_assay: Optional[str] = None,
    mcs_timeout: int = 120,
    min_examples_for_class: int = 2,
    validity_samples: int = 400,
) -> MarkushModel:
    """Строит ядро, позиции и три варианта формулы Маркуша."""
    reset_registries()
    mols: List[Chem.Mol] = []
    numbers: List[int] = []
    for c in compounds:
        m = Chem.MolFromSmiles(c.smiles)
        if m is None:
            continue
        mols.append(m)
        numbers.append(c.number)
    if len(mols) < 2:
        raise ValueError("Для построения формулы Маркуша нужно не менее двух корректных структур.")

    core, mode, n_atoms, smarts = _best_mcs(mols, mcs_timeout)
    matches = [mol.GetSubstructMatch(core) for mol in mols]

    ring_obs: Dict[int, Dict[str, List[int]]] = {}
    exo_obs: Dict[int, Dict[str, List[int]]] = {}
    exo_absent: Dict[int, List[int]] = {}
    exo_max: Dict[int, int] = {}
    bridge_compounds: Dict[int, List[int]] = {}
    carbon_hs: Dict[int, int] = {}

    for mol, number, match in zip(mols, numbers, matches):
        if not match:
            continue
        core_atoms = set(match)
        for ci, ai in enumerate(match):
            atom = mol.GetAtomWithIdx(ai)
            ring_obs.setdefault(ci, {}).setdefault(atom.GetSymbol(), []).append(number)
            if atom.GetSymbol() == "C":
                carbon_hs[ci] = min(carbon_hs.get(ci, 99), atom.GetTotalNumHs())
            frags, is_bridge = _exo_fragment(mol, ai, core_atoms)
            if is_bridge:
                bridge_compounds.setdefault(ci, []).append(number)
            elif not frags:
                exo_absent.setdefault(ci, []).append(number)
            else:
                exo_max[ci] = max(exo_max.get(ci, 0), len(frags))
                for frag in frags:
                    exo_obs.setdefault(ci, {}).setdefault(
                        canonical_fragment(frag), []
                    ).append(number)

    ring_positions: List[RingPosition] = [
        RingPosition(
            label="", core_index=ci, observed=dict(ring_obs[ci]), carbon_min_h=carbon_hs.get(ci)
        )
        for ci in sorted(ring_obs)
        if len(ring_obs[ci]) > 1
    ]
    sub_positions: List[SubstituentPosition] = [
        SubstituentPosition(
            label="",
            core_index=ci,
            observed=dict(exo_obs[ci]),
            optional=bool(exo_absent.get(ci)),
            max_count=exo_max.get(ci, 1),
        )
        for ci in sorted(exo_obs)
        if ci not in bridge_compounds
    ]
    _relabel(ring_positions, sub_positions)

    exemplar_idx = 0
    exemplar = mols[exemplar_idx]
    match = matches[exemplar_idx]
    bare = _bare_core(exemplar, match)
    # В _bare_core атомы ядра сохраняют относительный порядок исходной молекулы,
    # поэтому позиция ci соответствует порядковому номеру match[ci] среди отобранных.
    order = sorted(range(len(match)), key=lambda ci: match[ci])
    core_index_map = {ci: pos for pos, ci in enumerate(order)}

    # --- какие кольцевые системы становятся переменными Y ---------------------
    systems: List[Tuple[List[int], str]] = []

    def _claimed(cis: Sequence[int]) -> bool:
        return any(set(cis) & set(done) for done, _ in systems)

    for ci in sorted(bridge_compounds):
        cis = _system_core_indices(mols, matches, [ci])
        if not _claimed(cis):
            systems.append((cis, "bridge"))

    by_system: Dict[Tuple[int, ...], List[RingPosition]] = {}
    for rp in ring_positions:
        cis = tuple(_system_core_indices(mols, matches, [rp.core_index]))
        by_system.setdefault(cis, []).append(rp)
    exemplar_assign = (
        _assignment_of(exemplar, numbers[0], core, ring_positions, sub_positions, [])
        if bare is not None
        else None
    )
    for cis, rps in by_system.items():
        if _claimed(cis):
            continue
        if bare is None or exemplar_assign is None or not _atomwise_system_ok(
            bare, core_index_map, set(cis), rps, sub_positions, ring_positions, exemplar_assign,
        ):
            systems.append((list(cis), "ring_atoms"))

    ring_variations: List[RingVariation] = []
    absorbed: set = set()
    for cis, reason in systems:
        alternatives: Dict[str, List[int]] = {}
        for mol, number, m in zip(mols, numbers, matches):
            if not m:
                continue
            frag = _system_fragment(mol, m, cis)
            if frag:
                alternatives.setdefault(frag, []).append(number)
        label = f"Y{len(ring_variations) + 1}"
        ring_variations.append(
            RingVariation(label, cis[0], alternatives, {}, list(cis), {}, reason)
        )
        absorbed |= set(cis)

    if absorbed:
        # Атомы и заместители внутри переменного кольца отдельными переменными
        # быть не могут: они входят в саму альтернативу кольца.
        ring_positions = [rp for rp in ring_positions if rp.core_index not in absorbed]
        sub_positions = [sp for sp in sub_positions if sp.core_index not in absorbed]
        _relabel(ring_positions, sub_positions)

    for rv in ring_variations:
        others = [(o.label, o.system_core_indices) for o in ring_variations if o is not rv]
        for frag in rv.alternatives:
            fm = Chem.MolFromSmiles(frag)
            for atom in fm.GetAtoms() if fm is not None else []:
                m = atom.GetAtomMapNum()
                if atom.GetAtomicNum() == 0 and m and m not in rv.attachments:
                    rv.attachments[m] = _describe_core_atom(
                        exemplar, match, _attach_target(m), ring_positions, others,
                        sub_positions,
                    )
        _dedupe_attachments(rv)

    model = MarkushModel(
        core_smarts=smarts,
        core_smiles=Chem.MolToSmiles(bare) if bare is not None else "",
        mcs_mode=mode,
        mcs_atoms=n_atoms,
        exemplar_number=numbers[exemplar_idx],
        ring_positions=ring_positions,
        substituent_positions=sub_positions,
        ring_variations=ring_variations,
        formula_smiles=(
            formula_cxsmiles(
                bare, dict(core_index_map), ring_positions, sub_positions, ring_variations,
            )
            if bare is not None
            else ""
        ),
    )
    bridged = [rv for rv in ring_variations if rv.reason == "bridge"]
    if bridge_compounds and bridged:
        affected = sorted({n for ns in bridge_compounds.values() for n in ns})
        model.scaffold_compounds = affected
        labels = ", ".join(rv.label for rv in bridged)
        model.warnings.append(
            "Каркасная вариация: соединения "
            + ", ".join(str(n) for n in affected)
            + " несут в соответствующих позициях мостиковый фрагмент вместо простого "
            "заместителя (замена кольца на его биоизостер). Она описана переменным "
            f"кольцом {labels} формулы (I), поэтому эти соединения входят в "
            "независимый пункт наравне с остальными."
        )
    collapsed = [rv for rv in ring_variations if rv.reason == "ring_atoms"]
    if collapsed:
        model.warnings.append(
            "Кольца "
            + ", ".join(rv.label for rv in collapsed)
            + " описаны перечнем наблюдавшихся кольцевых систем, а не поатомными "
            "переменными X: независимый выбор атомов в них давал химически "
            "невозможные структуры."
        )

    if bare is None:
        model.warnings.append(
            "Не удалось вырезать корректное ядро из эталонной молекулы: "
            "метрика химической валидности не рассчитана."
        )

    category_by_compound: Dict[int, Optional[str]] = {}
    for c in compounds:
        res = c.result_for(primary_assay) if primary_assay else (c.results[0] if c.results else None)
        category_by_compound[c.number] = res.category if res else None

    assignments = [
        _assignment_of(mol, number, core, ring_positions, sub_positions, ring_variations)
        for mol, number in zip(mols, numbers)
    ]

    for level in VARIANT_LEVELS:
        model.variants[level] = _make_variant(
            assignments=assignments,
            level=level,
            model=model,
            mols=mols,
            numbers=numbers,
            core=core,
            bare=bare,
            core_index_map=core_index_map,
            category_by_compound=category_by_compound,
            min_examples_for_class=min_examples_for_class,
            validity_samples=validity_samples,
        )

    model.drawn_groups = dict(DRAWN_GROUPS)
    return model


def _relabel(ring_positions: Sequence[RingPosition], sub_positions: Sequence[SubstituentPosition]) -> None:
    for i, rp in enumerate(ring_positions, start=1):
        rp.label = f"X{i}"
    for i, sp in enumerate(sub_positions, start=1):
        sp.label = f"R{i}"
    sub_by_core = {sp.core_index: sp.label for sp in sub_positions}
    for rp in ring_positions:
        rp.bears = sub_by_core.get(rp.core_index, "")


_ATOMWISE_LIMIT = 4096


def _atomwise_system_ok(
    bare: Chem.Mol,
    core_index_map: Dict[int, int],
    system: set,
    rps: Sequence[RingPosition],
    sub_positions: Sequence[SubstituentPosition],
    all_rps: Sequence[RingPosition],
    exemplar: "Assignment",
    options: Optional[Dict[str, List[str]]] = None,
) -> bool:
    """Можно ли описать кольцевую систему независимыми переменными атомами X.

    Перебираются все сочетания значений X этой системы (вместе с заместителями
    на её атомах), остальные переменные — как в эталонном соединении. Пара
    «значение X + заместитель», не собирающаяся ни в одном сочетании,
    исключается оговоркой и браком не считается. Любое другое несобираемое
    сочетание означает, что поатомная запись описывает несуществующие кольца,
    и система должна стать переменным кольцом Y.
    """
    subs = [sp for sp in sub_positions if sp.core_index in system]
    x_pools = [(rp.label, (options or {}).get(rp.label, list(rp.observed.keys()))) for rp in rps]
    s_pools = []
    for sp in subs:
        obs = [canonical_fragment(f) for f in sp.observed]
        if sp.max_count <= 1:
            pool = [(f,) for f in obs] + ([()] if sp.optional else [])
        else:
            pool = [()] if sp.optional else []
            for k in range(1, sp.max_count + 1):
                pool.extend(itertools.combinations_with_replacement(obs, k))
        s_pools.append((sp.label, pool))
    total = 1
    for _, pool in x_pools + s_pools:
        total *= max(1, len(pool))
    if total > _ATOMWISE_LIMIT:
        return False
    results: List[Tuple[Dict[str, str], Dict[str, Tuple[str, ...]], bool]] = []
    for combo in itertools.product(*[p for _, p in x_pools + s_pools]):
        rings = dict(exemplar.rings)
        subs_choice = dict(exemplar.subs)
        for (label, _), v in zip(x_pools, combo[: len(x_pools)]):
            rings[label] = v
        for (label, _), v in zip(s_pools, combo[len(x_pools):]):
            subs_choice[label] = v
        ok = _assemble(bare, core_index_map, rings, subs_choice, all_rps, sub_positions) is not None
        results.append((rings, subs_choice, ok))
    bearer = {sp.core_index: sp.label for sp in subs}
    pairs = [(rp.label, bearer[rp.core_index]) for rp in rps if rp.core_index in bearer]
    bad_pairs = set()
    for xl, sl in pairs:
        seen: Dict[Tuple[str, Tuple[str, ...]], bool] = {}
        for rings, subs_choice, ok in results:
            k = (rings[xl], subs_choice[sl])
            seen[k] = seen.get(k, False) or ok
        bad_pairs |= {(xl, sl, k) for k, ok in seen.items() if not ok}
    for rings, subs_choice, ok in results:
        if ok:
            continue
        excused = any((xl, sl, (rings[xl], subs_choice[sl])) in bad_pairs for xl, sl in pairs)
        if not excused:
            return False
    return True


def covered_by(
    mol: Chem.Mol,
    assignment: Optional[Assignment],
    ring_positions: Sequence[RingPosition],
    sub_positions: Sequence[SubstituentPosition],
    ring_variations: Sequence["RingVariation"],
    bare: Optional[Chem.Mol],
    core_index_map: Dict[int, int],
) -> bool:
    """Описывает ли формула это соединение — проверка обратной сборкой.

    Раньше соединение считалось покрытым, если каждое его значение входило в
    перечень допустимых. Такая проверка не замечала, что из перечисленных
    значений нельзя собрать само соединение: например, когда в «X1 is CH or N»
    азот реально стоит в другом кольце. Теперь соединение собирается заново из
    своих же значений переменных, и результат сравнивается с оригиналом по
    InChIKey с учётом стереохимии. Покрыто — только если значения допустимы и
    собранная молекула совпала с исходной.
    """
    if assignment is None:
        return False
    for rp in ring_positions:
        if assignment.rings.get(rp.label) not in rp.options:
            return False
    for sp in sub_positions:
        value = assignment.subs.get(sp.label, ())
        if not value:
            if not sp.optional:
                return False
            continue
        allowed = {canonical_fragment(x) for x in sp.enumerated}
        if any(f not in allowed for f in value):
            return False
        if len(value) > max(1, sp.max_count):
            return False
    for rv in ring_variations:
        if assignment.variations.get(rv.label) not in rv.alternatives:
            return False
    if bare is None:
        return True
    rebuilt = _rebuild(assignment, bare, core_index_map, ring_positions, sub_positions, ring_variations)
    return _same_compound(rebuilt, mol)


def _make_variant(
    level: str,
    model: MarkushModel,
    mols: Sequence[Chem.Mol],
    numbers: Sequence[int],
    core: Chem.Mol,
    bare: Optional[Chem.Mol],
    core_index_map: Dict[int, int],
    category_by_compound: Dict[int, Optional[str]],
    min_examples_for_class: int,
    validity_samples: int,
    assignments: Sequence[Optional[Assignment]] = (),
) -> MarkushVariant:
    ring_positions = [
        RingPosition(
            label=rp.label,
            core_index=rp.core_index,
            observed=dict(rp.observed),
            carbon_min_h=rp.carbon_min_h,
            bears=rp.bears,
        )
        for rp in model.ring_positions
    ]
    sub_positions = [
        SubstituentPosition(
            label=sp.label,
            core_index=sp.core_index,
            observed=dict(sp.observed),
            optional=sp.optional,
            max_count=sp.max_count,
        )
        for sp in model.substituent_positions
    ]
    ring_variations = list(model.ring_variations)

    for sp in sub_positions:
        sp.allowed = generalize(
            list(sp.observed.keys()),
            level=level,
            min_examples_for_class=min_examples_for_class,
        )
    for rp in ring_positions:
        rp.allowed = list(rp.observed.keys())

    if level == "broad" and bare is not None and ring_positions:
        # Широкий вариант допускает азот (или углерод) там, где наблюдался
        # только один элемент, — но лишь если вся кольцевая система при этом
        # остаётся химически осмысленной. Без этой проверки широкий вариант
        # возвращал тот же дефект, что и поатомная запись колец.
        exemplar_assign = next((a for a in assignments if a is not None), None)
        wanted = {rp.label: list(dict.fromkeys(rp.allowed + ["N", "C"])) for rp in ring_positions}
        if exemplar_assign is not None:
            groups: Dict[Tuple[int, ...], List[RingPosition]] = {}
            for rp in ring_positions:
                key = tuple(sorted(_ring_system_atoms(mols[0], mols[0].GetSubstructMatch(core)[rp.core_index])))
                groups.setdefault(key, []).append(rp)
            match0 = mols[0].GetSubstructMatch(core)
            for atoms, rps in groups.items():
                system = {ci for ci, ai in enumerate(match0) if ai in set(atoms)}
                if _atomwise_system_ok(
                    bare, core_index_map, system, rps, sub_positions, ring_positions,
                    exemplar_assign, options={rp.label: wanted[rp.label] for rp in rps},
                ):
                    for rp in rps:
                        rp.allowed = wanted[rp.label]

    # Метрика 1: покрытие — значения допустимы и соединение собирается обратно.
    core_matched = sum(1 for mol in mols if mol.HasSubstructMatch(core))
    covered_flags = [
        covered_by(mol, a, ring_positions, sub_positions, ring_variations, bare, core_index_map)
        for mol, a in zip(mols, assignments)
    ]
    matched = sum(1 for ok in covered_flags if ok)
    uncovered = [n for n, ok in zip(numbers, covered_flags) if not ok]

    # Узкий вариант — перечень реально наблюдавшихся сочетаний (вырожденная
    # формула по образцу RU 2431633). Сочетание включает и кольцо Y: раньше
    # оно в ключ не входило, и соединения, различавшиеся только кольцом,
    # схлопывались в одно сочетание (14 «сочетаний» на 15 соединений USP1).
    distinct: Dict[Tuple, Assignment] = {}
    for a in assignments:
        if a is not None:
            distinct.setdefault(a.key(), a)
    enumerated_only = level == "narrow" and bool(distinct)

    provisos: List[Proviso] = []
    if bare is not None and not enumerated_only:
        provisos = _incompatible_pairs(
            bare, core_index_map, ring_positions, sub_positions, variations=ring_variations
        )

    # Метрика 2: комбинаторный размер пространства.
    if enumerated_only:
        space = len(distinct)
    else:
        space = 1
        for rv in ring_variations:
            space *= max(1, len(rv.alternatives))
        paired = {}
        for rp in ring_positions:
            sp = next((x for x in sub_positions if x.core_index == rp.core_index), None)
            if sp is None:
                space *= max(1, len(rp.options))
                continue
            banned = {
                (pr.ring_value, pr.sub_option)
                for pr in provisos
                if pr.ring_label == rp.label and pr.sub_label == sp.label
            }
            combos = sum(
                1
                for value in rp.options
                for choice in (sp.choices or [()])
                if (value, describe_fragment_choice(choice)) not in banned
            )
            space *= max(1, combos)
            paired[sp.label] = True
        for sp in sub_positions:
            if sp.label in paired:
                continue
            space *= max(1, len(sp.choices))

    # Метрики 3 и 4: поддержка примерами и «пустые» альтернативы.
    support: List[ValueSupport] = []
    empty: List[str] = []

    def _cats(comps: Sequence[int]) -> Dict[str, int]:
        out: Dict[str, int] = {}
        for n in comps:
            cat = category_by_compound.get(n)
            if cat:
                out[cat] = out.get(cat, 0) + 1
        return out

    for rv in ring_variations:
        for fragment in rv.ordered():
            comps = sorted(set(rv.alternatives[fragment]))
            name = rv.name(fragment)
            value = f"({rv.tag(fragment)})" + (f" {name}" if name else "")
            support.append(ValueSupport(rv.label, value, comps, _cats(comps)))
    for rp in ring_positions:
        for value in rp.options:
            comps = sorted(set(rp.observed.get(value, [])))
            support.append(ValueSupport(rp.label, value, comps, _cats(comps)))
            if not comps:
                empty.append(f"{rp.label} = {value}")
    for sp in sub_positions:
        for cls in sp.allowed:
            for member in cls.members:
                canon = canonical_fragment(member)
                comps = sorted(set(sp.observed.get(canon, [])))
                shown = describe_fragment(canon, register=False)
                support.append(ValueSupport(sp.label, shown, comps, _cats(comps)))
                if not comps:
                    empty.append(f"{sp.label} = {shown}")

    # Метрика 5: химическая валидность — всегда измеряется сборкой молекул.
    sampled = valid = 0
    exhaustive = False
    if enumerated_only and bare is not None:
        # Раньше узкий вариант объявлялся корректным «по построению», без
        # сборки. Теперь каждое сочетание собирается и проверяется RDKit.
        for a in distinct.values():
            sampled += 1
            if _rebuild(a, bare, core_index_map, ring_positions, sub_positions, ring_variations) is not None:
                valid += 1
        exhaustive = True
    elif bare is not None:
        sampled, valid, exhaustive = _estimate_validity(
            bare, core_index_map, ring_positions, sub_positions,
            max_samples=validity_samples, provisos=provisos, variations=ring_variations,
        )

    metrics = MarkushMetrics(
        coverage_matched=matched,
        coverage_total=len(mols),
        core_matched=core_matched,
        space_size=space,
        examples=len(mols),
        support=support,
        empty_alternatives=empty,
        validity_sampled=sampled,
        validity_valid=valid,
        validity_exhaustive=exhaustive,
        uncovered=uncovered,
    )

    return MarkushVariant(
        level=level,
        ring_positions=ring_positions,
        substituent_positions=sub_positions,
        metrics=metrics,
        core_smiles=model.core_smiles,
        core_smarts=model.core_smarts,
        enumerated_only=enumerated_only,
        ring_variations=ring_variations,
        provisos=provisos,
    )
