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
from rdkit.Chem import rdFMCS

from patentforge.core.substituents import (
    SubstituentClass,
    canonical_fragment,
    describe_fragment,
    generalize,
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
            lines.append(f"{rv.label} is {_join_or(rv.options())};")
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
        if self.provisos:
            lines.append(
                "provided that " + "; and ".join(p.text_en() for p in self.provisos) + ";"
            )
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
            lines.append(
                f"{rv.label} представляет собой {_join_or_ru(rv.options('ru'))};"
            )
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
        if self.provisos:
            lines.append(
                "при условии, что " + "; и ".join(p.text_ru() for p in self.provisos) + ";"
            )
        lines.append(
            "и при условии, что значения переменных в каждом случае выбираются так, чтобы "
            "структура была химически устойчивой и отвечала обычным правилам валентности"
        )
        return lines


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
    """Кольцо или линкер, заменяемый целиком (каркасная вариация, биоизостер).

    R-группами такая замена не описывается: меняется сам каркас. Поэтому она
    выносится в отдельную переменную формулы — «Y1 is 1,4-phenylene or
    cubane-1,4-diyl». Без неё соединения с мостиковым каркасом выпадают из
    независимого пункта (Prompt.pdf §2).
    """

    label: str
    seed_core_index: int
    alternatives: Dict[str, List[int]] = field(default_factory=dict)
    # Заместители, встреченные на самом переменном кольце, по альтернативам:
    # фрагмент кольца -> {заместитель -> номера соединений}. Фтор наблюдался
    # только на фенильном кольце, поэтому к кубану и пиразину он не относится.
    substituents: Dict[str, Dict[str, List[int]]] = field(default_factory=dict)

    def all_substituents(self) -> List[str]:
        out: List[str] = []
        for subs in self.substituents.values():
            for frag in subs:
                if frag not in out:
                    out.append(frag)
        return out

    def options(self, lang: str = "en") -> List[str]:
        """Названия альтернатив; у той, где наблюдался заместитель, с оговоркой."""
        out: List[str] = []
        for frag in self.alternatives:
            name = describe_ring(frag)
            subs = self.substituents.get(frag) or {}
            if subs:
                names = ", ".join(
                    describe_fragment(f, lang="ru" if lang == "ru" else "en")
                    for f in subs
                )
                name += (
                    f" optionally substituted with one {names}"
                    if lang != "ru"
                    else f", необязательно замещённый одной группой {names}"
                )
            out.append(name)
        return out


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
        fragments.append(smiles)

    return fragments, False


def _bare_core(exemplar: Chem.Mol, match: Sequence[int]) -> Optional[Chem.Mol]:
    """Ядро, вырезанное из эталонной молекулы (без внешних заместителей)."""
    em = Chem.RWMol(exemplar)
    keep = set(match)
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
            members = sorted(
                core_index_map[ci] for ci in variation_core_indices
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
) -> Optional[Chem.Mol]:
    """Собирает конкретную молекулу по выбранным значениям переменных."""
    em = Chem.RWMol(bare_core)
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
        anchor = em.GetAtomWithIdx(idx)
        anchor.SetNumExplicitHs(0)
        combined.AddBond(idx, offset + new_attach, bond_type)
        em = combined

    mol = em.GetMol()
    try:
        Chem.SanitizeMol(mol)
    except Exception:
        return None
    return mol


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
) -> List[Proviso]:
    """Сочетания «значение атома кольца + заместитель», не дающие валидной структуры.

    Сначала подбираются заведомо валидные базовые комбинации остальных
    переменных, затем в каждой из них проверяется испытуемая пара. Пара
    объявляется несовместимой, только если не прошла ни с одной базой.
    """
    rnd = random.Random(seed)
    ring_opts = [(rp.label, rp.options) for rp in ring_positions]
    sub_opts = [(sp.label, sp.choices or [("[*][H]",)]) for sp in sub_positions]
    baselines: List[Tuple[Dict[str, str], Dict[str, object]]] = []
    for _ in range(samples):
        ring_choice = {label: rnd.choice(opts) for label, opts in ring_opts if opts}
        sub_choice = {label: rnd.choice(opts) for label, opts in sub_opts if opts}
        if _assemble(
            bare_core, core_index_map, ring_choice, sub_choice, ring_positions, sub_positions
        ) is not None:
            baselines.append((ring_choice, sub_choice))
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
                for ring_base, sub_base in baselines:
                    ring_choice = dict(ring_base)
                    ring_choice[rp.label] = value
                    sub_choice = dict(sub_base)
                    sub_choice[sp.label] = choice
                    if _assemble(
                        bare_core, core_index_map, ring_choice, sub_choice,
                        ring_positions, sub_positions,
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
    parts = [describe_fragment(canonical_fragment(f)) for f in choice]
    return " and ".join(parts)


def _estimate_validity(
    bare_core: Chem.Mol,
    core_index_map: Dict[int, int],
    ring_positions: Sequence[RingPosition],
    sub_positions: Sequence[SubstituentPosition],
    max_samples: int,
    seed: int = 20260101,
    provisos: Sequence["Proviso"] = (),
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
    total = 1
    for _, opts in ring_opts + sub_opts:
        total *= max(1, len(opts))

    exhaustive = total <= max_samples
    rnd = random.Random(seed)
    tried = 0
    valid = 0

    if exhaustive:
        pools = [opts for _, opts in ring_opts] + [opts for _, opts in sub_opts]
        for combo in itertools.product(*pools) if pools else [()]:
            ring_choice = {ring_opts[i][0]: combo[i] for i in range(len(ring_opts))}
            sub_choice = {
                sub_opts[j][0]: combo[len(ring_opts) + j] for j in range(len(sub_opts))
            }
            if not _allowed(ring_choice, sub_choice):
                continue
            mol = _assemble(
                bare_core, core_index_map, ring_choice, sub_choice, ring_positions, sub_positions
            )
            tried += 1
            if mol is not None:
                valid += 1
        return tried, valid, True

    for _ in range(max_samples):
        ring_choice = {label: rnd.choice(opts) for label, opts in ring_opts if opts}
        sub_choice = {label: rnd.choice(opts) for label, opts in sub_opts if opts}
        if not _allowed(ring_choice, sub_choice):
            continue
        mol = _assemble(
            bare_core, core_index_map, ring_choice, sub_choice, ring_positions, sub_positions
        )
        tried += 1
        if mol is not None:
            valid += 1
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

    ring_obs: Dict[int, Dict[str, List[int]]] = {}
    exo_obs: Dict[int, Dict[str, List[int]]] = {}
    exo_absent: Dict[int, List[int]] = {}
    exo_max: Dict[int, int] = {}
    bridge_compounds: Dict[int, List[int]] = {}
    carbon_hs: Dict[int, int] = {}

    for mol, number in zip(mols, numbers):
        match = mol.GetSubstructMatch(core)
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

    ring_positions: List[RingPosition] = []
    counter = 0
    for ci in sorted(ring_obs):
        if len(ring_obs[ci]) > 1:
            counter += 1
            ring_positions.append(
                RingPosition(
                    label=f"X{counter}",
                    core_index=ci,
                    observed=dict(ring_obs[ci]),
                    carbon_min_h=carbon_hs.get(ci),
                )
            )

    sub_positions: List[SubstituentPosition] = []
    counter = 0
    for ci in sorted(exo_obs):
        if ci in bridge_compounds:
            continue
        counter += 1
        sub_positions.append(
            SubstituentPosition(
                label=f"R{counter}",
                core_index=ci,
                observed=dict(exo_obs[ci]),
                optional=bool(exo_absent.get(ci)),
                max_count=exo_max.get(ci, 1),
            )
        )

    sub_by_core = {sp.core_index: sp.label for sp in sub_positions}
    for rp in ring_positions:
        rp.bears = sub_by_core.get(rp.core_index, "")

    exemplar_idx = 0
    match = mols[exemplar_idx].GetSubstructMatch(core)
    bare = _bare_core(mols[exemplar_idx], match)
    core_index_map = {ci: i for i, ci in enumerate(sorted(range(len(match)), key=lambda x: x))}
    # В _bare_core атомы ядра сохраняют относительный порядок исходной молекулы,
    # поэтому позиция ci соответствует порядковому номеру match[ci] среди отобранных.
    order = sorted(range(len(match)), key=lambda ci: match[ci])
    core_index_map = {ci: pos for pos, ci in enumerate(order)}

    # Переменные кольца строятся до модели: они поглощают часть X-позиций и
    # влияют на рисунок формулы, поэтому порядок важен.
    ring_variations: List[RingVariation] = []
    variation_core_indices: set = set()
    if bridge_compounds:
        ring_variations = _build_ring_variations(
            mols, numbers, core, sorted(bridge_compounds), sub_positions
        )
        exemplar_mol = mols[exemplar_idx]
        for rv in ring_variations:
            system = _ring_system_atoms(exemplar_mol, match[rv.seed_core_index])
            variation_core_indices |= {ci for ci, ai in enumerate(match) if ai in system}

    if variation_core_indices:
        # Переменный атом внутри переменного кольца отдельной переменной быть не
        # может: иначе одна и та же вариабельность описана дважды и дважды
        # умножает размер пространства.
        ring_positions = [
            rp for rp in ring_positions if rp.core_index not in variation_core_indices
        ]
        for i, rp in enumerate(ring_positions, start=1):
            rp.label = f"X{i}"
        sub_by_core = {sp.core_index: sp.label for sp in sub_positions}
        for rp in ring_positions:
            rp.bears = sub_by_core.get(rp.core_index, "")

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
                bare, core_index_map, ring_positions, sub_positions,
                ring_variations, variation_core_indices,
            )
            if bare is not None
            else ""
        ),
    )
    if bridge_compounds:
        affected = sorted({n for ns in bridge_compounds.values() for n in ns})
        model.scaffold_compounds = affected
        labels = ", ".join(rv.label for rv in ring_variations) or "переменного кольца"
        model.warnings.append(
            "Каркасная вариация: соединения "
            + ", ".join(str(n) for n in affected)
            + " несут в соответствующих позициях мостиковый фрагмент вместо простого "
            "заместителя (замена кольца на его биоизостер). Она описана переменным "
            f"кольцом {labels} формулы (I), поэтому эти соединения входят в "
            "независимый пункт наравне с остальными."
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

    observed_combos = _observed_combinations(mols, numbers, core, ring_positions, sub_positions)

    for level in VARIANT_LEVELS:
        model.variants[level] = _make_variant(
            observed_combos=observed_combos,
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

    return model


def _build_ring_variations(
    mols: Sequence[Chem.Mol],
    numbers: Sequence[int],
    core: Chem.Mol,
    bridged_core_indices: Sequence[int],
    sub_positions: Sequence["SubstituentPosition"] = (),
) -> List[RingVariation]:
    """Группирует позиции с мостиком в переменные кольца формулы.

    Несколько мостиковых позиций обычно принадлежат одной кольцевой системе
    (у кубана их четыре), поэтому они схлопываются в одну переменную.
    """
    variations: List[RingVariation] = []
    seen_systems: List[set] = []
    exemplar = mols[0]
    exemplar_match = exemplar.GetSubstructMatch(core)
    if not exemplar_match:
        return variations

    for ci in bridged_core_indices:
        system = _ring_system_atoms(exemplar, exemplar_match[ci])
        if any(system & done for done in seen_systems):
            continue
        seen_systems.append(system)
        label = f"Y{len(variations) + 1}"
        alternatives: Dict[str, List[int]] = {}
        subs: Dict[str, List[int]] = {}
        for mol, number in zip(mols, numbers):
            match = mol.GetSubstructMatch(core)
            if not match:
                continue
            fragment = ring_system_fragment(mol, match[ci], match)
            if fragment:
                alternatives.setdefault(fragment, []).append(number)
            declared_atoms = [
                match[sp.core_index]
                for sp in sub_positions
                if sp.core_index < len(match)
            ]
            for sub in ring_substituents(mol, match[ci], match, declared_atoms):
                subs.setdefault(fragment, {}).setdefault(
                    canonical_fragment(sub), []
                ).append(number)
        if len(alternatives) > 1:
            variations.append(RingVariation(label, ci, alternatives, subs))
    return variations


def covered_by(
    mol: Chem.Mol,
    core: Chem.Mol,
    ring_positions: Sequence[RingPosition],
    sub_positions: Sequence[SubstituentPosition],
    ring_variations: Sequence["RingVariation"] = (),
) -> bool:
    """Описывают ли текстовые определения переменных эту молекулу целиком.

    Совпадения со скелетом недостаточно. Запрос MCS содержит джокеры вида
    [#6,#7] и нестрогие кольцевые связи, поэтому ему удовлетворяют и молекулы,
    которых определения переменных не описывают: например, соединения с
    мостиковым каркасом вместо ароматического кольца совпадают со скелетом,
    хотя ни один X не допускает такой замены. Раньше покрытие считалось по
    скелету и поэтому завышалось — в документе стояло «15 из 15» там, где
    формула реально описывала 12.

    Молекула считается покрытой, если: значение каждого переменного атома
    кольца входит в число допустимых; каждый заместитель входит в перечень
    допустимых для своей позиции; и ни в одной не объявленной позиции ядра нет
    ни заместителя, ни мостика.
    """
    match = mol.GetSubstructMatch(core)
    if not match:
        return False
    core_atoms = set(match)

    # Позиции, входящие в объявленное переменное кольцо: мостик там разрешён,
    # если сама кольцевая система — одна из перечисленных альтернатив.
    variation_atoms: set = set()
    declared_atoms = [
        match[sp.core_index] for sp in sub_positions if sp.core_index < len(match)
    ]
    for rv in ring_variations:
        system = _ring_system_atoms(mol, match[rv.seed_core_index])
        fragment = ring_system_fragment(mol, match[rv.seed_core_index], match)
        if fragment not in rv.alternatives:
            return False
        # Заместитель на самом переменном кольце покрыт, если он перечислен в
        # определении Y_i именно для этой альтернативы: фтор наблюдался только
        # на фенильном кольце, и распространять его на кубан нельзя.
        allowed = set(rv.substituents.get(fragment, {}))
        for sub in ring_substituents(
            mol, match[rv.seed_core_index], match, declared_atoms
        ):
            if canonical_fragment(sub) not in allowed:
                return False
        variation_atoms |= system

    for rp in ring_positions:
        symbol = mol.GetAtomWithIdx(match[rp.core_index]).GetSymbol()
        if symbol not in rp.options:
            return False

    declared = {sp.core_index for sp in sub_positions}
    for sp in sub_positions:
        frags, is_bridge = _exo_fragment(mol, match[sp.core_index], core_atoms)
        if is_bridge and match[sp.core_index] not in variation_atoms:
            return False
        if not frags:
            if not sp.optional:
                return False
            continue
        allowed = {canonical_fragment(x) for x in sp.enumerated}
        if any(canonical_fragment(f) not in allowed for f in frags):
            return False
        if len(frags) > max(1, sp.max_count):
            return False

    # Позиции ядра, для которых переменная не объявлена, должны быть «как нарисовано»:
    # любой заместитель или мостик там формулой не описан.
    for ci, ai in enumerate(match):
        if ci in declared:
            continue
        frags, is_bridge = _exo_fragment(mol, ai, core_atoms)
        if ai in variation_atoms:
            # Мостик внутри объявленного переменного кольца и заместители на
            # нём проверены выше, при разборе самой кольцевой вариации.
            continue
        if is_bridge or frags:
            return False
    return True


def _observed_combinations(
    mols: Sequence[Chem.Mol],
    numbers: Sequence[int],
    core: Chem.Mol,
    ring_positions: Sequence[RingPosition],
    sub_positions: Sequence[SubstituentPosition],
) -> List[Tuple[str, ...]]:
    """Комбинации значений переменных, реально встретившиеся в примерах.

    Узкий вариант формулы опирается на этот перечень: он задаёт не произведение
    позиций, а конкретные сочетания, каждое из которых подтверждено примером
    (приём «вырожденной» формулы Маркуша, как в RU 2431633).
    """
    combos: List[Tuple[str, ...]] = []
    for mol in mols:
        match = mol.GetSubstructMatch(core)
        if not match:
            continue
        core_atoms = set(match)
        row: List[str] = []
        for rp in ring_positions:
            row.append(mol.GetAtomWithIdx(match[rp.core_index]).GetSymbol())
        for sp in sub_positions:
            frags, is_bridge = _exo_fragment(mol, match[sp.core_index], core_atoms)
            if is_bridge:
                row.append("bridge")
            elif not frags:
                row.append("H")
            else:
                row.append("+".join(sorted(canonical_fragment(x) for x in frags)))
        combos.append(tuple(row))
    return list(dict.fromkeys(combos))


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
    observed_combos: Optional[List[Tuple[str, ...]]] = None,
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

    for rp in ring_positions:
        observed = list(rp.observed.keys())
        if level == "broad":
            # Широкий вариант допускает азот в позициях, где наблюдался только углерод.
            allowed = list(dict.fromkeys(observed + ["N", "C"]))
        else:
            allowed = observed
        rp.allowed = allowed

    for sp in sub_positions:
        sp.allowed = generalize(
            list(sp.observed.keys()),
            level=level,
            min_examples_for_class=min_examples_for_class,
        )

    # Метрика 1: покрытие. Строго по определениям переменных, а не по скелету.
    core_matched = sum(1 for mol in mols if mol.HasSubstructMatch(core))
    ring_variations = list(getattr(model, "ring_variations", []))
    covered_flags = [
        covered_by(mol, core, ring_positions, sub_positions, ring_variations)
        for mol in mols
    ]
    matched = sum(1 for ok in covered_flags if ok)
    uncovered = [n for n, ok in zip(numbers, covered_flags) if not ok]

    enumerated_only_hint = level == "narrow" and bool(observed_combos)

    # Явные правила совместимости переменных: сочетания, не дающие валидной
    # структуры, из формулы исключаются, а не остаются «мёртвым» объёмом.
    provisos: List[Proviso] = []
    if bare is not None and not enumerated_only_hint:
        provisos = _incompatible_pairs(
            bare, core_index_map, ring_positions, sub_positions
        )

    # Метрика 2: комбинаторный размер пространства.
    enumerated_only = level == "narrow" and bool(observed_combos)
    if enumerated_only:
        space = len(observed_combos or [])
    else:
        space = 1
        for rv in ring_variations:
            # Альтернатива с необязательным заместителем на кольце даёт два
            # варианта: с заместителем и без. Без этого размер пространства
            # занижался, хотя пункт 1 охватывает оба.
            space *= max(
                1,
                sum(
                    1 + len(rv.substituents.get(frag) or {})
                    for frag in rv.alternatives
                ),
            )
        paired = {}
        for rp in ring_positions:
            sp = next((x for x in sub_positions if x.core_index == rp.core_index), None)
            if sp is None:
                space *= max(1, len(rp.options))
                continue
            # Позиция с заместителем считается парой: запрещённые оговоркой
            # сочетания в объём притязаний не входят.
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
    for rv in ring_variations:
        for fragment, comps in rv.alternatives.items():
            cats_rv: Dict[str, int] = {}
            for n in sorted(set(comps)):
                cat = category_by_compound.get(n)
                if cat:
                    cats_rv[cat] = cats_rv.get(cat, 0) + 1
            support.append(
                ValueSupport(rv.label, describe_ring(fragment), sorted(set(comps)), cats_rv)
            )
    for rp in ring_positions:
        for value in rp.options:
            comps = sorted(set(rp.observed.get(value, [])))
            cats: Dict[str, int] = {}
            for n in comps:
                cat = category_by_compound.get(n)
                if cat:
                    cats[cat] = cats.get(cat, 0) + 1
            support.append(ValueSupport(rp.label, value, comps, cats))
            if not comps:
                empty.append(f"{rp.label} = {value}")
    for sp in sub_positions:
        for cls in sp.allowed:
            for member in cls.members:
                canon = canonical_fragment(member)
                comps = sorted(set(sp.observed.get(canon, [])))
                cats = {}
                for n in comps:
                    cat = category_by_compound.get(n)
                    if cat:
                        cats[cat] = cats.get(cat, 0) + 1
                support.append(ValueSupport(sp.label, describe_fragment(canon), comps, cats))
                if not comps:
                    empty.append(f"{sp.label} = {describe_fragment(canon)}")

    # Метрика 5: химическая валидность собранных молекул.
    sampled = valid = 0
    exhaustive = False
    if enumerated_only:
        # Узкий вариант перечисляет только реально полученные молекулы,
        # поэтому все его структуры химически корректны по построению.
        sampled = valid = len(observed_combos or [])
        exhaustive = True
    elif bare is not None:
        sampled, valid, exhaustive = _estimate_validity(
            bare, core_index_map, ring_positions, sub_positions,
            max_samples=validity_samples, provisos=provisos,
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
