"""Классификация заместителей и их обобщение до родовых классов.

Нужна для построения вариантов формулы Маркуша: узкий вариант перечисляет
наблюдавшиеся заместители, средний и широкий обобщают их до родовых классов.
Каждый класс задан перечислимым списком членов, поэтому комбинаторный размер
химического пространства и химическая валидность считаются, а не оцениваются.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

ATTACH = "[*]"


@dataclass
class SubstituentClass:
    """Родовой класс заместителей с перечислимым составом."""

    name_en: str
    name_ru: str
    members: List[str] = field(default_factory=list)  # SMILES с точкой присоединения [*]

    @property
    def size(self) -> int:
        return len(self.members)


# Перечислимые родовые классы. SMILES членов записаны с точкой присоединения [*].
ALKYL_C1_C4 = SubstituentClass(
    "C1-C4 alkyl",
    "C1-C4-алкил",
    ["[*]C", "[*]CC", "[*]CCC", "[*]C(C)C", "[*]CCCC", "[*]CC(C)C", "[*]C(C)CC", "[*]C(C)(C)C"],
)
def _all_alkyls(max_carbons: int) -> List[str]:
    """Все ациклические насыщенные алкильные группы C1..Cn (с точкой присоединения).

    Раньше класс «C1-C6 alkyl» перечислял 12 групп, хотя под это название
    подпадают 33 (C1 — 1, C2 — 1, C3 — 2, C4 — 4, C5 — 8, C6 — 17). Размер
    химического пространства широкого варианта поэтому занижался, а текст
    пункта заявлял больше, чем считала программа. Теперь класс строится
    перебором всех деревьев, и название совпадает с составом.
    """
    found = {Chem.MolToSmiles(Chem.MolFromSmiles("[*]C"))}
    frontier = {"[*]C"}
    for _ in range(max_carbons - 1):
        nxt = set()
        for smi in frontier:
            mol = Chem.MolFromSmiles(smi)
            for atom in mol.GetAtoms():
                if atom.GetSymbol() != "C" or atom.GetTotalNumHs() == 0:
                    continue
                em = Chem.RWMol(mol)
                new = em.AddAtom(Chem.Atom(6))
                em.AddBond(atom.GetIdx(), new, Chem.BondType.SINGLE)
                out = em.GetMol()
                Chem.SanitizeMol(out)
                nxt.add(Chem.MolToSmiles(out))
        found |= nxt
        frontier = nxt
    return sorted(found, key=lambda s: (s.count("C"), s))


def _all_fluoroalkyls() -> List[str]:
    """Метил и этил, в которых хотя бы один атом водорода замещён фтором."""
    out = set()
    for n1 in range(0, 3):          # фторы на первом атоме этила (CH2 -> CF2)
        for n2 in range(0, 4):      # фторы на втором атоме (CH3 -> CF3)
            if n1 + n2 == 0:
                continue
            smi = "[*]C" + "(F)" * n1 + "C" + "(F)" * n2
            out.add(Chem.MolToSmiles(Chem.MolFromSmiles(smi)))
    for n in range(1, 4):
        out.add(Chem.MolToSmiles(Chem.MolFromSmiles("[*]C" + "(F)" * n)))
    return sorted(out)


ALKYL_C1_C6 = SubstituentClass("C1-C6 alkyl", "C1-C6-алкил", _all_alkyls(6))
CYCLOALKYL_C3_C6 = SubstituentClass(
    "C3-C6 cycloalkyl",
    "C3-C6-циклоалкил",
    ["[*]C1CC1", "[*]C1CCC1", "[*]C1CCCC1", "[*]C1CCCCC1"],
)
# Прежний класс «C1-C2 haloalkyl» содержал 6 групп, а под название подпадают
# сотни (любые сочетания F, Cl, Br, I на метиле и этиле). Класс сужен до того,
# что действительно перечисляется: фторалкилы C1-C2, 14 групп.
HALOALKYL_C1_C2 = SubstituentClass("C1-C2 fluoroalkyl", "C1-C2-фторалкил", _all_fluoroalkyls())
# Все 8 алкоксигрупп C1-C4: раньше не хватало изобутокси и втор-бутокси.
ALKOXY_C1_C4 = SubstituentClass(
    "C1-C4 alkoxy",
    "C1-C4-алкокси",
    ["[*]O" + s[3:] for s in ALKYL_C1_C4.members],
)
HALOGEN = SubstituentClass("halogen", "галоген", ["[*]F", "[*]Cl", "[*]Br", "[*]I"])
CYANO = SubstituentClass("cyano", "циано", ["[*]C#N"])
OXO = SubstituentClass("oxo", "оксо", ["[*]=O"])
THIOXO = SubstituentClass("thioxo", "тиоксо", ["[*]=S"])
HYDROGEN = SubstituentClass("hydrogen", "водород", ["[*][H]"])

_ALL_CLASSES = [
    HYDROGEN,
    HALOGEN,
    CYANO,
    OXO,
    THIOXO,
    ALKYL_C1_C4,
    ALKYL_C1_C6,
    CYCLOALKYL_C3_C6,
    HALOALKYL_C1_C2,
    ALKOXY_C1_C4,
]


def _fragment_mol(frag_smiles: str) -> Optional[Chem.Mol]:
    mol = Chem.MolFromSmiles(frag_smiles, sanitize=False)
    if mol is None:
        return None
    try:
        Chem.SanitizeMol(mol, catchErrors=True)
    except Exception:
        return None
    return mol


_NAMES_RU = {
    "H": "водород",
    "methyl": "метил",
    "ethyl": "этил",
    "n-propyl": "н-пропил",
    "isopropyl": "изопропил",
    "tert-butyl": "трет-бутил",
    "cyclopropyl": "циклопропил",
    "cyclobutyl": "циклобутил",
    "methoxy": "метокси",
    "ethoxy": "этокси",
    "trifluoromethyl": "трифторметил",
    "difluoromethyl": "дифторметил",
    "fluoro": "фтор",
    "chloro": "хлор",
    "bromo": "бром",
    "iodo": "йод",
    "cyano": "циано",
    "oxo": "оксо",
    "n-butyl": "н-бутил",
    "isobutyl": "изобутил",
    "sec-butyl": "втор-бутил",
    "hydroxy": "гидрокси",
    "amino": "амино",
    "sulfanyl": "сульфанил",
    "difluoromethoxy": "дифторметокси",
    "trifluoromethoxy": "трифторметокси",
    "carboxy": "карбокси",
    "carbamoyl": "карбамоил",
    "nitro": "нитро",
    "(2H3)methyl": "(2H3)метил",
    "thioxo": "тиоксо",
}


# Дескрипторы CIP для фрагментов, вычисленные в целой молекуле:
# канонический SMILES фрагмента -> {индекс атома в этом SMILES: "R"/"S"}.
# None — у разных соединений один и тот же фрагмент получил разные
# дескрипторы (зависят от окружения); тогда название не строится.
STEREO_LABELS: Dict[str, Optional[Dict[int, str]]] = {}

# Группы, которым нельзя дать систематическое название: они приводятся в
# формуле изобретения рисунком. Фрагмент -> метка рисунка «S1», «S2»...
DRAWN_GROUPS: Dict[str, str] = {}


def reset_registries() -> None:
    """Сбрасывает реестры перед разбором новой серии."""
    STEREO_LABELS.clear()
    DRAWN_GROUPS.clear()


def register_stereo(frag_smiles: str, labels: Dict[int, str]) -> None:
    key = canonical_fragment(frag_smiles)
    if key in STEREO_LABELS and STEREO_LABELS[key] != labels:
        STEREO_LABELS[key] = None
    else:
        STEREO_LABELS.setdefault(key, labels)


def drawn_label(frag_smiles: str) -> str:
    key = canonical_fragment(frag_smiles)
    if key not in DRAWN_GROUPS:
        DRAWN_GROUPS[key] = f"S{len(DRAWN_GROUPS) + 1}"
    return DRAWN_GROUPS[key]


def fragment_name(frag_smiles: str, lang: str = "en") -> Optional[str]:
    """Название заместителя или None, если его нельзя назвать без рисунка."""
    from patentforge.core.naming import substituent_name

    canon = canonical_fragment(frag_smiles)
    known = _known_name(canon)
    if known is not None:
        if lang == "ru":
            return _NAMES_RU.get(known, known)
        return known
    if canon in STEREO_LABELS and STEREO_LABELS[canon] is None:
        return None
    labels = STEREO_LABELS.get(canon)
    return substituent_name(canon, lang=lang, cip=labels)


def describe_fragment(frag_smiles: str, lang: str = "en", register: bool = True) -> str:
    """Имя заместителя для текста (lang: "en" или "ru").

    Раньше всё, чего не было в короткой таблице, называлось заглушкой
    «substituent (5 heavy atoms)», а разные группы получали одинаковое имя.
    Теперь имя систематическое (модуль naming), а если назвать группу нельзя —
    ссылка на её рисунок: «the group of formula (S1)». Рисунок вставляется в
    формулу изобретения вместе с пунктом 1.
    """
    name = fragment_name(frag_smiles, lang)
    if name is not None:
        return name
    if not register:
        # Для служебных списков (поддержка значений, «пустые» альтернативы)
        # метка рисунка не заводится: рисунок нужен только тому, что попадает
        # в текст пункта.
        key = canonical_fragment(frag_smiles)
        if key in DRAWN_GROUPS:
            label = DRAWN_GROUPS[key]
        else:
            return key
    else:
        label = drawn_label(frag_smiles)
    return f"группа формулы ({label})" if lang == "ru" else f"the group of formula ({label})"


def _describe_en(frag_smiles: str) -> str:
    return describe_fragment(frag_smiles, "en")


def _known_name(frag_smiles: str) -> Optional[str]:
    known = {
        "[*][H]": "H",
        "[*]C": "methyl",
        "[*]CC": "ethyl",
        "[*]CCC": "n-propyl",
        "[*]C(C)C": "isopropyl",
        "[*]C(C)(C)C": "tert-butyl",
        "[*]C1CC1": "cyclopropyl",
        "[*]C1CCC1": "cyclobutyl",
        "[*]CCCC": "n-butyl",
        "[*]CC(C)C": "isobutyl",
        "[*]C(C)CC": "sec-butyl",
        "[*]O": "hydroxy",
        "[*]N": "amino",
        "[*]S": "sulfanyl",
        "[*]OC(F)F": "difluoromethoxy",
        "[*]OC(F)(F)F": "trifluoromethoxy",
        "[*]C(=O)O": "carboxy",
        "[*]C(=O)N": "carbamoyl",
        "[*]C([2H])([2H])[2H]": "(2H3)methyl",
        "[*][N+](=O)[O-]": "nitro",
        "[*]OC": "methoxy",
        "[*]OCC": "ethoxy",
        "[*]C(F)(F)F": "trifluoromethyl",
        "[*]C(F)F": "difluoromethyl",
        "[*]F": "fluoro",
        "[*]Cl": "chloro",
        "[*]Br": "bromo",
        "[*]I": "iodo",
        "[*]C#N": "cyano",
        "[*]=O": "oxo",
        "[*]=S": "thioxo",
    }
    global _KNOWN_CANON
    if not _KNOWN_CANON:
        _KNOWN_CANON = {canonical_fragment(k): v for k, v in known.items()}
    return _KNOWN_CANON.get(canonical_fragment(frag_smiles))


_KNOWN_CANON: Dict[str, str] = {}


def canonical_fragment(frag_smiles: str) -> str:
    mol = _fragment_mol(frag_smiles)
    if mol is None:
        return frag_smiles
    try:
        return Chem.MolToSmiles(mol)
    except Exception:
        return frag_smiles


def classify(frag_smiles: str) -> SubstituentClass:
    """Подбирает минимальный родовой класс, которому принадлежит заместитель."""
    canon = canonical_fragment(frag_smiles)
    for cls in _ALL_CLASSES:
        if canon in {canonical_fragment(m) for m in cls.members}:
            return cls
    mol = _fragment_mol(canon)
    if mol is None:
        return SubstituentClass("as drawn", "как изображено", [canon])
    has_ring = mol.GetRingInfo().NumRings() > 0
    aromatic = any(a.GetIsAromatic() for a in mol.GetAtoms())
    if has_ring and aromatic:
        return SubstituentClass("optionally substituted heteroaryl/aryl", "необязательно замещённый (гетеро)арил", [canon])
    if has_ring:
        return SubstituentClass("optionally substituted cycloalkyl/heterocyclyl", "необязательно замещённый цикл", [canon])
    return SubstituentClass("as drawn", "как изображено", [canon])


_WIDENING: Dict[str, SubstituentClass] = {
    ALKYL_C1_C4.name_en: ALKYL_C1_C6,
    CYCLOALKYL_C3_C6.name_en: CYCLOALKYL_C3_C6,
    HALOALKYL_C1_C2.name_en: HALOALKYL_C1_C2,
    ALKOXY_C1_C4.name_en: ALKOXY_C1_C4,
    HALOGEN.name_en: HALOGEN,
}


def _single(frag: str) -> SubstituentClass:
    """Класс из одного конкретного заместителя с именами на обоих языках."""
    return SubstituentClass(describe_fragment(frag), describe_fragment(frag, "ru"), [frag])


# Доля членов родового класса, которая должна быть подтверждена примерами,
# чтобы средний вариант имел право назвать класс вместо перечня значений.
_CLASS_SUPPORT_MIN = 0.3


def generalize(
    observed: Sequence[str],
    level: str,
    min_examples_for_class: int = 2,
) -> List[SubstituentClass]:
    """Возвращает набор классов, покрывающих наблюдавшиеся заместители.

    level == "narrow"  — каждый заместитель как есть;
    level == "medium"  — обобщение до родового класса, если в классе
                         наблюдалось не менее min_examples_for_class членов;
    level == "broad"   — обобщение до расширенного класса всегда.
    """
    canon = [canonical_fragment(s) for s in observed]
    if level == "narrow":
        return [_single(c) for c in dict.fromkeys(canon)]

    groups: Dict[str, List[str]] = {}
    classes: Dict[str, SubstituentClass] = {}
    for frag in dict.fromkeys(canon):
        cls = classify(frag)
        groups.setdefault(cls.name_en, []).append(frag)
        classes[cls.name_en] = cls

    out: List[SubstituentClass] = []
    for name, frags in groups.items():
        cls = classes[name]
        if cls.size <= 1:
            # Раньше здесь оставался только первый заместитель группы, а
            # остальные молча пропадали из формулы. На наборе WO 2023/085367
            # так терялось 9 из 15 реально наблюдавшихся значений R1, и
            # средний вариант покрывал 9 соединений из 22 против 22 у узкого.
            out.extend(_single(f) for f in frags)
            continue
        target = _WIDENING.get(name, cls) if level == "broad" else cls
        if level != "broad" and len(frags) < min_examples_for_class:
            out.extend(_single(f) for f in frags)
            continue
        members = {canonical_fragment(m) for m in target.members}
        inside = [f for f in frags if canonical_fragment(f) in members]
        outside = [f for f in frags if canonical_fragment(f) not in members]
        # Обобщение до родового класса оправдано, только если примерами
        # подтверждена заметная часть его членов. «C1-C2 fluoroalkyl» — это
        # 14 групп; если в примерах встретились две, пункт притязает на 12
        # неподтверждённых альтернатив, и по п. 53 Правил это дефект
        # обоснованности. На наборе WO 2023/085367 так появлялись 19
        # неподтверждённых альтернатив из 36.
        supported = len(inside) / target.size if target.size else 0.0
        if level != "broad" and supported < _CLASS_SUPPORT_MIN:
            out.extend(_single(f) for f in frags)
            continue
        if inside:
            out.append(target)
        out.extend(_single(f) for f in outside)
    return out


def _with_observed(cls: SubstituentClass, frags: Sequence[str]) -> SubstituentClass:
    """Класс, в котором гарантированно есть все наблюдавшиеся заместители.

    Родовые классы заданы заранее фиксированным перечнем. Если реально
    встретившийся заместитель в этот перечень не входит, обобщение выбрасывает
    пример из охвата: на наборе WO 2023/085367 средний вариант покрывал 9 из 22
    соединений против 22 из 22 у узкого. Обобщение не должно сужать охват.
    """
    members = list(dict.fromkeys(list(cls.members) + list(frags)))
    if len(members) == len(cls.members):
        return cls
    # Раньше выпавший из перечня член молча добавлялся в класс, а название
    # класса оставалось прежним: «C1-C2 haloalkyl» включал группу C3. Текст
    # пункта и посчитанное пространство расходились. Сюда такое больше не
    # должно попадать: generalize() отдаёт выпавшие значения отдельными
    # пунктами перечня с собственными названиями.
    raise ValueError(f"Наблюдавшиеся заместители вне класса {cls.name_en}: {frags}")
