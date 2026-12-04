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
ALKYL_C1_C6 = SubstituentClass(
    "C1-C6 alkyl",
    "C1-C6-алкил",
    ALKYL_C1_C4.members + ["[*]CCCCC", "[*]CCCCCC", "[*]CC(C)(C)C", "[*]CCC(C)C"],
)
CYCLOALKYL_C3_C6 = SubstituentClass(
    "C3-C6 cycloalkyl",
    "C3-C6-циклоалкил",
    ["[*]C1CC1", "[*]C1CCC1", "[*]C1CCCC1", "[*]C1CCCCC1"],
)
HALOALKYL_C1_C2 = SubstituentClass(
    "C1-C2 haloalkyl",
    "C1-C2-галогеналкил",
    ["[*]C(F)(F)F", "[*]C(F)F", "[*]CF", "[*]C(Cl)(Cl)Cl", "[*]CCl", "[*]C(F)(F)CF"],
)
ALKOXY_C1_C4 = SubstituentClass(
    "C1-C4 alkoxy",
    "C1-C4-алкокси",
    ["[*]OC", "[*]OCC", "[*]OCCC", "[*]OC(C)C", "[*]OCCCC", "[*]OC(C)(C)C"],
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


def describe_fragment(frag_smiles: str, lang: str = "en") -> str:
    """Короткое человекочитаемое имя заместителя (lang: "en" или "ru")."""
    name = _describe_en(frag_smiles)
    if lang != "ru":
        return name
    if name in _NAMES_RU:
        return _NAMES_RU[name]
    if name.startswith("ring substituent ("):
        return "циклический заместитель (" + name[len("ring substituent ("):].replace(
            "heavy atoms", "тяжёлых атомов"
        )
    if name.startswith("substituent ("):
        return "заместитель (" + name[len("substituent ("):].replace("heavy atoms", "тяжёлых атомов")
    return name


def _describe_en(frag_smiles: str) -> str:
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
        "[*]C#N": "cyano",
        "[*]=O": "oxo",
        "[*]=S": "thioxo",
    }
    canon = canonical_fragment(frag_smiles)
    canon_known = {canonical_fragment(k): v for k, v in known.items()}
    if canon in canon_known:
        return canon_known[canon]
    mol = _fragment_mol(canon)
    if mol is None:
        return canon
    heavy = sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() > 1 and a.GetAtomicNum() != 0)
    rings = mol.GetRingInfo().NumRings()
    if rings:
        return f"ring substituent ({heavy} heavy atoms)"
    return f"substituent ({heavy} heavy atoms)"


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
        if level == "broad":
            out.append(_with_observed(_WIDENING.get(name, cls), frags))
        elif len(frags) >= min_examples_for_class:
            out.append(_with_observed(cls, frags))
        else:
            out.extend(_single(f) for f in frags)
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
    return SubstituentClass(name_en=cls.name_en, name_ru=cls.name_ru, members=members)
