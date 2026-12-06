"""Систематические названия заместителей для текста формулы изобретения.

Зачем. Раньше всё, чего не было в короткой таблице, называлось заглушкой
«substituent (5 heavy atoms)». На наборе WO 2023/085367 так выглядели почти все
значения R1 в пункте 1, причём разные группы получали одинаковую заглушку и в
перечне стояли дубли. Пункт с такими значениями неопределёнен.

Что умеет. Название по правилам ИЮПАК (рекомендации 2013 г., P-29, P-31.1.4,
P-14.4) строится для четырёх типов групп, с заместителями-префиксами:

* ациклическая насыщенная углеродная цепь: «2,2,2-trifluoroethyl»,
  «1,1,1-trifluoropropan-2-yl», «2,2,2-trifluoro-1-hydroxyethyl»;
* насыщенный карбоцикл из 3–8 атомов: «3,3-difluorocyclobutyl»;
* фенил: «4-chloro-2-methylphenyl»;
* пиридинил: «6-methoxypyridin-3-yl».

Префиксы: галогены, гидрокси, алкокси, циано, амино, нитро, оксо и
углеродные ветви, которые называются тем же алгоритмом рекурсивно
(«4-(trifluoromethyl)phenyl»). Стереоцентры обозначаются дескриптором CIP,
вычисленным в контексте целой молекулы и переданным вызывающим кодом.

Чего не умеет — сознательно. Гетероциклы кроме пиридина, конденсированные
системы, стереоцентры вне главной цепи: для них возвращается None, и
вызывающий код приводит группу рисунком. Выдумывать название нельзя: каждое
название, которое здесь строится, проверено разбором обратно в структуру
(OPSIN) в tests/test_naming.py.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence, Tuple

from rdkit import Chem

# Простые префиксы: канонический SMILES ветви с точкой присоединения ->
# (англ., рус., сложный ли префикс — то есть нужны ли скобки).
_SIMPLE_PREFIXES: Dict[str, Tuple[str, str, bool]] = {
    "[*]F": ("fluoro", "фтор", False),
    "[*]Cl": ("chloro", "хлор", False),
    "[*]Br": ("bromo", "бром", False),
    "[*]I": ("iodo", "йод", False),
    "[*]O": ("hydroxy", "гидрокси", False),
    "[*]OC": ("methoxy", "метокси", False),
    "[*]OCC": ("ethoxy", "этокси", False),
    "[*]C#N": ("cyano", "циано", False),
    "[*]N": ("amino", "амино", False),
    "[*]=O": ("oxo", "оксо", False),
    "[*]N(C)C": ("dimethylamino", "диметиламино", True),
    "[*]OC(F)(F)F": ("trifluoromethoxy", "трифторметокси", True),
    "[*]OC(F)F": ("difluoromethoxy", "дифторметокси", True),
    "[*]OC(C)C": ("propan-2-yloxy", "пропан-2-илокси", True),
    "[*][N+](=O)[O-]": ("nitro", "нитро", False),
    "[*]C(=O)O": ("carboxy", "карбокси", False),
    "[*]C(=O)N": ("carbamoyl", "карбамоил", False),
    "[*]S(C)(=O)=O": ("methanesulfonyl", "метансульфонил", False),
}

_STEMS_EN = {1: "meth", 2: "eth", 3: "prop", 4: "but", 5: "pent", 6: "hex", 7: "hept", 8: "oct"}
_STEMS_RU = {1: "мет", 2: "эт", 3: "проп", 4: "бут", 5: "пент", 6: "гекс", 7: "гепт", 8: "окт"}
_MULT = {2: "di", 3: "tri", 4: "tetra", 5: "penta", 6: "hexa", 7: "hepta", 8: "octa", 9: "nona"}
_MULT_RU = {2: "ди", 3: "три", 4: "тетра", 5: "пента", 6: "гекса", 7: "гепта", 8: "окта", 9: "нона"}
_MULT_COMPLEX = {2: "bis", 3: "tris", 4: "tetrakis"}
_MULT_COMPLEX_RU = {2: "бис", 3: "трис", 4: "тетракис"}


@dataclass(frozen=True)
class _Prefix:
    en: str
    ru: str
    complex: bool


def _canon(mol: Chem.Mol) -> str:
    return Chem.MolToSmiles(mol)


def _branch_fragment(mol: Chem.Mol, start: int, parent: int) -> Optional[str]:
    """Ветвь от атома start (без parent) как фрагмент с точкой присоединения."""
    branch = set()
    stack = [start]
    while stack:
        idx = stack.pop()
        if idx in branch:
            continue
        branch.add(idx)
        for nb in mol.GetAtomWithIdx(idx).GetNeighbors():
            j = nb.GetIdx()
            if j == parent and idx == start:
                continue
            if j == parent:
                return None  # ветвь замыкается на родителя — это цикл, не ветвь
            if j not in branch:
                stack.append(j)
    bond = mol.GetBondBetweenAtoms(start, parent)
    em = Chem.RWMol(mol)
    dummy = em.AddAtom(Chem.Atom(0))
    em.AddBond(dummy, start, bond.GetBondType() if bond else Chem.BondType.SINGLE)
    keep = branch | {dummy}
    for ai in sorted((a.GetIdx() for a in mol.GetAtoms() if a.GetIdx() not in keep), reverse=True):
        em.RemoveAtom(ai)
    frag = em.GetMol()
    try:
        Chem.SanitizeMol(frag)
    except Exception:  # noqa: BLE001
        return None
    return _canon(frag)


def _canonical_key(smiles: str) -> str:
    mol = Chem.MolFromSmiles(smiles)
    return _canon(mol) if mol is not None else smiles


_SIMPLE_CANON: Dict[str, Tuple[str, str, bool]] = {}


def _simple_prefix(frag: str) -> Optional[_Prefix]:
    if not _SIMPLE_CANON:
        for k, v in _SIMPLE_PREFIXES.items():
            _SIMPLE_CANON[_canonical_key(k)] = v
    hit = _SIMPLE_CANON.get(_canonical_key(frag))
    return _Prefix(*hit) if hit else None


def _has_stereo(mol: Chem.Mol, atoms: Sequence[int]) -> bool:
    for i in atoms:
        if mol.GetAtomWithIdx(i).GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED:
            return True
    return False


def _prefix_for_branch(mol: Chem.Mol, start: int, parent: int, depth: int) -> Optional[_Prefix]:
    """Префикс для ветви, отходящей от скелета: простой или рекурсивно названный."""
    frag = _branch_fragment(mol, start, parent)
    if frag is None:
        return None
    simple = _simple_prefix(frag)
    if simple is not None:
        return simple
    if depth > 3:
        return None
    named = _name(frag, depth=depth + 1, cip=None)
    if named is None:
        return None
    en, ru, has_locants_or_subs = named
    # Замещённый или с локантами префикс берётся в скобки: «4-(trifluoromethyl)».
    return _Prefix(en, ru, has_locants_or_subs)


def _sort_key_en(p: _Prefix) -> str:
    return p.en.lstrip("(").lower()


_RU_ALPHABET = "абвгдеёжзийклмнопрстуфхцчшщъыьэюя"


def _sort_key_ru(p: _Prefix) -> Tuple:
    return tuple(_RU_ALPHABET.find(ch) if ch in _RU_ALPHABET else 100 + ord(ch) for ch in p.ru.lower())


def _assemble_prefixes(
    items: Sequence[Tuple[int, _Prefix]], lang: str, show_locants: bool
) -> str:
    """Собирает строку префиксов: «2,2,2-trifluoro-1-hydroxy»."""
    groups: Dict[Tuple[str, str, bool], List[int]] = {}
    for loc, p in items:
        groups.setdefault((p.en, p.ru, p.complex), []).append(loc)
    prefixes = [(_Prefix(*k), sorted(v)) for k, v in groups.items()]
    if lang == "ru":
        prefixes.sort(key=lambda pv: _sort_key_ru(pv[0]))
    else:
        prefixes.sort(key=lambda pv: _sort_key_en(pv[0]))
    parts: List[str] = []
    for p, locs in prefixes:
        base = p.ru if lang == "ru" else p.en
        n = len(locs)
        if p.complex:
            body = f"({base})"
            if n > 1:
                mult = (_MULT_COMPLEX_RU if lang == "ru" else _MULT_COMPLEX).get(n)
                if mult is None:
                    raise ValueError("слишком много одинаковых сложных префиксов")
                body = mult + body
        else:
            body = base if n == 1 else (_MULT_RU if lang == "ru" else _MULT)[n] + base
        if show_locants:
            parts.append(",".join(str(x) for x in locs) + "-" + body)
        else:
            parts.append(body)
    out = ""
    for i, part in enumerate(parts):
        if i and (part[0].isdigit()):
            out += "-"
        out += part
    return out


def _join_prefix_stem(prefix: str, stem: str) -> str:
    if not prefix:
        return stem
    # «-(trifluoromethyl)» перед буквой пишется слитно: «(трифторметил)фенил».
    return prefix + stem


# --- ациклическая цепь ------------------------------------------------------


def _acyclic_skeleton(mol: Chem.Mol, attach: int) -> Optional[set]:
    """Насыщенные ациклические атомы углерода, связанные с attach через C–C."""
    a0 = mol.GetAtomWithIdx(attach)
    if a0.GetSymbol() != "C" or a0.IsInRing():
        return None
    skel = set()
    stack = [attach]
    while stack:
        i = stack.pop()
        if i in skel:
            continue
        atom = mol.GetAtomWithIdx(i)
        if atom.GetSymbol() != "C" or atom.IsInRing() or atom.GetIsAromatic():
            continue
        if any(b.GetBondType() != Chem.BondType.SINGLE for b in atom.GetBonds()
               if b.GetOtherAtom(atom).GetAtomicNum() != 0):
            # кратная связь: C≡N (циано) — это префикс, а не часть цепи
            if i == attach:
                return None
            continue
        skel.add(i)
        for nb in atom.GetNeighbors():
            if nb.GetSymbol() == "C" and nb.GetIdx() not in skel:
                stack.append(nb.GetIdx())
    return skel


def _tree_path(mol: Chem.Mol, skel: set, u: int, v: int) -> List[int]:
    prev = {u: None}
    stack = [u]
    while stack:
        i = stack.pop()
        if i == v:
            break
        for nb in mol.GetAtomWithIdx(i).GetNeighbors():
            j = nb.GetIdx()
            if j in skel and j not in prev:
                prev[j] = i
                stack.append(j)
    path = [v]
    while prev[path[-1]] is not None:
        path.append(prev[path[-1]])
    return list(reversed(path))


def _name_acyclic(
    mol: Chem.Mol, attach: int, dummy: int, depth: int, cip: Optional[Dict[int, str]]
) -> Optional[Tuple[str, str, bool]]:
    skel = _acyclic_skeleton(mol, attach)
    if not skel:
        return None
    candidates: List[Tuple] = []
    nodes = sorted(skel)
    for u in nodes:
        for v in nodes:
            path = _tree_path(mol, skel, u, v)
            if attach not in path:
                continue
            if len(path) > 8:
                return None
            chain_set = set(path)
            prefixes: List[Tuple[int, _Prefix]] = []
            ok = True
            for pos, ai in enumerate(path, start=1):
                for nb in mol.GetAtomWithIdx(ai).GetNeighbors():
                    j = nb.GetIdx()
                    if j == dummy or j in chain_set:
                        continue
                    p = _prefix_for_branch(mol, j, ai, depth)
                    if p is None:
                        ok = False
                        break
                    prefixes.append((pos, p))
                if not ok:
                    break
            if not ok:
                continue
            # Стереоцентр вне главной цепи названием не передаём — рисунок.
            if cip:
                off = [i for i in cip if i not in chain_set and i != dummy]
                if off:
                    return None
            att_loc = path.index(attach) + 1
            locs = sorted(loc for loc, _ in prefixes)
            alpha = [loc for loc, _ in sorted(prefixes, key=lambda lp: _sort_key_en(lp[1]))]
            key = (-len(path), att_loc, -len(prefixes), locs, alpha)
            candidates.append((key, path, prefixes, att_loc))
    if not candidates:
        return None
    candidates.sort(key=lambda c: c[0])
    _, path, prefixes, att_loc = candidates[0]
    n = len(path)
    show = n > 1
    stereo = ""
    if cip:
        descs = sorted((path.index(i) + 1, lab) for i, lab in cip.items() if i in path)
        if descs:
            stereo = "(" + ",".join(f"{loc}{lab}" for loc, lab in descs) + ")-"

    def render(lang: str) -> str:
        stems = _STEMS_RU if lang == "ru" else _STEMS_EN
        if att_loc == 1:
            stem = stems[n] + ("ил" if lang == "ru" else "yl")
        else:
            stem = stems[n] + ("ан" if lang == "ru" else "an") + f"-{att_loc}-" + ("ил" if lang == "ru" else "yl")
        pre = _assemble_prefixes(prefixes, lang, show)
        return stereo + _join_prefix_stem(pre, stem)

    complex_ = bool(prefixes) or att_loc != 1 or bool(stereo)
    return render("en"), render("ru"), complex_


# --- циклы -------------------------------------------------------------------


def _ring_of(mol: Chem.Mol, attach: int) -> Optional[Tuple[int, ...]]:
    ri = mol.GetRingInfo()
    rings = [r for r in ri.AtomRings() if attach in r]
    if len(rings) != 1:
        return None
    ring = rings[0]
    # Кольцо должно быть изолированным (не конденсированным).
    for other in ri.AtomRings():
        if other is not ring and set(other) & set(ring):
            if set(other) != set(ring):
                return None
    return ring


def _ring_order(mol: Chem.Mol, ring: Tuple[int, ...], start: int) -> List[List[int]]:
    """Два обхода кольца от атома start (по часовой и против)."""
    n = len(ring)
    nbrs = {i: [nb.GetIdx() for nb in mol.GetAtomWithIdx(i).GetNeighbors() if nb.GetIdx() in ring] for i in ring}
    orders = []
    for first in nbrs[start]:
        order = [start, first]
        while len(order) < n:
            nxt = [j for j in nbrs[order[-1]] if j != order[-2]]
            if not nxt:
                break
            order.append(nxt[0])
        orders.append(order)
    return orders


def _name_ring(
    mol: Chem.Mol, attach: int, dummy: int, depth: int, cip: Optional[Dict[int, str]]
) -> Optional[Tuple[str, str, bool]]:
    ring = _ring_of(mol, attach)
    if ring is None:
        return None
    atoms = [mol.GetAtomWithIdx(i) for i in ring]
    n = len(ring)
    symbols = [a.GetSymbol() for a in atoms]
    aromatic = all(a.GetIsAromatic() for a in atoms)
    saturated = not aromatic and all(
        b.GetBondType() == Chem.BondType.SINGLE
        for b in mol.GetBonds()
        if b.GetBeginAtomIdx() in ring and b.GetEndAtomIdx() in ring
    )
    kind = None
    if saturated and all(s == "C" for s in symbols) and 3 <= n <= 8:
        kind = "cycloalkyl"
    elif aromatic and n == 6 and all(s == "C" for s in symbols):
        kind = "phenyl"
    elif aromatic and n == 6 and symbols.count("N") == 1 and symbols.count("C") == 5:
        kind = "pyridinyl"
    if kind is None:
        return None
    if cip and any(i in ring for i in cip):
        return None  # цис/транс-изомерия в кольце — рисунком
    if cip:
        return None

    ring_set = set(ring)
    best = None
    if kind == "pyridinyl":
        n_idx = next(i for i in ring if mol.GetAtomWithIdx(i).GetSymbol() == "N")
        orders = _ring_order(mol, ring, n_idx)
    else:
        orders = _ring_order(mol, ring, attach)
    for order in orders:
        prefixes: List[Tuple[int, _Prefix]] = []
        ok = True
        for pos, ai in enumerate(order, start=1):
            for nb in mol.GetAtomWithIdx(ai).GetNeighbors():
                j = nb.GetIdx()
                if j == dummy or j in ring_set:
                    continue
                p = _prefix_for_branch(mol, j, ai, depth)
                if p is None:
                    ok = False
                    break
                prefixes.append((pos, p))
            if not ok:
                break
        if not ok:
            return None
        att_loc = order.index(attach) + 1
        locs = sorted(loc for loc, _ in prefixes)
        alpha = [loc for loc, _ in sorted(prefixes, key=lambda lp: _sort_key_en(lp[1]))]
        key = (att_loc, locs, alpha)
        if best is None or key < best[0]:
            best = (key, prefixes, att_loc)
    if best is None:
        return None
    _, prefixes, att_loc = best

    def render(lang: str) -> str:
        if kind == "cycloalkyl":
            stem = ("цикло" + _STEMS_RU[n] + "ил") if lang == "ru" else ("cyclo" + _STEMS_EN[n] + "yl")
            show = bool(prefixes)
        elif kind == "phenyl":
            stem = "фенил" if lang == "ru" else "phenyl"
            show = True
        else:
            stem = (f"пиридин-{att_loc}-ил" if lang == "ru" else f"pyridin-{att_loc}-yl")
            show = True
        pre = _assemble_prefixes(prefixes, lang, show)
        return _join_prefix_stem(pre, stem)

    complex_ = bool(prefixes) or kind == "pyridinyl"
    return render("en"), render("ru"), complex_


def _name(frag: str, depth: int, cip: Optional[Dict[int, str]]) -> Optional[Tuple[str, str, bool]]:
    mol = Chem.MolFromSmiles(frag)
    if mol is None:
        return None
    dummies = [a for a in mol.GetAtoms() if a.GetAtomicNum() == 0]
    if len(dummies) != 1 or dummies[0].GetDegree() != 1:
        return None
    dummy = dummies[0]
    bond = dummy.GetBonds()[0]
    if bond.GetBondType() != Chem.BondType.SINGLE:
        return None
    attach = dummy.GetNeighbors()[0].GetIdx()
    if any(a.GetIsotope() for a in mol.GetAtoms() if a.GetAtomicNum() > 0):
        return None  # изотопная метка в название не переносится — рисунок
    if cip is None and _has_stereo(mol, [a.GetIdx() for a in mol.GetAtoms()]):
        return None
    atom = mol.GetAtomWithIdx(attach)
    if atom.GetSymbol() == "O" and atom.GetDegree() == 2 and not atom.IsInRing():
        return _name_oxy(mol, attach, dummy.GetIdx(), depth)
    if atom.IsInRing():
        return _name_ring(mol, attach, dummy.GetIdx(), depth, cip)
    return _name_acyclic(mol, attach, dummy.GetIdx(), depth, cip)


_OXY_CONTRACT = ("methyl", "ethyl", "propyl", "butyl")


def _name_oxy(mol: Chem.Mol, oxygen: int, dummy: int, depth: int) -> Optional[Tuple[str, str, bool]]:
    """Алкоксигруппа: «propoxy», «propan-2-yloxy», «2,2,2-trifluoroethoxy» (P-63.2.2)."""
    other = [nb.GetIdx() for nb in mol.GetAtomWithIdx(oxygen).GetNeighbors() if nb.GetIdx() != dummy]
    if len(other) != 1:
        return None
    frag = _branch_fragment(mol, other[0], oxygen)
    if frag is None:
        return None
    inner = _name(frag, depth=depth + 1, cip=None)
    if inner is None:
        return None
    en, ru, _ = inner
    # Сокращённая форма «-oxy» вместо «-yloxy» — для метила, этила, пропила
    # и бутила, в том числе замещённых: «2-methylpropoxy», «2,2,2-trifluoroethoxy».
    if any(en.endswith(stem) for stem in _OXY_CONTRACT) and not en.endswith("an-1-yl"):
        en_out = en[: -len("yl")] + "oxy"
        ru_out = ru[: -len("ил")] + "окси" if ru.endswith("ил") else ru + "окси"
    else:
        en_out = en + "oxy"
        ru_out = ru + "окси"
    return en_out, ru_out, True


def substituent_name(
    frag_smiles: str, lang: str = "en", cip: Optional[Dict[int, str]] = None
) -> Optional[str]:
    """Систематическое название заместителя или None, если назвать нельзя.

    frag_smiles — фрагмент с одной точкой присоединения [*]. cip — дескрипторы
    CIP по индексам атомов этого SMILES (вычисленные в целой молекуле): без них
    фрагмент со стереоцентром не называется, иначе два энантиомера получили бы
    одно и то же название.
    """
    try:
        named = _name(frag_smiles, depth=0, cip=cip)
    except Exception:  # noqa: BLE001
        return None
    if named is None:
        return None
    en, ru, _ = named
    return ru if lang == "ru" else en
