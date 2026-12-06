"""Отрисовка 2D-структур для вставки в документ.

Основной путь — MolDraw2DCairo: он даёт самое чистое изображение. В сборках
RDKit без поддержки Cairo (случается на macOS и Windows) используется запасной
путь через Pillow. Если недоступны оба, функция возвращает None, и документ
собирается без картинки, но с подписью и SMILES — то есть сборка не падает.
"""

from __future__ import annotations

import io
import re
from typing import Optional

from rdkit import Chem, RDLogger
from rdkit.Chem import Draw
from rdkit.Chem.Draw import rdMolDraw2D

RDLogger.DisableLog("rdApp.*")

_CAIRO_AVAILABLE: Optional[bool] = None


def cairo_available() -> bool:
    """Есть ли в этой сборке RDKit поддержка Cairo (проверяется один раз)."""
    global _CAIRO_AVAILABLE
    if _CAIRO_AVAILABLE is None:
        try:
            probe = Chem.MolFromSmiles("CC")
            drawer = rdMolDraw2D.MolDraw2DCairo(80, 60)
            rdMolDraw2D.PrepareAndDrawMolecule(drawer, probe)
            drawer.FinishDrawing()
            _CAIRO_AVAILABLE = bool(drawer.GetDrawingText())
        except Exception:
            _CAIRO_AVAILABLE = False
    return bool(_CAIRO_AVAILABLE)


_VARIABLE_LABEL = re.compile(r"([A-Z])(\d+)")


_NO_KEKULIZE = "_pf_variable_bonds"


def _is_generic(mol: Chem.Mol) -> bool:
    """Есть ли переменный атом X внутри кольца — тогда связи кольца пунктирные.

    Метки точек присоединения (*, **) и вершины Y/R вне колец к этому не
    относятся: рисунок альтернативы кольца — конкретная структура, и пунктир
    «одинарная или двойная» на ней был бы неверен.
    """
    return any(
        a.GetAtomicNum() == 0 and a.HasProp("atomLabel") and a.IsInRing()
        for a in mol.GetAtoms()
    )


def _generic_formula(smiles: str) -> Optional[Chem.Mol]:
    """Общая формула: связи колец с переменными атомами — «одинарная или двойная».

    Порядки связей в кекулевой записи взяты из одного конкретного соединения и
    в общей формуле буквально неверны (например, двойная связь к X5 при X5 = O).
    Поэтому в кольцах, содержащих X_i, связи помечаются как ароматические и
    рисуются сплошной линией с пунктиром — принятое в патентах обозначение
    переменного порядка связи. Остальные кольца остаются как есть: молекула
    читается без повторного определения ароматичности, иначе пунктиром
    покрылись бы и неизменные кольца.
    """
    params = Chem.SmilesParserParams()
    params.sanitize = False
    mol = Chem.MolFromSmiles(smiles, params)
    if mol is None:
        return None
    try:
        Chem.SanitizeMol(
            mol,
            Chem.SanitizeFlags.SANITIZE_ALL
            ^ Chem.SanitizeFlags.SANITIZE_KEKULIZE
            ^ Chem.SanitizeFlags.SANITIZE_SETAROMATICITY,
        )
    except Exception:
        return None
    ri = mol.GetRingInfo()
    for atom_ring, bond_ring in zip(ri.AtomRings(), ri.BondRings()):
        if not any(
            mol.GetAtomWithIdx(i).GetAtomicNum() == 0
            and mol.GetAtomWithIdx(i).HasProp("atomLabel")
            for i in atom_ring
        ):
            continue
        for b in bond_ring:
            bond = mol.GetBondWithIdx(b)
            bond.SetBondType(Chem.BondType.AROMATIC)
            bond.SetIsAromatic(True)
        for i in atom_ring:
            mol.GetAtomWithIdx(i).SetIsAromatic(True)
    mol.SetBoolProp(_NO_KEKULIZE, True)
    return mol


def _kekulize(mol: Chem.Mol) -> bool:
    return not (mol.HasProp(_NO_KEKULIZE) and mol.GetBoolProp(_NO_KEKULIZE))


def _prepare(smiles: str) -> Optional[Chem.Mol]:
    mol = Chem.MolFromSmiles((smiles or "").strip())
    if mol is None:
        return None
    if _is_generic(mol):
        mol = _generic_formula((smiles or "").strip()) or mol
    # Метки переменных общей формулы (X1, R2 из CXSMILES) рисуются с подстрочным
    # индексом, как принято в патентных чертежах: X₁, R₂.
    for atom in mol.GetAtoms():
        if atom.HasProp("atomLabel"):
            m = _VARIABLE_LABEL.fullmatch(atom.GetProp("atomLabel"))
            if m:
                atom.SetProp("atomLabel", f"{m.group(1)}<sub>{m.group(2)}</sub>")
    try:
        Draw.rdDepictor.Compute2DCoords(mol)
    except Exception:
        return None
    return mol


def _png_cairo(mol: Chem.Mol, width: int, height: int) -> Optional[bytes]:
    try:
        drawer = rdMolDraw2D.MolDraw2DCairo(width, height)
        opts = drawer.drawOptions()
        opts.addStereoAnnotation = True
        opts.bondLineWidth = 2
        rdMolDraw2D.PrepareAndDrawMolecule(drawer, mol, kekulize=_kekulize(mol))
        drawer.FinishDrawing()
        data = drawer.GetDrawingText()
        return data if data else None
    except Exception:
        return None


def _png_pillow(mol: Chem.Mol, width: int, height: int) -> Optional[bytes]:
    """Запасной путь: растр через Pillow, без Cairo."""
    try:
        image = Draw.MolToImage(mol, size=(width, height), kekulize=_kekulize(mol))
        buffer = io.BytesIO()
        image.save(buffer, format="PNG")
        return buffer.getvalue()
    except Exception:
        return None


def structure_png(smiles: str, width: int = 900, height: int = 520) -> Optional[bytes]:
    """PNG-изображение структуры по SMILES; None, если отрисовать не удалось."""
    mol = _prepare(smiles)
    if mol is None:
        return None
    if cairo_available():
        data = _png_cairo(mol, width, height)
        if data:
            return data
    return _png_pillow(mol, width, height)


def structure_svg(smiles: str, width: int = 900, height: int = 520) -> Optional[str]:
    """SVG-изображение структуры — для веб-предпросмотра, Cairo не требуется."""
    mol = _prepare(smiles)
    if mol is None:
        return None
    try:
        drawer = rdMolDraw2D.MolDraw2DSVG(width, height)
        drawer.drawOptions().addStereoAnnotation = True
        rdMolDraw2D.PrepareAndDrawMolecule(drawer, mol, kekulize=_kekulize(mol))
        drawer.FinishDrawing()
        return drawer.GetDrawingText()
    except Exception:
        return None
