"""Чтение SDF: структуры плюс произвольные SD-теги."""

from __future__ import annotations

import re
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from patentforge.core.labels import label_as_int, normalize_label
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdMolDescriptors

from patentforge.models import SourceRef
from patentforge.paths import resolve

RDLogger.DisableLog("rdApp.*")

# Какие SD-теги считаем номером соединения, а какие — активностью.
_NUMBER_TAGS = ("compound_no", "compound", "cpd", "cpd_no", "no", "number", "id", "name",
                "номер", "обозначение", "метка", "label")
_VALUE_RE = re.compile(r"^\s*([<>]?=?)\s*([0-9]+(?:[.,][0-9]+)?)\s*$")
_UNIT_SUFFIX = re.compile(r"_(nm|um|µm|mkm|нм|мкм|nmol|molar|m)$", re.I)
_CAT_SUFFIX = re.compile(r"_(category|cat|категория)$", re.I)


def _assay_key(tag: str) -> str:
    """Имя теста без суффиксов единиц и категории: USP1_IC50_nM и USP1_IC50_Category -> USP1_IC50."""
    key = _CAT_SUFFIX.sub("", tag)
    key = _UNIT_SUFFIX.sub("", key)
    return key.strip("_ ") or tag


class SdfRecord:
    """Одна запись SDF с нормализованными полями."""

    __slots__ = ("mol", "props", "source_label", "index")

    def __init__(self, mol: Chem.Mol, props: Dict[str, str], source_label: str, index: int) -> None:
        self.mol = mol
        self.props = props
        self.source_label = source_label
        self.index = index

    @property
    def smiles(self) -> str:
        return Chem.MolToSmiles(self.mol)

    @property
    def inchikey(self) -> str:
        try:
            return Chem.MolToInchiKey(self.mol)
        except Exception:
            return ""

    @property
    def formula(self) -> str:
        return rdMolDescriptors.CalcMolFormula(self.mol)

    @property
    def mol_weight(self) -> float:
        return round(Descriptors.MolWt(self.mol), 2)

    def activity_tags(self) -> Dict[str, Tuple[Optional[float], Optional[str]]]:
        """Теги активности: {имя_теста: (значение, категория)}.

        Значение и категория распознаются по суффиксам тегов, а не по жёсткому
        списку имён, поэтому читаются и чужие SDF.
        """
        values: Dict[str, Optional[float]] = {}
        cats: Dict[str, Optional[str]] = {}
        for key, raw in self.props.items():
            low = key.lower()
            if low in _NUMBER_TAGS:
                continue
            text = (raw or "").strip()
            base = _assay_key(key)
            if _CAT_SUFFIX.search(low):
                cats[base] = text or None
            else:
                m = _VALUE_RE.match(text)
                if m:
                    values[base] = float(m.group(2).replace(",", "."))
                elif text == "":
                    values.setdefault(base, None)
        out: Dict[str, Tuple[Optional[float], Optional[str]]] = {}
        for key, val in values.items():
            out[key] = (val, cats.get(key))
        for key, cat in cats.items():
            out.setdefault(key, (None, cat))
        return out

    def declared_label(self) -> Optional[str]:
        """Обозначение соединения из SD-тега или из имени записи.

        Строкой («12», «1a»): буквенные метки в патентах встречаются не реже
        числовых, а при приведении к int буква молча терялась.
        """
        for key, raw in self.props.items():
            if key.lower() in _NUMBER_TAGS:
                label = normalize_label(raw)
                if label:
                    return label
        name = self.mol.GetProp("_Name") if self.mol.HasProp("_Name") else ""
        if name and not name.lower().endswith(".sdf"):
            return normalize_label(name)
        return None

    def declared_number(self) -> Optional[int]:
        """Целочисленное обозначение, если оно целиком числовое."""
        return label_as_int(self.declared_label())


def read_sdf(path: str | Path) -> List[SdfRecord]:
    """Читает SDF и возвращает записи с разобранными свойствами."""
    fp = resolve(path)
    records: List[SdfRecord] = []
    supplier = Chem.SDMolSupplier(str(fp))
    for idx, mol in enumerate(supplier):
        if mol is None:
            continue
        props = {k: mol.GetProp(k) for k in mol.GetPropNames()}
        label = ""
        if mol.HasProp("_Name"):
            label = mol.GetProp("_Name").strip()
        records.append(SdfRecord(mol, props, label, idx))
    for r in records:
        r.props.setdefault("__source__", fp.name)
    return records


def source_ref(path: str | Path, index: int) -> SourceRef:
    return SourceRef(file=resolve(path).name, locator=f"запись #{index + 1}")
