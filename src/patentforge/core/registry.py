"""Реестр соединений: сопоставление между источниками и сквозная перенумерация.

Сопоставление идёт в три шага:
  1. структуры из всех SDF дедуплицируются по InChIKey (единый список молекул);
  2. результаты испытаний привязываются по исходному номеру соединения — из
     SD-тега, из таблицы Excel/CSV или, если номеров нет нигде, по порядку
     следования записей (такой случай явно отмечается в журнале);
  3. методики синтеза привязываются по тому же исходному номеру.

После сопоставления всем соединениям присваиваются новые номера 1..N, а
соответствие «исходное обозначение -> номер в заявке» сохраняется в отчёте.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

from patentforge.core.activity import CategoryScale
from patentforge.ingest.notes_reader import (
    assay_modality,
    read_bio_note,
    read_synthesis_note,
    dedupe_steps,
    mark_shared_steps,
)
from patentforge.ingest.sdf_reader import SdfRecord, read_sdf
from patentforge.ingest.analytics_reader import read_analytical_methods
from patentforge.ingest.table_reader import ActivityTable, read_activity_table
from patentforge.core.labels import label_as_int, label_sort_key
from patentforge.models import Assay, Compound, Dataset, SourceRef, SynthesisProcedure
from patentforge.paths import resolve


@dataclass
class _Candidate:
    """Структура до присвоения итогового номера."""

    record: SdfRecord
    inchikey: str
    declared: Optional[str]
    source_files: List[str]


def _assay_id_from_key(key: str) -> str:
    """Человекочитаемый идентификатор теста из имени тега или заголовка."""
    text = key.replace("_", " ").strip()
    for token in ("IC50", "IC₅₀", "EC50", "Ki", "Kd", "GI50"):
        text = text.replace(token, "")
    return " ".join(text.split()) or key


def _assay_id_from_key_in(assay: Assay, keys: Sequence[str]) -> bool:
    """Относится ли испытание к одному из заголовков столбцов таблицы."""
    return any(_assay_id_from_key(k) == assay.assay_id for k in keys)


def _match_assay(existing: Sequence[Assay], key: str) -> Optional[Assay]:
    """Находит протокол, относящийся к данному ключу результатов."""
    target = _assay_id_from_key(key).lower().replace("-", "").replace(" ", "")
    for a in existing:
        probe = a.assay_id.lower().replace("-", "").replace(" ", "").replace("/", "")
        if not probe:
            continue
        if probe in target or target in probe:
            return a
        head = probe.split("uaf")[0]
        if len(head) >= 3 and head in target:
            return a
    return None


class RegistryBuilder:
    """Собирает Dataset из набора файлов."""

    def __init__(
        self,
        scale: Optional[CategoryScale] = None,
        order: str = "source",
        safety_scale: Optional[CategoryScale] = None,
    ) -> None:
        self.scale = scale or CategoryScale.default()
        self.safety_scale = safety_scale or CategoryScale.safety_default()
        self.order = order if order in ("source", "potency") else "source"
        self.log: List[str] = []

    def scale_for(self, role: str) -> Optional[CategoryScale]:
        """Шкала категорий по роли показателя. Для фармакокинетики — нет."""
        if role == "safety":
            return self.safety_scale
        if role == "pk":
            return None
        return self.scale

    # --- сбор ---------------------------------------------------------------

    def build(
        self,
        sdf_paths: Sequence[str | Path] = (),
        table_paths: Sequence[str | Path] = (),
        synthesis_paths: Sequence[str | Path] = (),
        bio_paths: Sequence[str | Path] = (),
        analytics_paths: Sequence[str | Path] = (),
    ) -> Dataset:
        candidates = self._collect_structures(sdf_paths)
        if not candidates:
            raise ValueError("Не найдено ни одной химической структуры: нужен хотя бы один SDF.")

        tables = [read_activity_table(p) for p in table_paths]
        for t in tables:
            for note in t.notes:
                self.log.append(f"{t.source.file}: {note}")

        assays = self._collect_assays(bio_paths)
        procedures = self._collect_procedures(synthesis_paths)

        compounds = self._assign_numbers(candidates)
        self._attach_activity(compounds, candidates, tables, assays)
        self._attach_synthesis(compounds, candidates, procedures)
        self._attach_table_protocols(tables, assays)
        methods = self._collect_analytical_methods(analytics_paths)

        # Повтор одной и той же стадии считается по всем записям сразу: когда
        # на каждое соединение заведён отдельный файл, общих стадий внутри
        # одного файла не бывает, и они переписывались в каждый пример.
        shared = mark_shared_steps(procedures)

        dataset = Dataset(
            compounds=compounds,
            assays=assays,
            shared_intermediates=shared,
            analytical_methods=methods,
            ingest_log=list(self.log),
        )
        return dataset

    # --- шаги ---------------------------------------------------------------

    def _collect_structures(self, sdf_paths: Sequence[str | Path]) -> List[_Candidate]:
        by_key: Dict[str, _Candidate] = {}
        order: List[str] = []
        for path in sdf_paths:
            fp = resolve(path)
            records = read_sdf(fp)
            numbered = sum(1 for r in records if r.declared_label() is not None)
            self.log.append(
                f"{fp.name}: прочитано {len(records)} структур, "
                f"исходная нумерация есть у {numbered} из {len(records)}."
            )
            for rec in records:
                key = rec.inchikey or rec.smiles
                if key in by_key:
                    cand = by_key[key]
                    if fp.name not in cand.source_files:
                        cand.source_files.append(fp.name)
                    if cand.declared is None:
                        cand.declared = rec.declared_label()
                    continue
                cand = _Candidate(
                    record=rec,
                    inchikey=key,
                    declared=rec.declared_label(),
                    source_files=[fp.name],
                )
                by_key[key] = cand
                order.append(key)
        dedup = len(order)
        total = sum(len(read_sdf(resolve(p))) for p in sdf_paths)
        if total > dedup:
            self.log.append(
                f"Дедупликация по InChIKey: из {total} записей осталось {dedup} уникальных структур "
                f"(одно и то же соединение встречалось в нескольких файлах)."
            )
        return [by_key[k] for k in order]

    def _collect_assays(self, bio_paths: Sequence[str | Path]) -> List[Assay]:
        assays: List[Assay] = []
        for path in bio_paths:
            found = read_bio_note(path)
            assays.extend(found)
            self.log.append(
                f"{resolve(path).name}: распознано протоколов испытаний — {len(found)} "
                f"({', '.join(a.assay_id for a in found) or 'нет'})."
            )
        return assays

    def _collect_procedures(
        self, synthesis_paths: Sequence[str | Path]
    ) -> Dict[str, SynthesisProcedure]:
        procedures: Dict[str, SynthesisProcedure] = {}
        for path in synthesis_paths:
            procs, shared = read_synthesis_note(path)
            procedures.update(procs)
            self.log.append(
                f"{resolve(path).name}: методик синтеза — {len(procs)} "
                f"(исходные номера {_compact(sorted(procs))}), "
                f"общих повторяющихся стадий — {len(shared)}."
            )
        return procedures

    def _assign_numbers(self, candidates: List[_Candidate]) -> List[Compound]:
        ordered = list(candidates)
        if self.order == "source":
            ordered.sort(key=lambda c: label_sort_key(c.declared))
        compounds: List[Compound] = []
        renumbered = 0
        for idx, cand in enumerate(ordered, start=1):
            rec = cand.record
            labels: Dict[str, str] = {}
            if cand.declared is not None:
                labels["исходное обозначение"] = cand.declared
                if label_as_int(cand.declared) is not None:
                    labels["исходный номер"] = cand.declared
                if cand.declared != str(idx):
                    renumbered += 1
            if rec.source_label and not rec.source_label.lower().endswith(".sdf"):
                labels["метка в файле"] = rec.source_label
            compounds.append(
                Compound(
                    number=idx,
                    smiles=rec.smiles,
                    inchikey=rec.inchikey,
                    formula=rec.formula,
                    mol_weight=rec.mol_weight,
                    source_labels=labels,
                    sources=[SourceRef(file=f) for f in cand.source_files],
                )
            )
        self.log.append(
            f"Присвоена сквозная нумерация 1..{len(compounds)}; "
            f"номер изменился у {renumbered} соединений."
        )
        return compounds

    def _attach_activity(
        self,
        compounds: List[Compound],
        candidates: List[_Candidate],
        tables: Sequence[ActivityTable],
        assays: List[Assay],
    ) -> None:
        from patentforge.models import AssayResult

        by_declared: Dict[str, Compound] = {}
        for comp, cand in zip(sorted(compounds, key=lambda c: c.number), _sorted_candidates(candidates, self.order)):
            if cand.declared is not None:
                by_declared[cand.declared] = comp

        positional_used = False

        # 1. Теги из SDF.
        for comp, cand in zip(sorted(compounds, key=lambda c: c.number), _sorted_candidates(candidates, self.order)):
            for key, (value, category) in cand.record.activity_tags().items():
                assay = _match_assay(assays, key) if assays else None
                assay_id = assay.assay_id if assay else _assay_id_from_key(key)
                comp.results.append(
                    AssayResult(
                        assay_id=assay_id,
                        value=value,
                        unit="nM",
                        kind="IC50",
                        category=category or self.scale.categorize(value),
                        source=SourceRef(file=cand.source_files[0], locator=f"SD-тег {key}"),
                    )
                )
                self._ensure_assay(assays, assay_id)

        # 2. Таблицы Excel/CSV.
        for table in tables:
            # Роль и единицы берём из распознанного столбца: иначе показатели
            # фармакокинетики («Cmax, нг/мл») попадали в заявку как IC50 в нМ
            # и получали категорию активности.
            by_key = {col.assay_key: col for col in table.columns}
            for number, entry in sorted(table.rows.items(), key=lambda kv: label_sort_key(kv[0])):
                comp = by_declared.get(number)
                if comp is None:
                    position = label_as_int(number)
                    if position is not None and 1 <= position <= len(compounds):
                        comp = sorted(compounds, key=lambda c: c.number)[position - 1]
                        positional_used = True
                    else:
                        self.log.append(
                            f"{table.source.file}: строка №{number} не сопоставлена ни с одной структурой."
                        )
                        continue
                for key, value in entry.items():
                    col = by_key.get(key)
                    role = col.role if col else "efficacy"
                    unit = (col.unit if col else "nM") or ""
                    kind = col.kind if col else "IC50"
                    col_scale = self.scale_for(role)
                    assay = _match_assay(assays, key) if assays else None
                    assay_id = assay.assay_id if assay else _assay_id_from_key(key)
                    existing = comp.result_for(assay_id)
                    if existing is not None:
                        if existing.value is None and value is not None:
                            existing.value = value
                            existing.category = (
                                col_scale.categorize(value) if col_scale else None
                            )
                        elif (
                            existing.value is not None
                            and value is not None
                            and abs(existing.value - value) > 1e-9
                        ):
                            self.log.append(
                                f"Расхождение для соединения {comp.number}, тест «{assay_id}»: "
                                f"SDF даёт {existing.value}, {table.source.file} даёт {value}. "
                                f"Оставлено значение из SDF."
                            )
                        continue
                    comp.results.append(
                        AssayResult(
                            assay_id=assay_id,
                            value=value,
                            unit=unit,
                            kind=kind,
                            category=col_scale.categorize(value) if col_scale else None,
                            source=SourceRef(file=table.source.file, locator=f"строка №{number}"),
                            role=role,
                        )
                    )
                    self._ensure_assay(assays, assay_id, role=role)

        if positional_used:
            self.log.append(
                "Часть строк таблицы сопоставлена по порядку следования, так как исходных "
                "номеров в структурах не было. Проверьте соответствие вручную."
            )

        # Пересчёт категорий по пользовательской шкале (и там, где категория пришла из файла).
        for comp in compounds:
            for res in comp.results:
                res_scale = self.scale_for(res.role)
                if res_scale is None:
                    res.category = None
                    continue
                recomputed = res_scale.categorize(res.value)
                if res.value is not None and recomputed != res.category:
                    if res.category:
                        self.log.append(
                            f"Соединение {comp.number}, «{res.assay_id}»: категория из файла "
                            f"«{res.category}» заменена на «{recomputed}» по заданной шкале."
                        )
                    res.category = recomputed

    def _collect_analytical_methods(self, paths: Sequence[str | Path]):
        """Настройки прибора и варианты градиента ЖХ-МС."""
        best = None
        for path in paths:
            methods = read_analytical_methods(path)
            if methods.empty:
                continue
            self.log.append(
                f"{methods.source.file}: вариантов градиента — "
                f"{len(methods.descriptions)} ({', '.join(sorted(methods.descriptions))})."
            )
            if best is None or len(methods.descriptions) > len(best.descriptions):
                best = methods
        return best

    def _attach_table_protocols(self, tables, assays: List[Assay]) -> None:
        """Методика с текстового листа книги и контроли — к своему испытанию.

        В книгах экспертной сессии постановка теста описана на листе «Записи»
        рядом с результатами. Пока читался только лист с цифрами, у тестов
        «USP1/UAF1» и «MDA-MB-436» в заявке не оказывалось текста протокола,
        хотя он лежал в том же файле.
        """
        for table in tables:
            ids = [col.assay_key for col in table.columns]
            targets = [a for a in assays if a.assay_id in ids or _assay_id_from_key_in(a, ids)]
            if table.texts:
                text = "\n".join(table.texts)
                for assay in targets:
                    if not assay.protocol_ru.strip():
                        assay.protocol_ru = text
                        assay.source = SourceRef(file=table.source.file, locator="лист методики")
                        if not assay.modality:
                            assay.modality = assay_modality(assay.assay_id, text)
                        self.log.append(
                            f"{table.source.file}: текст методики с листа книги привязан "
                            f"к испытанию «{assay.assay_id}»."
                        )
            for col in table.columns:
                for assay in targets:
                    if assay.assay_id == col.assay_key or _assay_id_from_key(col.assay_key) == assay.assay_id:
                        # Единицы берём из столбца: иначе контроль по hERG
                        # печатался в заявке как «Ref-A 3.4 nM» вместо мкМ.
                        assay.unit = col.unit or assay.unit
                        assay.kind = col.kind or assay.kind
            for name, values in table.references.items():
                for assay in targets:
                    if assay.assay_id in values or any(k in values for k in ids):
                        value = values.get(assay.assay_id)
                        if value is None:
                            continue
                        assay.references[name] = value
                        self.log.append(
                            f"{table.source.file}: контрольный образец «{name}» "
                            f"по испытанию «{assay.assay_id}» — {value}."
                        )

    def _ensure_assay(self, assays: List[Assay], assay_id: str, role: str = "efficacy") -> None:
        existing = next((a for a in assays if a.assay_id == assay_id), None)
        if existing is not None:
            existing.role = role if existing.role == "efficacy" else existing.role
            return
        assays.append(
            Assay(
                assay_id=assay_id,
                title_en=assay_id,
                title_ru=assay_id,
                protocol_ru="",
                role=role,
                modality=assay_modality(assay_id),
            )
        )
        if role != "pk":
            self.log.append(
                f"Для теста «{assay_id}» нет текстового протокола во входных материалах — "
                f"в заявке раздел протокола будет помечен как отсутствующий."
            )

    def _attach_synthesis(
        self,
        compounds: List[Compound],
        candidates: List[_Candidate],
        procedures: Dict[str, SynthesisProcedure],
    ) -> None:
        if not procedures:
            return
        pairs = list(zip(sorted(compounds, key=lambda c: c.number), _sorted_candidates(candidates, self.order)))
        used: set[int] = set()
        for comp, cand in pairs:
            key = cand.declared
            if key is None or key not in procedures:
                continue
            comp.synthesis = procedures[key]
            if procedures[key].iupac_name and not comp.iupac_name:
                comp.iupac_name = procedures[key].iupac_name
            used.add(key)
        if not used:
            for comp, _cand in pairs:
                if str(comp.number) in procedures:
                    comp.synthesis = procedures[str(comp.number)]
                    used.add(comp.number)
            if used:
                self.log.append(
                    "Методики привязаны по позиции, так как исходных номеров в структурах не было."
                )
        orphans = sorted(set(procedures) - used, key=label_sort_key)
        if orphans:
            self.log.append(
                f"Методики для исходных номеров {_compact(orphans)} не привязаны ни к одной структуре."
            )
        without = [c.number for c in compounds if not c.has_synthesis]
        if without:
            self.log.append(
                f"Нет методики синтеза для соединений {_compact(without)} — "
                f"в разделе EXAMPLES они будут помечены как не описанные."
            )


def _sorted_candidates(candidates: List[_Candidate], order: str) -> List[_Candidate]:
    ordered = list(candidates)
    if order == "source":
        ordered.sort(key=lambda c: label_sort_key(c.declared))
    return ordered


def _compact(labels: Sequence[object]) -> str:
    """[1,2,3,7] -> '1-3, 7'. Буквенные обозначения просто перечисляются.

    Диапазон «1-15» осмыслен только для сплошной числовой нумерации; для меток
    вида «1a», «1b» он соврал бы, поэтому они выводятся списком.
    """
    if not labels:
        return "—"
    items = sorted({str(x) for x in labels}, key=label_sort_key)
    if not all(x.isdigit() for x in items):
        return ", ".join(items)
    nums = sorted(int(x) for x in items)
    out: List[str] = []
    start = prev = nums[0]
    for n in nums[1:]:
        if n == prev + 1:
            prev = n
            continue
        out.append(str(start) if start == prev else f"{start}-{prev}")
        start = prev = n
    out.append(str(start) if start == prev else f"{start}-{prev}")
    return ", ".join(out)


def build_dataset(
    sdf_paths: Sequence[str | Path] = (),
    table_paths: Sequence[str | Path] = (),
    synthesis_paths: Sequence[str | Path] = (),
    bio_paths: Sequence[str | Path] = (),
    analytics_paths: Sequence[str | Path] = (),
    scale: Optional[CategoryScale] = None,
    order: str = "source",
) -> Dataset:
    """Удобная обёртка над RegistryBuilder."""
    return RegistryBuilder(scale=scale, order=order).build(
        sdf_paths=sdf_paths,
        table_paths=table_paths,
        synthesis_paths=synthesis_paths,
        bio_paths=bio_paths,
        analytics_paths=analytics_paths,
    )
