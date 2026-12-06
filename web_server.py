#!/usr/bin/env python3
"""Веб-сервер PatentForge (FastAPI + современный SPA-интерфейс).

Запуск из корня проекта patent_forge:
    pip install -r requirements-web.txt
    uvicorn web_server:app --host 0.0.0.0 --port 8000
"""

from __future__ import annotations

import base64
import inspect
import io
import json
import os
import secrets
import re
import shutil
import sys
import tempfile
import traceback
import uuid
from time import perf_counter
from decimal import InvalidOperation
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from fastapi import FastAPI, File, Form, HTTPException, Request, UploadFile
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import FileResponse, HTMLResponse, JSONResponse, Response
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel, Field

# Импорт ядра PatentForge
try:
    from patentforge.core.review import audit_data, benchmark_reference, compare_reference, plain_paragraph, registry_result
    from patentforge.core.similarity import cosine_tfidf, docx_text
    from patentforge.core.output_metrics import automatic_review_rows, document_rows, variant_rows
    from patentforge.export.docx_exporter import DocxOptions
    from patentforge.export.markdown_exporter import export_markdown
    from patentforge.export.render import structure_png
    from patentforge.pipeline import run_pipeline, write_outputs

    PATENTFORGE_AVAILABLE = True
    PATENTFORGE_IMPORT_ERROR = ""
except Exception as exc:  # noqa: BLE001
    PATENTFORGE_AVAILABLE = False
    PATENTFORGE_IMPORT_ERROR = f"{type(exc).__name__}: {exc}"
    # Техническая причина нужна тому, кто поднимает сервер, поэтому она идёт в
    # журнал uvicorn. В интерфейс пользователю она больше не выводится.
    print(
        "[PatentForge] Расчётное ядро не загрузилось: "
        f"{PATENTFORGE_IMPORT_ERROR}\n"
        "            Запускайте web_server.py из корня patent_forge_v3 "
        "с его окружением: source .venv/bin/activate",
        file=sys.stderr,
    )

app = FastAPI(title="PatentForge Web", version="1.0.0")

# Необязательный пароль на весь интерфейс (HTTP Basic Auth).
# Включается переменной окружения PF_PASSWORD; логин — PF_USER (по умолчанию "patent").
_AUTH_USER = os.environ.get("PF_USER", "patent")
_AUTH_PASSWORD = os.environ.get("PF_PASSWORD", "")


@app.middleware("http")
async def _basic_auth(request: Request, call_next):
    if _AUTH_PASSWORD:
        header = request.headers.get("authorization", "")
        ok = False
        if header.lower().startswith("basic "):
            try:
                user, _, pwd = base64.b64decode(header[6:]).decode("utf-8").partition(":")
                ok = secrets.compare_digest(user, _AUTH_USER) and secrets.compare_digest(pwd, _AUTH_PASSWORD)
            except Exception:  # noqa: BLE001
                ok = False
        if not ok:
            return Response(
                "Authentication required",
                status_code=401,
                headers={"WWW-Authenticate": 'Basic realm="PatentForge", charset="UTF-8"'},
            )
    return await call_next(request)


app.add_middleware(
    CORSMiddleware,
    allow_origins=["*"],
    allow_credentials=True,
    allow_methods=["*"],
    allow_headers=["*"],
)

UI_DIR = ROOT / "web_ui"
SESSIONS_DIR = Path(tempfile.gettempdir()) / "patentforge_web_sessions"
SESSIONS_DIR.mkdir(parents=True, exist_ok=True)

# Хранилище активных сессий в памяти: project_id -> dict
PROJECTS: dict[str, dict[str, Any]] = {}


class RecalculateRequest(BaseModel):
    variant: str = "medium"
    language: str = "en"
    order: str = "source"
    bounds: str = "50, 1000, 10000"
    min_examples_for_class: int = 2
    applicant: str = ""
    inventors: list[str] = Field(default_factory=list)
    title: str = ""
    translate_procedures: bool = True
    include_appendix: bool = True
    include_structures: bool = True
    validity_samples: int = 400
    mcs_timeout: int = 120
    llm_polish: bool = False


def _scale_config(text: str) -> dict[str, Any]:
    try:
        edges = [float(x.strip()) for x in text.split(",") if x.strip()]
    except ValueError:
        return {}
    if not edges:
        return {}
    edges = sorted(edges)
    labels = [chr(ord("A") + i) for i in range(len(edges) + 1)]
    bins = []
    low = 0.0
    for label, high in zip(labels, edges):
        bins.append({"label": label, "low": low, "high": high})
        low = high
    bins.append({"label": labels[len(edges)], "low": low, "high": None})
    return {"unit": "nM", "bins": bins}


def _call_compatible(fn: Any, **kwargs: Any) -> Any:
    """Вызывает функцию ядра, передавая только поддерживаемые её сигнатурой аргументы."""
    sig = inspect.signature(fn)
    params = sig.parameters
    if any(p.kind == inspect.Parameter.VAR_KEYWORD for p in params.values()):
        return fn(**kwargs)
    filtered = {k: v for k, v in kwargs.items() if k in params}
    return fn(**filtered)


def _png_to_data_url(raw: bytes | None) -> str | None:
    if not raw:
        return None
    return "data:image/png;base64," + base64.b64encode(raw).decode("ascii")


def _safe_filename(name: str) -> str:
    cleaned = Path(name).name.replace("\x00", "")
    return cleaned or "upload.bin"


def _apply_note_role_prefix(filename: str, role: str) -> str:
    """Гарантирует распознавание роли записки в notes_reader независимо от исходного имени."""
    lower = filename.lower()
    if role == "synth":
        if not any(k in lower for k in ("синтет", "синтез", "synth")):
            return f"synth_{filename}"
    elif role == "bio":
        if not any(k in lower for k in ("биолог", "bio", "протокол")):
            return f"bio_{filename}"
    return filename


def _serialize_result(
    project_id: str,
    result: Any,
    params: dict[str, Any],
    workdir: Path,
) -> dict[str, Any]:
    """Сериализует объект PipelineResult в JSON для фронтенда и кэширует PNG/экспорт."""
    images_dir = workdir / "images"
    images_dir.mkdir(parents=True, exist_ok=True)

    # 1. Формула Маркуша
    m = result.markush
    markush_smiles = getattr(m, "formula_smiles", None) or getattr(m, "core_smiles", "") or ""
    markush_png_bytes = structure_png(markush_smiles) if markush_smiles else None
    if markush_png_bytes:
        (images_dir / "markush.png").write_bytes(markush_png_bytes)

    variants_payload: dict[str, Any] = {}
    for key, v in getattr(m, "variants", {}).items():
        metrics = getattr(v, "metrics", None)
        empty_alts = list(getattr(metrics, "empty_alternatives", []) or [])
        support_obj = getattr(metrics, "support", None)
        support_count = len(support_obj) if support_obj is not None else 0

        # Поддержка серий для UI
        support_details: list[dict[str, Any]] = []
        if isinstance(support_obj, dict):
            for alt_key, alt_val in support_obj.items():
                support_details.append({"label": str(alt_key), "detail": str(alt_val)})
        elif isinstance(support_obj, (list, tuple)):
            for item in support_obj:
                # ValueSupport: позиция, значение, соединения-примеры, их категории
                support_details.append(
                    {
                        "position": str(getattr(item, "position", "")),
                        "value": str(getattr(item, "value", "")),
                        "compounds": [int(n) for n in (getattr(item, "compounds", []) or [])],
                        "categories": dict(getattr(item, "categories", {}) or {}),
                    }
                )

        defs_en = v.definition_lines_en() if hasattr(v, "definition_lines_en") else []
        defs_ru = v.definition_lines_ru() if hasattr(v, "definition_lines_ru") else defs_en

        variants_payload[key] = {
            "key": key,
            "title_ru": getattr(v, "title_ru", key),
            "explanations": variant_rows(v),
            "coverage_matched": getattr(metrics, "coverage_matched", 0),
            "coverage_total": getattr(metrics, "coverage_total", 0),
            "coverage_pct": getattr(metrics, "coverage_pct", 0),
            "space_size": getattr(metrics, "space_size", 0),
            "space_per_example": round(float(getattr(metrics, "space_per_example", 0.0)), 1),
            "empty_alternatives": empty_alts,
            "empty_count": len(empty_alts),
            "support_total": support_count,
            "support_details": support_details,
            "validity_pct": getattr(metrics, "validity_pct", None),
            "definitions_en": list(defs_en),
            "definitions_ru": list(defs_ru),
        }

    markush_payload = {
        "mcs_atoms": getattr(m, "mcs_atoms", 0),
        "mcs_mode": getattr(m, "mcs_mode", "strict"),
        "formula_smiles": markush_smiles,
        "core_smiles": getattr(m, "core_smiles", ""),
        "image_url": f"./api/projects/{project_id}/markush/image.png" if markush_png_bytes else None,
        "warnings": list(getattr(m, "warnings", []) or []),
        "scaffold_compounds": list(getattr(m, "scaffold_compounds", []) or []),
        "variants": variants_payload,
        "active_variant": params["variant"],
    }

    # 2. Соединения и SAR-таблица
    assay_ids: list[str] = []
    for c in result.dataset.compounds:
        for r in getattr(c, "results", []) or []:
            aid = getattr(r, "assay_id", None)
            if aid and aid not in assay_ids:
                assay_ids.append(aid)

    compounds_payload: list[dict[str, Any]] = []
    for c in result.dataset.compounds:
        c_num = getattr(c, "number", 0)
        c_smiles = (
            getattr(c, "smiles", None)
            or getattr(c, "canonical_smiles", None)
            or getattr(c, "input_smiles", None)
            or ""
        )
        c_png = structure_png(c_smiles) if c_smiles else None
        if c_png:
            (images_dir / f"compound_{c_num}.png").write_bytes(c_png)

        results_map: dict[str, Any] = {}
        for aid in assay_ids:
            r = c.result_for(aid) if hasattr(c, "result_for") else None
            if r is None or getattr(r, "value", None) is None:
                results_map[aid] = None
            else:
                results_map[aid] = {
                    "value": getattr(r, "value", None),
                    "unit": getattr(r, "unit", "nM"),
                    "category": getattr(r, "category", "—"),
                }

        source_labels = getattr(c, "source_labels", {}) or {}
        orig_label = (
            source_labels.get("исходный номер")
            or source_labels.get("source_id")
            or source_labels.get("id")
            or "—"
        )

        # Попытка извлечь текст методики синтеза, если модель хранит его
        synth_text = (
            getattr(c, "synthesis_text", None)
            or getattr(c, "procedure_text", None)
            or getattr(c, "procedure", None)
            or ""
        )

        compounds_payload.append(
            {
                "number": c_num,
                "source_label": str(orig_label),
                "source_labels": {str(k): str(v) for k, v in source_labels.items()},
                "smiles": c_smiles,
                "image_url": f"./api/projects/{project_id}/compounds/{c_num}/image.png" if c_png else None,
                "formula": getattr(c, "formula", "—"),
                "mol_weight": getattr(c, "mol_weight", None),
                "has_synthesis": bool(getattr(c, "has_synthesis", False)),
                "synthesis_text": str(synth_text) if synth_text else "",
                "is_scaffold_variant": c_num in markush_payload["scaffold_compounds"],
                "results": results_map,
            }
        )

    # 3. Валидация
    issues_payload: list[dict[str, Any]] = []
    for issue in getattr(result.report, "issues", []) or []:
        issues_payload.append(
            {
                "code": getattr(issue, "code", "ISSUE"),
                "severity": getattr(issue, "severity", "info"),
                "message": getattr(issue, "message", ""),
                "hint": getattr(issue, "hint", "") or "",
            }
        )

    claim_problems = list(getattr(result, "claim_problems", []) or [])

    # 4. Документ, пункты формулы и файлы экспорта
    draft_out_dir = workdir / "draft"
    draft_out_dir.mkdir(parents=True, exist_ok=True)
    docx_opts = _call_compatible(
        DocxOptions,
        include_appendix=params["include_appendix"],
        include_structures=params["include_structures"],
    )
    # write_outputs принимает префикс имени файла, а не папку:
    # получатся draft/patent_draft.docx, .md и _report.json
    outputs = write_outputs(result, draft_out_dir / "patent_draft", docx_options=docx_opts)

    md_text = export_markdown(result.draft)
    (draft_out_dir / "patent_draft.md").write_text(md_text, encoding="utf-8")

    # Читаем JSON отчёт, если он записан
    report_json_data: dict[str, Any] = {}
    report_path = outputs.get("report") if isinstance(outputs, dict) else None
    if report_path and Path(report_path).exists():
        try:
            report_json_data = json.loads(Path(report_path).read_text(encoding="utf-8"))
        except Exception:  # noqa: BLE001
            report_json_data = {}

    claims_payload: list[dict[str, Any]] = []
    indep_set = {
        getattr(ic, "number", ic)
        for ic in (getattr(result.draft, "independent_claims", []) or [])
    }
    for claim in getattr(result.draft, "claims", []) or []:
        num = getattr(claim, "number", 0)
        text = getattr(claim, "text", "")
        # ClaimItem хранит зависимость явно: independent и depends_on.
        # Раньше здесь читалось несуществующее is_independent, а родитель
        # угадывался регуляркой по тексту, и пункты 5-6 теряли зависимость.
        is_indep = bool(getattr(claim, "independent", num in indep_set))
        depends = list(getattr(claim, "depends_on", []) or [])
        parent_num = int(depends[0]) if (depends and not is_indep) else None
        claims_payload.append(
            {
                "number": num,
                "text": text,
                "is_independent": is_indep,
                "parent_claim": parent_num,
            }
        )

    # 5. Журнал источников
    ingest_log = list(getattr(result.dataset, "ingest_log", []) or [])

    return {
        "project_id": project_id,
        "params": params,
        "summary": {
            "compounds_count": len(compounds_payload),
            "claims_count": len(claims_payload),
            "independent_claims_count": sum(1 for c in claims_payload if c["is_independent"]),
            "report_summary": result.report.summary() if hasattr(result.report, "summary") else "",
            "errors_count": sum(1 for i in issues_payload if i["severity"] == "error"),
            "warnings_count": sum(1 for i in issues_payload if i["severity"] == "warning") + len(claim_problems),
            "info_count": sum(1 for i in issues_payload if i["severity"] == "info"),
            "translation_quality": report_json_data.get("translation_quality"),
        },
        # Сходство исходных файлов с готовой заявкой (TF-IDF): показывает,
        # какая часть каждого источника дошла до текста.
        "source_similarity": report_json_data.get("сходство_источников_с_заявкой", {}),
        "output_metrics": document_rows(result, outputs["docx"]),
        "markush": markush_payload,
        "assay_ids": assay_ids,
        "compounds": compounds_payload,
        "validation": {
            "summary": result.report.summary() if hasattr(result.report, "summary") else "",
            "issues": issues_payload,
            "claim_problems": claim_problems,
        },
        "document": {
            "notes": list(getattr(result.draft, "notes", []) or []),
            "claims": claims_payload,
            "markdown": md_text,
            "exports": {
                "docx": f"./api/projects/{project_id}/export/docx",
                "appendix": f"./api/projects/{project_id}/export/appendix",
                "md": f"./api/projects/{project_id}/export/md",
                "json": f"./api/projects/{project_id}/export/json",
            },
        },
        "ingest_log": ingest_log,
        "files": params.get("uploaded_files", []),
    }


def _execute_pipeline(project_id: str, paths: list[str], params: dict[str, Any], workdir: Path) -> dict[str, Any]:
    started = perf_counter()
    if not PATENTFORGE_AVAILABLE:
        raise HTTPException(
            status_code=503,
            detail=(
                "Сервер не может собирать заявки: не загрузилось расчётное ядро. "
                "Это настройка сервера, а не ошибка в ваших данных — сообщите администратору."
            ),
        )

    cfg = {
        "activity_scale": _scale_config(params["bounds"]),
        "min_examples_for_class": int(params.get("min_examples_for_class", 2)),
    }

    try:
        result = _call_compatible(
            run_pipeline,
            paths=paths,
            variant=params["variant"],
            language=params["language"],
            order=params["order"],
            config=cfg,
            applicant=params["applicant"],
            inventors=params["inventors"],
            title=params["title"],
            translate_procedures=params["translate_procedures"],
            validity_samples=params.get("validity_samples", 400),
            mcs_timeout=params.get("mcs_timeout", 120),
            llm_polish=params.get("llm_polish", False),
        )
    except Exception as exc:  # noqa: BLE001
        tb = traceback.format_exc(limit=4)
        raise HTTPException(status_code=400, detail=f"Ошибка выполнения пайплайна: {exc}\n{tb}") from exc

    payload = _serialize_result(project_id, result, params, workdir)
    draft_path = workdir / "draft" / "patent_draft.docx"
    audit = audit_data(result, draft_path)
    payload["review"] = {"revision": uuid.uuid4().hex, "items": audit["items"]}
    payload["review"]["registry"] = registry_result(audit)

    actual_keys = {c["inchikey"] for c in audit["compounds"]}
    for name in ("ru2704967", "wo2023085367"):
        reference = benchmark_reference(name, ROOT)
        if actual_keys == {link["inchikey"] for link in reference["links"]}:
            payload["review"]["benchmark"] = name
            payload["review"]["benchmark_result"] = compare_reference(audit, reference)
            break
    payload["automatic_review"] = automatic_review_rows(
        result, workdir / "draft" / "patent_draft.docx", perf_counter() - started
    )
    PROJECTS[project_id] = {
        "workdir": workdir,
        "paths": paths,
        "params": params,
        "payload": payload,
        "audit": audit,
        "original_docx": draft_path.read_bytes(),
    }
    return payload


@app.get("/api/health")
def health() -> dict[str, Any]:
    demo_candidate = (ROOT.parent / "Данные от компании")
    return {
        "status": "ok",
        "patentforge_available": PATENTFORGE_AVAILABLE,
        "import_error": PATENTFORGE_IMPORT_ERROR,
        "default_demo_folder": str(demo_candidate) if demo_candidate.exists() else "",
    }


@app.get("/api/folder/inspect")
def inspect_folder(path: str = "") -> dict[str, Any]:
    """Что лежит в указанной папке — до запуска сборки.

    Опечатку в пути раньше было видно только по ошибке 400 после нажатия
    «Собрать»: сборка идёт десятки секунд, и человек терял их зря.
    Новых возможностей по чтению диска это не даёт: ту же папку принимает
    и /api/projects/analyze.
    """
    clean = (path or "").strip()
    if not clean:
        return {"ok": False, "reason": "Путь не указан."}
    folder = Path(clean).expanduser()
    if not folder.exists():
        return {"ok": False, "reason": "Папки по этому пути нет."}
    if not folder.is_dir():
        return {"ok": False, "reason": "Это файл, а не папка."}
    if not os.access(folder, os.R_OK):
        return {"ok": False, "reason": "Папка есть, но сервер не может её прочитать."}

    try:
        from patentforge.paths import find_files
    except Exception:  # noqa: BLE001
        return {"ok": False, "reason": "Сервер не может прочитать папку: не загрузилось ядро."}

    groups = {
        "structures": (".sdf", ".sd", ".mol"),
        "tables": (".xlsx", ".xlsm", ".csv", ".tsv"),
        "notes": (".docx", ".md", ".txt"),
    }
    found: dict[str, list[str]] = {}
    for key, suffixes in groups.items():
        files = find_files(folder, suffixes)
        found[key] = sorted(f.name for f in files)

    if not found["structures"]:
        return {
            "ok": False,
            "reason": "В папке и её подпапках нет ни одного SDF со структурами.",
            "found": found,
        }
    return {"ok": True, "found": found}


@app.post("/api/projects/analyze")
async def analyze_project(
    files: list[UploadFile] = File(default=[]),
    file_roles: str = Form(default="{}"),
    folder_path: str = Form(default=""),
    variant: str = Form(default="medium"),
    language: str = Form(default="en"),
    order: str = Form(default="source"),
    bounds: str = Form(default="50, 1000, 10000"),
    min_examples_for_class: int = Form(default=2),
    applicant: str = Form(default=""),
    inventors: str = Form(default="[]"),
    title: str = Form(default=""),
    translate_procedures: bool = Form(default=True),
    include_appendix: bool = Form(default=True),
    include_structures: bool = Form(default=True),
    validity_samples: int = Form(default=400),
    mcs_timeout: int = Form(default=120),
    llm_polish: bool = Form(default=False),
) -> JSONResponse:
    project_id = uuid.uuid4().hex[:12]
    workdir = SESSIONS_DIR / project_id
    uploads_dir = workdir / "uploads"
    uploads_dir.mkdir(parents=True, exist_ok=True)

    try:
        roles_map: dict[str, str] = json.loads(file_roles) if file_roles else {}
    except json.JSONDecodeError:
        roles_map = {}

    try:
        inventors_list: list[str] = json.loads(inventors) if inventors else []
    except json.JSONDecodeError:
        inventors_list = [i.strip() for i in inventors.split(";") if i.strip()]

    paths: list[str] = []
    uploaded_meta: list[dict[str, str]] = []

    for up in files:
        if not up.filename:
            continue
        orig_name = _safe_filename(up.filename)
        role = roles_map.get(orig_name, "auto")
        disk_name = _apply_note_role_prefix(orig_name, role)
        fp = uploads_dir / disk_name
        content = await up.read()
        fp.write_bytes(content)
        paths.append(str(fp))
        uploaded_meta.append({"name": orig_name, "disk_name": disk_name, "role": role})

    clean_folder = folder_path.strip()
    if clean_folder:
        paths.append(clean_folder)

    if not paths:
        shutil.rmtree(workdir, ignore_errors=True)
        raise HTTPException(status_code=400, detail="Не выбрано ни одного файла и не указана папка на сервере.")

    params = {
        "variant": variant,
        "language": language,
        "order": order,
        "bounds": bounds,
        "min_examples_for_class": min_examples_for_class,
        "applicant": applicant,
        "inventors": inventors_list,
        "title": title,
        "translate_procedures": translate_procedures,
        "include_appendix": include_appendix,
        "include_structures": include_structures,
        "validity_samples": validity_samples,
        "mcs_timeout": mcs_timeout,
        "llm_polish": llm_polish,
        "folder_path": clean_folder,
        "uploaded_files": uploaded_meta,
    }

    payload = _execute_pipeline(project_id, paths, params, workdir)
    return JSONResponse(content=payload)


class AuditRequest(BaseModel):
    revision: str
    benchmark: str = ""
    reference: dict[str, Any] | None = None


class ReviewedDocumentRequest(BaseModel):
    revision: str
    edits: dict[int, str]


def review_session(project_id: str, revision: str):
    session = PROJECTS.get(project_id)
    if not session or session.get("payload", {}).get("review", {}).get("revision") != revision:
        raise HTTPException(409, "Версия заявки изменилась. Откройте свежий результат сборки.")
    return session


@app.post("/api/projects/{project_id}/review/reference")
def evaluate_reference(project_id: str, req: AuditRequest):
    session = review_session(project_id, req.revision)
    try:
        reference = benchmark_reference(req.benchmark, ROOT) if req.benchmark else req.reference
        if reference is None:
            raise ValueError("Выберите эталон или загрузите JSON.")
        return compare_reference(session["audit"], reference)
    except (ValueError, KeyError, TypeError, AttributeError, InvalidOperation) as error:
        raise HTTPException(400, f"Проверьте эталон. {error}") from None


@app.post("/api/projects/{project_id}/review/text-similarity")
async def calculate_text_similarity(
    project_id: str, revision: str = Form(...), text: str = Form(""),
    file: UploadFile | None = File(None),
):
    from zipfile import BadZipFile, ZipFile
    from lxml.etree import XMLSyntaxError
    from docx.opc.exceptions import PackageNotFoundError

    session = review_session(project_id, revision)
    try:
        if file and file.filename:
            if text.strip():
                raise ValueError("Выберите один источник сравнения: текст или файл.")
            raw = await file.read(5_000_001)
            if len(raw) > 5_000_000:
                raise ValueError("Размер файла должен быть до 5 МБ.")
            extension = Path(file.filename).suffix.lower()
            if extension == ".docx":
                with ZipFile(io.BytesIO(raw)) as archive:
                    if sum(item.file_size for item in archive.infolist()) > 30_000_000:
                        raise ValueError("Слишком большой объём распакованных данных.")
                text = docx_text(io.BytesIO(raw))
            elif extension == ".txt":
                text = raw.decode("utf-8-sig")
            else:
                raise ValueError("Используйте файл DOCX или TXT в кодировке UTF-8.")
        if len(text) > 1_000_000:
            raise ValueError("Текст сравнения должен быть до 1 000 000 символов.")
        return cosine_tfidf(docx_text(io.BytesIO(session["original_docx"])), text)
    except UnicodeDecodeError as error:
        raise HTTPException(400, "Сохраните текстовый файл в кодировке UTF-8.") from error
    except (BadZipFile, XMLSyntaxError, PackageNotFoundError, KeyError) as error:
        raise HTTPException(400, "Не удалось прочитать файл DOCX.") from error
    except ValueError as error:
        raise HTTPException(400, str(error)) from error


@app.post("/api/projects/{project_id}/review/word-changes")
async def compare_word(project_id: str, revision: str = Form(...), file: UploadFile = File(...)):
    from docx import Document
    from zipfile import BadZipFile, ZipFile

    session = review_session(project_id, revision)
    raw = await file.read(20_000_001)
    if len(raw) > 20_000_000:
        raise HTTPException(400, "Размер DOCX должен быть до 20 МБ.")
    try:
        with ZipFile(io.BytesIO(raw)) as archive:
            if sum(entry.file_size for entry in archive.infolist()) > 60_000_000:
                raise ValueError("Слишком большой объём распакованных данных.")
        edited = Document(io.BytesIO(raw))
    except (BadZipFile, ValueError, KeyError) as error:
        raise HTTPException(400, "Не удалось открыть файл как DOCX.") from error
    from collections import Counter

    def indexed(paragraphs):
        counts = Counter()
        for paragraph in paragraphs:
            match = re.match(r"^(\[\d+\]|\d+\.)\s+", paragraph.strip())
            if match:
                counts[(match.group(1), paragraph.strip())] += 1
        return counts

    original = Document(io.BytesIO(session["original_docx"]))
    before = indexed(p.text for p in original.paragraphs)
    after = indexed(p.text for p in edited.paragraphs)
    old = before - after
    new = after - before
    shared = set(label for label, _ in before) & set(label for label, _ in after)
    return {"shared": len(shared), "total": sum(before.values()),
            "before": [x[1] for x in old.elements()], "after": [x[1] for x in new.elements()]}


@app.post("/api/projects/{project_id}/review/docx")
def download_reviewed(project_id: str, req: ReviewedDocumentRequest):
    from docx import Document

    session = review_session(project_id, req.revision)
    allowed = {item["id"] for item in session["audit"]["items"]}
    if not req.edits.keys() <= allowed:
        raise HTTPException(400, "В запросе есть фрагмент, недоступный для редактирования.")
    doc = Document(io.BytesIO(session["original_docx"]))
    paragraphs = doc.paragraphs
    for index, value in req.edits.items():
        paragraph = paragraphs[index]
        if (not plain_paragraph(paragraph) or not value.strip() or len(value) > 30000
                or re.search(r"[\x00-\x08\x0b\x0c\x0e-\x1f\ufffe\uffff]", value)):
            raise HTTPException(400, "Исправьте пустой, слишком длинный или нечитаемый фрагмент.")
        paragraph.runs[0].text = value
        for run in paragraph.runs[1:]:
            run.text = ""
    stream = io.BytesIO()
    doc.save(stream)
    return Response(stream.getvalue(), media_type="application/vnd.openxmlformats-officedocument.wordprocessingml.document",
                    headers={"Content-Disposition": 'attachment; filename="patent_reviewed.docx"'})


@app.post("/api/projects/{project_id}/recalculate")
def recalculate_project(project_id: str, req: RecalculateRequest) -> JSONResponse:
    session = PROJECTS.get(project_id)
    if not session:
        raise HTTPException(status_code=404, detail="Сессия проекта не найдена. Загрузите файлы заново.")

    params = dict(session["params"])
    params.update(req.model_dump())
    payload = _execute_pipeline(project_id, session["paths"], params, session["workdir"])
    return JSONResponse(content=payload)


@app.get("/api/projects/{project_id}/markush/image.png")
def get_markush_image(project_id: str) -> FileResponse:
    session = PROJECTS.get(project_id)
    if not session:
        raise HTTPException(status_code=404, detail="Проект не найден")
    img_path = session["workdir"] / "images" / "markush.png"
    if not img_path.exists():
        raise HTTPException(status_code=404, detail="Изображение формулы недоступно")
    return FileResponse(img_path, media_type="image/png")


@app.get("/api/projects/{project_id}/compounds/{compound_number}/image.png")
def get_compound_image(project_id: str, compound_number: int) -> FileResponse:
    session = PROJECTS.get(project_id)
    if not session:
        raise HTTPException(status_code=404, detail="Проект не найден")
    img_path = session["workdir"] / "images" / f"compound_{compound_number}.png"
    if not img_path.exists():
        raise HTTPException(status_code=404, detail="Изображение соединения недоступно")
    return FileResponse(img_path, media_type="image/png")


@app.get("/api/projects/{project_id}/export/{fmt}")
def export_artifact(project_id: str, fmt: str) -> Response:
    session = PROJECTS.get(project_id)
    if not session:
        raise HTTPException(status_code=404, detail="Проект не найден")

    draft_dir = session["workdir"] / "draft"
    if fmt in ("docx", "appendix"):
        # Файлов .docx теперь два: сама заявка и протокол проверок.
        name = "patent_draft_appendix.docx" if fmt == "appendix" else "patent_draft.docx"
        target = draft_dir / name
        if not target.exists():
            raise HTTPException(status_code=404, detail="DOCX-файл не найден")
        return FileResponse(
            target,
            media_type="application/vnd.openxmlformats-officedocument.wordprocessingml.document",
            filename=name,
        )
    if fmt == "md":
        md_file = draft_dir / "patent_draft.md"
        if not md_file.exists():
            raise HTTPException(status_code=404, detail="Markdown-файл не найден")
        return FileResponse(md_file, media_type="text/markdown; charset=utf-8", filename="patent_draft.md")
    if fmt == "json":
        candidates = list(draft_dir.glob("*report*.json"))
        if candidates:
            return FileResponse(candidates[0], media_type="application/json", filename="patent_report.json")
        return JSONResponse(content=session["payload"])
    raise HTTPException(status_code=400, detail="Неизвестный формат экспорта")


if UI_DIR.exists():
    app.mount("/static", StaticFiles(directory=str(UI_DIR)), name="static")


@app.get("/", response_class=HTMLResponse)
def index() -> HTMLResponse:
    index_file = UI_DIR / "index.html"
    if not index_file.exists():
        return HTMLResponse("<h1>PatentForge Web UI не найден (web_ui/index.html)</h1>", status_code=500)
    return HTMLResponse(index_file.read_text(encoding="utf-8"))
