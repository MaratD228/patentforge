"""Экспорт проекта заявки в Markdown — для быстрой вычитки и диффов."""

from __future__ import annotations

from typing import List

from patentforge.draft.document import PatentDraft


def export_markdown(draft: PatentDraft) -> str:
    out: List[str] = [f"# {draft.title}", ""]

    counter = 0
    for section in draft.sections:
        out += [f"## {section.title}", ""]
        for block in section.blocks:
            if block.kind == "subheading":
                out += [f"### {block.text}", ""]
            elif block.kind == "paragraph":
                if block.numbered:
                    counter += 1
                    out += [f"[{counter:04d}] {block.text}", ""]
                else:
                    out += [block.text, ""]
            elif block.kind == "note":
                out += [f"> **Пометка.** {block.text}", ""]
            elif block.kind == "list":
                out += [f"- {item}" for item in block.items] + [""]
            elif block.kind == "structure":
                out += [f"*{block.caption}*: `{block.smiles}`", ""]
            elif block.kind == "table" and block.table:
                t = block.table
                out += [f"**{t.caption}**", ""]
                # В Markdown картинок нет, поэтому колонка структур
                # печатается строкой SMILES с честной подписью.
                headers = list(t.headers)
                if t.structure_column is not None and t.structure_column < len(headers):
                    headers[t.structure_column] += " (SMILES)"
                out += ["| " + " | ".join(headers) + " |"]
                out += ["|" + "|".join(["---"] * len(headers)) + "|"]
                for row in t.rows:
                    out += ["| " + " | ".join(row) + " |"]
                out += [""]
                if t.note:
                    out += [f"_{t.note}_", ""]

    out += ["## CLAIMS", ""]
    formula_smiles = next(
        (
            block.smiles
            for section in draft.sections
            for block in section.blocks
            if block.kind == "structure" and "Formula (I)" in (block.caption or "")
        ),
        "",
    )
    wherein = "wherein:" if draft.language == "en" else "где:"
    for claim in draft.claims:
        text = f"{claim.number}. {claim.text}"
        if formula_smiles and claim.number == 1 and wherein in text:
            head, tail = text.split(wherein, 1)
            out += [head.rstrip(), "", f"*Formula (I)*: `{formula_smiles}`", "", f"{wherein}{tail}", ""]
            continue
        out += [text, ""]
        for caption, smiles in claim.structures:
            out += [f"*{caption}*: `{smiles}`", ""]
    # Реферат — последним листом, как в поданной заявке (Правило 8 РСТ).
    if draft.abstract:
        out += [
            "## " + ("ABSTRACT" if draft.language == "en" else "РЕФЕРАТ"),
            "",
            draft.abstract,
            "",
        ]
    return "\n".join(out)
