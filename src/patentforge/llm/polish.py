"""Необязательная языковая правка через LLM.

Важно: LLM здесь не генерирует содержание и не достаёт факты. Он получает уже
собранный по правилам английский текст и только приводит его к гладкому
патентному стилю. После правки выполняется проверка: все числа, выходы и
массы из исходного фрагмента обязаны присутствовать в результате. Если хотя бы
одно число потерялось или появилось новое, правка отклоняется и остаётся
исходный вариант. Поэтому LLM не может «дорисовать» данные.

Пайплайн работает полностью без этого модуля и без ключей.
"""

from __future__ import annotations

import os
import re
from dataclasses import dataclass, field
from typing import Dict, List, Optional

SYSTEM_PROMPT = (
    "You are a patent attorney's language editor. You will receive an English draft of an "
    "experimental procedure for a patent application. Rewrite it in formal, impersonal patent "
    "style (past passive voice). Obey these rules strictly:\n"
    "1. Do NOT add, remove or change any number, quantity, yield, temperature, time, mass, "
    "volume, chemical name, reagent or analytical value.\n"
    "2. Do NOT add any statement that is not already present in the input.\n"
    "3. If a fragment of the input is not in English, translate it faithfully without inventing "
    "detail; if you cannot determine the meaning, leave it unchanged.\n"
    "4. Return only the rewritten text, with no preamble and no commentary."
)

_NUMBER = re.compile(r"\d+(?:[.,]\d+)?")


@dataclass
class PolishResult:
    """Результат правки с указанием, принята ли она."""

    text: str
    accepted: bool
    reason: str = ""
    provider: str = ""
    lost_numbers: List[str] = field(default_factory=list)
    added_numbers: List[str] = field(default_factory=list)


def _numbers(text: str) -> Dict[str, int]:
    counts: Dict[str, int] = {}
    for m in _NUMBER.finditer(text or ""):
        key = m.group(0).replace(",", ".")
        counts[key] = counts.get(key, 0) + 1
    return counts


def verify_numbers_preserved(original: str, candidate: str) -> PolishResult:
    """Проверяет, что правка не изменила ни одного числа."""
    before = _numbers(original)
    after = _numbers(candidate)
    lost = [k for k, v in before.items() if after.get(k, 0) < v]
    added = [k for k, v in after.items() if before.get(k, 0) < v]
    if lost or added:
        return PolishResult(
            text=original,
            accepted=False,
            reason="Правка отклонена: набор чисел изменился.",
            lost_numbers=sorted(lost),
            added_numbers=sorted(added),
        )
    return PolishResult(text=candidate, accepted=True)


def available_providers() -> List[str]:
    """Провайдеры, для которых есть ключ в окружении."""
    out: List[str] = []
    if os.getenv("OPENAI_API_KEY"):
        out.append("openai")
    if os.getenv("ANTHROPIC_API_KEY"):
        out.append("anthropic")
    return out


def _call_openai(text: str, model: str, base_url: Optional[str]) -> str:
    from openai import OpenAI

    client = OpenAI(api_key=os.environ["OPENAI_API_KEY"], base_url=base_url or None)
    resp = client.chat.completions.create(
        model=model,
        messages=[
            {"role": "system", "content": SYSTEM_PROMPT},
            {"role": "user", "content": text},
        ],
        temperature=0.0,
    )
    return (resp.choices[0].message.content or "").strip()


def _call_anthropic(text: str, model: str) -> str:
    import anthropic

    client = anthropic.Anthropic(api_key=os.environ["ANTHROPIC_API_KEY"])
    resp = client.messages.create(
        model=model,
        max_tokens=4096,
        system=SYSTEM_PROMPT,
        messages=[{"role": "user", "content": text}],
        temperature=0.0,
    )
    parts = [b.text for b in resp.content if getattr(b, "type", "") == "text"]
    return "\n".join(parts).strip()


def polish_text(
    text: str,
    provider: str = "auto",
    model: Optional[str] = None,
    base_url: Optional[str] = None,
) -> PolishResult:
    """Правит язык фрагмента через LLM и проверяет сохранность чисел."""
    if not text.strip():
        return PolishResult(text=text, accepted=False, reason="Пустой текст.")

    chosen = provider
    if provider == "auto":
        found = available_providers()
        if not found:
            return PolishResult(
                text=text,
                accepted=False,
                reason="Нет ключей API (OPENAI_API_KEY или ANTHROPIC_API_KEY): "
                "использован текст, собранный по правилам.",
            )
        chosen = found[0]

    try:
        if chosen == "openai":
            candidate = _call_openai(text, model or "gpt-4o-mini", base_url)
        elif chosen == "anthropic":
            candidate = _call_anthropic(text, model or "claude-sonnet-5-5")
        else:
            return PolishResult(text=text, accepted=False, reason=f"Неизвестный провайдер: {chosen}")
    except Exception as exc:  # noqa: BLE001
        return PolishResult(text=text, accepted=False, reason=f"Ошибка вызова LLM: {exc}")

    result = verify_numbers_preserved(text, candidate)
    result.provider = chosen
    if result.accepted:
        result.reason = "Правка принята: все числа сохранены."
    return result
