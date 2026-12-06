(() => {
  "use strict";
  const get = (id) => document.getElementById(id);
  const number = new Intl.NumberFormat("ru-RU", {maximumFractionDigits: 1});
  let current;
  let edits;
  let decisions;
  let limit;
  let activeMs;
  let lastAction;

  function add(parent, tag, text, cls) {
    const node = document.createElement(tag);
    if (text) node.textContent = text;
    if (cls) node.className = cls;
    parent.append(node);
    return node;
  }

  function showTime() {
    get("edit-review-time").textContent = lastAction === null && activeMs === 0 ?
      "Активное время вычитки ещё не измерялось." :
      `Активная вычитка в приложении — ${number.format(activeMs / 1000)} с.`;
  }

  function interaction() {
    if (!current || document.hidden) return;
    const now = performance.now();
    if (lastAction !== null && now - lastAction <= 30000) activeMs += now - lastAction;
    lastAction = now;
    showTime();
  }

  function reviewedSummary() {
    const items = current.review.items;
    const pending = items.filter((item) => !decisions.has(item.id));
    const without = pending.filter((item) => !item.evidence.length).length;
    const similar = pending.filter((item) => item.status === "Найден похожий фрагмент").length;
    const rejected = [...decisions.values()].filter((status) => status === "unsupported").length;
    const approved = [...decisions.values()].filter((status) => status === "confirmed").length;
    get("edit-review-counts").textContent = `Проверяемых фрагментов — ${items.length}. Без найденного источника — ${without}. С похожим источником для сверки — ${similar}. Отмечено вами: подтверждено — ${approved}, без подтверждения — ${rejected}.`;
    get("edit-review-download").disabled = edits.size === 0;
  }

  function renderItems() {
    const filter = get("edit-review-filter").value;
    const list = get("edit-review-items");
    list.replaceChildren();
    const items = current.review.items.filter(({id}) => filter === "all" ||
      (filter === "checked" ? decisions.has(id) : !decisions.has(id)));
    for (const item of items.slice(0, limit)) {
      const row = add(list, "details", "", "disclosure");
      const originalLabel = item.text.match(/^(\[\d+\]|\d+\.)/)?.[0] || "";
      const decision = decisions.get(item.id);
      const status = decision === "confirmed" ? "Подтверждено" : decision === "unsupported" ?
        "Нет подтверждения" : decision === "check" ? "Требует проверки" : item.status;
      add(row, "summary", `${originalLabel} ${status} · ${item.text.slice(originalLabel.length, originalLabel.length + 84).trim()}`);
      add(row, "p", item.text);
      for (const hit of item.evidence) {
        add(row, "p", hit.source, "field-hint");
        add(row, "blockquote", hit.text);
      }
      const controls = add(row, "div", "", "btn-row");
      for (const [key,label] of [["confirmed","Подтверждено"], ["check","Требует проверки"], ["unsupported","Нет подтверждения"], ["","Снять отметку"]]) {
        const button = add(controls, "button", label, "btn btn-quiet btn-sm");
        button.type = "button";
        button.setAttribute("aria-pressed", String(key ? decision === key : !decision));
        button.addEventListener("click", () => {
          if (key) decisions.set(item.id, key);
          else decisions.delete(item.id);
          reviewedSummary();
          renderItems();
          const restored = [...list.children].find((entry) => entry.dataset.reviewId == item.id);
          if (restored) {
            restored.open = true;
            restored.querySelector("summary").focus();
          } else {
            get("edit-review-filter").focus();
          }
        });
      }
      row.dataset.reviewId = item.id;
      const edit = add(row, "div", "", "field");
      const label = add(edit, "label", "Исправленный текст");
      const textarea = add(edit, "textarea");
      textarea.id = `edit-review-${item.id}`;
      label.htmlFor = textarea.id;
      textarea.value = edits.get(item.id) ?? item.text;
      textarea.rows = 4;
      textarea.addEventListener("input", () => {
        if (textarea.value === item.text) edits.delete(item.id);
        else edits.set(item.id, textarea.value);
        if (decisions.delete(item.id)) {
          row.querySelector("summary").textContent = `${originalLabel} Изменено · проверьте снова`;
          for (const button of controls.children) button.setAttribute("aria-pressed", String(button.textContent === "Снять отметку"));
        }
        reviewedSummary();
      });
    }
    get("edit-review-more").hidden = items.length <= limit;
    if (!items.length) add(list, "p", "В этой группе нет фрагментов.");
  }

  async function send(project, suffix, body) {
    const response = await fetch(`./api/projects/${encodeURIComponent(project.project_id)}/review/${suffix}`, {
      method: "POST",
      headers: {"Content-Type": "application/json"},
      body: JSON.stringify({revision: project.review.revision, ...body}),
    });
    if (!response.ok) {
      const value = await response.json().catch(() => ({}));
      throw new Error(typeof value.detail === "string" ? value.detail : "Не удалось выполнить проверку. Проверьте данные.");
    }
    return response;
  }

  function showReference(audit, result, message, label = "") {
    for (const [key,title] of [["links","Связи подтверждены в DOCX по эталону"], ["facts","Измерения перенесены в DOCX по эталону"]]) {
      const [matched,total] = audit.counts[key];
      add(result, "p", total ? `${title} — ${matched} из ${total} (${number.format(100 * matched / total)} %).` :
        `${title} — эталон не содержит таких записей.`);
    }
    if (audit.differences.length) {
      add(result, "h3", `Расхождения · ${audit.differences.length}`);
      const list = add(result, "ul");
      for (const entry of audit.differences) add(list, "li", entry.join(" · "));
    }
    message.textContent = label ? label + ". " + audit.note : audit.note;
  }

  async function compareWord(event) {
    event.preventDefault();
    const project = current;
    const output = get("edit-word-result");
    const status = get("edit-word-status");
    output.replaceChildren();
    status.textContent = "Сравниваем файлы…";
    const button = event.submitter;
    button.disabled = true;
    const body = new FormData();
    body.append("revision", project.review.revision);
    body.append("file", get("edit-word-file").files[0]);
    try {
      const response = await fetch(`./api/projects/${encodeURIComponent(project.project_id)}/review/word-changes`, {method: "POST", body});
      const data = await response.json();
      if (current !== project) return;
      if (!response.ok) throw new Error(data.detail || "Не удалось открыть DOCX.");
      status.textContent = data.shared === 0 ?
        "Общие номера не найдены. Проверьте, что загружена версия этой заявки." :
        `Общих номеров — ${data.shared}. Изменённых или удалённых фрагментов исходника — ${data.before.length}. Добавленных или изменённых фрагментов в версии Word — ${data.after.length}.`;
      if (data.shared) {
        for (const [key, title] of [["before", "В исходном тексте"], ["after", "В версии из Word"]]) {
          if (!data[key].length) continue;
          const details = add(output, "details", "", "disclosure");
          add(details, "summary", title);
          const list = add(details, "ul");
          for (const passage of data[key]) add(list, "li", passage);
        }
      }
    } catch (error) {
      if (current === project) status.textContent = error.message;
    } finally { button.disabled = false; }
  }

  async function evaluate(event) {
    event.preventDefault();
    const project = current;
    const benchmark = get("audit-benchmark").value;
    const file = get("audit-file").files[0];
    const message = get("audit-reference-status");
    const result = get("audit-reference-result");
    const button = event.submitter;
    result.replaceChildren();
    message.textContent = "Сверяем…";
    button.disabled = true;
    try {
      if (!benchmark && !file) throw new Error("Выберите опубликованный патент или загрузите свой эталон.");
      if (!benchmark && file.size > 2_000_000) throw new Error("Размер эталона должен быть до 2 МБ.");
      const reference = benchmark ? null : JSON.parse(await file.text().then(text => text.replace(/^\uFEFF/, "")));
      const response = await send(project, "reference", {benchmark, reference});
      const audit = await response.json();
      if (current !== project) return;
      showReference(audit, result, message);
    } catch (error) {
      if (current === project) message.textContent = error instanceof SyntaxError ?
        "Файл не удалось прочитать. Проверьте формат JSON по образцу." : error.message;
    } finally { button.disabled = false; }
  }

  async function download() {
    const project = current;
    const message = get("edit-review-status");
    const button = get("edit-review-download");
    button.disabled = true;
    try {
      const response = await send(project, "docx", {edits: Object.fromEntries(edits)});
      if (current !== project) return;
      const url = URL.createObjectURL(await response.blob());
      const link = document.createElement("a");
      link.href = url;
      link.download = "patent_reviewed.docx";
      link.click();
      setTimeout(() => URL.revokeObjectURL(url), 1000);
      message.textContent = "DOCX с правками подготовлен. Метрики сборки относятся к исходному DOCX.";
    } catch (error) {
      if (current === project) message.textContent = error.message;
    } finally {
      if (current === project) button.disabled = edits.size === 0;
    }
  }

  function render(project) {
    if (current === project || !project.review) return;
    current = project;
    window.PatentForgeSimilarity.render(project);
    edits = new Map();
    decisions = new Map();
    limit = 20;
    activeMs = 0;
    lastAction = null;
    const registry = project.review.registry;
    const registryView = get("audit-registry-result");
    registryView.replaceChildren();
    add(registryView, "h3", "DOCX по реестру");
    for (const [key, title] of [
      ["structures", "Структуры в строках DOCX"],
      ["syntheses", "Примеры синтеза в DOCX"],
      ["measurements", "Измерения в таблицах DOCX"],
    ]) {
      const [matched, total] = registry[key];
      add(registryView, "p", total ? `${title} — ${matched} из ${total} (${number.format(100 * matched / total)} %).` :
        `${title} — нет ожидаемых записей.`);
    }
    if (registry.differences.length) {
      const details = add(registryView, "details", "", "disclosure");
      add(details, "summary", `Расхождения в DOCX · ${registry.differences.length}`);
      const list = add(details, "ul");
      for (const message of registry.differences) add(list, "li", message);
    }
    get("audit-reference-form").reset();
    get("audit-reference-result").replaceChildren();
    get("audit-reference-status").textContent = "";
    get("edit-review-status").textContent = "";
    get("edit-word-form").reset();
    get("edit-word-result").replaceChildren();
    get("edit-word-status").textContent = "";
    get("edit-review-filter").value = "pending";
    get("edit-review-panel").open = false;
    get("audit-reference-panel").open = Boolean(project.review.benchmark_result);
    if (project.review.benchmark_result) {
      const select = get("audit-benchmark");
      select.value = project.review.benchmark;
      showReference(project.review.benchmark_result, get("audit-reference-result"), get("audit-reference-status"),
        "Эталон подобран автоматически по структурам");
    }
    renderItems();
    reviewedSummary();
    showTime();
  }

  window.PatentForgeReview = {render};
  document.addEventListener("DOMContentLoaded", () => {
    get("audit-reference-form").addEventListener("submit", evaluate);
    get("edit-word-form").addEventListener("submit", compareWord);
    get("edit-review-download").addEventListener("click", download);
    get("edit-review-more").addEventListener("click", () => { limit += 20; renderItems(); });
    get("edit-review-filter").addEventListener("change", () => { limit = 20; renderItems(); });
    const panel = get("edit-review-panel");
    for (const formEvent of ["click", "input", "keydown"]) panel.addEventListener(formEvent, interaction, true);
    document.addEventListener("visibilitychange", () => { lastAction = null; });
    window.addEventListener("hashchange", () => { lastAction = null; });
  });
})();
