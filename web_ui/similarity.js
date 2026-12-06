(() => {
  "use strict";
  const get = (id) => document.getElementById(id);
  const number = new Intl.NumberFormat("ru-RU", {maximumFractionDigits: 3});
  const percent = new Intl.NumberFormat("ru-RU", {style: "percent", maximumFractionDigits: 1});
  let current;

  function add(container, tag, text) {
    const node = document.createElement(tag);
    node.textContent = text;
    container.append(node);
    return node;
  }

  function showText(output, value) {
    add(output, "p", `Сходство — ${number.format(value.score)} из 1 (${percent.format(value.score)}).`);
    add(output, "p", `Общих слов и числовых записей — ${value.shared_terms}. Уникальных в каждом тексте — ${value.draft_terms} в DOCX и ${value.reference_terms} в образце.`);
  }

  async function submit(event) {
    event.preventDefault();
    if (!current) return;
    const project = current;
    const form = event.currentTarget;
    const button = form.querySelector('button[type="submit"]');
    const output = get("similarity-text-result");
    output.textContent = "Считаем…";
    button.disabled = true;
    try {
      const fields = new FormData(form);
      fields.set("revision", project.review.revision);
      const address = `./api/projects/${encodeURIComponent(project.project_id)}/review/text-similarity`;
      const response = await fetch(address, { method: "POST", body: fields });
      const value = await response.json();
      if (project !== current) return;
      if (!response.ok) throw new Error(typeof value.detail === "string" ? value.detail : "Проверьте введённые данные.");
      output.replaceChildren();
      showText(output, value);
    } catch (error) {
      if (project === current) output.textContent = error.message || "Не удалось выполнить расчёт.";
    } finally {
      if (project === current) button.disabled = false;
    }
  }

  function renderSources(project) {
    const host = get("similarity-sources");
    if (!host) return;
    host.replaceChildren();
    const data = project.source_similarity || {};
    const files = data["файлы"] || [];
    if (!files.length) return;
    add(host, "h3", "Сходство исходных файлов с заявкой");
    add(host, "p", data["метод"] || "");
    const table = document.createElement("table");
    const head = table.insertRow();
    ["Исходный файл", "С заявкой", "Ближайший раздел", "С разделом", "Общие термины"]
      .forEach((title) => { const th = document.createElement("th"); th.textContent = title; head.append(th); });
    files.forEach((item) => {
      const row = table.insertRow();
      [
        item["файл"],
        number.format(item["сходство_с_заявкой"]),
        item["ближайший_раздел"] || "—",
        number.format(item["сходство_с_разделом"]),
        (item["общие_термины"] || []).slice(0, 6).join(", "),
      ].forEach((value) => { row.insertCell().textContent = value; });
    });
    host.append(table);
    const weak = data["слабо_отражены"] || [];
    if (weak.length) {
      add(host, "p", `Слабо отражены в тексте: ${weak.join(", ")}. Проверьте, не потеряны ли данные.`);
    }
    const empty = data["без_текста"] || [];
    if (empty.length) {
      add(host, "p", `Без извлекаемого текста (сравнивать нечего): ${empty.join(", ")}.`);
    }
  }

  function render(project) {
    current = project;
    renderSources(project);
    const form = get("similarity-text-form");
    form.reset();
    form.querySelector('button[type="submit"]').disabled = false;
    get("similarity-text-result").replaceChildren();
  }

  window.PatentForgeSimilarity = {render};
  document.addEventListener("DOMContentLoaded", () => {
    get("similarity-text-form").addEventListener("submit", submit);
  });
})();
