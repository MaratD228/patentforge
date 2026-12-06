/*
  PatentForge — клиент рабочего интерфейса.
  Все данные приходят от сервера (/api/projects/...). Демо-данных и
  нарисованных «на глаз» молекул здесь нет: если чего-то нет в ответе,
  интерфейс так и говорит.
*/
(() => {
  "use strict";

  // ---------- Утилиты ----------
  const $ = (sel, root = document) => root.querySelector(sel);
  const $$ = (sel, root = document) => Array.from(root.querySelectorAll(sel));

  const esc = (s) =>
    String(s ?? "")
      .replace(/&/g, "&amp;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;")
      .replace(/"/g, "&quot;");

  const nf = new Intl.NumberFormat("ru-RU", { maximumFractionDigits: 1 });
  const nfInt = new Intl.NumberFormat("ru-RU", { maximumFractionDigits: 0 });
  const fmt = (n) => (n === null || n === undefined || Number.isNaN(Number(n)) ? "—" : nf.format(Number(n)));
  const fmtInt = (n) => (n === null || n === undefined ? "—" : nfInt.format(Number(n)));

  // 1 соединение, 2 соединения, 5 соединений
  function plural(n, one, few, many) {
    const a = Math.abs(n) % 100;
    const b = a % 10;
    if (a > 10 && a < 20) return many;
    if (b > 1 && b < 5) return few;
    if (b === 1) return one;
    return many;
  }
  const count = (n, one, few, many) => `${n} ${plural(n, one, few, many)}`;

  const icon = (id, cls = "icon") => `<svg class="${cls}" aria-hidden="true"><use href="#${id}"/></svg>`;

  function debounce(fn, ms) {
    let t;
    return (...args) => {
      clearTimeout(t);
      t = setTimeout(() => fn(...args), ms);
    };
  }

  // ---------- Состояние ----------
  const state = {
    data: null, // ответ сервера
    builtAt: null,
    imgVersion: 0,
    files: [], // { file, kind: sdf|table|notes, role: auto|synth|bio }
    inventors: [],
    serverOk: false,
    previewVariant: null,
    compoundFilter: "all",
    compoundSearch: "",
    sort: { key: "number", dir: 1 },
    docQuery: "",
    docMarks: [],
    docIndex: -1,
    docHtml: "",
    pendingDocTarget: null,
  };

  const VIEWS = ["setup", "markush", "compounds", "document", "checks", "log"];
  const VARIANTS = [
    { key: "narrow", name: "Узкий", hint: "Перечень сочетаний переменных, встреченных в примерах. Каждое значение подтверждено примером, обойти формулу легко." },
    { key: "medium", name: "Средний", hint: "Значение заменяется классом (C1-C4-алкил, галоген), если класс подтверждён минимумом примеров из «Параметров расчёта»; неподтверждённые идут перечнем." },
    { key: "broad", name: "Широкий", hint: "Класс берётся шире наблюдавшегося (C1-C4-алкил → C1-C6), а в позициях кольца допускается азот там, где был только углерод. Охват наибольший, часть значений ничем не подтверждена." },
  ];
  const variantName = (k) => (VARIANTS.find((v) => v.key === k) || { name: k }).name;

  // ---------- Уведомления ----------
  function toast(message, { type = "info", timeout } = {}) {
    const box = $("#toasts");
    const el = document.createElement("div");
    el.className = `toast${type === "error" ? " toast-error" : ""}`;
    el.setAttribute("role", type === "error" ? "alert" : "status");
    el.innerHTML = `${type === "error" ? icon("i-error") : ""}<p>${esc(message)}</p>
      <button type="button" aria-label="Закрыть уведомление">${icon("i-close")}</button>`;
    el.querySelector("button").addEventListener("click", () => el.remove());
    box.appendChild(el);
    // Ошибки висят, пока их не закроют: их нужно успеть прочитать
    const ms = timeout ?? (type === "error" ? 0 : 5000);
    if (ms) setTimeout(() => el.remove(), ms);
  }

  // ---------- Навигация ----------
  function currentView() {
    const h = location.hash.replace("#", "");
    return VIEWS.includes(h) ? h : "setup";
  }

  function showView(name, { focus = false } = {}) {
    $$(".view").forEach((v) => (v.hidden = v.dataset.view !== name));
    $$(".sidenav a").forEach((a) => {
      if (a.dataset.view === name) a.setAttribute("aria-current", "page");
      else a.removeAttribute("aria-current");
    });
    if (focus) {
      const h1 = $(`#view-${name} h1`);
      if (h1) {
        h1.setAttribute("tabindex", "-1");
        h1.focus({ preventScroll: true });
      }
      window.scrollTo({ top: 0 });
    }
    if (name === "document" && state.pendingDocTarget) {
      const id = state.pendingDocTarget;
      state.pendingDocTarget = null;
      requestAnimationFrame(() => scrollToDocAnchor(id));
    }
  }

  function go(name) {
    if (location.hash === `#${name}`) showView(name, { focus: true });
    else location.hash = name;
  }

  // ---------- Сервер ----------
  async function checkHealth() {
    const box = $("#server-status");
    const txt = $("#server-status-text");
    try {
      const res = await fetch("./api/health", { cache: "no-store" });
      if (res.status === 401) {
        state.serverOk = false;
        box.dataset.state = "bad";
        txt.textContent = "Требуется вход";
        toast("Интерфейс закрыт паролем. Обновите страницу и введите логин и пароль.", { type: "error" });
        updateRunControls();
        return;
      }
      if (!res.ok) throw new Error(`HTTP ${res.status}`);
      const h = await res.json();
      state.serverOk = !!h.patentforge_available;
      box.dataset.state = state.serverOk ? "ok" : "bad";
      txt.textContent = state.serverOk ? "Сервер готов" : "Сервер не готов к работе";
      if (!state.serverOk) {
        toast(
          "Сервер отвечает, но не может собирать заявки: не удалось загрузить расчётное ядро. " +
            "Это настройка сервера, не ваши данные — сообщите администратору.",
          { type: "error" }
        );
        // Техническая причина нужна тому, кто поднимает сервер, а не тому, кто
        // работает с интерфейсом: раньше текст исключения Python выводился
        // пользователю прямо в уведомлении.
        if (h.import_error) console.error("PatentForge: ядро не загрузилось —", h.import_error);
      }
    } catch (err) {
      // Раньше любая ошибка внутри этого блока показывалась как «Сервер не
      // отвечает» — в том числе ошибка в самом интерфейсе. Это сбивало с толку:
      // сервер при этом работал.
      state.serverOk = false;
      box.dataset.state = "bad";
      const offline = err instanceof TypeError;
      txt.textContent = offline ? "Нет связи с сервером" : "Ошибка интерфейса";
      if (!offline) {
        toast("Страница загрузилась не полностью. Обновите её с очисткой кэша: Ctrl+Shift+R.", { type: "error" });
        console.error("PatentForge: сбой при проверке сервера —", err);
      }
    }
    updateRunControls();
  }

  async function readError(res) {
    try {
      const body = await res.json();
      const d = body.detail;
      if (typeof d === "string") return d;
      if (Array.isArray(d)) return d.map((x) => x.msg || JSON.stringify(x)).join("; ");
      return JSON.stringify(body);
    } catch {
      return `Сервер ответил кодом ${res.status}`;
    }
  }

  // ---------- Файлы ----------
  const EXT = {
    sdf: ["sdf", "sd", "mol"],
    table: ["xlsx", "xlsm", "csv", "tsv"],
    notes: ["docx", "md", "txt"],
  };
  const KIND_NAME = { sdf: "Структуры", table: "Таблица", notes: "Записка" };

  function kindOf(name) {
    const ext = name.split(".").pop().toLowerCase();
    return Object.keys(EXT).find((k) => EXT[k].includes(ext)) || null;
  }

  function addFiles(list) {
    const skipped = [];
    for (const f of list) {
      const kind = kindOf(f.name);
      if (!kind) {
        skipped.push(f.name);
        continue;
      }
      if (state.files.some((x) => x.file.name === f.name && x.file.size === f.size)) continue;
      state.files.push({ file: f, kind, role: "auto" });
    }
    if (skipped.length) {
      toast(`Не подходит по типу и пропущено: ${skipped.join(", ")}. Нужны .sdf, .mol, .xlsx, .csv, .tsv, .docx, .md или .txt.`, { type: "error" });
    }
    renderFiles();
  }

  function renderFiles() {
    const by = (k) => state.files.filter((f) => f.kind === k);
    const rows = [
      { k: "sdf", title: "Структуры, SDF", need: "обязательно" },
      { k: "table", title: "Результаты испытаний", need: "по желанию" },
      { k: "notes", title: "Записки химика и биолога", need: "по желанию" },
    ];
    $("#inputs-checklist").innerHTML = rows
      .map(({ k, title, need }) => {
        const n = by(k).length;
        return `<li class="${n ? "is-done" : ""}">${icon(n ? "i-check" : "i-info")}
          <div><strong>${title}</strong><span>${n ? count(n, "файл", "файла", "файлов") : `не добавлено, ${need}`}</span></div></li>`;
      })
      .join("");

    $("#file-list").innerHTML = state.files
      .map((f, i) => {
        const role =
          f.kind === "notes"
            ? `<label class="visually-hidden" for="role-${i}">Что в записке ${esc(f.file.name)}</label>
               <select id="role-${i}" data-role="${i}">
                 <option value="auto" ${f.role === "auto" ? "selected" : ""}>Определить по имени</option>
                 <option value="synth" ${f.role === "synth" ? "selected" : ""}>Методики синтеза</option>
                 <option value="bio" ${f.role === "bio" ? "selected" : ""}>Биологические испытания</option>
               </select>`
            : "";
        return `<li><span class="file-kind">${KIND_NAME[f.kind]}</span>
          <span class="file-name" title="${esc(f.file.name)}">${esc(f.file.name)}</span>${role}
          <button type="button" class="btn btn-quiet btn-sm btn-icon" data-remove="${i}" aria-label="Убрать ${esc(f.file.name)}">${icon("i-close")}</button></li>`;
      })
      .join("");
    updateRunControls();
  }

  function updateRunControls() {
    const hasSdf = state.files.some((f) => f.kind === "sdf");
    const folder = $("#folder-path").value.trim();
    const scaleOk = !scaleError();
    const hint = $("#run-hint");
    // Две панели независимы: верхняя собирает из папки на сервере, нижняя —
    // из загруженных файлов. Путь из верхней панели нижнюю кнопку не включает.
    let reason = "";
    if (!state.serverOk) reason = "Сервер недоступен, собрать проект сейчас нельзя.";
    else if (!scaleOk) reason = "Исправьте границы категорий активности.";
    else if (!hasSdf) reason = state.files.length ? "Среди файлов нет SDF со структурами." : "Добавьте хотя бы один SDF со структурами.";
    hint.textContent = reason || `Готово к сборке: ${count(state.files.length, "файл", "файла", "файлов")}.`;
    $("#run-files").disabled = !!reason;
    $("#run-case").disabled = !state.serverOk || !folder || !scaleOk;
    $("#check-folder").disabled = !state.serverOk || !folder;
  }

  // ---------- Шкала активности ----------
  const DEFAULT_BOUNDS = [50, 1000, 10000];

  function bounds() {
    return [1, 2, 3].map((i) => parseFloat($(`#bound-${i}`).value));
  }

  function scaleError() {
    const b = bounds();
    if (b.some((x) => !Number.isFinite(x) || x <= 0)) return "Границы должны быть положительными числами.";
    if (!(b[0] < b[1] && b[1] < b[2])) return "Каждая следующая граница должна быть больше предыдущей.";
    return "";
  }

  function renderScale() {
    const err = scaleError();
    const errBox = $("#scale-error");
    errBox.hidden = !err;
    errBox.textContent = err;
    [1, 2, 3].forEach((i) => $(`#bound-${i}`).setAttribute("aria-invalid", err ? "true" : "false"));
    const b = bounds().map((x) => (Number.isFinite(x) ? fmt(x) : "?"));
    $("#scale-strip").innerHTML = `
      <div class="cat-a"><b>A</b><small>≤ ${b[0]}</small></div>
      <div class="cat-b"><b>B</b><small>${b[0]}–${b[1]}</small></div>
      <div class="cat-c"><b>C</b><small>${b[1]}–${b[2]}</small></div>
      <div class="cat-d"><b>D</b><small>&gt; ${b[2]}</small></div>`;
    updateRunControls();
  }

  // ---------- Параметры ----------
  function params() {
    return {
      variant: $('input[name="variant"]:checked').value,
      language: $('input[name="language"]:checked').value,
      order: $("#order").value,
      bounds: bounds().join(", "),
      min_examples_for_class: parseInt($("#min-examples").value, 10) || 2,
      applicant: $("#applicant").value.trim(),
      inventors: state.inventors.slice(),
      title: $("#title").value.trim(),
      translate_procedures: $("#chk-translate").checked,
      include_appendix: $("#chk-appendix").checked,
      include_structures: $("#chk-structures").checked,
      validity_samples: parseInt($("#validity-samples").value, 10) || 400,
      mcs_timeout: parseInt($("#mcs-timeout").value, 10) || 120,
      llm_polish: false,
    };
  }

  function renderVariantHint() {
    const k = $('input[name="variant"]:checked').value;
    $("#variant-hint").textContent = VARIANTS.find((v) => v.key === k).hint;
  }

  function renderInventors() {
    $("#inventors-chips").innerHTML = state.inventors
      .map((n, i) => `<li class="chip">${esc(n)}<button type="button" data-inv="${i}" aria-label="Убрать автора ${esc(n)}">${icon("i-close")}</button></li>`)
      .join("");
  }

  // ---------- Сборка ----------
  let busyTimer = null;

  function busyStart(title) {
    const dlg = $("#busy-dialog");
    $("#busy-title").textContent = title;
    const t0 = Date.now();
    const tick = () => {
      const s = Math.floor((Date.now() - t0) / 1000);
      $("#busy-time").textContent = `Прошло ${Math.floor(s / 60)}:${String(s % 60).padStart(2, "0")}`;
    };
    tick();
    busyTimer = setInterval(tick, 1000);
    if (!dlg.open) dlg.showModal();
  }

  function busyEnd() {
    clearInterval(busyTimer);
    const dlg = $("#busy-dialog");
    if (dlg.open) dlg.close();
  }

  async function build({ useCase }) {
    if (scaleError()) {
      renderScale();
      return;
    }
    const p = params();
    const fd = new FormData();
    const roles = {};
    if (!useCase) {
      state.files.forEach((f) => {
        fd.append("files", f.file);
        if (f.kind === "notes") roles[f.file.name] = f.role;
      });
    }
    fd.append("file_roles", JSON.stringify(roles));
    fd.append("folder_path", useCase ? $("#folder-path").value.trim() : "");
    Object.entries(p).forEach(([k, v]) => fd.append(k, Array.isArray(v) ? JSON.stringify(v) : String(v)));

    busyStart("Собираю проект заявки");
    try {
      const res = await fetch("./api/projects/analyze", { method: "POST", body: fd });
      if (!res.ok) throw new Error(await readError(res));
      const data = await res.json();
      acceptData(data);
      go("markush");
      toast(`Проект собран: ${count(data.summary.compounds_count, "соединение", "соединения", "соединений")}, ${count(data.summary.claims_count, "пункт", "пункта", "пунктов")} формулы.`);
    } catch (err) {
      toast(networkMessage(err), { type: "error" });
    } finally {
      busyEnd();
    }
  }

  async function applyVariant(key) {
    if (!state.data) return;
    const p = { ...state.data.params, variant: key };
    delete p.folder_path;
    delete p.uploaded_files;
    busyStart(`Пересобираю заявку под вариант «${variantName(key)}»`);
    try {
      const res = await fetch(`./api/projects/${state.data.project_id}/recalculate`, {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify(p),
      });
      if (!res.ok) throw new Error(await readError(res));
      const data = await res.json();
      acceptData(data);
      const radio = $(`input[name="variant"][value="${key}"]`);
      if (radio) radio.checked = true;
      renderVariantHint();
      toast(`Пункт 1 и текст заявки теперь построены на варианте «${variantName(key)}».`);
    } catch (err) {
      toast(networkMessage(err), { type: "error" });
    } finally {
      busyEnd();
    }
  }

  // ---------- Проверка папки на сервере ----------
  async function checkFolder() {
    const path = $("#folder-path").value.trim();
    const out = $("#folder-check");
    if (!path) {
      out.textContent = "";
      out.removeAttribute("data-state");
      return;
    }
    const btn = $("#check-folder");
    btn.disabled = true;
    out.dataset.state = "";
    out.textContent = "Проверяю папку…";
    try {
      const res = await fetch(`./api/folder/inspect?path=${encodeURIComponent(path)}`, { cache: "no-store" });
      if (!res.ok) throw new Error(await readError(res));
      const r = await res.json();
      const f = r.found || {};
      const parts = [
        count((f.structures || []).length, "файл", "файла", "файлов") + " со структурами",
        count((f.tables || []).length, "таблица", "таблицы", "таблиц"),
        count((f.notes || []).length, "записка", "записки", "записок"),
      ];
      out.dataset.state = r.ok ? "ok" : "bad";
      out.textContent = r.ok
        ? `Папка найдена: ${parts.join(", ")}. Можно собирать.`
        : `${r.reason}${f.structures ? ` Найдено: ${parts.join(", ")}.` : ""}`;
    } catch (err) {
      out.dataset.state = "bad";
      out.textContent = networkMessage(err);
    } finally {
      btn.disabled = !$("#folder-path").value.trim();
    }
  }

  function networkMessage(err) {
    // «uvicorn» и «SSH-туннель» — слова для того, кто поднимает сервер.
    if (err instanceof TypeError) return "Нет связи с сервером. Проверьте подключение и обновите страницу.";
    return err.message || "Не удалось выполнить запрос.";
  }

  function acceptData(data) {
    state.data = data;
    resetManualReview();
    state.builtAt = new Date();
    state.imgVersion += 1;
    state.previewVariant = data.markush?.active_variant || data.params?.variant || "medium";
    state.docQuery = "";
    $("#doc-search").value = "";
    document.body.classList.add("is-built");
    renderAll();
  }

  // ---------- Экспорт ----------
  async function exportFile(fmtKey) {
    if (!state.data) return;
    const url = state.data.document?.exports?.[fmtKey] || `./api/projects/${state.data.project_id}/export/${fmtKey}`;
    try {
      const res = await fetch(url);
      if (!res.ok) throw new Error(await readError(res));
      const blob = await res.blob();
      const cd = res.headers.get("Content-Disposition") || "";
      const m = cd.match(/filename\*=UTF-8''([^;]+)|filename="?([^";]+)"?/i);
      const name = m ? decodeURIComponent(m[1] || m[2]) : `patent_draft.${fmtKey}`;
      const a = document.createElement("a");
      a.href = URL.createObjectURL(blob);
      a.download = name;
      document.body.appendChild(a);
      a.click();
      a.remove();
      setTimeout(() => URL.revokeObjectURL(a.href), 1000);
    } catch (err) {
      const msg = networkMessage(err);
      toast(/не найден|not found/i.test(msg) ? `${msg}. Похоже, сервер перезапускался: соберите проект заново.` : msg, { type: "error" });
    }
  }

  function setMenu(open) {
    const btn = $("#export-more");
    const menu = $("#export-menu");
    btn.setAttribute("aria-expanded", String(open));
    menu.hidden = !open;
    if (open) menu.querySelector("button").focus();
  }

  // ---------- Рендер: шапка и навигация ----------
  function docTitle() {
    const md = state.data?.document?.markdown || "";
    const m = md.match(/^#\s+(.+)$/m);
    return m ? m[1].trim() : "Проект заявки";
  }

  function renderTopbar() {
    const d = state.data;
    const built = !!d;
    $("#export-docx").disabled = !built;
    $("#export-more").disabled = !built;
    if (!built) return;
    const s = d.summary;
    const time = state.builtAt.toLocaleTimeString("ru-RU", { hour: "2-digit", minute: "2-digit" });
    $("#project-state").innerHTML = `<strong>${esc(docTitle())}</strong>, собран в ${time}`;
    $("#project-state").title = docTitle();

    const link = $("#issues-link");
    const parts = [];
    if (s.errors_count) parts.push(`<span class="is-err">${icon("i-error")}</span>${count(s.errors_count, "ошибка", "ошибки", "ошибок")}`);
    if (s.warnings_count) parts.push(`<span class="is-warn">${icon("i-alert")}</span>${count(s.warnings_count, "предупреждение", "предупреждения", "предупреждений")}`);
    if (!parts.length) parts.push(`${icon("i-check")}Проверки пройдены`);
    link.innerHTML = parts.join("&ensp;");
    link.hidden = false;

    $("#nav-compounds").textContent = d.compounds.length;
    const n = (d.validation?.issues || []).length + (d.validation?.claim_problems || []).length;
    $("#nav-checks").textContent = n || "";
  }

  function renderEmptyStates() {
    $$(".needs-project").forEach((el) => {
      el.innerHTML = `<div class="empty"><h2>Проект ещё не собран</h2>
        <p>Загрузите исходные материалы или укажите папку с ними на сервере, затем нажмите «Собрать».</p>
        <a class="btn btn-primary" href="#setup">К исходным материалам</a></div>`;
    });
  }

  // ---------- Рендер: формула (I) ----------
  function variantDefs(v) {
    const lang = state.data.params?.language === "ru" ? "ru" : "en";
    return (lang === "ru" ? v.definitions_ru : v.definitions_en) || v.definitions_en || [];
  }

  function showMetrics(selector, title, rows) {
    const panel = $(selector);
    panel.innerHTML = `<h2>${esc(title)}</h2><div class="table-wrap"><table class="data-table">
      <thead><tr><th>Показатель</th><th>Результат</th><th>Что это значит</th></tr></thead>
      <tbody>${rows.map(([name, value, note]) => `<tr><th scope="row">${esc(name)}</th><td>${esc(value)}</td><td>${esc(note)}</td></tr>`).join("")}</tbody>
    </table></div>`;
  }

  function renderMarkush() {
    const m = state.data.markush;
    const active = m.active_variant || "medium";
    const sel = state.previewVariant || active;
    const vs = m.variants || {};
    showMetrics("#variant-metrics", "Показатели формулы · " + variantName(sel), vs[sel]?.explanations || []);

    $("#markush-lead").textContent = `Общая формула построена по максимальной общей подструктуре соединений (${m.mcs_atoms} атомов). Сейчас в пункт 1 заявки входит вариант «${variantName(active)}».`;

    // Рисунок и машинная запись
    const v = state.imgVersion;
    $("#formula-stage").innerHTML = m.image_url
      ? `<img src="${esc(m.image_url)}?v=${v}" width="900" height="520" alt="Формула (I): общий каркас с переменными атомами X1–X10 и заместителями R1–R3" />`
      : `<p class="muted">Рисунок формулы не построен: RDKit не смог отрисовать запись.</p>`;
    $("#formula-cxsmiles").textContent = m.formula_smiles || "—";
    const png = $("#download-formula-png");
    if (m.image_url) {
      png.href = `${m.image_url}?v=${v}`;
      png.hidden = false;
    } else png.hidden = true;

    // Таблица сравнения
    const keys = VARIANTS.map((x) => x.key).filter((k) => vs[k]);
    const cell = (k, html, tone = "") => `<td class="${k === sel ? "is-selected" : ""} ${tone}">${html}</td>`;
    const validityTone = (p) => (p === null || p === undefined ? "" : p >= 70 ? "tone-good" : p >= 25 ? "tone-warn" : "tone-bad");
    const rows = [
      {
        th: "Покрытие примеров",
        small: "Сколько соединений из заявки описывает пункт 1.",
        td: (x) => [`${x.coverage_matched} из ${x.coverage_total}`, ""],
      },
      {
        th: "Размер химического пространства",
        small: "Сколько разных структур охватывает формула.",
        td: (x) => [fmtInt(x.space_size), ""],
      },
      {
        th: "Структур на один пример",
        small: "Чем больше, тем труднее доказать, что охват подкреплён данными.",
        td: (x) => [fmtInt(x.space_per_example), x.space_per_example > 1000 ? "tone-warn" : ""],
      },
      {
        th: "Значения без примера",
        small: "Заявленные значения переменных, которых нет ни у одного соединения.",
        td: (x) => [`${x.empty_count} из ${x.support_total}`, x.empty_count ? "tone-warn" : "tone-good"],
      },
      {
        th: "Химическая валидность",
        small: "Доля случайных комбинаций, из которых RDKit собрал корректную молекулу.",
        td: (x) => [x.validity_pct === null || x.validity_pct === undefined ? "—" : `${fmt(x.validity_pct)} %`, validityTone(x.validity_pct)],
      },
    ];
    $("#variant-table").innerHTML = `
      <caption class="visually-hidden">Сравнение трёх вариантов формулы Маркуша</caption>
      <thead><tr><td></td>${keys
        .map(
          (k) => `<th scope="col" class="${k === sel ? "is-selected" : ""}">
            <button type="button" class="variant-pick" data-variant="${k}" aria-pressed="${k === sel}">
              ${variantName(k)}<small class="${k === active ? "in-doc" : ""}">${k === active ? "в заявке" : "&nbsp;"}</small>
            </button></th>`
        )
        .join("")}</tr></thead>
      <tbody>${rows
        .map(
          (r) => `<tr><th scope="row">${r.th}<small>${r.small}</small></th>${keys
            .map((k) => {
              const [html, tone] = r.td(vs[k]);
              return cell(k, html, tone);
            })
            .join("")}</tr>`
        )
        .join("")}</tbody>`;

    const applyRow = $("#apply-row");
    applyRow.hidden = sel === active;
    if (sel !== active) {
      $("#apply-text").textContent = `Вы смотрите вариант «${variantName(sel)}». В заявке сейчас «${variantName(active)}». Применение пересоберёт формулу изобретения и текст.`;
      $("#apply-variant").textContent = `Применить «${variantName(sel)}»`;
      $("#apply-variant").dataset.variant = sel;
    }

    // Предупреждения
    $("#markush-notes").innerHTML = (m.warnings || [])
      .map((w) => `<div class="note note-warn">${icon("i-alert")}<p>${esc(w)}</p></div>`)
      .join("");

    // Определения выбранного варианта
    const sv = vs[sel];
    $("#h-defs").textContent = `Определения переменных, вариант «${variantName(sel)}»`;
    const support = {};
    (sv.support_details || []).forEach((s) => {
      if (!s.position) return;
      (support[s.position] = support[s.position] || []).push(s);
    });
    $("#defs-list").innerHTML = variantDefs(sv)
      .map((line) => {
        const text = line.replace(/;\s*$/, "");
        const mm = text.match(/^(?:each\s+|каждый\s+)?([XR]\d+)\b/i);
        const name = mm ? mm[1] : "";
        const sup = support[name] || [];
        const supHtml = sup.length
          ? `<ul class="support">${sup
              .map((s) =>
                s.compounds.length
                  ? `<li><b>${esc(s.value)}</b>${s.compounds.length > 8 ? `${count(s.compounds.length, "пример", "примера", "примеров")}` : `соед. ${s.compounds.join(", ")}`}</li>`
                  : `<li class="is-empty"><b>${esc(s.value)}</b>нет примеров</li>`
              )
              .join("")}</ul>`
          : "";
        // «X1 is CH or N» → «CH or N»: имя переменной уже стоит слева
        const shown = name ? text.replace(new RegExp(`^${name}\\s+(?:is|представляет собой)\\s+`, "i"), "") : text;
        return `<dt>${esc(name || "—")}</dt><dd><p lang="${state.data.params?.language === "ru" ? "ru" : "en"}">${esc(shown)}</p>${supHtml}</dd>`;
      })
      .join("");
  }

  // ---------- Рендер: соединения ----------
  function catOf(r) {
    return r && r.value !== null && r.value !== undefined ? r.category : null;
  }

  function catChip(c) {
    if (!c || !/^[ABCD]$/.test(c)) return "";
    return `<span class="cat cat-${c.toLowerCase()}" title="Категория ${c}">${c}</span>`;
  }

  function renderLegend() {
    const b = String(state.data.params?.bounds || DEFAULT_BOUNDS.join(", ")).split(",").map((x) => fmt(parseFloat(x)));
    $("#cat-legend").innerHTML = `<span>IC<sub>50</sub>, нМ:</span> ${catChip("A")} ≤ ${b[0]} ${catChip("B")} ≤ ${b[1]} ${catChip("C")} ≤ ${b[2]} ${catChip("D")} больше`;
  }

  function renderCompounds() {
    const d = state.data;
    const cs = d.compounds || [];
    const assays = d.assay_ids || [];
    const withSynth = cs.filter((c) => c.has_synthesis).length;
    const withAct = cs.filter((c) => Object.values(c.results || {}).some((r) => r && r.value !== null)).length;
    $("#compounds-lead").textContent = `${count(cs.length, "соединение", "соединения", "соединений")} со сквозной нумерацией. Методика синтеза есть у ${withSynth}, результаты испытаний у ${withAct}.`;
    renderLegend();

    const sortTh = (key, label, cls = "") => {
      const on = state.sort.key === key;
      const aria = on ? (state.sort.dir > 0 ? "ascending" : "descending") : "none";
      return `<th scope="col" class="${cls}" aria-sort="${aria}"><button type="button" class="sort-btn" data-sort="${esc(key)}"><span>${label}</span>${icon(on ? (state.sort.dir > 0 ? "i-up" : "i-down") : "i-sort")}</button></th>`;
    };
    $("#compound-table").innerHTML = `
      <caption class="visually-hidden">Соединения заявки</caption>
      <thead><tr>
        ${sortTh("number", "№")}
        <th scope="col">Структура</th>
        <th scope="col">В источнике</th>
        <th scope="col">Брутто-формула</th>
        ${sortTh("mw", "М. м.", "num")}
        <th scope="col">Методика</th>
        ${assays.map((a) => sortTh(`a:${a}`, `${esc(a)}, IC<sub>50</sub> нМ`, "num")).join("")}
      </tr></thead><tbody id="compound-rows"></tbody>`;
    renderCompoundRows();
  }

  function renderCompoundRows() {
    const d = state.data;
    const assays = d.assay_ids || [];
    const q = state.compoundSearch.trim().toLowerCase();
    let rows = (d.compounds || []).filter((c) => {
      const hasAct = Object.values(c.results || {}).some((r) => r && r.value !== null);
      if (state.compoundFilter === "no_synth" && c.has_synthesis) return false;
      if (state.compoundFilter === "no_activity" && hasAct) return false;
      if (state.compoundFilter === "scaffold" && !c.is_scaffold_variant) return false;
      if (!q) return true;
      return [String(c.number), c.source_label || "", c.formula || ""].some((s) => s.toLowerCase().includes(q));
    });

    const { key, dir } = state.sort;
    const val = (c) => {
      if (key === "number") return c.number;
      if (key === "mw") return c.mol_weight ?? null;
      if (key.startsWith("a:")) {
        const r = c.results?.[key.slice(2)];
        return r && r.value !== null ? r.value : null;
      }
      return null;
    };
    rows = rows.slice().sort((a, b) => {
      const va = val(a);
      const vb = val(b);
      if (va === null && vb === null) return a.number - b.number;
      if (va === null) return 1; // нет данных — всегда в конце
      if (vb === null) return -1;
      return (va - vb) * dir || a.number - b.number;
    });

    const body = $("#compound-rows");
    if (!rows.length) {
      body.innerHTML = `<tr class="empty-row"><td colspan="${6 + assays.length}">Под фильтр не попало ни одного соединения.</td></tr>`;
      return;
    }
    const v = state.imgVersion;
    body.innerHTML = rows
      .map((c) => {
        const img = c.image_url
          ? `<img src="${esc(c.image_url)}?v=${v}" width="112" height="64" loading="lazy" alt="Структура соединения ${c.number}" />`
          : `<span class="thumb-missing">нет рисунка</span>`;
        const acts = assays
          .map((a) => {
            const r = c.results?.[a];
            if (!r || r.value === null || r.value === undefined) return `<td class="num"><span class="nodata">нет данных</span></td>`;
            return `<td class="num"><span class="act">${fmt(r.value)} ${catChip(catOf(r))}</span></td>`;
          })
          .join("");
        return `<tr>
          <td><button type="button" class="row-open" data-open="${c.number}" aria-label="Открыть соединение ${c.number}">${c.number}</button>${c.is_scaffold_variant ? '<span class="tag-scaffold" title="Каркасная вариация: описана отдельным зависимым пунктом">каркас</span>' : ""}</td>
          <td><div class="thumb">${img}</div></td>
          <td class="mono">${esc(c.source_label)}</td>
          <td class="mono">${esc(c.formula)}</td>
          <td class="num">${c.mol_weight ? c.mol_weight.toFixed(2).replace(".", ",") : "—"}</td>
          <td>${c.has_synthesis ? '<span class="yes">есть</span>' : '<span class="no">нет</span>'}</td>
          ${acts}
        </tr>`;
      })
      .join("");
  }

  // ---------- Карточка соединения ----------
  let lastOpener = null;

  function exampleSlice(n) {
    const lines = (state.data.document?.markdown || "").split("\n");
    const re = new RegExp(`^###\\s+(?:Example|Пример)\\s+${n}\\.`);
    const start = lines.findIndex((l) => re.test(l));
    if (start < 0) return null;
    let end = lines.length;
    for (let i = start + 1; i < lines.length; i++) {
      if (/^#{1,3}\s/.test(lines[i])) {
        end = i;
        break;
      }
    }
    return lines.slice(start + 1, end).filter((l) => !/^\*[^*]+\*:\s*`/.test(l.trim()));
  }

  function openCompound(n, opener) {
    const c = (state.data.compounds || []).find((x) => x.number === n);
    if (!c) return;
    lastOpener = opener || null;
    $("#cd-title").textContent = `Соединение ${c.number}`;
    $("#cd-sub").textContent = `В исходных материалах: ${c.source_label}${c.is_scaffold_variant ? ". Каркасная вариация" : ""}`;

    const assays = state.data.assay_ids || [];
    const act = assays
      .map((a) => {
        const r = c.results?.[a];
        return `<tr><th scope="row">${esc(a)}</th><td class="num">${
          r && r.value !== null ? `<span class="act">${fmt(r.value)} ${esc(r.unit || "нМ")} ${catChip(catOf(r))}</span>` : '<span class="nodata">нет данных</span>'
        }</td></tr>`;
      })
      .join("");

    const slice = exampleSlice(c.number);
    let proc;
    if (!c.has_synthesis) {
      proc = `<div class="note note-warn">${icon("i-alert")}<p>Во входных материалах нет методики синтеза этого соединения. В тексте заявки это сказано прямо, без домысливания.</p></div>`;
    } else if (slice && slice.length) {
      proc = `<div class="procedure">${renderBlocks(slice, { compact: true })}</div>
        <p><a href="#document" data-doc-target="example-${c.number}">Открыть пример ${c.number} в тексте заявки</a></p>`;
    } else {
      proc = `<p class="muted">Методика есть, но в тексте заявки пример не найден.</p>`;
    }

    const v = state.imgVersion;
    $("#cd-body").innerHTML = `
      <div class="sheet-structure">${
        c.image_url ? `<img src="${esc(c.image_url)}?v=${v}" width="900" height="520" alt="Структура соединения ${c.number}" />` : '<p class="muted">Рисунок не построен.</p>'
      }</div>
      <dl class="facts">
        <dt>Брутто-формула</dt><dd class="mono">${esc(c.formula)}</dd>
        <dt>Мол. масса</dt><dd class="mono">${c.mol_weight ? c.mol_weight.toFixed(2).replace(".", ",") : "—"}</dd>
        <dt>SMILES</dt><dd><div class="smiles-line"><code translate="no">${esc(c.smiles || "—")}</code>
          <button type="button" class="btn btn-quiet btn-sm btn-icon" data-copy="${esc(c.smiles || "")}" aria-label="Копировать SMILES">${icon("i-copy")}</button></div></dd>
      </dl>
      <h3>Биологическая активность</h3>
      <table class="data-table"><tbody>${act || '<tr><td class="nodata">Испытаний нет.</td></tr>'}</tbody></table>
      <h3>Методика синтеза</h3>
      ${proc}`;
    const dlg = $("#compound-dialog");
    dlg.showModal();
    $("#cd-close").focus();
  }

  function closeCompound() {
    const dlg = $("#compound-dialog");
    if (dlg.open) dlg.close();
  }

  // ---------- Текст заявки: разбор Markdown ----------
  function slug(s) {
    return (
      "sec-" +
      s
        .toLowerCase()
        .replace(/[^a-zа-яё0-9]+/gi, "-")
        .replace(/^-|-$/g, "")
        .slice(0, 60)
    );
  }

  function inline(text) {
    // Код в обратных кавычках не трогаем (в SMILES есть звёздочки)
    return text
      .split(/(`[^`]*`)/)
      .map((part) => {
        if (part.startsWith("`") && part.endsWith("`") && part.length > 1) {
          return `<code translate="no">${esc(part.slice(1, -1))}</code>`;
        }
        return esc(part)
          .replace(/\*\*([^*]+)\*\*/g, "<strong>$1</strong>")
          .replace(/(^|[^\w*])\*([^*\s][^*]*?)\*(?!\w)/g, "$1<em>$2</em>")
          .replace(/(\[(?:подлежит заполнению|НЕТ ДАННЫХ[^\]]*|to be completed[^\]]*)\])/gi, '<span class="placeholder">$1</span>');
      })
      .join("");
  }

  function figureFor(caption, smiles) {
    const d = state.data;
    const v = state.imgVersion;
    let src = null;
    if (d.markush?.formula_smiles && smiles === d.markush.formula_smiles) src = d.markush.image_url;
    else {
      const c = (d.compounds || []).find((x) => x.smiles === smiles);
      if (c) src = c.image_url;
    }
    if (!src) return `<p><em>${esc(caption)}</em>: <code translate="no">${esc(smiles)}</code></p>`;
    return `<figure><img src="${esc(src)}?v=${v}" width="900" height="520" loading="lazy" alt="${esc(caption)}" /><figcaption>${esc(caption)}</figcaption></figure>`;
  }

  function renderBlocks(lines, { compact = false, outline = null } = {}) {
    const out = [];
    let inClaims = false;
    let i = 0;
    while (i < lines.length) {
      const raw = lines[i];
      const t = raw.trim();
      if (!t) {
        i++;
        continue;
      }
      let m;
      if ((m = t.match(/^(#{1,3})\s+(.*)$/))) {
        const level = m[1].length;
        const text = m[2];
        if (compact) {
          i++;
          continue;
        }
        let id = slug(text);
        const ex = text.match(/^(?:Example|Пример)\s+(\d+)\./);
        if (ex) id = `example-${ex[1]}`;
        if (level === 2) inClaims = /^(CLAIMS|ФОРМУЛА ИЗОБРЕТЕНИЯ)/i.test(text);
        if (outline && level >= 2) outline.push({ level, text, id });
        out.push(`<h${level} id="${id}">${inline(text)}</h${level}>`);
        i++;
        continue;
      }
      if (t.startsWith("|")) {
        const rows = [];
        while (i < lines.length && lines[i].trim().startsWith("|")) {
          rows.push(lines[i].trim());
          i++;
        }
        const cells = (r) => r.replace(/^\||\|$/g, "").split("|").map((x) => x.trim());
        const head = cells(rows[0]);
        const body = rows.slice(1).filter((r) => !/^\|?\s*:?-{2,}/.test(r));
        out.push(`<div class="table-wrap"><table><thead><tr>${head.map((h) => `<th scope="col">${inline(h)}</th>`).join("")}</tr></thead><tbody>${body
          .map((r) => `<tr>${cells(r).map((c) => `<td${c.length > 24 ? ' class="long"' : ""}>${inline(c)}</td>`).join("")}</tr>`)
          .join("")}</tbody></table></div>`);
        continue;
      }
      if (t.startsWith("- ")) {
        const items = [];
        while (i < lines.length && lines[i].trim().startsWith("- ")) {
          items.push(lines[i].trim().slice(2));
          i++;
        }
        out.push(`<ul>${items.map((x) => `<li>${inline(x)}</li>`).join("")}</ul>`);
        continue;
      }
      if (t.startsWith(">")) {
        const q = [];
        while (i < lines.length && lines[i].trim().startsWith(">")) {
          q.push(lines[i].trim().replace(/^>\s?/, ""));
          i++;
        }
        out.push(`<blockquote>${q.map(inline).join("<br />")}</blockquote>`);
        continue;
      }
      if ((m = t.match(/^\*([^*]+)\*:\s*`([^`]+)`$/))) {
        out.push(figureFor(m[1], m[2]));
        i++;
        continue;
      }
      if (inClaims && (m = t.match(/^(\d+)\.\s+(.*)$/))) {
        out.push(`<div class="claim" id="claim-${m[1]}"><span>${m[1]}.</span><p>${inline(m[2])}</p></div>`);
        i++;
        continue;
      }
      if ((m = t.match(/^\[(\d{4})\]\s*(.*)$/))) {
        out.push(`<p class="para"><span class="para-num">[${m[1]}]</span>${inline(m[2])}</p>`);
        i++;
        continue;
      }
      out.push(`<p>${inline(t)}</p>`);
      i++;
    }
    return out.join("\n");
  }

  function renderDocument() {
    const d = state.data;
    const outline = [];
    state.docHtml = renderBlocks((d.document?.markdown || "").split("\n"), { outline });
    $("#paper").innerHTML = state.docHtml || '<p class="muted">Текст заявки пуст.</p>';

    // Оглавление: разделы и примеры
    let html = '<p class="doc-outline-title">Содержание</p><ol>';
    let open = false;
    outline.forEach((o) => {
      if (o.level === 2) {
        if (open) html += "</ol></li>";
        html += `<li class="lvl-2"><a href="#document" data-doc-target="${o.id}">${esc(o.text)}</a><ol>`;
        open = true;
      } else {
        html += `<li><a href="#document" data-doc-target="${o.id}" title="${esc(o.text)}">${esc(o.text)}</a></li>`;
      }
    });
    if (open) html += "</ol></li>";
    html += "</ol>";
    $("#doc-outline").innerHTML = html;

    $("#doc-notes").innerHTML = (d.document?.notes || [])
      .map((n) => `<div class="note">${icon("i-info")}<p>${esc(n)}</p></div>`)
      .join("");
    runDocSearch();
  }

  function scrollToDocAnchor(id) {
    const el = document.getElementById(id);
    if (!el) return;
    el.scrollIntoView({ block: "start", behavior: matchMedia("(prefers-reduced-motion: reduce)").matches ? "auto" : "smooth" });
    el.classList.remove("flash");
    void el.offsetWidth;
    el.classList.add("flash");
  }

  // Поиск: подсвечивает совпадения, а не прячет строки (таблицы не рвутся)
  function runDocSearch() {
    const paper = $("#paper");
    const q = state.docQuery.trim();
    paper.innerHTML = state.docHtml;
    state.docMarks = [];
    state.docIndex = -1;
    if (q.length >= 2) {
      const needle = q.toLowerCase();
      const walker = document.createTreeWalker(paper, NodeFilter.SHOW_TEXT);
      const nodes = [];
      while (walker.nextNode()) nodes.push(walker.currentNode);
      for (const node of nodes) {
        const text = node.nodeValue;
        const low = text.toLowerCase();
        let pos = low.indexOf(needle);
        if (pos < 0) continue;
        const frag = document.createDocumentFragment();
        let last = 0;
        while (pos >= 0 && state.docMarks.length < 1000) {
          frag.appendChild(document.createTextNode(text.slice(last, pos)));
          const mark = document.createElement("mark");
          mark.textContent = text.slice(pos, pos + needle.length);
          frag.appendChild(mark);
          state.docMarks.push(mark);
          last = pos + needle.length;
          pos = low.indexOf(needle, last);
        }
        frag.appendChild(document.createTextNode(text.slice(last)));
        node.parentNode.replaceChild(frag, node);
      }
    }
    const n = state.docMarks.length;
    $("#doc-search-count").textContent = q.length < 2 ? "" : n ? `${n} ${plural(n, "совпадение", "совпадения", "совпадений")}` : "Не найдено";
    $("#doc-prev").disabled = $("#doc-next").disabled = n === 0;
    if (n) stepDocSearch(1);
  }

  function stepDocSearch(delta) {
    const n = state.docMarks.length;
    if (!n) return;
    if (state.docIndex >= 0) state.docMarks[state.docIndex].classList.remove("is-current");
    state.docIndex = (state.docIndex + delta + n) % n;
    const mk = state.docMarks[state.docIndex];
    mk.classList.add("is-current");
    mk.scrollIntoView({ block: "center" });
    $("#doc-search-count").textContent = `${state.docIndex + 1} из ${n}`;
  }

  // ---------- Проверки ----------

  function reviewPairs() {
    return ["matching", "facts", "claims"].map((key) => ({
      key,
      total: $(`#review-${key}-total`),
      part: $(`#review-${key}-part`),
      result: $(`#review-${key}-result`),
    }));
  }

  function resetManualReview() {
    $("#manual-review-form").reset();
    $("#manual-review-entry").open = false;
    $("#manual-review-status").textContent = "";
    for (const { part, result } of reviewPairs()) {
      part.setCustomValidity("");
      result.textContent = "Нет данных сверки";
    }
    $("#review-time-result").textContent = "Нет данных сверки";
  }

  function calculateManualReview(event) {
    event.preventDefault();
    const pairs = reviewPairs();
    for (const { total, part } of pairs) {
      if (!total.value && !part.value) continue;
      if (!Number.isSafeInteger(total.valueAsNumber) || !Number.isSafeInteger(part.valueAsNumber) ||
          part.valueAsNumber > total.valueAsNumber) {
        part.setCustomValidity("Укажите общее число и число «из них». Второе число должно быть целым и не больше первого.");
        part.reportValidity();
        return;
      }
    }

    const number = new Intl.NumberFormat("ru-RU", { maximumFractionDigits: 2 });
    for (const { key, total, part, result } of pairs) {
      if (!total.value) {
        result.textContent = "Нет данных сверки";
        continue;
      }
      const counts = `${fmtInt(part.valueAsNumber)} из ${fmtInt(total.valueAsNumber)}`;
      result.textContent = key === "claims" ? counts :
        `${counts} (${number.format(100 * part.valueAsNumber / total.valueAsNumber)} %)`;
    }
    const minutes = $("#review-minutes");
    $("#review-time-result").textContent = minutes.value ?
      `${number.format(minutes.valueAsNumber)} мин` : "Нет данных сверки";
    $("#manual-review-status").textContent = "Результаты обновлены для этой сборки. При пересборке или обновлении страницы они сбросятся.";
  }

  function renderChecks() {
    const d = state.data;
    showMetrics("#output-metrics", "Показатели собранной заявки", d.output_metrics || []);
    showMetrics("#automatic-review", "Автоматическая сверка заявки", d.automatic_review || []);
    window.PatentForgeReview.render(d);
    const issues = d.validation?.issues || [];
    const claims = d.validation?.claim_problems || [];
    const s = d.summary;
    const total = (String(s.report_summary || "").match(/проверок:\s*(\d+)/) || [])[1];
    const parts = [
      s.errors_count ? count(s.errors_count, "ошибка", "ошибки", "ошибок") : "ошибок нет",
      s.warnings_count ? count(s.warnings_count, "предупреждение", "предупреждения", "предупреждений") : "предупреждений нет",
      s.info_count ? count(s.info_count, "замечание", "замечания", "замечаний") : "замечаний нет",
    ];
    $("#checks-lead").textContent = `${total ? `Выполнено ${count(+total, "проверка", "проверки", "проверок")}` : "Результат проверок"}: ${parts.join(", ")}. Ошибки стоит закрыть до подачи, предупреждения — оценить патентному поверенному.`;

    const groups = [
      { sev: "error", title: "Ошибки", ic: "i-error" },
      { sev: "warning", title: "Предупреждения", ic: "i-alert" },
      { sev: "info", title: "Замечания", ic: "i-info" },
    ];
    let html = groups
      .map((g) => {
        const list = issues.filter((x) => (x.severity || "info") === g.sev);
        if (!list.length) return "";
        return `<section class="check-group sev-${g.sev}" aria-labelledby="cg-${g.sev}">
          <h2 id="cg-${g.sev}">${icon(g.ic)}${g.title}, ${list.length}</h2>
          ${list
            .map(
              (x) => `<article class="issue"><p>${esc(x.message)}</p>${x.hint ? `<p class="hint">Что сделать: ${esc(x.hint)}</p>` : ""}<p class="code" translate="no">${esc(x.code)}</p></article>`
            )
            .join("")}
        </section>`;
      })
      .join("");
    if (claims.length) {
      html += `<section class="check-group sev-warning" aria-labelledby="cg-claims"><h2 id="cg-claims">${icon("i-alert")}Формула изобретения, ${claims.length}</h2>
        ${claims.map((x) => `<article class="issue"><p>${esc(x)}</p></article>`).join("")}</section>`;
    }
    if (!html) html = `<p class="all-clear">${icon("i-check")}Все проверки пройдены, замечаний нет.</p>`;
    $("#checks-body").innerHTML = html;
  }

  // ---------- Журнал ----------
  function renderLog() {
    const d = state.data;
    $("#ingest-list").innerHTML = (d.ingest_log || []).map((l) => `<li>${esc(l)}</li>`).join("") || "<li>Журнал пуст.</li>";
    $("#renumber-table").innerHTML = `<caption class="visually-hidden">Карта перенумерации</caption>
      <thead><tr><th scope="col">№ в заявке</th><th scope="col">В источнике</th><th scope="col">Брутто-формула</th><th scope="col">Методика</th></tr></thead>
      <tbody>${(d.compounds || [])
        .map(
          (c) => `<tr><td class="mono">${c.number}</td><td class="mono">${esc(c.source_label)}</td><td class="mono">${esc(c.formula)}</td><td>${
            c.has_synthesis ? '<span class="yes">есть</span>' : '<span class="no">нет</span>'
          }</td></tr>`
        )
        .join("")}</tbody>`;
  }

  function renderAll() {
    renderTopbar();
    if (!state.data) return;
    renderMarkush();
    renderCompounds();
    renderDocument();
    renderChecks();
    renderLog();
  }

  // ---------- События ----------
  document.addEventListener("DOMContentLoaded", () => {
    $("#manual-review-form").addEventListener("submit", calculateManualReview);
    $("#manual-review-form").addEventListener("input", () => {
      for (const { part } of reviewPairs()) part.setCustomValidity("");
      $("#manual-review-status").textContent = "";
    });
    renderEmptyStates();
    renderScale();
    renderFiles();
    renderVariantHint();
    showView(currentView());
    checkHealth();

    window.addEventListener("hashchange", () => showView(currentView(), { focus: true }));

    // Файлы
    const input = $("#file-input");
    input.addEventListener("change", () => {
      addFiles(input.files);
      input.value = "";
    });
    const dz = $("#dropzone");
    ["dragenter", "dragover"].forEach((ev) =>
      dz.addEventListener(ev, (e) => {
        e.preventDefault();
        dz.classList.add("is-over");
      })
    );
    ["dragleave", "drop"].forEach((ev) => dz.addEventListener(ev, () => dz.classList.remove("is-over")));
    dz.addEventListener("drop", (e) => {
      e.preventDefault();
      addFiles(e.dataTransfer.files);
    });
    $("#file-list").addEventListener("click", (e) => {
      const b = e.target.closest("[data-remove]");
      if (!b) return;
      state.files.splice(+b.dataset.remove, 1);
      renderFiles();
    });
    $("#file-list").addEventListener("change", (e) => {
      const s = e.target.closest("[data-role]");
      if (s) state.files[+s.dataset.role].role = s.value;
    });
    $("#folder-path").addEventListener("input", () => {
      // Результат прошлой проверки к новому пути не относится.
      const out = $("#folder-check");
      out.textContent = "";
      out.removeAttribute("data-state");
      updateRunControls();
    });

    // Шкала
    [1, 2, 3].forEach((i) => $(`#bound-${i}`).addEventListener("input", renderScale));
    $("#reset-scale").addEventListener("click", () => {
      DEFAULT_BOUNDS.forEach((v, i) => ($(`#bound-${i + 1}`).value = v));
      renderScale();
    });

    // Параметры
    $$('input[name="variant"]').forEach((r) => r.addEventListener("change", renderVariantHint));
    const inv = $("#inventor-input");
    const addInventor = () => {
      inv.value
        .split(";")
        .map((s) => s.trim())
        .filter(Boolean)
        .forEach((n) => state.inventors.push(n));
      inv.value = "";
      renderInventors();
    };
    inv.addEventListener("keydown", (e) => {
      if (e.key === "Enter" || e.key === ";") {
        e.preventDefault();
        addInventor();
      } else if (e.key === "Backspace" && !inv.value && state.inventors.length) {
        state.inventors.pop();
        renderInventors();
      }
    });
    inv.addEventListener("blur", () => inv.value.trim() && addInventor());
    $("#inventors-chips").addEventListener("click", (e) => {
      const b = e.target.closest("[data-inv]");
      if (!b) return;
      state.inventors.splice(+b.dataset.inv, 1);
      renderInventors();
      inv.focus();
    });

    // Сборка
    $("#check-folder").addEventListener("click", checkFolder);
    $("#folder-path").addEventListener("keydown", (e) => {
      if (e.key === "Enter") {
        e.preventDefault();
        checkFolder();
      }
    });
    $("#run-case").addEventListener("click", () => build({ useCase: true }));
    $("#run-files").addEventListener("click", () => build({ useCase: false }));
    $("#busy-dialog").addEventListener("cancel", (e) => e.preventDefault()); // сборку нельзя «закрыть» Esc

    // Экспорт
    $("#export-docx").addEventListener("click", () => exportFile("docx"));
    $("#export-more").addEventListener("click", (e) => {
      e.stopPropagation();
      setMenu($("#export-menu").hidden);
    });
    $("#export-menu").addEventListener("click", (e) => {
      const b = e.target.closest("[data-export]");
      if (!b) return;
      setMenu(false);
      exportFile(b.dataset.export);
    });
    $("#export-menu").addEventListener("keydown", (e) => {
      const items = $$("#export-menu [role=menuitem]");
      const i = items.indexOf(document.activeElement);
      if (e.key === "ArrowDown") items[(i + 1) % items.length].focus();
      else if (e.key === "ArrowUp") items[(i - 1 + items.length) % items.length].focus();
      else if (e.key === "Escape") {
        setMenu(false);
        $("#export-more").focus();
      } else return;
      e.preventDefault();
    });
    document.addEventListener("click", (e) => {
      if (!e.target.closest("#export-group")) setMenu(false);
    });

    // Формула (I)
    $("#variant-table").addEventListener("click", (e) => {
      const b = e.target.closest("[data-variant]");
      if (!b) return;
      state.previewVariant = b.dataset.variant;
      renderMarkush();
      $(`#variant-table [data-variant="${b.dataset.variant}"]`).focus();
    });
    $("#apply-variant").addEventListener("click", (e) => applyVariant(e.currentTarget.dataset.variant));
    $("#copy-cxsmiles").addEventListener("click", () => copy(state.data?.markush?.formula_smiles || ""));

    // Соединения
    $("#compound-search").addEventListener(
      "input",
      debounce((e) => {
        state.compoundSearch = e.target.value;
        renderCompoundRows();
      }, 120)
    );
    $$('input[name="cfilter"]').forEach((r) =>
      r.addEventListener("change", () => {
        state.compoundFilter = r.value;
        renderCompoundRows();
      })
    );
    $("#compound-table").addEventListener("click", (e) => {
      const s = e.target.closest("[data-sort]");
      if (s) {
        const k = s.dataset.sort;
        state.sort = { key: k, dir: state.sort.key === k ? -state.sort.dir : 1 };
        renderCompounds();
        $(`#compound-table [data-sort="${CSS.escape(k)}"]`).focus();
        return;
      }
      const o = e.target.closest("[data-open]");
      if (o) openCompound(+o.dataset.open, o);
    });

    // Карточка соединения
    const dlg = $("#compound-dialog");
    $("#cd-close").addEventListener("click", closeCompound);
    dlg.addEventListener("click", (e) => {
      if (e.target === dlg) closeCompound(); // клик по фону
      const c = e.target.closest("[data-copy]");
      if (c) copy(c.dataset.copy);
    });
    dlg.addEventListener("close", () => {
      if (lastOpener && document.contains(lastOpener)) lastOpener.focus();
    });

    // Переходы к месту в тексте заявки (из карточки и оглавления)
    document.addEventListener("click", (e) => {
      const a = e.target.closest("[data-doc-target]");
      if (!a) return;
      e.preventDefault();
      const id = a.dataset.docTarget;
      lastOpener = null;
      closeCompound();
      if (currentView() === "document") scrollToDocAnchor(id);
      else {
        state.pendingDocTarget = id;
        location.hash = "document";
      }
    });

    // Поиск по тексту заявки
    $("#doc-search").addEventListener(
      "input",
      debounce((e) => {
        state.docQuery = e.target.value;
        runDocSearch();
      }, 200)
    );
    $("#doc-search").addEventListener("keydown", (e) => {
      if (e.key === "Enter") {
        e.preventDefault();
        stepDocSearch(e.shiftKey ? -1 : 1);
      }
    });
    $("#doc-prev").addEventListener("click", () => stepDocSearch(-1));
    $("#doc-next").addEventListener("click", () => stepDocSearch(1));

    // «/» — к поиску на текущей странице
    document.addEventListener("keydown", (e) => {
      if (e.key !== "/" || e.target.closest("input, textarea, select") || e.metaKey || e.ctrlKey) return;
      const target = { compounds: "#compound-search", document: "#doc-search" }[currentView()];
      if (target && state.data) {
        e.preventDefault();
        $(target).focus();
      }
    });
  });

  async function copy(text) {
    if (!text) return;
    try {
      await navigator.clipboard.writeText(text);
      toast("Скопировано в буфер обмена.", { timeout: 2500 });
    } catch {
      toast("Браузер не дал доступ к буферу обмена: страница открыта не по https или не через localhost. Выделите текст и скопируйте вручную.", { type: "error" });
    }
  }
})();
