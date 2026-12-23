// Render a frozen comparison. No model or job dispatch from this view.
function node(tag, text, cls) {
  const item = document.createElement(tag);
  if (text !== undefined) item.textContent = text;
  if (cls) item.className = cls;
  return item;
}
function button(text, action, cls) {
  const item = node("button", text, cls);
  item.type = "button";
  item.addEventListener("click", action);
  return item;
}
function link(text, href) {
  const a = node("a", text);
  a.href = href;
  return a;
}
function taskLink(text, view, task) {
  return link(text, "/orchestration?" + new URLSearchParams({ view, task }));
}
function box(cls, ...contents) {
  const section = node("div", undefined, cls);
  section.append(...contents);
  return section;
}
function tag(text, tone) {
  const item = node("span", text, "blind-tag");
  item.dataset.tone = tone;
  return item;
}
function dateText(time) {
  return new Intl.DateTimeFormat("zh-CN", { dateStyle: "medium", timeStyle: "medium" }).format(new Date(time));
}
function disclosure(title) {
  const details = node("details", undefined, "card blind-about");
  details.append(node("summary", title));
  return details;
}

function summaryPanel(data, choose) {
  const s = data.summary;
  const score = node("div", undefined, "blind-score");
  const number = node("strong", String(s.agree));
  number.append(node("span", " / " + s.total + " 项"));
  const bar = node("div", undefined, "blind-bar");
  const segment = node("span");
  segment.style.width = String(s.agree / s.total * 100) + "%";
  bar.append(segment);
  score.append(node("span", "放行判断一致"), number, bar,
    node("p", "历史支持 " + s.original_supported + " 项，盲审支持 " + s.blind_supported + " 项。", "muted"),
    node("small", "仅比较是否支持限定范围内通过，不代表准确率。", "muted"));
  const matrix = node("div", undefined, "blind-matrix");
  matrix.setAttribute("aria-label", "历史与盲审判断对照，点击数字筛选");
  matrix.append(node("small", "点击筛选"), node("b", "盲审支持"), node("b", "盲审未支持"));
  for (const [label, keys] of [["历史通过", ["both_accept", "hold"]], ["历史待核查", ["release", "both_hold"]]]) {
    matrix.append(node("b", label));
    for (const key of keys) {
      const item = button(String(s[key]), () => choose(key));
      item.dataset.kind = key;
      item.setAttribute("aria-label", data.changes[key] + " " + s[key] + " 项");
      item.title = data.changes[key];
      matrix.append(item);
    }
  }
  return box("card blind-summary", score, matrix);
}

function auditNotes(data) {
  const details = disclosure("查看盲测方法、原始规则与封存摘要");
  details.append(node("p", "本次为单次回顾性盲审。独立 Codex CLI 会话只收到随机编号和汇总证据，未提供任务名、旧评级、验收建议或通过数量。网页不发起模型调用。"),
    node("p", "主记录与三份比较结果已按旧回执核对摘要。另三份质控、图表和索引记录按同源版本核查并记录摘要。证据整理者知道历史结论，不能排除资料选取的影响。"),
    node("p", data.comparison + "原结论保留，所有分歧由人工复核。"));
  const records = node("dl");
  for (const [name, value] of [
    ["整例记录", data.version + " · " + dateText(data.observed)], ["输入准备", dateText(data.prepared)],
    ["推理开始", dateText(data.seal.started)], ["答卷封存", dateText(data.seal.sealed)],
    ["揭盲对照", dateText(data.revealed)], ["运行方式", [data.seal.engine, data.seal.model].filter(Boolean).join(" · ")],
    ["输入 SHA-256", data.seal.request_sha256], ["答卷 SHA-256", data.seal.answer_sha256],
    ["评分规则 SHA-256", data.seal.protocol_sha256], ...Object.entries(data.inputs),
  ]) records.append(node("dt", name), node("dd", value));
  const json = link("下载完整对照 JSON", "/api/blind-review");
  json.download = "blind-review.json";
  details.append(records, node("h3", "原始评审指令"), node("pre", data.rubric), json);
  return details;
}

function projects(data) {
  const details = disclosure("可接入的开源评测项目 · " + data.projects.length + " 个");
  details.id = "evaluation-projects";
  details.append(node("p", "以下为 GitHub 资料调研，尚未安装或运行。"));
  for (const project of data.projects) {
    const a = link(project.repo + " ↗", "https://github.com/" + project.repo);
    a.target = "_blank";
    a.rel = "noopener noreferrer";
    details.append(box("blind-project", box("blind-line", a, tag(project.use, "both_accept")),
      node("p", project.fit), node("p", project.limit, "muted")));
  }
  return details;
}

function showTask(detail, task, data, focus) {
  detail.replaceChildren();
  if (!task) {
    detail.append(node("p", "没有符合条件的任务。清空搜索或切换分组可查看其他记录。", "muted"));
    return;
  }
  const title = node("h3", task.label);
  title.tabIndex = -1;
  detail.append(box("blind-line", title, tag(task.change_label, task.change)),
    node("p", task.task + "  ·  匿名编号 " + task.id, "blind-code"));
  const opinions = box("blind-opinions",
    box("blind-old", node("small", "历史验收"), node("strong", task.original_label),
      node("p", task.original_evidence)),
    box("blind-new", node("small", "Codex 首轮盲审"), node("strong", task.decision_label),
      node("p", task.reason)));
  detail.append(opinions);
  if (task.followup) detail.append(box("blind-action", node("strong", "盲审建议"), node("p", task.followup)));
  const notes = data.findings.filter((finding) => finding.tasks.includes(task.task));
  for (const note of notes) {
    const followup = box("blind-check", node("strong", "揭盲后复查 · " + note.title),
      node("p", task.recheck?.text || note.text));
    if (task.recheck) followup.append(node("small", "复查来源  " + task.recheck.file, "blind-code"));
    detail.append(followup);
  }
  const observations = node("ol");
  task.facts.forEach((fact, i) => {
    const li = node("li", fact);
    if (task.refs.includes(i + 1)) li.append(node("small", "引用", "blind-cite"));
    observations.append(li);
  });
  detail.append(node("h4", "模型看到的全部证据"), observations,
    node("p", "来源文件  " + task.sources.join(" · "), "blind-code"),
    box("blind-links", link("查看专项复核与实测", "/workbench?view=results&task=" + encodeURIComponent(task.task)),
      taskLink("查看历史验收", "acceptance", task.task),
      taskLink("查看任务调研", "research", task.task), taskLink("查看任务依赖", "tasks", task.task),
      ...(task.decision === "insufficient" ? [link("在工作台核查", "/workbench?task=" + encodeURIComponent(task.task))] : [])));
  if (focus && matchMedia("(max-width: 720px)").matches) {
    title.focus({ preventScroll: true });
    detail.scrollIntoView({ block: "start", behavior: "instant" });
  }
}

export async function setupBlind() {
  const root = document.getElementById("blind-view");
  const response = await fetch("/api/blind-review", { cache: "no-store" });
  if (!response.ok) throw new Error("盲审记录不可用");
  const data = await response.json();
  const s = data.summary;
  const params = new URLSearchParams(location.search);
  const list = node("div", undefined, "blind-list");
  const detail = node("section", undefined, "card blind-detail");
  detail.setAttribute("aria-label", "逐项判断和证据");
  const title = node("h2", "逐项对照");
  const count = node("span", "", "muted");
  count.setAttribute("role", "status");
  const select = node("select");
  select.setAttribute("aria-label", "按放行判断或盲审结论筛选");
  const options = [["changed", "仅分歧", s.changed], ["all", "全部任务", s.total],
    ...Object.entries(data.changes).map(([key, label]) => [key, label, s[key]]),
    ...Object.entries(data.grades).map(([key, label]) => [key, "盲审 · " + label, s.grades[key] || 0]),
    ...data.findings.map((note, i) => ["note" + i, note.title, note.tasks.length])];
  for (const [key, label, n] of options) select.add(new Option(label + "（" + n + "）", key));
  const query = node("input");
  query.type = "search";
  query.placeholder = "搜索任务或匿名编号";
  query.setAttribute("aria-label", query.placeholder);
  let selected = params.get("task");
  const matches = (t, key) => {
    if (key === "all") return true;
    if (key === "changed") return t.change === "hold" || t.change === "release";
    if (key.startsWith("note")) return data.findings[Number(key.slice(4))]?.tasks.includes(t.task);
    return t.change === key || t.decision === key;
  };
  const requested = params.get("group");
  select.value = options.some(([key]) => key === requested) ? requested : (s.changed ? "changed" : "all");
  if (selected && !data.tasks.some(t => t.task === selected && matches(t, select.value))) select.value = "all";

  function render(focus = false) {
    const phrase = query.value.trim().toLowerCase();
    const visible = data.tasks.filter(t => matches(t, select.value)
      && [t.task, t.id, t.label, t.stage, t.number].join(" ").toLowerCase().includes(phrase));
    const current = visible.find(t => t.task === selected) || visible[0];
    selected = current?.task;
    count.textContent = visible.length + " / " + s.total;
    list.replaceChildren();
    let active;
    for (const row of visible) {
      const item = button("", () => { selected = row.task; render(true); }, "blind-item");
      item.append(box("", node("strong", row.label), node("small", row.task)), tag(row.decision_label, row.change));
      item.setAttribute("aria-pressed", String(row === current));
      if (row === current) active = item;
      list.append(item);
    }
    if (active) {
      list.scrollTop = Math.max(0, active.offsetTop - list.clientHeight / 2 + active.offsetHeight / 2);
      if (focus && !matchMedia("(max-width: 720px)").matches) active.focus({ preventScroll: true });
    }
    showTask(detail, current, data, focus);
    for (const item of root.querySelectorAll("[data-kind]")) {
      item.setAttribute("aria-pressed", String(item.dataset.kind === select.value));
    }
    const url = new URL(location.href);
    url.searchParams.set("group", select.value);
    if (selected) url.searchParams.set("task", selected);
    else url.searchParams.delete("task");
    history.replaceState(history.state, "", url);
  }
  function choose(key) {
    query.value = "";
    select.value = key;
    selected = null;
    render();
    if (matchMedia("(max-width: 720px)").matches) table.scrollIntoView({ block: "start", behavior: "instant" });
  }
  const panel = summaryPanel(data, choose);
  const filters = box("blind-controls", box("blind-line", title, count), select, query,
    button("重置", () => choose("all"), "blind-reset"));
  const table = box("blind-grid", box("card blind-side", list), detail);
  const chips = data.findings.map((note, i) => {
    const chip = button(note.title + " · " + note.tasks.length, () => choose("note" + i), "blind-chip");
    chip.dataset.kind = "note" + i;
    chip.title = note.text;
    return chip;
  });
  const differences = new Set(data.tasks.filter(t => matches(t, "changed")).map(t => t.task));
  const quick = box("blind-picks",
    box("blind-row", node("strong", "分歧复查"), ...chips.filter((_, i) =>
      data.findings[i].tasks.some(key => differences.has(key)))),
    box("blind-row", node("strong", "判断一致仍需留意"), ...chips.filter((_, i) =>
      data.findings[i].tasks.every(key => !differences.has(key)))));
  const meta = box("blind-metadata", node("span", "归档 " + data.version + " · " + data.seal.engine + " · 首轮已封存，原结论未更改"),
    button("查看 " + s.changed + " 项分歧", () => choose("changed"), "blind-reset"));
  select.addEventListener("change", () => choose(select.value));
  query.addEventListener("input", () => render());
  const projectPanel = projects(data);
  root.replaceChildren(panel, meta, quick, filters, table, auditNotes(data), projectPanel);
  render();
  if (location.hash === "#evaluation-projects") {
    projectPanel.open = true;
    projectPanel.scrollIntoView({ behavior: "instant" });
  } else if (params.has("task") && matchMedia("(max-width: 720px)").matches) {
    detail.scrollIntoView({ block: "start", behavior: "instant" });
  }
}
