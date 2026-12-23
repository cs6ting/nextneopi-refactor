"use strict";

const statusLabels = {
  QUEUED: "正在提交", RUNNING: "运行中", SUCCEEDED: "成功", PARTIAL_SUCCESS: "部分成功",
  FAILED: "失败", BACKEND_ERROR: "执行错误", INPUT_ERROR: "提交失败", INTERRUPTED: "已中断",
  CACHED: "已复用", SKIPPED: "已跳过",
};
const artifactLabels = { all: "全量表 TSV", filtered: "过滤表 TSV", report: "病例报告 JSON" };
const entryLabels = { upload_single: "单端上传", upload_paired: "双端上传", example: "演示单病例", example_batch: "演示批次", cli: "命令行" };
const active = new Set(["QUEUED", "RUNNING"]);
const resumable = new Set(["FAILED", "PARTIAL_SUCCESS", "INTERRUPTED", "BACKEND_ERROR"]);
const dateFormat = new Intl.DateTimeFormat("zh-CN", { dateStyle: "short", timeStyle: "medium" });
const dayFormat = new Intl.DateTimeFormat("sv-SE", { timeZone: "Asia/Shanghai", year: "numeric", month: "2-digit", day: "2-digit" });
const byId = (id) => document.getElementById(id);

let selected = null;
let configured = false;
let previewOnly = true;
let busy = false;
let submitting = false;
let refreshing = false;
let generation = 0;
let historyKey = "";
let statsKey = "";
let trendKey = "";
let selectedDay = "";
let currentRuns = [];
let detailKey = "";
let requestError = "";
let refreshError = "";

function element(tag, content, className) {
  const node = document.createElement(tag);
  if (content !== undefined) node.textContent = content;
  if (className) node.className = className;
  return node;
}

function badge(state) {
  const node = element("span", statusLabels[state] || state, "badge");
  node.dataset.state = state;
  return node;
}

async function api(path, method = "GET") {
  const response = await fetch(path, { method });
  const data = await response.json();
  if (!response.ok) throw new Error(data.error || `请求失败（${response.status}）`);
  return data;
}

function showNotice() {
  const message = requestError || refreshError;
  byId("notice").textContent = message;
  byId("notice").hidden = !message;
}

function updateButtons() {
  byId("resume").disabled = previewOnly || busy || submitting;
}

function renderStatistics(totals, entries) {
  const key = JSON.stringify([totals, entries]);
  if (key === statsKey) return;
  statsKey = key;
  for (const metric of ["runs", "succeeded", "active", "attention", "reports"]) {
    byId(`stat-${metric}`).textContent = totals[metric] ?? 0;
  }
  byId("stat-candidates").textContent = `${totals.candidates ?? 0} / ${totals.kept ?? 0}`;
  const rows = entries.map((entry) => {
    const row = element("tr");
    for (const value of [entryLabels[entry.entry], entry.runs, entry.succeeded, entry.active, entry.attention, entry.reports, entry.candidates, entry.kept]) {
      row.append(element("td", value));
    }
    return row;
  });
  byId("statistics-rows").replaceChildren(...rows);
  byId("statistics-empty").hidden = rows.length > 0;
  const entryFilter = byId("entry-filter");
  if (entryFilter.options.length === 1) {
    for (const [value, label] of Object.entries(entryLabels)) {
      const option = element("option", label);
      option.value = value;
      entryFilter.append(option);
    }
  }
}

function statusCategory(state) {
  return state === "SUCCEEDED" ? "success" : active.has(state) ? "active" : "attention";
}

function elapsed(run) {
  if (!run.finished_at) return "—";
  const seconds = Math.round((Date.parse(run.finished_at) - Date.parse(run.started_at)) / 1000);
  if (seconds < 1) return "不足 1 秒";
  const hours = Math.floor(seconds / 3600);
  const minutes = Math.floor(seconds / 60) % 60;
  if (hours) return `${hours} 小时 ${minutes} 分钟`;
  return minutes ? `${minutes} 分 ${seconds % 60} 秒` : `${seconds} 秒`;
}

function selectDay(day) {
  selectedDay = selectedDay === day ? "" : day;
  renderTrend(currentRuns);
  renderHistory(currentRuns);
}

function renderTrend(runs) {
  const today = Date.now();
  const days = new Map(Array.from({ length: 14 }, (_, index) => [
    dayFormat.format(today - (13 - index) * 86400000), { success: 0, active: 0, attention: 0 },
  ]));
  for (const run of runs) {
    const counts = days.get(dayFormat.format(new Date(run.started_at)));
    if (counts) counts[statusCategory(run.state)] += 1;
  }
  if (!days.has(selectedDay)) selectedDay = "";
  const key = JSON.stringify([selectedDay, Array.from(days.entries())]);
  if (key === trendKey) return;
  trendKey = key;
  const maximum = Math.max(1, ...Array.from(days.values(), (values) => values.success + values.active + values.attention));
  const buttons = [...days].map(([day, values]) => {
    const count = values.success + values.active + values.attention;
    const button = element("button", undefined, "trend-day");
    button.type = "button";
    button.dataset.day = day;
    button.setAttribute("aria-pressed", String(day === selectedDay));
    const description = `${day}，${count} 次运行。成功 ${values.success}，进行中 ${values.active}，需查看 ${values.attention}`;
    button.setAttribute("aria-label", description);
    button.title = description;
    const track = element("span", undefined, "trend-track");
    track.setAttribute("aria-hidden", "true");
    for (const [category, value] of Object.entries(values)) {
      if (!value) continue;
      const bar = element("span", undefined, "trend-bar");
      bar.dataset.tone = category;
      bar.style.height = `${value / maximum * 100}%`;
      track.append(bar);
    }
    button.append(element("span", count), track, element("time", day.slice(5).replace("-", "/")));
    button.lastElementChild.dateTime = day;
    button.addEventListener("click", () => {
      selectDay(day);
      byId("run-trend").querySelector(`[data-day="${day}"]`)?.focus({ preventScroll: true });
    });
    return button;
  });
  byId("run-trend").replaceChildren(...buttons);
  byId("clear-day").hidden = !selectedDay;
}

function renderHistory(runs) {
  const entryFilter = byId("entry-filter").value;
  const stateFilter = byId("state-filter").value;
  const query = byId("run-search").value.trim().toLowerCase();
  const matching = runs.filter((run) => {
    const labels = [run.run_id, run.submission.case_id, ...run.case_ids];
    return (!entryFilter || run.submission.entry === entryFilter) && (!stateFilter || statusCategory(run.state) === stateFilter)
      && (!selectedDay || dayFormat.format(new Date(run.started_at)) === selectedDay)
      && (!query || labels.some((value) => value?.toLowerCase().includes(query)));
  });
  const countText = `${selectedDay ? `${selectedDay} · ` : ""}显示 ${matching.length} / ${runs.length} 条运行`;
  if (byId("history-matches").textContent !== countText) byId("history-matches").textContent = countText;
  const key = JSON.stringify([selected, matching]);
  if (key === historyKey) return;
  historyKey = key;
  const focused = document.activeElement?.dataset.runId;
  const rows = matching.map((run) => {
    const row = element("tr");
    const link = element("button", run.run_id, "run-link");
    link.type = "button";
    link.dataset.runId = run.run_id;
    link.setAttribute("aria-pressed", String(run.run_id === selected));
    link.addEventListener("click", () => select(run.run_id));
    row.classList.toggle("selected", run.run_id === selected);
    const name = element("td");
    name.append(link);
    const state = element("td");
    state.append(badge(run.state));
    const entry = [entryLabels[run.submission.entry], run.submission.case_id].filter(Boolean).join(" · ");
    row.append(name, element("td", entry), state, element("td", run.case_count),
      element("td", `${run.candidates} / ${run.kept}`), element("td", run.attempt ?? "—"),
      element("td", dateFormat.format(new Date(run.started_at))), element("td", elapsed(run)));
    return row;
  });
  byId("run-rows").replaceChildren(...rows);
  byId("run-table").hidden = matching.length === 0;
  byId("empty").hidden = matching.length > 0;
  byId("empty").textContent = runs.length ? "暂无符合筛选条件的记录。" : "暂无运行记录。";
  if (focused) {
    const link = rows.flatMap((row) => [...row.querySelectorAll("button")])
      .find((item) => item.dataset.runId === focused);
    link?.focus({ preventScroll: true });
  }
}

function runVersions(run) {
  const section = element("section", undefined, "run-versions");
  section.append(element("h3", "运行轮次"));
  const entries = element("ul");
  for (const version of run.versions) {
    const item = element("li");
    const parameters = new URLSearchParams({ run: run.run_id, attempt: version.attempt });
    if (version.cases.length === 1) parameters.set("case", version.cases[0]);
    const anchor = element("a", `第 ${version.attempt} 轮`);
    anchor.href = "/?" + parameters;
    item.append(anchor, badge(version.state), element("span", elapsed(version)));
    entries.append(item);
  }
  section.append(entries);
  return section;
}

function taskDetails(tasks) {
  const details = element("details");
  const container = element("div", undefined, "task-wrap");
  const table = element("table", undefined, "task-table");
  const heading = table.createTHead().insertRow();
  for (const label of ["任务", "状态", "重试记录"]) {
    const cell = element("th", label);
    cell.scope = "col";
    heading.append(cell);
  }
  const body = table.createTBody();
  for (const task of tasks) {
    const row = body.insertRow();
    row.insertCell().append(element("span", task.task, "mono"));
    row.insertCell().append(badge(task.state));
    row.insertCell().textContent = task.attempts.join(" / ") || task.message || "—";
  }
  container.append(table);
  details.append(element("summary", `查看 ${tasks.length} 项任务`), container);
  return details;
}

function casePanel(result, runId) {
  const panel = element("article", undefined, "case");
  const heading = element("div", undefined, "case-heading");
  heading.append(element("h3", result.case_id, "mono"), badge(result.state));
  panel.append(heading);
  const counts = Object.entries(result.task_counts)
    .map(([state, count]) => `${statusLabels[state] || state} ${count}`);
  if (result.tasks.some((task) => task.artifact_status === "EMPTY")) counts.push("候选表为空");
  panel.append(element("p", counts.join(" · ")));
  const files = element("div", undefined, "files");
  const report = element("a", "打开病例报告");
  report.href = "/?" + new URLSearchParams({ run: runId, case: result.case_id });
  files.append(report);
  for (const [kind, label] of Object.entries(artifactLabels)) {
    if (!result.files[kind]) continue;
    const link = element("a", label);
    link.href = result.files[kind];
    files.append(link);
  }
  if (files.childNodes.length) panel.append(files);
  panel.append(taskDetails(result.tasks));
  return panel;
}

function renderDetail(run) {
  const key = JSON.stringify(run);
  if (key === detailKey) return;
  detailKey = key;
  byId("detail").hidden = !run;
  if (!run) return;
  byId("selected-id").textContent = [run.run_id, run.attempt ? `第 ${run.attempt} 轮` : ""].filter(Boolean).join(" · ");
  byId("selected-state").replaceChildren(badge(run.state));
  byId("resume").hidden = previewOnly || !resumable.has(run.state);
  const nodes = run.cases.map((item) => casePanel(item, run.run_id));
  if (run.versions?.length > 1) nodes.unshift(runVersions(run));
  if (run.error) nodes.unshift(element("p", run.error, "notice"));
  if (active.has(run.state)) nodes.push(element("p", "工作流正在执行，结果将在完成后更新。", "placeholder"));
  byId("results").replaceChildren(...nodes);
}

async function refresh() {
  if (refreshing) return;
  refreshing = true;
  const current = generation;
  try {
    if (!configured) {
      const workflow = await api("/api/workflow");
      previewOnly = Boolean(workflow.preview_only);
      const cases = workflow.examples.flatMap((group) => group.cases.map((item) => item.id));
      byId("case-count").textContent = cases.length;
      byId("case-names").textContent = cases.join(" · ");
      byId("task-count").textContent = workflow.tasks_per_case;
      byId("worker-count").textContent = `${workflow.workers} 个工作进程`;
      byId("config-name").textContent = workflow.config;
      byId("manifest-name").textContent = workflow.manifest;
      configured = true;
    }
    const history = await api("/api/admin/statistics");
    if (current !== generation) return;
    busy = history.busy;
    currentRuns = history.runs;
    renderStatistics(history.totals, history.by_entry);
    renderTrend(history.runs);
    if (!history.runs.some((run) => run.run_id === selected)) selected = history.runs[0]?.run_id || null;
    renderHistory(history.runs);
    const run = selected ? await api(`/api/runs/${selected}`) : null;
    if (current !== generation) return;
    renderDetail(run);
    refreshError = "";
  } catch (error) {
    if (current === generation) refreshError = `读取运行状态失败。${error.message}`;
  } finally {
    refreshing = false;
    updateButtons();
    showNotice();
    if (current !== generation) void refresh();
  }
}

function select(runId) {
  if (runId === selected) return;
  selected = runId;
  generation += 1;
  renderDetail(null);
  void refresh();
}

async function submit(path) {
  submitting = true;
  requestError = "";
  updateButtons();
  showNotice();
  try {
    const run = await api(path, "POST");
    selected = run.run_id;
    generation += 1;
    busy = true;
    renderDetail(run);
  } catch (error) {
    requestError = error.message;
  } finally {
    submitting = false;
    updateButtons();
    showNotice();
    void refresh();
  }
}

byId("entry-filter").addEventListener("change", () => renderHistory(currentRuns));
byId("state-filter").addEventListener("change", () => renderHistory(currentRuns));
byId("run-search").addEventListener("input", () => renderHistory(currentRuns));
byId("clear-day").addEventListener("click", () => selectDay(""));
byId("resume").addEventListener("click", () => submit(`/api/runs/${selected}/resume`));
void refresh();
setInterval(refresh, 1600);
