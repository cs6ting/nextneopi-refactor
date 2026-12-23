import { node, reportView } from "/analysis-report.js";

const byId = (id) => document.getElementById(id);
const statusLabels = {
  QUEUED: "已提交", RUNNING: "分析中", SUCCEEDED: "分析完成", PARTIAL_SUCCESS: "部分样本已完成",
  FAILED: "分析失败", BACKEND_ERROR: "分析失败", INPUT_ERROR: "未能开始分析", INTERRUPTED: "分析已中断",
};
const active = new Set(["QUEUED", "RUNNING"]);
const retryable = new Set(["FAILED", "PARTIAL_SUCCESS", "INTERRUPTED", "BACKEND_ERROR"]);
const formatter = new Intl.DateTimeFormat("zh-CN", { dateStyle: "medium", timeStyle: "short" });
const storageKey = "nextneopi.my-analyses";
const identifier = /^[A-Za-z0-9][A-Za-z0-9_-]{0,63}$/;

let records = loadHistory();
let selected = null;
let selectedCase = null;
let selectedAttempt = null;
let currentState = null;
let revision = 0;
let timer;
let examples = [];
let published = [];
let exampleChoice = null;
let canRetry = false;
let submitting = false;
let previewOnly = true;
let agentModel = null;
let maxUploadGib = null;
let optionsRequested = false;

async function request(path, method = "GET") {
  const response = await fetch(path, { method });
  if (!response.ok) throw Object.assign(new Error("请求失败"), { status: response.status });
  return response.json();
}

function loadHistory() {
  try {
    const entries = JSON.parse(localStorage.getItem(storageKey)) ?? [];
    return entries.filter((entry) => /^web-[0-9a-f]{12}$/.test(entry?.id)
      && Number.isFinite(Date.parse(entry.submittedAt)));
  } catch {
    return [];
  }
}

function remember(run) {
  const merged = new Map([...loadHistory(), ...records].map((entry) => [entry.id, entry]));
  if (!merged.has(run.run_id)) {
    merged.set(run.run_id, { id: run.run_id, submittedAt: run.started_at, caseId: run.submission?.case_id });
  }
  records = [...merged.values()].sort((a, b) => Date.parse(b.submittedAt) - Date.parse(a.submittedAt));
  try {
    localStorage.setItem(storageKey, JSON.stringify(records));
  } catch {
    // Analyses remain accessible in this page if browser storage is unavailable.
  }
}

function message(id, text = "") {
  const target = byId(id);
  target.textContent = text;
  target.hidden = !text;
}

function updateButtons() {
  const busy = previewOnly || submitting || active.has(currentState);
  byId("submit-analysis").disabled = busy;
  byId("run-demo").disabled = !exampleChoice || busy;
  byId("retry-analysis").hidden = previewOnly || !canRetry || !retryable.has(currentState);
  byId("retry-analysis").disabled = submitting;
}

function renderHistory() {
  byId("empty-history").hidden = records.length > 0;
  const entries = records.map(({ id, submittedAt, caseId }) => {
    const item = node("li");
    const choice = node("a", undefined, "history-choice");
    choice.href = reportLink(id, identifier.test(caseId ?? "") ? caseId : null);
    choice.append(node("span", formatter.format(new Date(submittedAt))), node("small", id));
    if (caseId) choice.append(node("strong", caseId));
    item.append(choice);
    return item;
  });
  byId("history-items").replaceChildren(...entries);
}

function reportLink(runId, caseId = null, attempt = null) {
  const query = new URLSearchParams({ run: runId });
  if (caseId) query.set("case", caseId);
  if (attempt) query.set("attempt", attempt);
  return "/?" + query.toString();
}

function renderVersions(run) {
  const versions = run.versions ?? [];
  const visible = versions.length > 1 || (versions.length > 0 && (selectedAttempt || active.has(run.state)));
  const control = byId("report-version");
  control.hidden = !visible;
  if (!visible) return;
  const select = byId("report-attempt");
  const latest = node("option", "最新一轮");
  latest.value = "";
  const options = versions.map((version) => {
    const choice = node("option", `第 ${version.attempt} 轮 · ${statusLabels[version.state] ?? version.state}`);
    choice.value = version.attempt;
    return choice;
  });
  select.replaceChildren(latest, ...options);
  select.value = selectedAttempt ?? "";
}

function renderStatus(run) {
  currentState = run.state;
  updateButtons();
  const badge = node("span", statusLabels[run.state] ?? run.state, "status");
  badge.dataset.tone = active.has(run.state) ? "active" : run.state === "SUCCEEDED" ? "success" : "error";
  const time = node("time", formatter.format(new Date(run.started_at)));
  time.dateTime = run.started_at;
  const metadata = [run.run_id];
  if (selectedCase) metadata.push("病例 " + selectedCase);
  if (run.input_layout) metadata.push(run.input_layout === "paired" ? "双端 WES" : "单端 WES");
  if (run.attempt) metadata.push("第 " + run.attempt + " 轮");
  byId("analysis-status").replaceChildren(badge, time, node("span", metadata.join(" · "), "run-name"));
}

function showProgress(title, detail) {
  const wait = node("section", undefined, "card waiting");
  const progress = node("progress");
  progress.setAttribute("aria-label", title);
  wait.append(node("h2", title), node("p", detail), progress);
  byId("analysis-results").replaceChildren(wait);
  byId("analysis-results").setAttribute("aria-busy", "true");
}

function restoreReportAnchor() {
  const anchor = document.getElementById(location.hash.slice(1));
  if (anchor && byId("my-analyses").contains(anchor)) {
    requestAnimationFrame(() => {
      if (anchor.isConnected) anchor.scrollIntoView({ block: "start", behavior: "instant" });
    });
  }
}

function showReport(report) {
  const view = byId("analysis-results");
  view.replaceChildren(reportView(report));
  view.removeAttribute("aria-busy");
  const pdf = byId("report-pdf");
  if (report.report_pdf) pdf.href = report.report_pdf;
  pdf.hidden = !report.report_pdf;
  restoreReportAnchor();
}

function showCaseList(run) {
  const panel = node("section", undefined, "card report-choices");
  panel.append(node("h2", "选择要查看的病例报告"));
  for (const item of run.cases) {
    const link = node("a", undefined, "case-report-link");
    link.href = reportLink(run.run_id, item.case_id, selectedAttempt);
    link.append(node("strong", item.case_id), node("span", item.state === "SUCCEEDED" ? "已完成" : "失败", "muted"));
    panel.append(link);
  }
  const view = byId("analysis-results");
  view.replaceChildren(panel);
  view.removeAttribute("aria-busy");
}

async function monitor(id, version, snapshot) {
  try {
    const attemptQuery = selectedAttempt ? `?attempt=${selectedAttempt}` : "";
    const run = snapshot ?? await request(`/api/runs/${id}${attemptQuery}`);
    if (version !== revision) return;
    message("analysis-message");
    const stateChanged = currentState !== run.state;
    if (stateChanged) renderStatus(run);
    renderVersions(run);
    if (active.has(run.state)) {
      if (stateChanged) showProgress(statusLabels[run.state], "分析完成后，这里会自动显示所选病例的报告。");
      timer = setTimeout(monitor, 900, id, version);
      return;
    }
    if (run.cases.length) {
      canRetry = !selectedAttempt && run.cases.length === 1;
      const item = selectedCase ? run.cases.find((value) => value.case_id === selectedCase)
        : run.cases.length === 1 ? run.cases[0] : null;
      if (!item) {
        updateButtons();
        showCaseList(run);
        if (selectedCase) message("analysis-message", "找不到所选病例，请从下方列表选择。");
        return;
      }
      selectedCase = item.case_id;
      history.replaceState(null, "", reportLink(id, selectedCase, selectedAttempt) + location.hash);
      const report = await request(item.report_url);
      if (version !== revision) return;
      const batch = byId("batch-reports");
      batch.href = reportLink(id, null, selectedAttempt);
      batch.hidden = run.cases.length === 1;
      renderStatus(report);
      showReport(report);
      return;
    }
    canRetry = !selectedAttempt && run.submission?.entry !== "example_batch";
    updateButtons();
    byId("analysis-results").replaceChildren();
    byId("analysis-results").removeAttribute("aria-busy");
    message("analysis-message", run.state === "INPUT_ERROR" ? "暂时无法开始分析，请重新提交样本。" : "这次分析未生成报告。");
  } catch (error) {
    if (version !== revision) return;
    if (error.status === 404) {
      currentState = null;
      updateButtons();
      byId("analysis-status").replaceChildren();
      byId("analysis-results").replaceChildren();
      byId("analysis-results").removeAttribute("aria-busy");
      message("analysis-message", "这次分析的记录已不可用。");
    } else {
      message("analysis-message", "暂时无法读取报告，正在重新连接。");
      timer = setTimeout(monitor, 3000, id, version);
    }
  }
}

function selectAnalysis(id, snapshot, caseId = null, attempt = null) {
  clearTimeout(timer);
  if (snapshot && id !== selected) history.pushState(null, "", reportLink(id, caseId));
  selected = id;
  selectedCase = caseId;
  selectedAttempt = attempt;
  currentState = null;
  canRetry = false;
  revision += 1;
  byId("input-view").hidden = true;
  byId("my-analyses").hidden = false;
  byId("analysis-status").textContent = "正在读取分析状态…";
  byId("report-pdf").hidden = true;
  byId("batch-reports").hidden = true;
  byId("report-version").hidden = true;
  message("analysis-message");
  showProgress("正在读取报告", "稍候即可查看分析状态。");
  if (snapshot) {
    window.scrollTo({ top: 0, behavior: "instant" });
    byId("analyses-title").focus({ preventScroll: true });
  }
  updateButtons();
  void monitor(id, revision, snapshot);
}

function route() {
  if (!optionsRequested) void loadOptions();
  const params = new URL(location.href).searchParams;
  const linkedRun = params.get("run");
  const requestedCase = params.get("case");
  const caseId = identifier.test(requestedCase ?? "") ? requestedCase : null;
  const requestedAttempt = params.get("attempt");
  const attempt = /^[1-9][0-9]{0,7}$/.test(requestedAttempt ?? "") ? requestedAttempt : null;
  if (identifier.test(linkedRun ?? "")) {
    if (selected === linkedRun && selectedCase === caseId && selectedAttempt === attempt) {
      restoreReportAnchor();
      return;
    }
    selectAnalysis(linkedRun, null, caseId, attempt);
    return;
  }
  clearTimeout(timer);
  revision += 1;
  selected = null;
  selectedCase = null;
  selectedAttempt = null;
  currentState = null;
  byId("input-view").hidden = false;
  byId("my-analyses").hidden = true;
  renderEntry();
  renderHistory();
  updateButtons();
}

function sendFiles(path, form) {
  const data = new FormData(form);
  const bytes = [...data.values()].reduce((size, value) => size + (value instanceof File ? value.size : 0), 0);
  if (maxUploadGib && bytes >= maxUploadGib * 1024 ** 3) {
    throw new Error(`单次上传上限为 ${maxUploadGib} GiB。`);
  }
  const bar = byId("upload-progress");
  bar.value = 0;
  bar.hidden = false;
  message("upload-status", "正在上传文件…");
  return new Promise((resolve, reject) => {
    const xhr = new XMLHttpRequest();
    xhr.open("POST", path);
    xhr.responseType = "json";
    xhr.upload.onprogress = (event) => {
      if (event.lengthComputable) bar.value = Math.round(event.loaded * 100 / event.total);
    };
    xhr.upload.onload = () => message("upload-status", "上传完成，正在检查文件…");
    xhr.onload = () => {
      if (xhr.status === 202 && xhr.response?.run_id) resolve(xhr.response);
      else reject(Object.assign(new Error(xhr.response?.error ?? "上传失败，请重试。"), { status: xhr.status }));
    };
    xhr.onerror = () => reject(new Error("上传中断，请检查连接后重试。"));
    xhr.send(data);
  });
}

async function submit(path, form = null) {
  if (previewOnly || submitting) return;
  submitting = true;
  updateButtons();
  const target = form ? "submit-message" : path.endsWith("/resume") ? "analysis-message" : "demo-message";
  message(target);
  try {
    const run = form ? await sendFiles(path, form) : await request(path, "POST");
    remember(run);
    selectAnalysis(run.run_id, run, run.submission?.case_id ?? selectedCase);
    if (form) {
      form.reset();
      syncLayout();
    }
  } catch (error) {
    const fallback = form ? error.message : "提交失败，请检查连接后重试。";
    message(target, error.status === 409 ? "暂时有其他分析正在运行，请稍后再试。" : fallback);
  } finally {
    byId("upload-progress").hidden = true;
    message("upload-status");
    submitting = false;
    updateButtons();
  }
}

async function loadOptions() {
  optionsRequested = true;
  try {
    const workflow = await request("/api/workflow");
    previewOnly = Boolean(workflow.preview_only);
    agentModel = workflow.agent_model;
    byId("preview-modules").hidden = !previewOnly;
    document.querySelector(".entry-grid").hidden = previewOnly;
    document.querySelector(".examples").hidden = previewOnly;
    if (previewOnly) {
      byId("published-title").textContent = "已发布报告 · 只读";
      for (const input of form.querySelectorAll("input")) input.disabled = true;
    }
    published = workflow.original_reports ?? (workflow.original_report ? [workflow.original_report] : []);
    if (published.length === 1) {
      const [report] = published;
      const entry = byId("original-entry");
      entry.href = report.url;
      byId("original-entry-case").textContent = `查看 ${report.case}${report.comparison ? " · 含版本对照" : ""}`;
      entry.hidden = false;
    } else if (published.length) {
      const list = byId("original-reports");
      list.hidden = false;
      byId("published-search").addEventListener("input", renderPublished);
      renderPublished();
      if (location.hash === "#original-reports" && !selected) list.scrollIntoView();
    }
    examples = workflow.examples;
    if (!selected) renderEntry();
    maxUploadGib = workflow.max_upload_gib;
    byId("upload-hint").textContent = `支持 .fastq、.fq 及 .gz 压缩文件。单次最多 ${maxUploadGib} GiB。`;
    updateButtons();
  } catch {
    message("sample-count", "暂时无法读取示例样本，请刷新页面重试。");
    message("example-info", "暂时无法读取病例，请刷新页面重试。");
  }
}

function renderPublished() {
  const query = byId("published-search").value.trim().toLowerCase();
  const matches = published.filter((entry) => entry.case.toLowerCase().includes(query));
  byId("published-count").textContent = matches.length
    ? `显示 ${matches.length} / ${published.length} 例。选择病例，查看候选短肽和证据来源。`
    : "找不到匹配的病例，请尝试其他编号。";
  byId("published-cases").replaceChildren(...matches.map((entry) => {
    const row = node("li");
    const link = node("a", undefined, "case-report-link");
    link.href = entry.url;
    link.append(node("strong", entry.case), node("span", entry.comparison ? "含版本对照" : "查看报告", "muted"));
    row.append(link);
    return row;
  }));
}

function exampleDescription(item) {
  const layout = item.layout === "paired" ? "双端" : "单端";
  const count = item.total ? `${item.total} 条候选，${item.kept} 条入选` : "无候选";
  return `${layout}${item.gzip ? " · gzip" : ""} · ${count}`;
}

function renderEntries() {
  if (!examples.length) return;
  const entries = examples.flatMap((group) => group.cases.map((item) => ({ ...item, group: group.id })));
  message("sample-count", `${entries.length} 个模拟病例，每个病例可单独运行。`);
  const list = byId("example-cases");
  list.replaceChildren(...entries.map((entry) => {
    const row = node("li");
    const link = node("a", undefined, "case-report-link");
    link.href = `/examples/${entry.group}/${entry.id}`;
    link.append(node("strong", entry.id), node("span", exampleDescription(entry), "muted"));
    row.append(link);
    return row;
  }));
  list.hidden = false;
}

function renderEntry() {
  const [, page, group, id] = location.pathname.split("/");
  const upload = !previewOnly && (page === "single" || page === "paired");
  const demo = !previewOnly && page === "examples";
  byId("entry-menu").hidden = upload || demo;
  byId("analysis-history").hidden = upload || demo;
  byId("upload-panel").hidden = !upload;
  byId("example-panel").hidden = !demo;
  byId("page-title").textContent = upload ? (page === "single" ? "单端 WES 分析" : "双端 WES 分析")
    : demo ? "运行演示病例" : "肿瘤新抗原分析";
  const workspace = published.length && !demo && !upload;
  byId("entry-mode").textContent = workspace ? "分析工作台" : "演示工作流";
  byId("entry-intro").textContent = upload || demo ? "提交后生成这一病例的独立报告。"
    : workspace ? "打开已发布的病例追溯候选证据，或用演示工作流体验分析过程。"
    : "选择上传样本或运行演示病例。在报告中逐条追溯候选来源和筛选记录。";
  exampleChoice = null;
  if (previewOnly) {
    byId("entry-mode").textContent = "本地预览";
    byId("entry-intro").textContent = agentModel
      ? "查看已发布报告、任务调研和验收依据。编排的实际来源见各条记录。"
      : "查看已发布报告、任务调研和验收依据，或用合成数据体验规则编排。";
    return;
  }
  if (upload) {
    const layout = form.elements.namedItem("layout");
    layout.defaultValue = page;
    layout.value = page;
    form.action = `/api/runs/upload/${page}`;
    syncLayout();
  } else if (demo) {
    const item = examples.find((entry) => entry.id === group)?.cases.find((entry) => entry.id === id);
    if (item) {
      exampleChoice = { group, id };
      byId("example-title").textContent = `病例 ${id}`;
      message("example-info", exampleDescription(item));
    } else if (examples.length) {
      message("example-info", "找不到该演示病例。");
    }
  } else {
    renderEntries();
  }
}

function syncLayout() {
  const paired = form.elements.namedItem("layout").value === "paired";
  for (const field of document.querySelectorAll(".second-read")) {
    field.hidden = !paired;
    field.querySelector("input").disabled = !paired;
  }
}

const form = byId("sample-upload");
form.addEventListener("submit", (event) => {
  event.preventDefault();
  void submit(form.getAttribute("action"), form);
});
byId("run-demo").addEventListener("click", () => {
  if (exampleChoice) void submit(`/api/runs/examples/${exampleChoice.group}/${exampleChoice.id}`);
});
byId("retry-analysis").addEventListener("click", () => submit(`/api/runs/${selected}/resume`));
byId("report-attempt").addEventListener("change", (event) => {
  location.assign(reportLink(selected, selectedCase, event.target.value) + location.hash);
});
window.addEventListener("popstate", route);
route();
syncLayout();

if (["/", "/reports"].includes(location.pathname) && !new URLSearchParams(location.search).has("run")) {
  import("/workflow-map.js").then(({ setupResearchHome }) => setupResearchHome()).catch(() => {});
}
