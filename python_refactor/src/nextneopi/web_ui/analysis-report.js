const completed = new Set(["SUCCEEDED", "CACHED"]);
const taskStates = { SUCCEEDED: "已完成", CACHED: "已复用", FAILED: "失败", SKIPPED: "跳过" };
const downloads = { filtered: "筛选表 TSV", all: "全量表 TSV", report: "病例摘要 JSON" };

export function node(tag, text, className) {
  const element = document.createElement(tag);
  if (text !== undefined) element.textContent = text;
  if (className) element.className = className;
  return element;
}

function link(text, href) {
  const anchor = node("a", text);
  anchor.href = href;
  if (href.startsWith("#")) {
    anchor.addEventListener("click", (event) => {
      if (event.metaKey || event.ctrlKey || event.shiftKey || event.altKey) return;
      const target = document.getElementById(href.slice(1));
      if (!target) return;
      event.preventDefault();
      if (location.hash !== href) history.pushState(null, "", href);
      target.tabIndex = -1;
      target.focus({ preventScroll: true });
      target.scrollIntoView({ block: "start" });
    });
  }
  return anchor;
}

export function table(title, columns, rows, className = "") {
  const view = node("table", undefined, `report-table ${className}`);
  view.setAttribute("aria-label", title);
  const heading = view.createTHead().insertRow();
  for (const column of columns) {
    const cell = node("th", column);
    cell.scope = "col";
    heading.append(cell);
  }
  const body = view.createTBody();
  for (const values of rows) {
    const row = body.insertRow();
    for (const value of values) row.insertCell().append(value);
  }
  return view;
}

// Older reports can lack evidence references. Keep their original table layout.
export function candidateTable(title, columns, records, values, className = "") {
  const enabled = records.some((item) => item.evidence_url);
  const rows = records.map((item) => {
    const cells = values(item);
    if (!enabled) return cells;
    if (!item.evidence_url) return [...cells, "—"];
    const button = node("button", "查看证据", "evidence-open");
    button.type = "button";
    button.setAttribute("data-evidence-url", item.evidence_url);
    button.setAttribute("aria-haspopup", "dialog");
    const name = item.id ?? [item.gene, item.peptide, item.hla].filter(Boolean).join(" · ");
    if (name) button.setAttribute("aria-label", `查看证据 · ${name}`);
    return [...cells, button];
  });
  return table(title, enabled ? [...columns, "证据"] : columns, rows, enabled ? className + " has-evidence" : className);
}

function caseAnchor(item) {
  return `case-${item.case_id}`;
}

function stageAnchor(item, index) {
  return `${caseAnchor(item)}-stage-${index + 1}`;
}

function reportIndex(item) {
  const nav = node("nav", undefined, "card report-index");
  nav.setAttribute("aria-label", "报告目录");
  const list = node("ul");
  const entries = [["报告摘要", "#report-overview"], ...item.stages.map((stage, index) => [stage.title, `#${stageAnchor(item, index)}`])];
  if (item.result?.candidates.some((row) => row.evidence_url)) entries.splice(1, 0, ["候选证据", "#candidate-explorer"]);
  for (const [text, href] of entries) {
    const item = node("li");
    item.append(link(text, href));
    list.append(item);
  }
  nav.append(node("h2", "报告目录"), list);
  return nav;
}

function reportOverview(item) {
  const overview = node("section", undefined, "card report-overview");
  overview.id = "report-overview";
  const tasks = item.tasks;
  const metrics = [
    ["病例状态", caseStatus(item)],
    ["筛选前候选", item.result?.all_count ?? "—"],
    ["通过筛选", item.result?.filtered_count ?? "—"],
    ["完成任务", `${tasks.filter((task) => completed.has(task.state)).length} / ${tasks.length}`],
  ];
  const totals = node("dl", undefined, "metrics");
  for (const [label, value] of metrics) {
    const metric = node("div");
    metric.append(node("dt", label), node("dd", value));
    totals.append(metric);
  }
  overview.append(node("h2", "报告摘要"), totals);
  const insights = node("div", undefined, "report-insights");
  insights.append(screeningSummary(item.result), workflowSummary(item));
  overview.append(insights);
  return overview;
}

function meter(value, max, label, tone = "") {
  const indicator = node("meter", undefined, `summary-meter ${tone}`);
  indicator.max = max;
  indicator.value = value;
  indicator.setAttribute("aria-label", label);
  indicator.textContent = `${value} / ${max}`;
  return indicator;
}

function screeningSummary(result) {
  const card = node("section", undefined, "report-insight");
  card.append(node("h3", "候选筛选"));
  if (!result || !result.all_count) {
    card.append(node("p", result ? "无候选，未计算通过率。" : "此轮未生成候选表。", "muted"));
    return card;
  }
  const { all_count: total, filtered_count: kept } = result;
  const rate = new Intl.NumberFormat("zh-CN", { style: "percent", maximumFractionDigits: 1 }).format(kept / total);
  card.append(node("strong", rate, "screening-rate"), node("p", `${kept} 条入选 · ${total - kept} 条未通过`, "muted"));
  card.append(meter(kept, total, `${total} 条候选中 ${kept} 条入选`), link("查看候选明细", "#candidate-explorer"));
  return card;
}

function workflowSummary(item) {
  const card = node("section", undefined, "report-insight");
  card.append(node("h3", "阶段完成情况"));
  const stages = node("ul", undefined, "stage-summary");
  for (const [index, stage] of item.stages.entries()) {
    const count = stage.tasks.filter((task) => completed.has(task.state)).length;
    const total = stage.tasks.length;
    const row = node("li");
    row.append(link(stage.title, `#${stageAnchor(item, index)}`), meter(count, total, `${stage.title}完成 ${count} 项，共 ${total} 项`, count < total ? "incomplete" : ""));
    row.append(node("span", `${count}/${total}`));
    stages.append(row);
  }
  card.append(stages);
  return card;
}

function caseStatus(item) {
  return item.state === "SUCCEEDED" ? "完成" : "失败";
}

function taskTable(stage) {
  const rows = stage.tasks.map((task) => {
    const label = node("span", task.label);
    if (task.upstream.length) label.append(node("small", `上游任务 ${task.upstream.join("、")}`, "upstream"));
    const state = task.artifact_status === "EMPTY" ? "候选为空" : taskStates[task.state] ?? task.state;
    const artifact = task.download ? link("JSON", task.download) : "—";
    if (task.download) artifact.setAttribute("aria-label", `下载${task.label}任务记录 JSON`);
    return [label, state, artifact];
  });
  return table(`${stage.title}任务`, ["任务", "状态", "任务记录"], rows, "record-table");
}

function evidenceGrid(stage) {
  const grid = node("div", undefined, "evidence-grid");
  for (const task of stage.tasks) {
    for (const view of task.tables) {
      const item = node("section", undefined, "evidence");
      const title = ["变异列表", "模拟注释", "模拟定相"].includes(view.title) ? task.label : view.title;
      item.append(node("h4", `${title}（${view.rows.length}）`));
      if (view.rows.length) {
        const data = table(title, view.columns, view.rows);
        if (task.name === "annotate") {
          view.rows.forEach(([variant], index) => {
            data.tBodies[0].rows[index].id = `annotation-${variant}`;
          });
        }
        item.append(data);
      } else {
        item.append(node("p", "无条目"));
      }
      grid.append(item);
    }
  }
  return grid;
}

function candidateExplorer(item) {
  const explorer = node("section", undefined, "candidate-explorer");
  explorer.id = "candidate-explorer";
  const candidates = item.result.candidates;
  const provenance = candidates.some((row) => row.variant_id);
  const annotation = item.stages.flatMap((stage) => stage.tasks).find((task) => task.name === "annotate");
  const annotated = new Set(annotation?.tables.flatMap((view) => view.rows.map(([variant]) => variant)));
  const controls = node("div", undefined, "candidate-controls");
  const queryLabel = node("label", "搜索候选");
  const query = node("input");
  query.type = "search";
  query.placeholder = provenance ? "候选编号、来源变异、定相组" : "候选编号";
  queryLabel.append(query);
  const statusLabel = node("label", "筛选结果");
  const status = node("select");
  for (const [value, label] of [["", "全部"], ["passed", "已入选"], ["excluded", "未通过"]]) {
    const option = node("option", label);
    option.value = value;
    status.append(option);
  }
  statusLabel.append(status);
  controls.append(queryLabel, statusLabel);
  const count = node("p", undefined, "muted candidate-count");
  count.setAttribute("aria-live", "polite");
  const results = node("div", undefined, "candidate-scroll");
  results.tabIndex = 0;
  results.setAttribute("role", "region");
  results.setAttribute("aria-label", "候选明细表");
  if (candidates.some((row) => row.evidence_url)) {
    explorer.append(node("h4", "候选证据"), node("p", "选择候选后可核对来源和筛选记录，也可以就这条记录提问。", "muted stage-note"));
  }
  explorer.append(controls, count, results);

  function filter() {
    const term = query.value.trim().toLowerCase();
    const matching = candidates.filter((row) => (!status.value || row.passed === (status.value === "passed"))
      && [row.id, row.variant_id, row.phase_group].some((value) => value?.toLowerCase().includes(term)));
    count.textContent = `显示 ${matching.length} / ${candidates.length} 条候选`;
    if (!matching.length) {
      results.replaceChildren(node("p", "没有符合条件的候选。", "muted stage-note"));
      return;
    }
    const columns = provenance ? ["候选编号", "来源变异", "定相组", "排序", "筛选结果"] : ["候选编号", "筛选结果"];
    results.replaceChildren(candidateTable("最终候选结果", columns, matching, (row) => {
      const state = node("span", row.passed ? "通过" : "未通过");
      if (row.passed) state.className = "passed";
      const variant = annotated.has(row.variant_id) ? link(row.variant_id, `#annotation-${row.variant_id}`) : row.variant_id ?? "—";
      return provenance ? [row.id, variant, row.phase_group ?? "—", row.rank ?? "—", state] : [row.id, state];
    }, provenance ? "provenance-table" : ""));
  }

  query.addEventListener("input", filter);
  status.addEventListener("change", filter);
  filter();
  return explorer;
}

function finalResults(item) {
  const view = node("div");
  const result = item.result;
  if (result?.candidates.length) {
    view.append(candidateExplorer(item));
  } else {
    view.append(node("p", result ? "候选表为空。" : "该病例未生成候选表。", "muted stage-note"));
  }
  const files = node("div", undefined, "downloads");
  for (const [kind, label] of Object.entries(downloads)) {
    if (item.files[kind]) files.append(link(label, item.files[kind]));
  }
  if (files.childElementCount) view.append(files);
  return view;
}

function caseReport(item) {
  const article = node("article", undefined, "card case-report");
  article.id = caseAnchor(item);
  const title = node("header", undefined, "case-title");
  const badge = node("span", caseStatus(item), "status");
  if (item.state !== "SUCCEEDED") badge.dataset.tone = "error";
  title.append(node("h2", `病例 ${item.case_id}`), badge);
  article.append(title);
  if (item.result) {
    const { all_count: all, filtered_count: kept } = item.result;
    article.append(node("p", `${all} 条候选，${kept} 条通过筛选`, "muted case-summary"));
  }

  const stages = item.stages;
  for (const [index, stage] of stages.entries()) {
    const section = node("section", undefined, "report-stage");
    section.id = stageAnchor(item, index);
    const finished = stage.tasks.filter((task) => completed.has(task.state)).length;
    const heading = node("header", undefined, "stage-title");
    heading.append(node("h3", stage.title), node("p", `${finished} / ${stage.tasks.length} 项任务完成`, "muted"));
    section.append(heading);
    const evidence = evidenceGrid(stage);
    if (evidence.childElementCount) section.append(evidence);
    if (stage.tasks.some((task) => task.name === "report")) section.append(finalResults(item));
    section.append(taskTable(stage));
    article.append(section);
  }
  if (!stages.some((stage) => stage.tasks.some((task) => task.name === "report"))) article.append(finalResults(item));
  return article;
}

export function reportView(run) {
  const [item] = run.cases;
  const layout = node("div", undefined, "report-layout");
  const content = node("div", undefined, "report-content");
  content.append(reportOverview(item), caseReport(item));
  layout.append(reportIndex(item), content);
  return layout;
}
