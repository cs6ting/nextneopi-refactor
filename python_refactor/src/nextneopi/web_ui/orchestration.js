const endpoint = "/api/orchestration";
const get = (id) => document.getElementById(id);
const fields = get("plan-fields");
const modulePicker = get("orch-module");
const goalInput = get("orch-goal");
const fileInput = get("evidence-file");
const evidenceFilter = get("evidence-filter");
const statuses = {
  awaiting_evidence: ["等待证据", "info"],
  needs_review: ["需继续复核", "caution"],
  reviewed: ["已复核", "success"],
  closed: ["已关闭", "neutral"],
};
const observations = [
  ["shared", "检出且取值相同"], ["single", "仅一种方法检出"], ["partial", "部分方法检出"],
  ["conflict", "取值冲突"], ["negative", "均未检出"], ["unassessed", "无法评估"],
];
const modeLabel = { llm: "模型辅助", rules: "规则", fallback: "规则回退", manual: "手动指定" };
const comparisonChoice = get("comparison-choice");
const examples = {
  fusion: "只加一种方法，重点补查有争议的融合事件。",
  hla: "在相同分辨率下对照三种 HLA 分型结果，标出不一致的位点。",
  repertoire: "比较 MiXCR 和 TRUST4，区分克隆未检出和丰度不同。",
  expression: "对照全部方法的基因表达量，核查零值和缺失记录。",
};
let suggestedGoal = "";
const verdicts = {
  agreement: ["方法间一致", "success"], differences: ["方法间有分歧", "caution"],
  insufficient: ["证据不足", "caution"],
};
let config;
let session;
let taskMap;
let busy = false;
let retry;

const rootParams = new URLSearchParams(location.search);
const viewLabels = {
  overview: ["流程编排", "查看历史编排、调研依据与待核查项。"],
  plan: ["编排与复核", "为一个模块生成计划，再逐项复核证据。"],
  tasks: ["流程任务图", "查看节点依赖、下游任务和可关联的多方法对照。"],
  research: ["任务调研", "按任务查看参考仓库、补充调研和适用限制。"],
  acceptance: ["本地验收", "按任务查看本地验收依据和待核查项。"],
  blind: ["验收盲测", "隐藏旧结论，由 Codex 独立判断后逐项对照。"],
};
let workspaceView = "overview";

function setupResearchView(view) {
  import("/workflow-map.js").then(({ setupResearch }) => setupResearch(view)).catch(() => {
    get(view === "overview" ? "overview-status" : "research-message").textContent = "无法加载资料视图，请刷新页面。";
  });
}

function switchView(view) {
  workspaceView = view;
  document.body.dataset.workspaceView = view;
  const [title, detail] = viewLabels[view];
  get("page-title").textContent = title;
  get("workspace-description").textContent = detail;
  get("new-plan-link").hidden = view === "plan";
  get("blind-view").hidden = view !== "blind";
  const research = view === "research" || view === "acceptance";
  get("research-view").hidden = !research;
  if (!research && view !== "overview") {
    get("research-metrics").hidden = get("research-meta").hidden = true;
  }
  get("orch-layout").hidden = view !== "overview" && view !== "plan";
  get("workspace-overview").hidden = view !== "overview";
  get("orch-main").hidden = view !== "plan";
  get("orch-boundary").hidden = view !== "plan";
  get("orch-flow").hidden = view !== "plan";
  get("workflow-map").hidden = view !== "tasks" || !taskMap;
  get("map-unavailable").hidden = view !== "tasks" || !config || !!taskMap;
  if (view === "tasks" && taskMap) get("workflow-map").open = true;
  for (const item of document.querySelectorAll("[data-view-tab], [data-workspace-link]")) {
    if ((item.dataset.viewTab || item.dataset.workspaceLink) === view ||
        (view === "plan" && item.dataset.workspaceLink === "overview")) {
      item.setAttribute("aria-current", "page");
    } else item.removeAttribute("aria-current");
  }
}

function element(tag, value, className) {
  const item = document.createElement(tag);
  if (value !== undefined) item.textContent = value;
  if (className) item.className = className;
  return item;
}

function list(values, render = (value) => element("li", value)) {
  const ul = element("ul", undefined, "orch-list");
  ul.append(...values.map(render));
  return ul;
}

function pill(target, [label, tone]) {
  target.textContent = label;
  target.dataset.tone = tone;
}

function message(value, tone = "info", action) {
  retry = action;
  get("orch-notice").hidden = !value;
  get("orch-notice").dataset.tone = tone;
  get("orch-message").textContent = value;
  get("orch-retry").hidden = !action;
}

async function request(path = "", payload) {
  const options = { headers: { Accept: "application/json" }, cache: "no-store" };
  if (payload !== undefined) {
    options.method = "POST";
    options.headers["Content-Type"] = "application/json";
    options.body = typeof payload === "string" ? payload : JSON.stringify(payload);
  }
  const response = await fetch(endpoint + path, options);
  const data = await response.json().catch(() => null);
  if (!response.ok || !data || typeof data !== "object") {
    const error = new Error(typeof data?.error === "string" ? data.error :
      response.ok ? "服务返回了无法读取的响应。" : `请求失败（${response.status}）。`);
    error.status = response.status;
    throw error;
  }
  return data;
}

function syncControls() {
  fields.disabled = busy || !config?.enabled || !config.modules.length;
  get("orch-retry").disabled = busy;
  get("close-session").disabled = busy || !config?.enabled;
  get("submit-evidence").disabled = busy || !config?.enabled;
  fileInput.disabled = busy || !config?.enabled;
  get("scenario-field").hidden = !get("orch-demo").checked || !config?.features?.includes("demo_scenario");
  for (const button of get("session-list").querySelectorAll("button")) button.disabled = busy || !config?.enabled;
}

async function action(work, recover) {
  if (busy) return;
  busy = true;
  message("");
  syncControls();
  try {
    await work();
  } catch (error) {
    const conflict = error.status === 409;
    const detail = error.message === "Failed to fetch" ? "无法连接编排服务。" : error.message;
    message(conflict ? `${detail} 请刷新记录后再提交。` : detail, "error",
      conflict && session ? () => loadSession(session.id) : recover);
  } finally {
    busy = false;
    syncControls();
  }
}

function showModule() {
  const selected = config?.modules.find((item) => item.id === modulePicker.value);
  if (config?.preview_only && (!goalInput.value.trim() || goalInput.value === suggestedGoal)) {
    suggestedGoal = examples[selected?.id] || "";
    goalInput.value = suggestedGoal;
  }
  get("module-scope").textContent = selected?.scope || "";
  get("module-scope").hidden = !selected?.scope;
  get("method-options").hidden = !selected || !config.features?.includes("method_selection");
  comparisonChoice.replaceChildren(new Option("根据目标自动选择", ""));
  if (selected) {
    const [base, ...others] = selected.methods;
    for (const method of others) {
      comparisonChoice.add(new Option(`${base.label} + ${method.label}`, method.id));
    }
    comparisonChoice.add(new Option(selected.methods.map(m => m.label).join(" + "), others.map(m => m.id).join(",")));
    const automatic = !config.model ? "自动编排使用规则。" : "";
    get("comparison-note").textContent = `保留 ${base.label} 作为基线。${automatic}手动选择优先。`;
  }
  const advice = get("module-research");
  const contents = researchAdvice(selected?.research, selected?.methods);
  advice.replaceChildren(...contents);
  advice.hidden = !contents.length;
}

function stamp(value) {
  const date = new Date(value);
  return !value || Number.isNaN(date.getTime()) ? "" :
    new Intl.DateTimeFormat("zh-CN", { dateStyle: "medium", timeStyle: "short" }).format(date);
}

function showHistory() {
  const history = get("session-list");
  history.replaceChildren();
  for (const record of config.sessions) {
    const item = element("li");
    const button = element("button", undefined, "orch-history-button");
    button.type = "button";
    if (record.id === session?.id) button.setAttribute("aria-current", "true");
    const bothAgents = (record.plan?.mode || record.plan_mode) === "llm"
      && (record.review?.mode || record.review_mode) === "llm";
    button.append(element("strong", record.title + (bothAgents ? " · 双 Agent" : "")), element("span", record.goal),
      element("small", [scenarioLabel(record), statuses[record.status]?.[0], stamp(record.updated_at)]
        .filter(Boolean).join(" · ")));
    button.addEventListener("click", () => loadSession(record.id));
    item.append(button);
    history.append(item);
  }
  get("history-empty").textContent = "暂无编排记录。";
  get("history-empty").hidden = config.sessions.length > 0;
  get("preview-guide").hidden = !config.preview_only || config.sessions.length > 0;
}

function scenarioLabel(record) {
  if (!record.demo) return "导入对照";
  return record.scenario === "matched" ? "合成 · 全部匹配" : record.scenario === "mixed" ? "合成 · 有分歧" : "演示";
}

const decisions = { pass: "本轮通过", review: "需复核", insufficient: "证据不足", agreement_only: "仅确认方法间一致" };

function agentCard(role, stage, record) {
  const planner = role === "planner";
  const agent = stage?.agent;
  const card = element("div", undefined, "agent-card");
  const title = element("div", undefined, "orch-heading");
  const mode = element("span", undefined, "orch-pill");
  pill(mode, [stage ? (stage.mode === "llm" ? "已调用本机模型" : modeLabel[stage.mode]) : "未调用",
    stage?.mode === "fallback" ? "caution" : stage?.mode === "llm" ? "success" : "neutral"]);
  title.append(element("h3", planner ? "编排 Agent" : "结果分析 Agent"), mode);
  card.append(title);
  if (!stage) {
    card.append(element("p", record.status === "closed" ? "已结束，未提交证据。" :
      config.model ? "提交证据后，模型将根据汇总提出验收建议。" : "等待提交证据。", "muted"));
    return card;
  }
  const output = agent?.output;
  if (planner) {
    card.append(element("strong", stage.methods.map(m => m.label).join(" + "), "agent-choice"));
    const options = agent?.input?.options;
    if (options) {
      const hint = Object.keys(options).length === 1 ? "目标已指定全部方法" : "模型从候选项中选择对照";
      card.append(element("p", `固定基线为 ${stage.methods[0].label}。${hint}。`, "muted orch-caption"));
    }
  } else if (output?.recommendation) {
    card.append(element("strong", "模型建议 · " + decisions[output.recommendation], "agent-choice"));
    const topic = agent.input?.options[output.choice];
    if (topic) card.append(element("p", "优先关注 · " + topic, "muted orch-caption"));
  }
  if (output?.summary) card.append(element("p", "“" + output.summary + "”", "agent-comment"));
  if (agent?.error) card.append(element("p", agent.error, "orch-warning"));
  if (agent) {
    const meta = [agent.provider, agent.model, (agent.elapsed_ms / 1000).toFixed(2) + " 秒"];
    if (agent.output_tokens != null) meta.push(`输入 ${agent.input_tokens} / 输出 ${agent.output_tokens} tokens`);
    card.append(element("p", meta.join(" · "), "muted agent-meta"));
    if (agent.input) {
      const details = element("details", undefined, "agent-detail");
      details.append(element("summary", output ? "查看模型输入与回复" : "查看模型输入"));
      for (const [label, data] of [["任务说明", agent.instruction], ["实际输入", agent.input], ["结构化回复", output]]) {
        if (data) details.append(element("strong", label),
          element("pre", typeof data === "string" ? data : JSON.stringify(data, null, 2)));
      }
      card.append(details);
    }
  }
  return card;
}

function showAgents(record) {
  const panel = get("session-agents");
  panel.replaceChildren();
  panel.hidden = !record.plan.agent && !record.review?.agent && !record.review?.acceptance;
  if (panel.hidden) return;
  const pair = element("div", undefined, "agent-pair");
  pair.append(agentCard("planner", record.plan, record), agentCard("analyst", record.review, record));
  panel.append(pair);
  const check = record.review?.acceptance;
  if (!check) return;
  const rules = element("div", undefined, "agent-policy");
  rules.dataset.pass = String(check.decision === "pass");
  rules.append(element("strong", "规则验收 · " + decisions[check.decision]), list(check.reasons));
  const opinion = record.review.agent?.output?.recommendation;
  if (opinion && opinion !== check.decision) {
    rules.append(element("p", "模型建议与规则判定不同，请人工核查下方证据。", "orch-warning"));
  }
  rules.append(element("p", record.demo
    ? "模型只提供建议。规则按完整性、方法间差异和参考标签判定，结果仅适用于这组合成记录。"
    : "模型只提供建议。规则按完整性、方法间差异和所给标签判定。", "muted orch-caption"));
  panel.append(rules);
}

function showSteps(current) {
  const planReady = Boolean(current);
  const hasReview = Boolean(current?.review);
  const waiting = current?.status === "awaiting_evidence" || current?.status === "needs_review";
  const labels = planReady ? [
    "已生成",
    waiting ? (hasReview ? "可补充或结束" : "等待提交") : hasReview ? "已接收" : "已关闭",
    hasReview ? "已核对" : "待核对",
    hasReview ? "可查看" : "待生成",
  ] : Array(4).fill("未开始");
  if (current?.demo && hasReview && waiting) labels[1] = "已接收";
  if (current?.plan?.mode === "llm") labels[0] = "本机模型已选择";
  if (current?.review?.mode === "llm") labels[3] = "本机模型已复核";
  if (current?.status === "closed" && !hasReview) labels.splice(2, 2, "已结束", "已结束");
  const active = waiting && !(current?.demo && hasReview) ? 1 : hasReview && current?.status !== "closed" ? 3 : -1;
  const complete = [planReady, hasReview && (!waiting || current.demo), hasReview, hasReview];
  document.querySelectorAll(".orch-flow li").forEach((step, index) => {
    step.querySelector("small").textContent = labels[index];
    step.dataset.state = index === active ? "active" : complete[index] ? "complete" : "pending";
    if (index === active) step.setAttribute("aria-current", "step");
    else step.removeAttribute("aria-current");
  });
}

function description(entries) {
  const dl = element("dl", undefined, "orch-facts");
  for (const [key, value] of entries) {
    if (value === undefined || value === null || value === "") continue;
    const item = element("div");
    item.append(element("dt", key), element("dd", value));
    dl.append(item);
  }
  return dl;
}

function researchAdvice(research, methods, savedWithPlan = false) {
  if (!research) return [];
  const preferred = methods.find((method) => method.id === research.preferred);
  const pairing = preferred && methods[0] && methods[0].id !== preferred.id
    ? `${methods[0].label} + ${preferred.label}`
    : preferred?.label || research.methods?.[research.preferred]?.id || research.preferred;
  const source = savedWithPlan ? "本计划保存的 Codex 调研" : "已保存的 Codex 调研";
  const links = element("div", undefined, "orch-research-links");
  for (const [view, label] of [["research", "查看调研"], ["acceptance", "查看验收"]]) {
    const params = new URLSearchParams({ view });
    if (research.focus_task) params.set("task", research.focus_task);
    const link = element("a", label);
    link.href = "/orchestration?" + params;
    links.append(link);
  }
  return [
    element("h3", "Codex 调研建议"),
    description([["优先搭配", pairing], ["推荐理由", research.reason], ["复核重点", research.review_focus]]),
    links,
    element("p", [source, research.version].filter(Boolean).join(" · "), "muted orch-caption"),
  ];
}

function showPlan(plan, moduleId) {
  const methods = list(plan.methods, (method) => {
    const item = element("li");
    item.append(element("strong", method.label), element("p", method.note, "muted"));
    return item;
  });
  methods.classList.add("orch-methods");
  const tasks = list(plan.tasks, (task) => {
    if (!taskMap?.has(task)) return element("li", task);
    const item = element("li");
    const link = element("button", task);
    link.type = "button";
    link.title = "查看任务上下游";
    link.addEventListener("click", () => {
      switchView("tasks");
      const url = new URL("/orchestration", location.origin);
      url.searchParams.set("view", "tasks");
      url.searchParams.set("task", task);
      history.replaceState(history.state, "", url);
      taskMap.open(task);
    });
    item.append(link);
    return item;
  });
  tasks.classList.add("orch-tasks");
  const facts = description([["计划来源", modeLabel[plan.mode] || plan.mode], ["比较口径", plan.scope],
    ["局限", plan.limitation], ["编排依据", plan.rationale]]);
  const root = get("plan-content");
  root.replaceChildren(facts,
    element("h3", "计划方法", "orch-subhead"), methods,
    element("h3", "关联流程节点", "orch-subhead"), tasks);
  if (plan.research) {
    const advice = element("section", undefined, "orch-research-advice");
    advice.setAttribute("aria-label", "计划中的 Codex 调研建议");
    const catalog = config.modules.find(({ id }) => id === moduleId)?.methods || plan.methods;
    advice.append(...researchAdvice(plan.research, catalog, true));
    facts.after(advice);
  }
}

function valueLabel(value) {
  if (value === false) return "未检出";
  if (value === null || value === undefined) return "无法评估";
  return String(value);
}

function showEvidenceRows() {
  const target = get("evidence-rows");
  const rows = session.review.rows.filter((row) => {
    if (evidenceFilter.value === "reference_difference") return row.reference_status === "different";
    if (evidenceFilter.value === "updated") return row.previous_values;
    return !evidenceFilter.value || row.status === evidenceFilter.value;
  });
  target.replaceChildren();
  if (!rows.length) target.append(element("p", "没有符合条件的证据。", "muted"));
  for (const row of rows) {
    const detail = element("details", undefined, "orch-evidence-row");
    const summary = element("summary");
    summary.append(element("strong", row.key),
      element("span", observations.find(([id]) => id === row.status)?.[1] || row.status, "orch-pill"));
    const entries = session.plan.methods.map(method => {
      const current = valueLabel(row.values[method.id]);
      if (!Object.hasOwn(row.previous_values || {}, method.id)) return [method.label, current];
      return [method.label, `${current}（上版为 ${valueLabel(row.previous_values[method.id])}）`];
    });
    if (row.previous_values) summary.append(element("span", "取值有变化", "orch-pill"));
    if (row.reference_status) {
      if (row.reference_status === "different") {
        const warning = element("span", "与参考有差异", "orch-pill");
        warning.dataset.tone = "caution";
        summary.append(warning);
      }
      entries.push(["参考标签", row.expected == null ? "未标注" : valueLabel(row.expected)]);
    }
    detail.append(summary, description(entries));
    target.append(detail);
  }
}

function showBenchmark(report) {
  const section = get("benchmark");
  section.replaceChildren();
  section.hidden = !report;
  evidenceFilter.querySelector('[value="reference_difference"]')?.remove();
  if (!report) return;
  evidenceFilter.add(new Option("与参考有差异", "reference_difference"));
  const numeric = session.plan.numeric;
  const pct = number => number == null ? "—" : (number * 100).toFixed(1) + "%";
  section.append(element("h3", session.demo ? "对照合成标签" : "对照外部参考标签"),
    element("p", `${report.source} · ${report.version}。已标注 ${report.labeled} 项，其中 ${report.common} 项所有方法均可评估。`, "muted"));
  if (report.shared_mismatch) {
    section.append(element("p", `${report.shared_mismatch} 项方法间一致，但与参考值有差异。请展开逐条证据核对。`, "orch-warning"));
  }
  const container = element("div", undefined, "orch-metrics");
  const table = element("table");
  table.setAttribute("aria-label", "方法与参考标签对照");
  const header = table.createTHead().insertRow();
  const fields = numeric ? ["配对数值", "平均绝对误差"] : ["精确率", "召回率", "F1", "阳性取值匹配率", "独有且匹配"];
  for (const label of ["方法", "可评估", ...fields]) header.append(element("th", label));
  const body = table.createTBody();
  for (const method of session.plan.methods) {
    const stats = report.scores[method.id];
    const values = numeric ? [report.measured, stats.mae == null ? "—" : Number(stats.mae.toPrecision(5))]
      : [pct(stats.precision), pct(stats.recall), pct(stats.f1), pct(stats.exact_positive_rate), stats.unique_confirmed];
    const cells = [stats.available, ...values].map((value, index) => {
      const cell = element("td", value);
      cell.dataset.label = header.cells[index + 1].textContent;
      return cell;
    });
    body.insertRow().append(element("th", method.label), ...cells);
  }
  container.append(table);
  section.append(container, element("p", numeric
    ? "误差只比较参考与所有方法都有数值的记录，0 参与计算。未检出与缺项不换算为 0。"
    : "精确率、召回率和 F1 只比较是否检出。阳性取值匹配率另查标签是否相同。指标使用共同可评估的记录，分母为 0 时显示 —。", "muted orch-caption"));
}

function showReview(review) {
  get("review-result").hidden = !review;
  if (!review) return;
  const verdict = review.verdict === "agreement" && review.benchmark?.different
    ? ["方法间一致 · 与参考有差异", "caution"]
    : verdicts[review.verdict] || [review.verdict, "neutral"];
  pill(get("review-verdict"), verdict);
  const methodVersions = session.plan.methods.map((method) =>
    [method.label, Object.hasOwn(review.versions, method.id) ? review.versions[method.id] : "—"]);
  const counters = description(observations.map(([key, label]) => [label, review.counts[key]]));
  counters.classList.add("orch-counts");
  get("review-overview").replaceChildren(
    element("p", review.summary, "orch-summary"),
    counters,
    description([["复核方式", modeLabel[review.mode] || review.mode], ["病例", review.case_id],
      ["比较口径", review.scope], ...methodVersions]));
  get("review-advice").replaceChildren(review.guidance.length ? list(review.guidance) :
    element("p", "暂无进一步建议。", "muted"));
  evidenceFilter.querySelector('[value="updated"]')?.remove();
  if (review.change) {
    const change = review.change;
    if (change.updated) evidenceFilter.add(new Option("取值有变化", "updated"));
    const values = change.updated == null ? "" : `${change.updated} 项取值有变化，`;
    const reference = review.benchmark && change.reference_resolved != null
      ? `与参考的差异已解决 ${change.reference_resolved} 项，新增 ${change.reference_added} 项。` : "";
    get("review-overview").append(element("p",
      `相比第 ${change.from_revision} 版，新增 ${change.added} 项，${values}${change.changed} 项的方法间对照状态有变化。${reference}`, "muted"));
  }
  showBenchmark(review.benchmark);
  showEvidenceRows();
}

function showSession(record) {
  const different = session?.id !== record.id;
  session = record;
  switchView("plan");
  if (different || statuses[record.status]?.[1] === "success" || record.status === "closed") {
    fileInput.value = "";
  }
  if (different) evidenceFilter.value = "";
  const url = new URL(location.href);
  url.searchParams.delete("task");
  url.searchParams.delete("view");
  url.searchParams.set("module", record.module);
  url.searchParams.set("session", record.id);
  history.replaceState(history.state, "", url);
  document.querySelector('[data-view-tab="plan"]').href = url.pathname + url.search;
  config.sessions = [record, ...config.sessions.filter((item) => item.id !== record.id)]
    .sort((a, b) => String(b.updated_at || "").localeCompare(String(a.updated_at || ""))).slice(0, 20);
  get("orch-session").hidden = false;
  get("session-title").textContent = `${record.title} · ${scenarioLabel(record)} · 第 ${record.revision} 版`;
  get("session-goal").textContent = record.goal;
  pill(get("session-state"), statuses[record.status] || [record.status, "neutral"]);
  showSteps(record);
  showAgents(record);
  showPlan(record.plan, record.module);
  const open = (!config.preview_only || record.demo)
    && (record.status === "awaiting_evidence" || record.status === "needs_review");
  const canReview = open && (!record.demo || record.status === "awaiting_evidence");
  get("review-form").hidden = !canReview;
  get("file-field").hidden = !!record.demo;
  get("calls-example").textContent = record.plan.numeric
    ? '"calls": {"E01": 7.5, "E02": 0, "E03": null}'
    : '"calls": {"E01": "A", "E02": false, "E03": null}';
  fileInput.required = canReview && !record.demo;
  get("close-session").hidden = !open;
  get("submit-evidence").textContent = record.demo ? "复核演示记录" : "提交 JSON 复核";
  get("download-template").textContent = record.demo ? "下载演示证据" : "下载 JSON 空模板";
  get("download-benchmark").hidden = !canReview || record.demo || !config.features?.includes("reference");
  get("export-review").hidden = !record.review;
  get("evidence-instructions").textContent = !open ? "可查看已保存的计划和复核记录。" :
    record.demo ? (canReview ? "点击复核，将使用此计划的演示证据。" : "可查看演示结果或结束本次编排。") :
    record.status === "needs_review" ? "可补交同一病例、同一比较口径的新一轮证据。" :
    "按模板填写每种方法的结果，再导入 JSON 提交复核。";
  showReview(record.review);
  showHistory();
}

function sessionPath(id) {
  return "/" + encodeURIComponent(id);
}

function focusSession() {
  get("session-title").focus({ preventScroll: true });
  get("orch-session").scrollIntoView({ block: "start", behavior: "instant" });
}

function loadSession(id) {
  return action(async () => {
    message("正在读取编排记录…");
    showSession(await request(sessionPath(id)));
    message("");
    focusSession();
  }, () => loadSession(id));
}

function loadConfiguration() {
  return action(async () => {
    message("正在读取编排配置…");
    const result = await request();
    if (typeof result.enabled !== "boolean" || !Array.isArray(result.modules) || !Array.isArray(result.sessions)) {
      throw new Error("编排配置格式有误。");
    }
    config = result;
    modulePicker.replaceChildren(...config.modules.map((module) => {
      const option = element("option", module.title);
      option.value = module.id;
      return option;
    }));
    const requested = new URL(location.href).searchParams.get("module");
    if (config.modules.some((m) => m.id === requested)) modulePicker.value = requested;
    if (config.preview_only) {
      get("orch-demo").checked = true;
      get("orch-demo").disabled = true;
      document.querySelector(".orch-boundary").textContent = config.model
        ? "演示使用合成记录。实际编排和复核来源见各条记录。"
        : "规则模式使用内置合成数据，可查看已有资料和报告。";
    }
    showModule();
    showHistory();
    if (config.workflow_map && !taskMap) {
      try {
        const { setupMap } = await import("/workflow-map.js");
        taskMap = setupMap(config, (id) => {
          if (busy) return;
          switchView("plan");
          const url = new URL("/orchestration", location.origin);
          url.searchParams.set("view", "plan");
          url.searchParams.set("module", id);
          history.replaceState(history.state, "", url);
          modulePicker.value = id;
          showModule();
          modulePicker.focus();
          get("plan-form").scrollIntoView({ block: "center" });
        });
      } catch (error) {
        console.error("无法显示流程任务图", error);
      }
    }
    switchView(workspaceView);
    if (!config.enabled) {
      get("configuration-mode").hidden = true;
      message("流程编排暂不可用。请安装并启用 orchestration 扩展后刷新。", "caution", loadConfiguration);
      return;
    }
    const mode = get("configuration-mode");
    pill(mode, [config.model ? `已配置 · ${config.model}` : "规则模式", "info"]);
    mode.hidden = false;
    if (!config.modules.length) message("暂无可编排的模块。", "caution", loadConfiguration);
    else message("");
    const id = new URL(location.href).searchParams.get("session");
    if (id && workspaceView === "plan") {
      showSession(await request(sessionPath(id)));
      if (config.preview_only && session.demo) {
        modulePicker.value = session.module;
        showModule();
        get("demo-scenario").value = session.scenario || "mixed";
        goalInput.value = suggestedGoal = session.goal;
        if (session.comparisons) comparisonChoice.value = session.comparisons.join(",");
      }
      focusSession();
    }
  }, loadConfiguration);
}

const isRecord = (value) => value !== null && typeof value === "object" && !Array.isArray(value);
const codepoints = (value) => [...value].length;
function validLabel(value, limit) {
  return typeof value === "string" && value.trim() === value && value &&
    codepoints(value) <= limit && !/[\p{C}\p{Z}]/u.test(value.replaceAll(" ", ""));
}

async function importEvidence(file, record) {
  if (!file) throw new Error("请选择标准化 JSON 文件。");
  if (file.size > 512 * 1024) throw new Error("JSON 文件大小不能超过 512 KiB。");
  let data, raw;
  try {
    raw = new TextDecoder("utf-8", { fatal: true }).decode(await file.arrayBuffer());
    data = JSON.parse(raw);
  } catch {
    throw new Error("无法读取文件，请选择有效的 UTF-8 JSON。");
  }
  if (!isRecord(data) || Object.keys(data).filter(key => key !== "reference").length !== record.plan.methods.length ||
      !record.plan.methods.every(({ id }) => Object.hasOwn(data, id))) {
    throw new Error("请按计划提供每种方法的结果，不能增删或替换方法。");
  }
  const events = new Set();
  let context;
  for (const [name, row] of Object.entries(data)) {
    const ref = name === "reference";
    if (ref && !validLabel(row?.source, 200)) throw new Error("参考标签必须标明来源 source。");
    if (!isRecord(row) || Object.keys(row).length !== (ref ? 5 : 4) ||
        !["case_id", "scope", "version"].every((key) => Object.hasOwn(row, key) && validLabel(row[key], 100)) ||
        !Object.hasOwn(row, "calls") || !isRecord(row.calls)) {
      throw new Error("每种方法都需要 case_id、scope、version 和 calls。病例、口径和版本须为 1 至 100 字。");
    }
    if (row.case_id === "DEMO" || row.scope === "DEMO" || row.version === "demo") {
      throw new Error("请勿将演示记录导入正式对照。");
    }
    context ||= row;
    const previous = record.review;
    if (row.case_id !== context.case_id || row.scope !== context.scope ||
        (previous && (row.case_id !== previous.case_id || row.scope !== previous.scope))) {
      throw new Error("请提交同一病例、同一比较口径的结果。");
    }
    for (const [key, value] of Object.entries(row.calls)) {
      if (!/^[A-Za-z0-9][A-Za-z0-9_.:+/\-]{0,119}(?![\s\S])/.test(key)) {
        throw new Error("事件编号须以字母或数字开头，最长 120 字符。");
      }
      events.add(key);
      if (events.size > 500) throw new Error("一次最多比较 500 个不同事件。");
      if (value === null || value === false) continue;
      if (record.plan.numeric ? !(typeof value === "number" && value >= 0 && value <= Number.MAX_SAFE_INTEGER)
        : !validLabel(value, 200)) {
        throw new Error(record.plan.numeric ? "定量结果须为有限非负数，未检出用 false，无法评估用 null。"
          : "分类结果须为 1 至 200 字的标签，未检出用 false，无法评估用 null。");
      }
    }
  }
  // Keep duplicate keys intact for rejection by the server instead of silently overwriting observations.
  return raw;
}

get("orch-demo").addEventListener("change", syncControls);
modulePicker.addEventListener("change", showModule);
for (const [value, label] of observations) {
  const option = element("option", label);
  option.value = value;
  evidenceFilter.append(option);
}
evidenceFilter.addEventListener("change", showEvidenceRows);
get("orch-retry").addEventListener("click", () => retry?.());

get("plan-form").addEventListener("submit", (event) => {
  event.preventDefault();
  if (!config?.enabled || !modulePicker.value) return;
  const goal = goalInput.value.trim();
  if (!goal || codepoints(goal) > 300) {
    message("请输入 1 至 300 字的分析目标。", "error");
    goalInput.focus();
    return;
  }
  action(async () => {
    message(config.model && !comparisonChoice.value ? "编排 Agent 正在调用本机模型选方法…" : "正在生成编排计划…");
    const payload = { module: modulePicker.value, goal, demo: get("orch-demo").checked };
    if (payload.demo && config.features?.includes("demo_scenario")) payload.scenario = get("demo-scenario").value;
    if (comparisonChoice.value) payload.comparisons = comparisonChoice.value.split(",");
    showSession(await request("", payload));
    message("");
    focusSession();
  });
});
get("review-form").addEventListener("submit", (event) => {
  event.preventDefault();
  if (!session || !config?.enabled || get("review-form").hidden) return;
  action(async () => {
    message(config.model ? "正在核对证据，结果分析 Agent 将调用本机模型…" : "正在复核证据…");
    const payload = session.demo ? { revision: session.revision } :
      `{"revision":${JSON.stringify(session.revision)},"evidence":${await importEvidence(fileInput.files[0], session)}}`;
    const result = await request(sessionPath(session.id) + "/review", payload);
    evidenceFilter.value = "";
    showSession(result);
    fileInput.value = "";
    message("复核结果已更新。");
    if (get("session-agents").hidden) get("review-title").focus();
    else focusSession();
  });
});
get("close-session").addEventListener("click", () => {
  if (!session || !config?.enabled || get("close-session").hidden) return;
  action(async () => {
    message("正在结束编排…");
    showSession(await request(sessionPath(session.id) + "/close", { revision: session.revision }));
    message("本次编排已结束。");
  });
});
function downloadJson(name, data) {
  const url = URL.createObjectURL(new Blob([JSON.stringify(data, null, 2) + "\n"],
    { type: "application/json" }));
  const link = element("a");
  link.href = url;
  link.download = name;
  link.click();
  setTimeout(() => URL.revokeObjectURL(url), 1000);
}
get("download-template").addEventListener("click", () => {
  downloadJson(session.demo ? "orchestration-demo.json" : "orchestration-template.json", session.template);
});
get("download-benchmark").addEventListener("click", () => {
  downloadJson("orchestration-with-reference.json", { ...session.template,
    reference: { case_id: "", scope: "", source: "", version: "", calls: {} } });
});
get("export-review").addEventListener("click", () => {
  const {template, ...record} = session;
  downloadJson(`${session.id}-v${session.revision}.json`, record);
});

const requestedView = rootParams.get("view");
const initialView = Object.hasOwn(viewLabels, requestedView) ? requestedView :
  rootParams.has("session") || rootParams.has("module") ? "plan" : rootParams.has("task") ? "tasks" : "overview";
switchView(initialView);
if (initialView === "overview" || initialView === "research" || initialView === "acceptance") {
  setupResearchView(initialView);
}
if (initialView === "blind") {
  get("orch-notice").hidden = true;
  const download = get("new-plan-link");
  download.textContent = "导出盲测 CSV";
  download.href = "/api/blind-review/export.csv";
  download.download = "blind-review-67.csv";
  document.title = "验收盲测 · nextNEOpi";
  import("/blind-review.js").then(({ setupBlind }) => setupBlind()).catch(() => {
    get("blind-message").textContent = "盲测快照暂时无法读取。请核对本机服务和资料版本后刷新。";
  });
} else {
  loadConfiguration();
}
