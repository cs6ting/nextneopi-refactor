// Explore the archived dependency map locally, without creating plans or running tasks.
const get = id => document.getElementById(id);

function node(tag, text, cls) {
  const el = document.createElement(tag);
  if (text) el.textContent = text;
  if (cls) el.className = cls;
  return el;
}

function button(text, action, cls) {
  const el = node("button", text, cls);
  el.type = "button";
  el.addEventListener("click", action);
  return el;
}

export function setupMap({ workflow_map: { tasks, version }, modules, enabled }, chooseModule) {
  const container = get("workflow-map");
  const query = get("map-search");
  const stage = get("map-stage");
  const linked = get("map-compare");
  const list = get("map-list");
  const detail = get("map-detail");
  const index = new Map(tasks.map((task, i) => [task.id, {
    ...task, number: String(i + 1).padStart(2, "0"), children: [],
    module: modules.find(m => m.tasks.includes(task.id)),
  }]));
  const entries = [...index.values()];
  for (const task of entries) {
    for (const parent of task.parents) index.get(parent).children.push(task.id);
    const methods = task.module?.methods.map(m => m.label) || [];
    task.search = [task.number, task.label, task.id, task.stage, task.module?.title, ...methods].join(" ").toLowerCase();
  }
  const stages = [...new Set(tasks.map(t => t.stage))];
  const count = entries.filter(t => t.module).length;
  get("map-count").textContent = `${tasks.length} 项任务 · ${stages.length} 个阶段 · ${count} 个节点关联对照`;
  get("map-version").textContent = `整例流程快照 · ${version}。选择任务可查看直接依赖和后续任务。编号仅用于查找，页面不显示执行状态。`;
  stage.replaceChildren(new Option("全部阶段", ""), ...stages.map(name => new Option(name, name)));

  let current;
  function matches(task) {
    return (!linked.checked || task.module) && (!stage.value || task.stage === stage.value)
      && task.search.includes(query.value.trim().toLowerCase());
  }

  function connections(title, ids, empty) {
    const section = node("div", "", "map-connections");
    section.append(node("h4", title));
    if (!ids.length) section.append(node("p", empty, "muted"));
    for (const id of ids) {
      const target = index.get(id);
      const link = button(target.label, () => openTask(id), "map-edge");
      link.append(node("small", target.id));
      section.append(link);
    }
    return section;
  }

  function showTask(task) {
    current = task;
    for (const item of list.children) {
      item.setAttribute("aria-pressed", String(item.dataset.key === current?.id));
    }
    detail.replaceChildren();
    if (!task) {
      detail.append(node("p", "没有匹配的节点。可清空搜索或切换阶段。", "muted"), button("重置筛选", reset, "secondary"));
      return;
    }
    const center = node("div", "", "map-current");
    center.append(node("small", task.stage), node("h3", task.label), node("code", task.id));
    const graph = node("div", "", "map-graph");
    graph.append(connections("直接上游", task.parents, "起始节点"), center,
      connections("直接下游", task.children, "末端节点"));
    detail.append(graph);
    if (task.module) {
      const scope = node("div", "", "map-module");
      const info = node("div");
      info.append(node("strong", task.module.title + " · 可对照方法"),
        node("p", task.module.methods.map(m => m.label).join(" / "), "muted"));
      scope.append(info);
      if (enabled) scope.append(button("带入编排", () => {
        container.open = false;
        chooseModule(task.module.id);
      }, "primary"));
      detail.append(scope);
    } else {
      detail.append(node("p", "该节点仅展示依赖关系，尚未关联多方法对照。", "muted orch-caption"));
    }
  }

  function render() {
    const visible = entries.filter(matches);
    list.replaceChildren();
    get("map-total").textContent = `显示 ${visible.length} / ${entries.length} 项`;
    for (const task of visible) {
      const item = button("", () => showTask(task), "map-task");
      item.dataset.key = task.id;
      const name = node("span", task.label);
      name.append(node("small", task.id));
      item.append(node("small", task.number), name);
      if (task.module) item.append(node("span", "可对照", "orch-pill"));
      list.append(item);
    }
    showTask(visible.includes(current) ? current : visible[0]);
    centerSelected();
  }

  function centerSelected() {
    const active = list.querySelector('[aria-pressed="true"]');
    if (active) list.scrollTop = active.offsetTop - (list.clientHeight - active.offsetHeight) / 2;
  }

  function reset() {
    query.value = stage.value = "";
    linked.checked = false;
    render();
  }

  function openTask(id) {
    const task = index.get(id);
    if (!task) return;
    container.open = true;
    current = task;
    if (matches(task)) showTask(task);
    else reset();
    centerSelected();
    get("map-detail").scrollIntoView({ block: "nearest" });
  }

  query.addEventListener("input", render);
  stage.addEventListener("change", render);
  linked.addEventListener("change", render);
  container.addEventListener("toggle", () => { if (container.open) centerSelected(); });
  const params = new URL(location.href).searchParams;
  current = index.get(params.get("task")) ?? entries.find(t => t.module?.id === (params.get("module") || "fusion"));
  container.hidden = false;
  container.open = params.get("view") === "tasks" || index.has(params.get("task"));
  render();
  return { has: id => index.has(id), open: openTask };
}

const researchEndpoint = "/api/research";
const acceptancePriority = { MIXCR_DIFFERENT: 0, MINOR_NUMERIC: 1, MINOR_ROWS: 2 };
let researchRequest;

function readResearch() {
  researchRequest ||= fetch(researchEndpoint, { headers: { Accept: "application/json" }, cache: "no-store" })
    .then(async (response) => {
      if (!response.ok) throw new Error("暂时无法读取本地调研快照。");
      const data = await response.json();
      if (!data.summary || !Array.isArray(data.tasks) || !Array.isArray(data.repositories)) {
        throw new Error("调研快照格式有误。");
      }
      return data;
    });
  return researchRequest;
}

export async function setupResearchHome() {
  const { summary } = await readResearch();
  get("home-research-summary").textContent = `${summary.total} 项任务 · ${summary.repositories} 个仓库`;
  get("home-acceptance-summary").textContent = `${summary.verified} 项限定范围通过 · ${summary.attention} 项待核查`;
}

function taskHref(view, id) {
  return "/orchestration?" + new URLSearchParams({ view, ...(id ? { task: id } : {}) });
}

function link(label, href, className) {
  const item = node("a", label, className);
  item.href = href;
  return item;
}

function externalLink(url, label) {
  try {
    const parsed = new URL(url);
    if (parsed.protocol === "https:" && !parsed.username && !parsed.password) {
      const item = link(label || parsed.hostname, parsed.href);
      item.target = "_blank";
      item.rel = "noopener noreferrer";
      return item;
    }
  } catch {
    // Source identifiers without an HTTPS URL are displayed as text.
  }
  return null;
}

function statusPill(value, tone) {
  const item = node("span", value, "orch-pill");
  item.dataset.tone = tone;
  return item;
}

function taskBadge(task) {
  return statusPill(task.acceptance_label || (task.verified ? "限定范围通过" : "待核查"),
    task.verified ? "success" : "caution");
}

function compareAcceptance(a, b) {
  return (acceptancePriority[a.acceptance] ?? 3) - (acceptancePriority[b.acceptance] ?? 3) ||
    a.number - b.number;
}

function detailFields(entries) {
  const fields = node("dl", "", "research-facts");
  for (const [label, value] of entries) {
    if (value == null || value === "") continue;
    const line = node("div");
    line.append(node("dt", label), node("dd", String(value)));
    fields.append(line);
  }
  return fields;
}

function section(parent, title, entries) {
  const fields = detailFields(entries);
  if (!fields.children.length) return;
  const block = node("section", "", "research-detail-block");
  block.append(node("h4", title), fields);
  parent.append(block);
}

function showMetrics(data) {
  const root = get("research-metrics");
  const entries = [
    ["任务总数", data.summary.total, null], ["执行成功", data.summary.succeeded, null],
    ["限定范围通过", data.summary.verified, taskHref("acceptance") + "&status=verified"],
    ["待核查", data.summary.attention, taskHref("acceptance")],
  ];
  root.replaceChildren(...entries.map(([label, amount, href]) => {
    const card = href ? link("", href, "workspace-metric") : node("div", "", "workspace-metric");
    card.append(node("span", label), node("strong", String(amount ?? "—")));
    if (label === "待核查") card.dataset.tone = "attention";
    return card;
  }));
  const meta = get("research-meta");
  const version = data.version ? ` · 版本 ${data.version}` : "";
  const time = data.observed && !Number.isNaN(Date.parse(data.observed)) ? ` · ${new Intl.DateTimeFormat("zh-CN",
    { dateStyle: "medium", timeStyle: "short" }).format(new Date(data.observed))}` : "";
  const supplement = Number.isInteger(data.summary.supplements) ? `（含 ${data.summary.supplements} 个补充）` : "";
  const sources = Number.isInteger(data.summary.repositories) ? ` · ${data.summary.repositories} 个仓库${supplement}` : "";
  meta.textContent = "本地资料快照" + version + time + sources;
  meta.hidden = root.hidden = false;
}

function showOverview(data) {
  const pending = data.tasks.filter((task) => !task.verified).sort(compareAcceptance);
  get("overview-status").textContent = pending.length
    ? `${pending.length} 项待核查，可查看目前已有的证据、验收范围与后续建议。`
    : "这份快照暂无待核查任务。";
  get("overview-attention").replaceChildren(...pending.slice(0, 5).map((task) => {
    const entry = node("li");
    const item = link("", taskHref("acceptance", task.id), "research-task");
    const name = node("span");
    name.append(node("strong", task.label), node("small", task.stage));
    item.append(name, taskBadge(task));
    entry.append(item);
    return entry;
  }));
}

function showRepositories(panel, task, repositories) {
  const entries = (task.repo_ids || []).map((id) => repositories.get(id)).filter(Boolean);
  const urls = [...new Set(task.urls || [])].map((url) => externalLink(url, url)).filter(Boolean);
  if (!entries.length && !urls.length) return;
  const block = node("section", "", "research-detail-block");
  block.append(node("h4", "关联仓库与来源"));
  for (const repo of entries) {
    const card = node("div", "", "research-repo");
    const heading = node("div", "", "research-repo-heading");
    heading.append(externalLink(repo.url, repo.id) || node("strong", repo.id));
    if (repo.supplement) heading.append(statusPill("补充调研", "info"));
    card.append(heading);
    for (const text of [repo.description, repo.note]) {
      if (text) card.append(node("p", text, "muted"));
    }
    const origin = repo.origin && `来源 ${repo.origin}`;
    const role = repo.role && repo.role !== repo.origin && !repo.note?.includes(repo.role) && `用途 ${repo.role}`;
    if (origin || role) card.append(node("small", [origin, role].filter(Boolean).join(" · "), "muted"));
    if (repo.checked) card.append(node("small", `复核日期 ${repo.checked}`, "muted"));
    const source = externalLink(repo.source, "查看证据来源");
    if (source) card.append(source);
    else if (repo.source) card.append(node("small", repo.source, "muted"));
    block.append(card);
  }
  if (urls.length) {
    const sources = node("ul", "", "orch-list");
    for (const item of urls) {
      const row = node("li");
      row.append(item);
      sources.append(row);
    }
    block.append(sources);
  }
  panel.append(block);
}

function taskBrowser(data, view) {
  const acceptance = view === "acceptance";
  const entries = [...data.tasks].sort(acceptance ? compareAcceptance : (a, b) => a.number - b.number);
  const repos = new Map(data.repositories.map((repo) => [repo.id, repo]));
  const query = get("research-query"), stage = get("research-stage"), status = get("research-status");
  const records = get("research-list"), detail = get("research-detail");
  const params = new URLSearchParams(location.search);
  const linkedTask = entries.find((task) => task.id === params.get("task"));
  let current = linkedTask;
  const requestedStatus = params.get("status");
  const matchesStatus = (task, value) => value !== "verified" && value !== "attention" ||
    task.verified === (value === "verified");
  stage.replaceChildren(new Option("全部阶段", ""), ...[...new Set(entries.map((entry) => entry.stage))]
    .filter(Boolean).map((name) => new Option(name, name)));
  const defaultStatus = acceptance && !linkedTask?.verified ? "attention" : "";
  status.value = requestedStatus === "all" ? "" :
    ["verified", "attention"].includes(requestedStatus) && (!linkedTask || matchesStatus(linkedTask, requestedStatus))
      ? requestedStatus : defaultStatus;
  get("research-title").textContent = acceptance ? "历史整例验收" : "调研任务";
  get("research-export").hidden = false;
  get("research-message").hidden = true;
  get("research-content").hidden = false;

  function showTask(task) {
    detail.replaceChildren();
    if (!task) {
      detail.append(node("p", "没有匹配的任务。试试调整阶段、验收范围或搜索关键词。", "muted"));
      return;
    }
    const heading = node("div", "", "research-task-title");
    const title = node("h3", task.label);
    title.tabIndex = -1;
    heading.append(title, node("code", task.id));
    const badges = node("div", "", "research-badges");
    badges.append(statusPill(task.execution === "SUCCEEDED" ? "执行成功" : task.execution || "执行状态待查",
      task.execution === "SUCCEEDED" ? "success" : "neutral"), taskBadge(task));
    detail.append(heading, badges);
    if (acceptance) detail.append(link("查看专项复核与单模块复测 →",
      "/workbench?view=results&task=" + encodeURIComponent(task.id)));
    const evidence = () => section(detail, "本地验收", [["验收范围", task.acceptance_label], ["验收依据", task.evidence],
      ["执行耗时", Number.isFinite(task.seconds) ? `${task.seconds.toLocaleString("zh-CN")} 秒` : null],
      ["速度对照", task.speed], ["Codex 本机复核建议", task.comment]]);
    const research = () => section(detail, "任务调研", [["调研建议", task.action], ["原表历史记录", task.baseline],
      ["对照或参考", task.alternatives], ["可补充内容", task.benefit],
      ["局限", task.limitations], ["用法", task.usage]]);
    if (acceptance) { evidence(); research(); } else { research(); evidence(); }
    showRepositories(detail, task, repos);
    const actions = node("div", "", "orch-actions");
    actions.append(link("查看任务依赖", taskHref("tasks", task.id)));
    actions.append(link("对照盲测判断", taskHref("blind", task.id)));
    if (task.module) actions.append(link("带入编排", "/orchestration?" + new URLSearchParams({ view: "plan", module: task.module })));
    detail.append(actions);
  }

  function render(focus = false) {
    const text = query.value.trim().toLocaleLowerCase();
    const visible = entries.filter((task) => {
      const terms = [task.id, task.number, task.label, task.stage, ...(task.repo_ids || [])];
      return (!stage.value || stage.value === task.stage)
        && matchesStatus(task, status.value)
        && terms.join(" ").toLocaleLowerCase().includes(text);
    });
    if (!visible.includes(current)) current = visible[0];
    records.replaceChildren(...visible.map((task) => {
      const row = node("li");
      const selected = button("", () => select(task, false), "research-task");
      selected.setAttribute("aria-pressed", String(task === current));
      const title = node("span");
      title.append(node("strong", task.label), node("small", `${task.number} · ${task.stage}`));
      selected.append(title, taskBadge(task));
      row.append(selected);
      return row;
    }));
    get("research-count").textContent = `显示 ${visible.length} / ${entries.length} 项`;
    showTask(current);
    const active = records.querySelector('[aria-pressed="true"]');
    if (active) {
      const item = active.getBoundingClientRect();
      const viewport = records.getBoundingClientRect();
      if (item.top < viewport.top) records.scrollTop += item.top - viewport.top - 3;
      else if (item.bottom > viewport.bottom) records.scrollTop += item.bottom - viewport.bottom + 3;
    }
    if (focus) {
      detail.querySelector("h3")?.focus({ preventScroll: true });
      detail.scrollIntoView({ block: "start" });
    }
  }

  function select(task, clear) {
    current = task;
    if (clear) query.value = stage.value = status.value = "";
    const url = new URL(location.href);
    url.searchParams.set("task", task.id);
    url.searchParams.set("status", status.value || "all");
    history.replaceState(history.state, "", url);
    render(true);
  }

  for (const [control, event] of [[query, "input"], [stage, "change"], [status, "change"]]) {
    control.addEventListener(event, () => render());
  }
  const insights = get("research-insights");
  if (data.methodology || data.insights?.length) {
    insights.hidden = false;
    insights.append(node("h3", "资料来源与复核要点"));
    if (data.methodology) insights.append(node("p", data.methodology, "muted"));
    insights.append(node("p", "复核建议来自 Codex 的本机资料研究与结果分析。原表中的历史小模型记录保留在历史字段中。", "muted"));
    for (const entry of data.insights || []) {
      const block = node("div", "", "research-insight");
      block.append(node("h4", entry.title), node("p", entry.text));
      for (const id of entry.task_ids || []) {
        const task = entries.find((item) => item.id === id);
        if (task) block.append(button(task.label, () => select(task, true), "research-inline"));
      }
      insights.append(block);
    }
  }
  render();
  if (linkedTask && matchMedia("(max-width: 620px)").matches) {
    get("research-list-panel").scrollIntoView({ block: "start", behavior: "instant" });
  }
}

export async function setupResearch(view) {
  try {
    const data = await readResearch();
    if (document.body.dataset.workspaceView !== view) return;
    showMetrics(data);
    if (view === "overview") showOverview(data);
    else taskBrowser(data, view);
  } catch {
    get(view === "overview" ? "overview-status" : "research-message").textContent =
      "暂时无法读取本地调研与验收快照。资料接口可用后刷新页面即可查看。";
  }
}
