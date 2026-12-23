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
