// All model and archive strings are inserted as text, including reasons and repository names.
export function el(tag, cls, ...children) {
  const node = document.createElement(tag);
  if (cls) node.className = cls;
  node.append(...children.filter(x => x !== undefined && x !== null && x !== false));
  return node;
}
export const div = (cls, ...kids) => el("div", cls, ...kids);
export const p = (s, cls) => el("p", cls, s);
export const strong = s => el("strong", "", s);
export const tiny = s => el("small", "", s);
export function btn(content, cls, fn) {
  const button = el("button", cls, content);
  button.type = "button";
  button.addEventListener("click", fn);
  return button;
}
export function link(text, href, cls) {
  const a = el("a", cls, text);
  a.href = href;
  return a;
}
export function disclosure(title, ...children) {
  return el("details", "more", el("summary", "", title), ...children);
}
const symbols = {
  grid:"M3 3h7v7H3zM14 3h7v7h-7zM3 14h7v7H3zM14 14h7v7h-7z",
  plus:"M12 5v14M5 12h14", arrow:"M4 12h16m-6-6 6 6-6 6", chevron:"m9 6 6 6-6 6",
  down:"m6 9 6 6 6-6", check:"m4 12 5 5L20 6", clock:"M12 7v5l3 2M21 12a9 9 0 1 1-18 0 9 9 0 1 1 18 0",
  menu:"M4 6h16M4 12h16M4 18h16", close:"M6 6l12 12M18 6 6 18",
  folder:"M3 7V5q0-1 2-1h5l2 3h8q1 0 1 2v9q0 2-2 2H5q-2 0-2-2zM3 10h18",
  shield:"M12 2 4 5v6c0 5 3 8 8 11 5-3 8-6 8-11V5zM8.5 12l2.5 2.5 4.5-5",
  book:"M3 4h5q4 0 4 3v14q0-3-4-3H3zM21 4h-5q-4 0-4 3v14q0-3 4-3h5z",
  layers:"m2 7 10-5 10 5-10 5zM2 12l10 5 10-5M2 17l10 5 10-5",
  files:"M6 3h8l5 5v13H6zM14 3v6h5M9 13h7M9 17h5",
  branch:"M5 8v8m0-8a3 3 0 1 1 0-6 3 3 0 0 1 0 6zm0 8a3 3 0 1 1 0 6 3 3 0 0 1 0-6zm14-8a3 3 0 1 1 0-6 3 3 0 0 1 0 6zm0 0q0 6-7 6t-7 3",
  box:"M3 7l9-5 9 5v10l-9 5-9-5zM3 7l9 5 9-5M12 12v10",
  cpu:"M5 5h14v14H5zM9 9h6v6H9zM9 2v3m6-3v3M9 19v3m6-3v3M2 9h3m-3 6h3M19 9h3m-3 6h3",
  panel:"M3 4h18v16H3zM13 4v16", spark:"m10 4 2.4 6.6L19 13l-6.6 2.4L10 22l-2.4-6.6L1 13l6.6-2.4zM19 2v6m-3-3h6",
  search:"M17 10a7 7 0 1 1-14 0 7 7 0 1 1 14 0m-2 5 6 6", pause:"M8 5v14M16 5v14",
};
export function icon(name) {
  const ns = "http://www.w3.org/2000/svg";
  const svg = document.createElementNS(ns, "svg");
  svg.setAttribute("viewBox","0 0 24 24");
  svg.setAttribute("class","icon");
  svg.setAttribute("aria-hidden","true");
  const path = document.createElementNS(ns, "path");
  path.setAttribute("d",symbols[name]);
  svg.append(path);
  return svg;
}
export function resolveIcons(root) {
  root.querySelectorAll("[data-icon]").forEach(n => n.replaceWith(icon(n.dataset.icon)));
}
export function search(placeholder, change) {
  const input = el("input");
  input.placeholder = placeholder;
  input.type = "search";
  input.setAttribute("aria-label", placeholder);
  input.addEventListener("input", () => change(input.value.trim().toLowerCase()));
  return el("label", "search", icon("search"), input);
}

const badge = (s, tone = "") => el("span","badge " + tone, s);
export function resultBadge(result) {
  const verdict = result.accuracy_verdict;
  const node = badge(verdict,{"通过":"good","未通过":"fail","证据有限":"hold"}[verdict]);
  node.setAttribute("aria-label","准确性"+verdict);
  return node;
}
export function matches(row, value) {
  return [row.label, row.task, row.id, row.stage, "#" + row.number, String(row.number)].some(s => s.toLowerCase().includes(value));
}
export function methodCard(data, t, plan) {
  const chosen = plan?.choices[t.id];
  const card = div("method-note", el("h3", "", "这次怎样查证"),
    p(plan ? data.strategies[plan.strategy] : "编排完成后显示本次验收策略。"),
    chosen && p(chosen.why, "muted"),
    plan && disclosure("查看另外两种验收策略", ...Object.entries(data.strategies)
      .filter(([key])=>key!==plan.strategy).map(([,value])=>p(value))));
  const ids = new Set(t.repo_ids);
  const candidates = data.repositories.filter(r => ids.has(r.id));
  const list = div("repo-list", el("h3", "", "调研过的仓库 · " + candidates.length),
    tiny("均为历史调研资料，本次没有运行这些仓库。"));
  for (const repo of candidates) {
    const site = link(repo.id + " ↗", repo.url, "out");
    site.target = "_blank";
    site.rel = "noopener noreferrer";
    list.append(div("repo", div("between", site, badge(repo.archived ? "已归档" : repo.role)),
      p(repo.description), repo.note && p(repo.note, "muted")));
  }
  return div("stack", plan && card,
    div("paper stack", div("between", el("h3", "", "历史方法与候选"), badge(t.action)),
      p(t.baseline), strong("可对照的方法"), p(t.alternatives), strong("互补价值"), p(t.benefit),
      strong("局限"), p(t.limitations), strong("使用建议"), p(t.usage)), list);
}

function status(job, id) {
  const row = job.result?.details[id];
  if (row) return row.status;
  if (job.receipts?.[id]?.fact) return "hit";
  if (job.receipts?.[id]) return "gap";
  return "pending";
}
const colors = { gained:"补证支持", guard:"暂缓", supported:"支持", hold:"待核", hit:"有新证据", gap:"待补", pending:"已载入" };
const oldLink = (t) => link("核对首轮盲审与原验收 ↗",
  "/orchestration?" + new URLSearchParams({view:"blind",group:"all",task:t.task}), "out");
function evidence(data, job, t) {
  const answer = job.assessment?.answers[t.id];
  const receipt = job.receipts?.[t.id];
  const rows = [...t.facts];
  if (receipt?.fact) rows.push(receipt.fact);
  const facts = div("paper stack", el("h3", "", "验收依据"));
  rows.forEach((s,i) => {
    const added = i >= t.facts.length;
    facts.append(div("fact" + (added ? " added" : ""),
      div("between", strong("#" + (i+1) + (added ? "  补充记录" : "  原摘要")),
        answer?.refs.includes(i + 1) && badge("已引用", "good")), p(s)));
  });
  const now = status(job,t.id);
  const decision = div("paper stack", div("between", el("h3", "", job.engine === "archive" ? "封存的 Agent 判断" : "该次 Agent 判断"),
    badge(answer ? (now === "guard" ? "暂缓支持" : data.grades[answer.decision]) : "等待复评", now)),
    p(answer ? answer.reason : "尚未形成判断。可先核对原摘要和历史记录。"),
    now === "guard" && p("模型提出支持，但缺少已核对且被引用的新证据。程序保留人工复核。","warn"),
    answer && p("引用 " + answer.refs.map(n=>"#"+n).join("、"),"muted"));
  const src = disclosure("核对原始记录出处",p("整例版本 " + data.version),p(t.sources.join("、")),
    receipt?.file && p(receipt.file), receipt?.sha256 && p("SHA-256  " + receipt.sha256),
    receipt?.oracle_sha256 && p("参照索引  " + receipt.oracle_sha256));
  const check = t.comparison;
  const actual = div("paper stack checked-result",
    div("between",el("h3","","准确性"),resultBadge(check)),
    strong(check.accuracy_note || check.evidence),p(check.detail),check.downstream && p(check.downstream),tiny([check.scope,check.version,check.date].join(" · ")),
    strong("耗时 · "+check.timing.verdict),p(check.timing.reason),
    link("查看验收结果与来源 →","/workbench?view=results&task="+encodeURIComponent(t.task),"text"));
  return div("stack", actual, tiny("以下是 Agent 根据当时可见证据给出的判断。"), decision, facts,
    div("paper stack",el("h3", "", "历史对照"),
      div("between", strong("首轮盲审"),badge(data.grades[t.decision])),p(t.reason),
      div("between",strong("原验收"),badge(t.original_label)),p(t.original_evidence),
      t.followup && p("首轮建议　" + t.followup,"muted"),oldLink(t)),src);
}

function memory(data, job, t, open) {
  const req = job.plan?.choices[t.id];
  const rule = data.recipes[req?.recipe];
  const receipt = job.receipts?.[t.id];
  const change = job.result?.details[t.id];
  const content = div("stack");
  if (!rule) {
    content.append(div("paper stack", el("h3", "", !job.plan ? "正在等待编排" : "本节点未调用记忆"),
      p(!job.plan ? "计划确定后会在这里显示实际选择。" : req?.why || (t.trial ?
        "所选记忆没有用于本次复核，验收仅使用原摘要。" : "本节点没有封存的补证对照，只读首轮摘要。"))));
  } else {
    content.append(div("method-note stack",div("between",el("h3", "", rule.name),badge("编排 Agent 选用","good")),p(req.why)),
      div("paper stack",strong("为什么适用"),p(rule.need),strong("记忆建议查什么"),p(rule.query),
        strong("结论的边界"),p(rule.limit)),
      div("paper stack",strong(!receipt ? "等待查证" : receipt.fact ? "补充了 1 条事实" : "没有补到新证据"),
        p(receipt?.fact || receipt?.gap || "确认方案后读取封存索引。"),
        change && p(change.status === "gained" ? "复评引用了补充证据，建议从证据不足改为范围内支持。" :
          change.cited ? "复评引用了补充证据，仍需核对判断范围。" : "没有可归因于新增证据的支持。"),
        btn("查看引用和原始记录 →", "text", () => open("evidence",t.id))));
  }
  if (t.trial) {
    const trial = t.trial;
    const group = div("paper stack", el("h3", "", "同一任务的历史对照"),tiny("两次独立的 Codex 封存判断，供参考。"));
    for (const [name,response] of [["只读摘要",trial.control],["按原查法补证",trial.review]]) {
      group.append(div("between",strong(name),badge(data.grades[response.decision],response.decision==="supported"?"good":"")),
        p(response.reason));
    }
    content.append(group);
  }
  return content;
}

const groups = {
  all:["全部",()=>true],
  conflict:["原分歧",(job,t)=>["hold","release"].includes(t.change)],
  requests:["用记忆",(job,t)=>!!job.receipts?.[t.id]],
  hit:["已补证",(job,t)=>!!job.receipts?.[t.id]?.fact],
  gap:["仍缺证",(job,t)=>job.receipts?.[t.id] && !job.receipts[t.id].fact],
  gained:["补证支持",(job,t)=>status(job,t.id)==="gained"],
  held:["待核",(job,t)=>["guard","hold"].includes(status(job,t.id))],
  guard:["暂缓",(job,t)=>status(job,t.id)==="guard"],
};
function mapView(data, job, view, open) {
  const tasks = job.ids.map(k => data.rows[k]);
  const map = div("stages");
  const list = div("node-list");
  const filter = div("filters");
  const selector = search("查编号、阶段和任务名称", text => { view.query = text; refresh(); });
  selector.querySelector("input").value = view.query;
  function refresh() {
    const visible = tasks.filter(t=>groups[view.filter][1](job,t) && matches(t,view.query));
    filter.replaceChildren();
    for (const [id,[label,test]] of Object.entries(groups)) {
      const count = tasks.filter(t=>test(job,t)).length;
      if (!count && view.filter !== id) continue;
      const b = btn(label+" "+count,"",()=>{view.filter=id;refresh();});
      b.setAttribute("aria-pressed",String(id === view.filter));
      filter.append(b);
    }
    list.replaceChildren();
    map.replaceChildren();
    const good = tasks.filter(t=>["gained","supported"].includes(status(job,t.id))).length;
    map.append(div("between",strong(job.result ? "Agent 支持 " + good + " / " + tasks.length : "按阶段浏览"),
      link("查看验收结果 →","/workbench?view=results","text")));
    for (const stage of new Set(visible.map(t=>t.stage))) {
      const grid = div("tiles");
      const stageTasks = visible.filter(t=>t.stage===stage);
      for (const t of stageTasks) {
        const kind = status(job,t.id);
        const title = "#" + t.number + " " + t.label + " · " + colors[kind];
        const tile = btn(String(t.number), "tile " + kind, () => open("evidence", t.id));
        tile.title = title;
        tile.setAttribute("aria-label", title);
        grid.append(tile);
        const item = btn(div("node-line",el("span","n", String(t.number).padStart(2,"0")),
          div("", strong(t.label),tiny(t.task+" · 准确性"+t.comparison.accuracy_verdict+" · 耗时"+t.comparison.timing.verdict)), badge("Agent "+colors[kind],kind)), "", () => open("evidence",t.id));
        list.append(item);
      }
      map.append(div("cluster",div("between",tiny(stage),tiny(stageTasks.length+" 项")),grid));
    }
    if (job.result && visible.length) map.append(div("legend",badge("支持","supported"),badge("补证支持","gained"),badge("待核","hold")));
    if (!visible.length) map.append(p("未找到匹配记录，试试更换筛选条件。","muted"));
  }
  refresh();
  return div("stack",selector,filter,map, list);
}
export function inspector(data, job, view, open) {
  const tabs = document.querySelector(".tabs"), panel = document.querySelector(".panel-content");
  tabs.replaceChildren();
  for (const [id,label] of [["map","任务图"],["methods","方法"],["memory","记忆"],["evidence","验收依据"]]) {
    const tab = btn(label,"",()=>open(id,view.key));
    if (id === view.tab) tab.setAttribute("aria-current","page");
    tabs.append(tab);
  }
  if (view.tab==="map") {
    panel.replaceChildren(mapView(data,job,view,open));
    return;
  }
  const select = el("select","node-select");
  select.setAttribute("aria-label","切换任务节点");
  for (const k of job.ids) {
    const t = data.rows[k];
    select.add(new Option("#"+ t.number + "　" + t.label + "　" + k, k, false, k === view.key));
  }
  select.onchange = () => open(view.tab,select.value);
  const row = data.rows[view.key];
  const contents = view.tab === "memory" ? memory(data,job,row,open) :
    view.tab === "methods" ? methodCard(data,row,job.plan) : evidence(data,job,row);
  panel.replaceChildren(select,div("node-info",tiny(row.task),tiny(row.stage)),contents);
}
