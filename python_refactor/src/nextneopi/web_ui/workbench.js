(() => {
"use strict";
const { el, div, p, strong, tiny, btn, link, disclosure, icon, resolveIcons, inspector, methodCard, search, matches } = WorkbenchUI;

const $ = id => document.getElementById(id);
const main = $("main");
const snapshot = $("snapshot") ? JSON.parse($("snapshot").textContent) : null;
let params;
const base = "/workbench";
const url = id => base + "?session=" + id;
const names = {home:"汇报概览",history:"历史耗时",results:"准确性明细",time:"优化复测",timeline:"复测甘特图",tasks:"任务依赖",agent:"查证记录",review:"科研工作台",projects:"项目管理",session:"任务复核",methods:"方法库",memory:"记忆库",sessions:"复核记录"};
const stages = {scope:"识别任务",plan:"编排 Agent",rules:"核对验收条件",receipts:"调用记忆",assessment:"验收 Agent",result:"汇总与复核"};
const statuses = {working:"进行中",pausing:"正在暂停",confirm:"待确认",paused:"已暂停",done:"已完成",failed:"需重试"};
const date = value => new Date(value).toLocaleString("zh-CN",{month:"2-digit",day:"2-digit",hour:"2-digit",minute:"2-digit",hour12:false});
const time = value => new Date(value).toTimeString().slice(0,8);
let data, desk, current, draft, timer, apiOrigin="";
const memKey = "review-memory/";
const view = {tab:"map",key:null,filter:"all",query:""};
const rows = () => Object.values(data.rows).sort((a,b)=>a.number-b.number);
const active = job => ["working","pausing"].includes(job.status);
const source = j => j.engine === "codex" ? "本机 Codex" : "封存回放";

function menu(show) {
  document.body.classList.toggle("nav-open",show);
  $("mask").hidden=!show;
  $("menu").setAttribute("aria-expanded",String(show));
}
$("menu").onclick=()=>menu($("mask").hidden);
$("mask").onclick=()=>menu(false);
document.addEventListener("keydown",e=>{if(e.key==="Escape"){menu(false);document.body.classList.remove("inspect-open");}});
resolveIcons(document);
async function api(path="",body) {
  const options = body ? {method:"POST",headers:{"Content-Type":"application/json","X-Review-Desk":"1"},body:JSON.stringify(body)} : {};
  const answer=await fetch(apiOrigin+"/api/desk"+path,options);
  if(!answer.headers.get("Content-Type")?.includes("application/json"))throw new Error("工作台服务尚未就绪，请刷新。");
  const content=await answer.json();
  if(!answer.ok)throw new Error(content.error || "请求失败，请稍后重试。");
  return content;
}
function error(e) {
  $("alert").hidden=false;
  $("alert").replaceChildren(p(e.message || "本机服务连接中断。"),btn("关闭","text",()=>{$("alert").hidden=true;}));
}
function renderTemplate(id) {
  main.replaceChildren($(id).content.cloneNode(true));
  resolveIcons(main);
}
function heading(page) {
  spaces[area].page=page;
  $("page").textContent=names[page] || names.home;
  document.title=$("page").textContent+" · "+(snapshot?.library.project || data?.project || "nextNEOpi");
  document.querySelectorAll("[data-page]").forEach(a=>{
    if(a.dataset.page===page)a.setAttribute("aria-current","page");
    else a.removeAttribute("aria-current");
  });
}
function recent(section,all=false) {
  const header=div("between",el("h2","",all?"复核记录":"最近任务"));
  if(!all)header.append(link("查看全部 →",base+"?view=sessions","text"));
  const list=div("recent-list");
  const jobs=desk.recent.slice(0,all ? 80 : 5);
  for(const job of jobs){
    const a=link("",url(job.id),"recent");
    a.append(div("recent-icon",icon(job.engine==="codex"?"branch":"clock")),
      div("recent-name",strong(job.goal),tiny(source(job)+"　·　"+job.ids.length+" 项　·　"+date(job.updated))),
      el("span","tag "+job.status,statuses[job.status]),icon("chevron"));
    list.append(a);
  }
  if(!jobs.length)list.append(p("还没有复核任务。在上方描述目标，或选择一个示例。","muted"));
  section.append(header,list);
}

function defaults() {
  try {
    const saved=JSON.parse(localStorage.getItem(memKey+data.source));
    if(Array.isArray(saved))return saved.filter(k=>Object.hasOwn(data.recipes,k));
  } catch { /* Storage is optional for one-off tasks. */ }
  return Object.keys(data.recipes);
}
function choices(container,selected,full,change) {
  for(const [key,recipe] of Object.entries(data.recipes)){
    const input=el("input");
    input.type="checkbox"; input.value=key;input.checked=selected.includes(key);
    input.onchange=change;
    const label=el("label",full?"rule":"",input,div("",strong(recipe.name),
      full && p(recipe.need),full && p("复用查法　"+recipe.query),full && tiny(recipe.limit)));
    label.title=recipe.query;
    container.append(label);
  }
}
function selectedIn(container) {
  return [...container.querySelectorAll("input:checked")].map(n=>n.value);
}
function start() {
  renderTemplate("start");
  const use=draft || {};
  const match=rows().find(r=>r.task===params.get("task") || r.id===params.get("task"));
  const field=$("goal"), engine=$("engine"), scope=$("scope"), list=main.querySelector(".checklist");
  const scopeGroup=el("optgroup");scopeGroup.label="指定一个节点";
  for(const t of rows())scopeGroup.append(new Option("#"+t.number+" "+t.label,t.id));
  scope.append(scopeGroup);
  scope.value=use.scope || match?.id || "auto";
  if(!scope.value)scope.value="auto";
  field.value=use.goal ?? (match ? "复核"+match.label+"的历史证据和验收判断。" : "");
  engine.options[0].disabled=!desk.live;
  engine.value=use.engine || (desk.live ? "codex" : "archive");
  $("confirm").checked=use.confirm===true;
  function configure() {
    const count=selectedIn(list).length;
    $("options").querySelector("span").textContent=count?"项目记忆 "+count:"记忆已关闭";
    $("toggle-all").textContent=count?"全部关闭":"全部启用";
    const live=engine.value==="codex";
    $("send").querySelector("span").textContent=live?"开始复核":"开始回放";
    $("privacy").textContent=live?
      "本机识别范围与复核目标。Codex CLI 仅发送匿名统计和预设目标，通常需要几分钟。":
      "用已保存的 Codex 判断还原过程，不调用模型。";
    if(!desk.available){
      $("send").disabled=true;
      $("privacy").textContent="本机未安装 LangGraph 扩展，当前只能查看历史任务。";
    }
  }
  choices(list,use.enabled || defaults(),false,configure);
  $("toggle-all").onclick=()=>{
    const checked=!selectedIn(list).length;
    for(const box of list.querySelectorAll("input"))box.checked=checked;
    configure();
  };
  $("options").onclick=()=>{
    $("settings").hidden=!$("settings").hidden;
    $("options").setAttribute("aria-expanded",String(!$("settings").hidden));
  };
  engine.onchange=configure;
  configure();
  let request=0, wait;
  function preview(){
    clearTimeout(wait);
    const sequence=++request;
    const previewBox=$("scope-preview");
    const goal=field.value.trim();
    previewBox.hidden=true;
    if(!goal)return;
    wait=setTimeout(async()=>{
      try{
        const selected=await api("/preview",{goal,scope:scope.value});
        if(sequence!==request)return;
        const labels=selected.ids.length<=3?selected.ids.map(k=>data.rows[k].label).join("、")+" · ":"";
        previewBox.replaceChildren(strong("将复核 "+selected.ids.length+" 项　"),labels+data.intents[selected.intent]);
        previewBox.classList.remove("warn");
      }catch(e){
        if(sequence!==request)return;
        previewBox.textContent=e.message;
        previewBox.classList.add("warn");
      }
      previewBox.hidden=false;
    },180);
  }
  field.oninput=scope.onchange=preview;
  preview();
  for(const [ic,label,text] of [
    ["branch","复核全部 "+rows().length+" 项","复核全部任务，列出证据缺口。"],
    ["shield","复核 HLA 汇总","复核 HLA 汇总的证据和判定依据。"],
    ["layers","复核 RNA 表达比对","复核 RNA 表达比对的输出，列出还缺少的证据。"],
  ]){
    const b=btn(label,"example",()=>{field.value=text;scope.value="auto";field.focus();preview();});
    b.prepend(icon(ic));main.querySelector(".examples").append(b);
  }
  field.addEventListener("keydown",e=>{if(e.key==="Enter" && (e.metaKey || e.ctrlKey) && !e.isComposing)$("compose").requestSubmit();});
  $("compose").onsubmit=async e=>{
    e.preventDefault();
    if($("send").disabled || !field.value.trim()){field.focus();return;}
    $("send").disabled=true;
    try {
      const job=await api("",{goal:field.value,engine:engine.value,scope:scope.value,
        enabled:selectedIn(list),confirm:$("confirm").checked});
      if(!field.isConnected)return;
      draft=null;
      if(area==="research")await navigate(url(job.id));
      else{
        spaces.research.path=url(job.id);
        spaces.research.ready=false;
        $("research-tab").href=spaces.research.path;
      }
    }catch(e){if(field.isConnected){error(e);$("send").disabled=false;}}
  };
  recent(main.querySelector(".recents"));
  $("rail-content").replaceChildren(div("rail-project",tiny("当前项目"),strong(data.project || "nextNEOpi"),p("复查存档证据"),
    link("查看验收结果 →",base+"?view=results","text")));
  if(draft){field.focus();if(use.configure)$("options").click();}
}

function collection(page) {
  const box=div("collection",el("h1","",names[page]));
  main.replaceChildren(box);
  if(page==="projects"){
    box.append(div("project-cover",strong(data.project||"nextNEOpi"),
      p(rows().length+" 项任务　·　"+data.repositories.length+" 个参考仓库　·　"+Object.keys(data.recipes).length+" 种查证方法"),
      div("links",link("新建复核",base,"primary"),link("查看历史结果",base+"?view=history","secondary"))));
    recent(box,true);
  }else if(page==="sessions"){
    recent(box,true);
  }else if(page==="memory"){
    box.append(p("选择本机后续任务默认可以使用的查证办法。历史结论不会写入记忆，每次都重新核对证据。","muted"));
    const list=div("rule-list"),info=p("","muted");
    info.setAttribute("role","status");
    choices(list,defaults(),true,()=>{info.textContent="设置尚未保存";});
    const save=btn("保存为项目默认值","primary",()=>{
      try{
        const keys=selectedIn(list);
        localStorage.setItem(memKey+data.source,JSON.stringify(keys));
        info.textContent="本浏览器已保存，后续默认启用 "+keys.length+" 条。";
      }catch{error(new Error("浏览器禁止存储，仍可在新任务中调整选项。"));}
    });
    box.append(list,div("links",save,link("新建复核 →",base+"?view=review","text"),info));
  }else{
    box.append(p("按任务查阅方法及适用范围。"+data.repositories.length+" 个仓库仅作调研参考。","muted"));
    const items=div("catalog-list"), note=div("catalog-detail");
    function show(t){
      note.replaceChildren(el("h2","",t.label),tiny(t.task),methodCard(data,t),div("links",link("复核此节点 →",base+"?view=review&task="+encodeURIComponent(t.task),"primary"),link("查看验收依据",base+"?view=results&task="+encodeURIComponent(t.task),"text")));
      for(const b of items.children)b.classList.toggle("chosen",b.dataset.ref===t.id);
    }
    function render(query=""){
      items.replaceChildren();
      const filtered=rows().filter(t=>matches(t,query)||t.repo_ids.some(k=>k.toLowerCase().includes(query)));
      filtered.forEach(t=>{
        const b=btn("#"+t.number+"　"+t.label,"",()=>show(t));
        b.dataset.ref=t.id;items.append(b);
      });
      if(filtered.length)show(filtered[0]);else note.replaceChildren(p("没有匹配记录。","muted"));
    }
    box.append(div("catalog",div("shelf",search("搜索任务或仓库",render),items),note));
    render();
  }
}

function openPanel(tab,key,filter,visible=true) {
  if (key && current.ids.includes(key)) view.key=key;
  view.tab=tab;
  if (filter){view.filter=filter;view.query="";}
  inspector(data,current,view,openPanel);
  document.querySelector(".panel-content").scrollTop=0;
  if(visible && area==="research"){
    document.body.classList.add("inspect-open");
    const address=new URL(location.href);
    address.searchParams.set("tab",tab);
    address.searchParams.set("task",view.key);
    address.searchParams.set("filter",view.filter);
    history.replaceState(null,"",address);
  }
}
function edit(job,goal,scope,configured=true) {
  clearTimeout(timer);
  draft = {goal:goal || job.goal,engine:job.engine,scope:scope || job.scope,enabled:job.enabled,confirm:job.confirm,configure:configured};
  document.body.classList.remove("inspect-open","session");
  current=null;
  history.pushState(null,"",base+"?view=review");
  heading("review");
  start();
}
function describe(text) {
  const body=el("p","description");
  for(const token of text.split(/(B\d{3})/g)){
    if(current.ids.includes(token)){
      const b=btn(data.rows[token].label,"inline-ref",()=>openPanel("evidence",token));
      b.title=token;
      body.append(b);
    } else body.append(token);
  }
  return body;
}
async function change(action) {
  try{
    const result=await api("/"+current.id+"/"+action,{});
    if(current?.id===result.id)update(result);
  }catch(e){error(e);}
}
function line(key,role,mark,tone,content) {
  const event=current.events.find(e=>e.stage===key);
  const isAgent=key==="plan"||key==="assessment";
  const kind=current.engine==="archive" ? "封存回放" : "Codex";
  const root=el("section","event "+tone,div("avatar",icon(mark)),
    div("event-body",div("event-head",strong(role),isAgent&&el("span","source",kind),
      tiny(event?time(event.at):"")),content));
  root.id="event-"+key;
  return root;
}
function chips(keys,tab) {
  return div("pills",...keys.map(k=>{
    const b=btn(data.rows[k].label,"chip",()=>openPanel(tab,k));
    b.append(icon("chevron"));b.title=data.rows[k].task;
    return b;
  }));
}
function outline(job) {
  const panel=div("outline",tiny("本次进度"));
  for (const [key,name] of Object.entries(stages)) {
    const done=job.events.some(e=>e.stage===key);
    const on=!done && job.stage===key;
    const b=btn(name,done?"passed":on?"on":"",()=>{
      const target=$("event-"+key);
      target?.scrollIntoView({block:"start"});
      const tab={scope:"map",plan:"methods",rules:"evidence",receipts:"memory",assessment:"evidence",result:"map"}[key];
      if(done)openPanel(tab,view.key,"all",false);
      menu(false);
    });
    b.prepend(div("dot",done?icon("check"):""));
    b.disabled=!done&&!on;
    panel.append(b);
  }
  $("rail-content").replaceChildren(panel,
    div("rail-project",tiny("已授权的项目记忆"),strong(job.enabled.length+" / "+Object.keys(data.recipes).length+" 条查法"),
      btn("查看本次记忆 →","text",()=>{menu(false);openPanel("memory",job.ids.find(k=>job.receipts?.[k])||view.key);})));
}
function outcome(job) {
  const c=job.result.counts;
  const summary=div("result-overview");
  for(const [label,value,mode] of [["范围内支持",c.supported,"all"],["待人工核对",c.held,"held"],["补证后获支持",c.gained,"gained"]]) {
    const b=btn("",mode,()=>openPanel("map",null,mode));
    b.append(tiny(label),strong(String(value)),icon("chevron"));
    summary.append(b);
  }
  const content=div("stack",summary, p("首轮盲审支持 "+c.initial+" 项。本次 "+c.gained+" 项引用新证据后获支持"+(c.lost?"，另有 "+c.lost+" 项不再支持":"")+"。仅统计本次 Agent 复核。"),
    link("查看整例验收与单模块复测 →",base+"?view=results","text"));
  if(c.guard)content.append(btn(c.guard+" 项缺少改判依据，已暂缓支持 →","text",()=>openPanel("map",null,"guard")));
  if(c.held)content.append(p("待核项目中，"+c.insufficient+" 项证据不足，"+c.different+" 项明确不一致，"+c.review+" 项需复核口径。","muted"));
  const download=link("导出本次记录","/api/desk/"+job.id,"text");
  download.download="review-"+job.id.slice(0,8)+".json";
  content.append(div("pills",btn("查看待核项目 →","text",()=>openPanel("map",null,"held")),download,
    link("管理项目记忆","/workbench?view=memory","text")));
  return content;
}
function makeFeed(job) {
  const feed=$("feed"), content=[];
  const c=job.result?.counts;
  const gapIds=job.ids.filter(k=>job.receipts?.[k]?.fact);
  const n=job.ids.length;
  const original=job.ids.filter(k=>["hold","release"].includes(data.rows[k].change));
  content.push(div("goal",p(job.goal)));
  if(c)content.push(div("headline",strong("Agent 支持 "+c.supported+" / "+n+" 项"),el("span","","·"),
    btn(c.held+" 项待核对","text",()=>openPanel("map",null,"held")),el("span","","·"),
    btn(c.gained+" 项补证后改判","text",()=>openPanel("map",null,"gained"))));
  const scope=div("copy",p("本机选中 "+n+" 项。"+data.intents[job.intent]+"。"),
    div("pills",btn("查看 "+n+" 项任务图 →","text",()=>openPanel("map",null,"all")),
      original.length>0 && btn("历史分歧 "+original.length+" 项","text",()=>openPanel("map",null,"conflict"))));
  content.push(line("scope","识别复核范围","box","system",scope));
  if(job.plan) {
    const plan=job.plan;
    const calls=Object.entries(plan.choices);
    const strategies=div("copy",el("h3","",data.strategies[plan.strategy]),describe(plan.reason),
      tiny(job.engine==="codex"?"优先核对的节点":"关联节点"),chips(plan.focus,"methods"));
    if (calls.length) {
      const choices=div("requests");
      for(const [k,q] of calls){
        const jump=btn(data.rows[k].label,"text",()=>openPanel("memory",k));
        choices.append(div("request",jump, strong(data.recipes[q.recipe]?.name||"不查"),p(q.why)));
      }
      strategies.append(disclosure("逐项选择与理由 · "+calls.length+" 项",choices));
    }
    content.push(line("plan","编排 Agent","branch","planner",strategies));
  }
  if(job.rules) {
    content.push(line("rules","验收条件检查","shield","system",div("copy",
      p("已核对 "+job.rules.facts+" 条原始事实，"+job.rules.targets+" 项有补证索引。新增支持必须引用核对一致的新事实。"),
      tiny("程序校验范围与引用，执行成功不会直接判为通过。"))));
  }
  if(job.receipts) {
    const grouped = new Map();
    for(const k of Object.keys(job.receipts)){
      const key=job.plan.choices[k].recipe;
      if(!grouped.has(key))grouped.set(key,[]);
      grouped.get(key).push(k);
    }
    const total=Object.keys(job.receipts).length;
    const text = !job.enabled.length ? "本次关闭了记忆，只使用原摘要。":
      total ? "调用 "+grouped.size+" 种查法，检查 "+total+" 项，找到 "+gapIds.length+" 项补充记录。" :
      "当前范围内没有匹配的查证请求，沿用原摘要。";
    const mem=div("copy",p(text));
    if(total){
      const grid=div("memory-ledger");
      for(const [key,ids] of grouped){
        const hits=ids.filter(id=>job.receipts[id].fact);
        const b=btn("", "memory-row",()=>openPanel("memory",hits[0]||ids[0]));
        b.append(strong(data.recipes[key].name),tiny(ids.length+" 项"),
          el("span",hits.length?"found":"",hits.length?"补回 "+hits.length+" 项":"未补到"),icon("chevron"));
        grid.append(b);
      }
      mem.append(grid);
      if(gapIds.length)mem.append(tiny("交给验收 Agent 的新增证据"),chips(gapIds,"memory"));
      if(total>gapIds.length)mem.append(btn("查看未补到证据的 "+(total-gapIds.length)+" 项 →","text",()=>openPanel("map",null,"gap")));
    }
    content.push(line("receipts","项目记忆","layers","memory",mem));
  }
  if(job.assessment)content.push(line("assessment","验收 Agent","shield","reviewer",div("copy",
    describe(job.assessment.summary),
    btn("查看逐项判断和引用 →","text",()=>openPanel("evidence",gapIds[0]||view.key)))));
  if(job.result) {
    content.push(line("result","复核汇总","files","system",outcome(job)));
    const info=disclosure("本次来源和记录摘要",p("归档版本 "+data.version+"。所有建议仅用于软件复现复核，原验收记录未更改。"),
      p("原始问题保存在本机。系统仅传递本地识别的目标类别、匿名统计和可用查证办法。"));
    for(const block of [job.plan,job.assessment]){
      if(block.seal)info.append(p(block.seal.model+"　"+block.seal.sealed),p("答卷 SHA-256　"+block.seal.answer_sha256));
    }
    content.push(info);
  }else{
    const stage=job.stage;
    const pending=div("copy");
    const label={working:stages[stage]+"中",pausing:"当前步骤结束后暂停",paused:"已暂停",confirm:"请确认编排方案",failed:"本次复核已停止"}[job.status];
    if(job.status==="confirm")pending.append(p("确认后按上面的查法读取本地回执，再交给验收 Agent。"),
      div("links",btn("确认并继续","primary",()=>change("resume")),btn("调整后新建复核","secondary",()=>edit(job))));
    else if(active(job))pending.append(p(job.engine==="codex" && ["plan","assessment"].includes(stage) ?
      "等待独立 Codex 会话返回，通常需要几分钟。离开页面后本机仍会继续。" : "正在读取封存的历史记录。","muted"));
    else pending.append(p(job.status==="failed"?"此步骤没有取得可核对的结果。检查本机 Codex 登录和服务连接后可从该步重试。":"可从当前步骤继续，已保存的记录将保留。"),
      btn("继续复核","text",()=>change("resume")));
    const block=line(stage,label,"clock","waiting",pending);
    if(active(job))block.classList.add("pulse");
    content.push(block);
  }
  feed.replaceChildren(...content);
}

function update(job) {
  clearTimeout(timer);
  const initial=!current;
  current=job;
  $("session-meta").textContent=source(job)+" · "+date(job.created)+" · "+statuses[job.status];
  $("operations").replaceChildren();
  if(job.status==="working")$("operations").append(btn("暂停","secondary",()=>change("pause")));
  if(job.status==="paused" || job.status==="failed")$("operations").append(btn("继续","secondary",()=>change("resume")));
  if(desk.available)$("operations").append(btn("调整方案","secondary",()=>edit(job)));
  const hit=job.ids.find(k=>job.receipts?.[k]?.fact);
  if(initial){
    view.key=job.ids.find(k=>[k,data.rows[k].task].includes(params.get("task"))) || hit || job.plan?.focus[0] || job.ids[0];
    const tab=params.get("tab");
    view.tab=["methods","memory","evidence","map"].includes(tab)?tab:hit?"memory": "map";
    const filter=params.get("filter");
    if(["all","conflict","requests","gained","held","guard","gap","hit"].includes(filter))view.filter=filter;
  }else if(!new URL(location.href).searchParams.has("task") && hit) {
    view.key=hit;
  }
  outline(job);
  const feed=$("feed");
  const nearEnd=feed.scrollHeight-feed.scrollTop-feed.clientHeight<50;
  const expanded=[...feed.querySelectorAll("details[open]")].map(t=>t.querySelector("summary").textContent);
  const lastTop=feed.scrollTop;
  makeFeed(job);
  for(const summary of feed.querySelectorAll("summary"))if(expanded.includes(summary.textContent))summary.parentElement.open=true;
  feed.scrollTop=(!initial && nearEnd)?feed.scrollHeight:lastTop;
  inspector(data,current,view,openPanel);
  if(active(job)) timer=setTimeout(poll,1800);
}
async function poll(){
  try{
    const row=await api("/"+current.id);
    if(draft || current?.id!==row.id)return;
    $("alert").hidden=true;
    if(row.status!==current.status||row.events.length!==current.events.length)update(row);
    else if(active(row))timer=setTimeout(poll,1800);
  }catch(e){if(!draft&&current){if(area==="research")error(e);timer=setTimeout(poll,5000);}}
}
function session(job){
  document.body.classList.add("session");
  renderTemplate("workspace");
  $("page").textContent="任务复核";
  document.title="双 Agent 复核 · "+(data.project || "nextNEOpi");
  $("fold").onclick=()=>document.body.classList.remove("inspect-open");
  main.querySelector(".peek").onclick=()=>document.body.classList.add("inspect-open");
  $("follow").onsubmit=event=>{
    event.preventDefault();
    const input=event.currentTarget.querySelector("input");
    const q=input.value.trim();
    if(!q)return;
    const direct=job.ids.find(k=>[k,data.rows[k].task,data.rows[k].label,"#"+data.rows[k].number,String(data.rows[k].number)]
      .some(x=>x.toLowerCase()===q.toLowerCase()));
    if(direct){openPanel("evidence",direct);input.value="";return;}
    if(/^(记忆|项目记忆|看记忆|查看记忆)$/.test(q))return openPanel("memory",view.key);
    if(/^(方法|候选方法|查法)$/.test(q))return openPanel("methods",view.key);
    if(/^(分歧|待核|待核查)$/.test(q))return openPanel("map",null,q==="分歧"?"conflict":"held");
    edit(current,q,"auto",false);
  };
  update(job);
}

const results = base+"?view=results";
function findTask(list) {
  const form=el("form","lookup");
  const input=el("input");
  input.type="search";
  input.placeholder="搜索模块或编号，如 STAR";
  input.setAttribute("aria-label","查找模块");
  const submit=el("button","primary","查看结果");
  submit.type="submit";
  form.append(icon("search"),input,submit);
  form.onsubmit=e=>{
    e.preventDefault();
    const q=input.value.trim();
    const t=list.find(t=>t.number===Number(q));
    navigate(results+(t?"&task="+encodeURIComponent(t.task):q?"&q="+encodeURIComponent(q):""));
  };
  return form;
}
function chooseRun(archive,query) {
  const prior=query.get("edition")==="prior" && archive.previous;
  const selected=prior||archive;
  const labels=selected.history?.runs ? ["整例耗时","整例甘特图"] : ["历史耗时","复测甘特图"];
  for(const [i,mode] of ["history","timeline"].entries()){
    names[mode]=labels[i];
    $("history-menu").querySelector('[data-page="'+mode+'"]').lastChild.textContent=labels[i];
  }
  for(const a of $("history-menu").querySelectorAll("a")){
    const url=new URL(a.href);
    if(prior)url.searchParams.set("edition","prior");
    else url.searchParams.delete("edition");
    a.href=url.href;
  }
  return selected;
}
function runPicker(archive,report){
  if(!archive.previous)return;
  const bar=div("edition-picker");
  bar.setAttribute("role","group");
  bar.setAttribute("aria-label","选择整例");
  for(const [item,label,id] of [[archive,"本轮","latest"],[archive.previous,"上轮","prior"]]){
    const b=btn(label+" · "+item.history.date,"",()=>{
      if(report===item)return;
      const next=new URL(pathNow(),location.href);
      const mode=next.searchParams.get("mode");
      if(["history","timeline"].includes(mode))for(const key of ["filter","search"])next.searchParams.delete(key);
      for(const key of ["scope","revision"])next.searchParams.delete(key);
      next.searchParams.set("edition",id);
      navigate(next.href);
    });
    b.setAttribute("aria-pressed",String(report===item));bar.append(b);
  }
  const caption=report.history.runs?Object.keys(report.rows).length+" 项执行完成 · 单例全量":"历史整例及后续复测";
  historyMain.firstElementChild.prepend(div("between edition-bar",bar,tiny(caption)));
}
function overview(data,main) {
  const list=Object.values(data.rows).sort((a,b)=>a.number-b.number), units=data.tests || [];
  const valid=list.filter(t=>t.verified);
  const exact=valid.filter(t=>t.comparison.accuracy==="一致").length;
  const missing=list.filter(t=>t.comparison.accuracy_verdict==="证据有限");
  const fail=list.length-valid.length-missing.length;
  const intro=div("between overview-title",div("",el("h1","",(data.project||"项目")+" 历史结果"),
    p((data.history?"整例结束 "+data.history.date+"　·　":"")+"复核截至 "+data.date,"muted")),findTask(list));
  const groups=[
    ["exact","核对一致",exact],["diff","有差异，已通过",valid.length-exact],
    ["limited","待补证据",missing.length],["fail","未通过",fail]
  ].filter(g=>g[2]);
  const meter=div("coverage-bar"),legend=div("coverage-key");
  meter.setAttribute("aria-hidden","true");
  for(const [key,name,count] of groups){
    for(let i=0;i<count;i++)meter.append(el("span","segment "+key));
    const a=link("",results+"&accuracy="+key,"key "+key);
    a.append(el("i"),name,strong(count+" 项"));legend.append(a);
  }
  const title=div("between report-heading",
    el("h2","",icon("shield"),"准确性",tiny("重构新版与老师版对比")),
    link("查看全部明细 →",results,"text"));
  const score=div("coverage",div("numeral",strong(valid.length+""),
    el("span","","/ "+list.length+" 项通过")),meter,legend);
  const aside=div("gaps",div("between",strong(missing.length+" 项待补证据"),
    link("查看原因 →",results+"&accuracy=limited","text")));
  const gaps=new Map();
  for(const row of missing){
    const kind=row.comparison.accuracy_gap?.kind || "其他";
    gaps.set(kind,(gaps.get(kind)||0)+1);
  }
  const reasons={"原始输入":"缺老师的原始文件或校验值","剪接阳性样本":"缺有阳性结果的剪接样本"};
  for(const [kind,n] of gaps){
    const line=link("",results+"&accuracy=limited&gap="+encodeURIComponent(kind),"gap-link");
    line.append(strong(n+" 项"),el("span","",reasons[kind]||kind),icon("chevron"));aside.append(line);
  }
  const accuracy=el("section","report-panel",title,div("overview-breakdown",score,missing.length?aside:null));
  const box=div("collection overview",intro,accuracy);
  const h=data.history;
  if(h){
    const top=div("between report-heading",el("h2","",icon("clock"),h.runs?"两轮整例耗时":"历史整例耗时",tiny("时 · 分 · 秒")),link("查看对照 →",results+"&mode=history","text"));
    const panel=el("section","report-panel",top,WorkbenchResults.clocks(h));
    const output=list.find(t=>t.task==="sample_report");
    const decision=output?link("",results+"&task="+output.task,"decision"):null;
    if(decision)decision.append(icon("files"),strong("最终汇总"),el("span","",output.comparison.evidence),icon("chevron"));
    const items=div("highlights");
    const mix=Object.entries(h.clones);
    const hla=list.filter(t=>t.task.startsWith("hla"));
    if(mix.length){
      const n=mix.reduce((sum,[,v])=>sum+v.full35,0);
      const files=mix.reduce((sum,[,v])=>sum+v.matched_files,0);
      const row=link("",results+"&q=mixcr","summary-row");
      row.append(strong("MiXCR"),el("span","",mix.length+(h.runs?" 路，":" 路复测，")+n.toLocaleString("en-US")+" 个克隆的 35 列一致，"+files+" 份文件逐字节相同。"),icon("chevron"));
      items.append(row);
    }
    if(hla.length){
      const row=link("",results+"&q=hla","summary-row");
      const note=hla.find(t=>t.task==="hla")?.comparison.evidence||"";
      row.append(strong("HLA"),el("span","",hla.filter(t=>t.verified).length+" / "+hla.length+" 项通过。汇总中 "+note+"分型明细保留微差说明。"),icon("chevron"));items.append(row);
    }
    const ratios=units.map(r=>r.speedup);
    if(units.length){
      const row=link("",results+"&mode=time","summary-row");
      row.append(strong("独立复测"),el("span","",units.length+" 组单模块对照，提速 "+Math.min(...ratios).toFixed(2)+"～"+Math.max(...ratios).toFixed(2)+" 倍。"),icon("chevron"));items.append(row);
    }
    const highlights=el("section","report-panel highlights",el("h2","","重点结果"),items);
    box.replaceChildren(intro,...(decision?[decision]:[]),accuracy,div("summary-pair",panel,highlights));
    const info=div("archive-foot",icon("book"),p(h.runs?"局部差异见准确性明细。IGS 使用老师留存输入独立复算。整例时间按实际起止计算，单模块提速不能相加。":"本例按任务汇总历史整例与后续复测。RNA 嵌合比对的历史记录来自结果重放，IGS 使用老师保留的输入独立复算。"));
    if(h.runs)panel.append(link("查看整例甘特图 →",results+"&mode=timeline","text"));
    box.append(info);
    main.replaceChildren(box);
    return;
  }

  if(units.length) {
    const faster=units.filter(t=>t.speedup>1).length;
    const summary=faster===units.length ? units.length+" 组复测均提速" : units.length+" 组复测中 "+faster+" 组提速";
    const stats=el("section","report-panel timing-panel",
      div("between report-heading",el("h2","",icon("clock"),"耗时",tiny("重构版优化前后对比")),link("查看耗时明细 →",results+"&mode=time","text")),
      div("speed-line",strong(summary),p("同一病例、相同输入。计时范围有重叠，无法相加得到全流程耗时。","muted")),
      WorkbenchResults.timingTable(units,false));
    stats.id="benchmarks";
    box.append(stats);
  }
  main.replaceChildren(box);
  if(location.hash==="#benchmarks")$("benchmarks")?.scrollIntoView();
}

// The desk owns sessions. The report always renders the immutable export.
const historyMain=$("history-main");
const offline=location.protocol==="file:";
const spaces={
  research:{path:base,scroll:0,ready:false,page:"review"},
  history:{path:base+"?view=history",scroll:0,ready:false,page:"home"}
};
let area, sequence=0, connecting;
const pathNow=()=>base+(offline?location.hash.slice(1):location.search);
const isHistory=p=>offline||["history","home","results"].includes(p.get("view"))||
  (!p.has("session")&&!p.has("view")&&p.has("task"));

async function connect(){
  let context;
  // Only the designated loopback origin can attach the user's own review engine.
  if(snapshot && ["http://127.0.0.1:8765","http://localhost:8765"].includes(location.origin)){
    try{
      const answer=await fetch("http://127.0.0.1:18767/api/desk/context",{signal:AbortSignal.timeout(2200)});
      if(answer.ok){
        context=await answer.json();
        if(context.library?.source!==snapshot.source)context=null;
        else apiOrigin="http://127.0.0.1:18767";
      }
    }catch{ /* The server's own replay desk remains available. */ }
  }
  if(!context && snapshot)context=await api("/context");
  if(context){
    data=context.library;desk=context;
  }else{
    [data,desk]=await Promise.all([api("/library"),api()]);
  }
  if(snapshot){
    if(snapshot.source!==data.source)throw new Error("复核档案版本不匹配，请刷新页面。");
    data.project=snapshot.library.project;
  }
  projectName(data.project);
}
function projectName(value){
  const project=value||"nextNEOpi";
  for(const node of document.querySelectorAll("[data-project]"))node.textContent=project;
  $("project-initials").textContent=project.slice(0,2).toUpperCase();
}
async function ensureDesk(){
  if(!connecting)connecting=connect().catch(e=>{connecting=null;throw e;});
  return connecting;
}

function remember(){
  if(!area)return;
  const here=spaces[area];
  here.path=pathNow();here.scroll=window.scrollY;
  here.inspect=document.body.classList.contains("inspect-open");
  $(area+"-tab").href=here.path;
}
function reveal(which){
  area=which;
  const report=which==="history";
  main.hidden=report;
  historyMain.hidden=!report;
  $("research-menu").hidden=report;
  $("history-menu").hidden=!report;
  $("profile-name").textContent=report?"单病例 · 历史存档":"科研工作区";
  document.body.classList.toggle("session",!report&&!!current);
  document.body.classList.toggle("inspect-open",!report&&!!current&&!!spaces.research.inspect);
  for(const key of Object.keys(spaces)){
    const tab=$(key+"-tab");
    if(key===area)tab.setAttribute("aria-current","page");
    else tab.removeAttribute("aria-current");
  }
  $("alert").hidden=true;
  menu(false);
}
function clearJob(){
  clearTimeout(timer);
  current=draft=null;spaces.research.inspect=false;
  Object.assign(view,{tab:"map",key:null,filter:"all",query:""});
  document.body.classList.remove("inspect-open","session");
  $("rail-content").replaceChildren();
}
function showFailure(e){
  const box=area==="history"?historyMain:main;
  const retry=btn("重新连接","secondary",()=>route(false));
  box.replaceChildren(div("collection",el("h2","","暂时无法打开"+(area==="history"?"历史结果":"科研工作台")),p(e.message),retry));
}

async function route(restore=false){
  const token=++sequence;
  const query=new URL(pathNow(),location.href).searchParams;
  const which=isHistory(query)?"history":"research";
  const state=spaces[which];
  const reuse=state.ready&&state.path===pathNow()&&restore;
  const position=reuse?state.scroll:restore?history.state?.scroll||0:0;
  reveal(which);
  if(reuse){
    heading(state.page);
    window.scrollTo(0,position);
    return;
  }
  state.ready=false;
  try {
    const page=query.get("view");
    if(which==="history"){
      if(!snapshot)await ensureDesk();
      if(token!==sequence)return;
      const archive=snapshot?.library||data;
      const report=chooseRun(archive,query);
      $("history-menu").querySelector('[data-page="history"]').hidden=!report.history;
      if(page==="results"||query.has("task")){
        const mode=query.get("mode");
        heading(["time","history","timeline","tasks","agent"].includes(mode)?mode:"results");
        await WorkbenchResults.renderResults(historyMain,query,report,navigate,snapshot?.trials);
        if(token===sequence)heading(state.page);
      }else{
        heading("home");
        overview(report,historyMain);
      }
      if(token===sequence)runPicker(archive,report);
    }else{
      const key=query.get("session");
      clearJob();
      params=query;
      heading(key?"session":(["methods","projects","sessions","memory"].includes(page)?page:"review"));
      main.replaceChildren(p("正在打开科研工作台…","loading"));
      const hadDesk=!!desk;
      await ensureDesk();
      if(token!==sequence)return;
      if(key){
        const job=await api("/"+key);
        if(token!==sequence)return;
        session(job);
      }else{
        if(hadDesk && !["methods","memory"].includes(page)){
          const info=await api();
          if(token!==sequence)return;
          Object.assign(desk,info);
        }
        if(["methods","projects","memory","sessions"].includes(page))collection(page);
        else start();
      }
    }
    if(token!==sequence)return;
    state.path=pathNow();state.ready=true;
    $(area+"-tab").href=state.path;
    if(location.hash!=="#benchmarks")window.scrollTo(0,position);
  }catch(e){if(token===sequence)showFailure(e);}
}

function navigate(target,restore=false){
  remember();
  const dest=new URL(target,location.href);
  if(area==="history"&&isHistory(dest.searchParams))WorkbenchUI.keepEdition(dest);
  const next=base+dest.search;
  history.replaceState({scroll:window.scrollY},"",location.href);
  if(pathNow()!==next)history.pushState(null,"",WorkbenchUI.pageAddress(next));
  return route(restore||isHistory(dest.searchParams)!==(area==="history"));
}
function init(){
  history.scrollRestoration="manual";
  if(snapshot)projectName(snapshot.library.project);
  if(offline){
    $("research-tab").hidden=true;
    $("history-tab").href=base+"?view=history";
  }
  document.addEventListener("click",event=>{
    if(event.defaultPrevented||event.button!==0||event.metaKey||event.ctrlKey||event.shiftKey||event.altKey)return;
    const a=event.target.closest("a[href]");
    if(!a||a.target||a.hasAttribute("download"))return;
    const dest=new URL(a.href);
    if(dest.origin!==location.origin||dest.pathname!==base)return;
    event.preventDefault();
    if(a.id==="research-tab"||a.id==="history-tab"){
      const key=a.id==="history-tab"?"history":"research";
      menu(false);
      if(key!==area)navigate(spaces[key].path,true);
      return;
    }
    navigate(dest.href);
  });
  window.addEventListener("popstate",()=>{
    if(area)spaces[area].scroll=scrollY;
    route(true);
  });
  route();
}
init();
})();
