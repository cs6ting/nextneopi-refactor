import { el, div, p, strong, tiny, btn, link, disclosure, icon, resolveIcons, inspector, methodCard, search, matches } from "/review-panels.js";

const $ = id => document.getElementById(id);
const main = $("main");
const params = new URLSearchParams(location.search);
const base = "/workbench";
const url = id => base + "?session=" + id;
const names = {home:"项目概览",results:"准确性验收",time:"模块提速",timeline:"复测甘特图",tasks:"流程任务图",agent:"智能体查证",review:"复核助手",methods:"方法库",memory:"记忆库",sessions:"复核记录"};
const stages = {scope:"识别任务",plan:"编排 Agent",rules:"核对验收条件",receipts:"调用记忆",assessment:"验收 Agent",result:"汇总与复核"};
const statuses = {working:"进行中",pausing:"正在暂停",confirm:"待确认",paused:"已暂停",done:"已完成",failed:"需重试"};
const date = value => new Date(value).toLocaleString("zh-CN",{month:"2-digit",day:"2-digit",hour:"2-digit",minute:"2-digit",hour12:false});
const time = value => new Date(value).toTimeString().slice(0,8);
let data, desk, current, draft, timer;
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
  const answer=await fetch("/api/desk"+path,options);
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
  $("page").textContent=names[page] || names.home;
  document.title=$("page").textContent+" · "+(data.project || "nextNEOpi");
  document.querySelectorAll("[data-page]").forEach(a=>{
    if(a.dataset.page===page)a.setAttribute("aria-current","page");
    else a.removeAttribute("aria-current");
  });
}
function recent(section,all=false) {
  const header=div("between",el("h2","",all?"本地复核记录":"最近任务"));
  if(!all)header.append(link("查看全部 →",base+"?view=sessions","text"));
  const list=div("recent-list");
  const jobs=desk.recent.filter(job=>job.engine==="codex").slice(0,all ? 80 : 5);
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
  engine.value="codex";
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
      location.assign(url(job.id));
    }catch(e){error(e);$("send").disabled=false;}
  };
  recent(main.querySelector(".recents"));
  $("rail-content").replaceChildren(div("rail-project",tiny("当前项目"),strong(data.project || "nextNEOpi"),p("复查存档证据"),
    link("查看验收结果 →",base+"?view=results","text")));
  if(draft){field.focus();if(use.configure)$("options").click();}
}

function collection(page) {
  const box=div("collection",el("h1","",names[page]));
  main.replaceChildren(box);
  if(page==="sessions"){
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
      note.replaceChildren(el("h2","",t.label),tiny(t.task),methodCard(data,t),link("查看验收依据 →",base+"?view=results&task="+encodeURIComponent(t.task),"primary"));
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
  if(visible){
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
  history.pushState(null,"",base+"?view=review");
  heading("review");
  review();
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
    update(result);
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
  if(desk.live)$("operations").append(btn("调整方案","secondary",()=>edit(job)));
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
    if(draft)return;
    $("alert").hidden=true;
    if(row.status!==current.status||row.events.length!==current.events.length)update(row);
    else if(active(row))timer=setTimeout(poll,1800);
  }catch(e){if(!draft){error(e);timer=setTimeout(poll,5000);}}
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
const latest = () => rows().map(t=>t.comparison.date).filter(Boolean).sort().at(-1);
function findTask() {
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
    const t=rows().find(t=>t.task===q || t.number===Number(q));
    location.assign(results+(t?"&task="+encodeURIComponent(t.task):q?"&q="+encodeURIComponent(q):""));
  };
  return form;
}
function summaryCard(title,number,description,href,symbol,tone="") {
  const a=link("",href,"overview-link "+tone);
  a.append(div("between",div("overview-label",icon(symbol),title),icon("chevron")),
           strong(number),p(description));
  return a;
}
function mmss(value) {
  const sec=Math.round(value);
  return [Math.floor(sec/60),sec%60].map(v=>String(v).padStart(2,"0")).join(":");
}
function overview() {
  const list=rows(), counts=key=>list.filter(t=>t.comparison.accuracy_verdict===key).length;
  const units=data.tests || [];
  const passed=units.filter(t=>t.speedup>1).length;
  const day=data.observed.slice(0,10), snap=data.benchmarks;
  const intro=div("between overview-title",div("",el("h1","","项目概览"),
        p("工作台 "+data.workbench+"　·　最近复核 "+data.date,"muted")),findTask());
  const cards=div("overview-grid",
    summaryCard("准确性通过",counts("通过")+" / "+list.length+" 项","查看逐项结果与差异备注",results,"shield"),
    summaryCard("证据有限",counts("证据有限")+" 项","查看缺少的文件或验证条件",results+"&accuracy=limited","files","attention"),
    summaryCard("模块复测提速",passed+" / "+units.length+" 组","同一输入，比较优化前后",results+"&mode=time","clock"));
  const wall=link("",results+"&mode=timeline","wall-link");
  wall.append(icon("branch"),strong("复测甘特图"),el("span","",day+" 模块复测的实际起止时间"),icon("chevron"));
  const box=div("collection overview",intro,cards);
  if(snap?.rows?.length){
    const body=el("tbody");
    for(const r of snap.rows){
      const ratio=r.before/r.after;
      const bar=el("progress");
      bar.max=Math.max(...snap.rows.map(x=>x.before/x.after));
      bar.value=ratio;
      bar.setAttribute("aria-label","提速 "+ratio.toFixed(2)+" 倍");
      const name=link(r.label,results+"&task="+encodeURIComponent(r.task),"bench-link");
      const note=disclosure("结果一致",p(r.check),tiny("基准 "+r.baseline+" · 合入 "+r.release));
      body.append(el("tr","",el("th","",name,tiny(r.range)),el("td","",mmss(r.before)),
        el("td","",strong(mmss(r.after))),el("td","",div("ratio-cell",bar,strong(ratio.toFixed(2)+"×"))),
        el("td","",note)));
    }
    const table=el("table","bench-table",el("thead","",el("tr","",...["模块与范围","优化前","优化后","加速比","输出核对"].map(s=>el("th","",s)))),body);
    const section=el("section","bench-section",
      div("between",el("h2","","最新单模块加速"),tiny(snap.date+"　·　分:秒")),
      p("同一病例全量输入，比较重构版优化前后。点击模块看验收依据，展开「结果一致」看核对范围。","muted"),
      div("bench-wrap",table));
    section.id="benchmarks";
    box.append(section);
  }
  box.append(wall);
  main.replaceChildren(box);
  if(location.hash==="#benchmarks")$("benchmarks")?.scrollIntoView();
}
function review(){
  if(desk.live && desk.available) return start();
  const list=rows().filter(t=>t.comparison.accuracy_verdict!=="通过");
  const box=div("collection overview",el("h1","","待核任务"),
    p("输入任务名查询结果，或点击下面的项目查看待补证据。当前仅查询已验收的记录。","muted"),
    findTask(),el("h2","","共 "+list.length+" 项"));
  for(const t of list){
    const a=link("",results+"&task="+encodeURIComponent(t.task),"review-row");
    a.append(strong(t.number+"　"+t.label),p(t.comparison.accuracy_gap?.needed||t.comparison.detail),icon("chevron"));
    box.append(a);
  }
  main.replaceChildren(box);
}
async function init() {
  [data,desk]=await Promise.all([api("/library"),api()]);
  const project=data.project || "nextNEOpi";
  for(const node of document.querySelectorAll("[data-project]"))node.textContent=project;
  $("project-initials").textContent=project.slice(0,2).toUpperCase();
  const key=params.get("session");
  const page=params.get("view");
  const live=desk.live && desk.available;
  document.querySelector('[data-page="memory"]').hidden=!live;
  if(!live){
    names.review="待核任务";
    const nav=document.querySelector('[data-page="review"]');
    nav.replaceChildren(icon("search"),names.review);
  }
  if(key && !live) {
    const task=params.get("task");
    location.replace(results+(task?"&task="+encodeURIComponent(task):""));
    return;
  }
  if(key) {
    heading("review");
    return session(await api("/"+key));
  }
  if(page==="results" || (!page && params.has("task"))){
    const {renderResults}=await import("/workbench-results.js");
    await renderResults(main,params,data);
    const selected=new URL(location.href).searchParams.get("mode");
    heading(["time","timeline","tasks","agent"].includes(selected)?selected:"results");
    return;
  }
  if(page==="review"){ heading(page);return review(); }
  if(page==="methods" || (live && ["memory","sessions"].includes(page))){
    heading(page);return collection(page);
  }
  heading("home");
  overview();
}

window.addEventListener("popstate",()=>location.reload());
init().catch(e=>{main.replaceChildren(div("collection",el("h2","","当前记录暂时无法打开"),p(e.message),link("返回科研工作台",base,"text")));});
