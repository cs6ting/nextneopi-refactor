import { el, div, p, strong, tiny, link, btn, icon, search, resultBadge } from "/review-panels.js";

const basis = {SINGLE_PROCESS:"单项对照",GROUP_ONLY:"组合对比",GROUP_SHARED:"跨任务组合",MISSING_OR_DIFFERENT:"缺可比基准"};
const metric = (label, value) => div("clock-metric",tiny(label),strong(value));
const ratioText = n => n == null ? "—" : n.toFixed(3)+"×";
const seconds = n => n == null ? "" : n.toFixed(6);
const dateText = value => value.slice(5).replace("-","/");
function duration(value) {
  if(value == null) return "—";
  if(value < 60) return value.toFixed(value < 1 ? 3 : 2)+" 秒";
  const n = Math.round(value);
  return [Math.floor(n/3600), Math.floor(n/60)%60, n%60].map(v=>String(v).padStart(2,"0")).join(":");
}

function exportRows(rows, data) {
  const lines = [["编号","任务","模块","流程状态","准确性验收","输出对照","差异备注","已核实","尚缺证据","耗时验收","耗时判定依据","对照结果","说明","来源","版本","日期","证据文件",
    "老师版单项耗时(秒)","新版整例任务耗时(秒)","单项复测(秒)","复测日期","复测进程数","单项加速比(老师/新版优先复测)","计时口径","计时说明",
    "计时组","老师克隆数","新版克隆数","匹配","漏报","多报","读数相同","35列整行相同","文件相同","老师文件数","克隆F1",
    "历史整例结论","历史整例依据","首轮盲审","盲审理由"]];
  for (const t of rows) {
    const r = t.comparison, c = r.timing;
    const unit = data.timing_units[c.unit];
    lines.push([t.number,t.task,t.label,r.execution==="SUCCEEDED"?"完成":r.execution,r.accuracy_verdict,r.accuracy,r.accuracy_note||"",r.accuracy_gap?.verified||r.evidence,r.accuracy_gap?.needed||"",unit?.combined?"按组合验收":c.verdict,c.reason,r.evidence,r.detail+(r.downstream || ""),r.scope,r.version,r.date,r.ref,
      unit?.combined?"":seconds(c.teacher),seconds(c.full),seconds(c.retest),c.retest_date||"",c.workers||"",!unit?.combined && !c.stale ? c.ratio?.toFixed(6)??"" : "",basis[c.basis],c.scope,
      c.unit||"",
      ...["reference","reported","matched","missing","extra","equal_counts","full35","matched_files","teacher_files","f1"]
        .map(key=>r.clones?.[key]??""),
      t.original_label,t.original_evidence,data.grades[t.decision],t.reason]);
  }
  downloadCsv(lines,"BC009-验收结果-"+rows.length+"项.csv");
}

function downloadCsv(lines,filename) {
  const quote = v => '"' + (typeof v === "number" || /^-?\d+\.\d+$/.test(v) ? String(v) : String(v).replace(/^(?=\s*[=+@-])/,"'")).replaceAll('"','""') + '"';
  const csv = lines.map(line => line.map(quote).join(",")).join("\r\n");
  const url = URL.createObjectURL(new Blob(["\uFEFF",csv],{type:"text/csv;charset=utf-8"}));
  const a = link("",url);
  a.download = filename;
  a.click();
  setTimeout(()=>URL.revokeObjectURL(url),1000);
}

const resultsPage = "/workbench?view=results";
const timePage = resultsPage+"&mode=time";
const historyPage = resultsPage+"&mode=timeline";
const namedTasks = {mutect2:"Mutect2", strelka:"Strelka", varscan:"VarScan", sequenza:"Sequenza",regtools:"RegTools",
  manta:"Manta", germline:"胚系变异", hla_extract:"HLA 提取", pvacsplice:"pVACsplice", mixmhc_splicing:"MixMHC · 剪接",
  rna_chimeric:"STAR · 嵌合比对", rna_expression_alignment:"STAR · 表达比对", arriba_native_evidence:"Arriba · 融合事件检测"};
const nameOf=t=>namedTasks[t.task] || (t.task.endsWith(".mixcr") ? "MiXCR · "+t.label.replace("免疫组库","") : t.label);
const taskLink=t=>resultsPage+"&task="+encodeURIComponent(t.task);
const option=(value, choices, fallback)=>Object.hasOwn(choices,value)?value:fallback;
const normalized=s=>String(s).toLowerCase().replace(/[\s_.·-]/g,"") || String(s).trim();
function includesQuery(row,query) {
  if(!query) return true;
  if(/^#?\d+$/.test(query)) return row.number===Number(query.replace("#",""));
  return [row.label,row.task,row.id,nameOf(row)].some(x=>normalized(x).includes(normalized(query)));
}
function selectControl(label, choices, value, change) {
  const node = el("select","result-sort");
  node.setAttribute("aria-label",label);
  for(const [key,name] of Object.entries(choices)) node.add(new Option(name,key));
  node.value=value;
  node.onchange=()=>change(node.value);
  return node;
}
function address(mode,params) {
  const url = new URL(mode,location.href);
  for(const [k,v] of Object.entries(params)) if(v) url.searchParams.set(k,v);
  history.replaceState(null,"",url);
}
function frame(main, data, mode, download) {
  const tabs = el("nav","result-tabs");
  tabs.setAttribute("aria-label","验收视图");
  const views=[
    ["accuracy",resultsPage,"shield","准确性验收"],
    ["time",timePage,"clock","耗时对比"],
    ["timeline",historyPage,"branch","整例甘特图"]
  ];
  for (const [key,url,symbol,label] of views) {
    const tab=link("",url);
    tab.append(icon(symbol),label);
    if(key===mode) {
      tab.setAttribute("aria-current","page");
      document.title=label+" · BC009";
    }
    tabs.append(tab);
  }
  const dates=Object.values(data.rows).map(r=>r.comparison.date);
  const page=div("collection results",
    div("between results-title",div("",el("h1","","BC009 验收结果"),
      tiny("重构新版与老师版对照　·　"+(mode==="timeline" ? "整例 "+data.version+" · "+data.observed.slice(0,10) : "最近复核 "+dates.sort().at(-1)))),download),tabs);
  main.replaceChildren(page);
  return page;
}
function counters(label,options,change) {
  const bar=div("verdict-filters");
  bar.setAttribute("role","group");
  bar.setAttribute("aria-label",label);
  const choices=Object.entries(options).map(([key,title])=>{
    const value=strong(""), b=btn(div("",el("span","",title),value),"vf-"+key,()=>change(key));
    b.dataset.group=key;
    bar.append(b);
    return {b,value,key};
  });
  return {bar, update(rows,current,test) {
    for(const {key,value,b} of choices) {
      const n=rows.filter(t=>test(t,key)).length;
      value.textContent=n;
      b.setAttribute("aria-pressed",String(current===key));
    }
  }};
}
function filterTools(placeholder,query,onInput,onClear,...controls) {
  const input=search(placeholder,onInput);
  const field=input.querySelector("input");
  field.value=query;
  const clear=btn("清空筛选","text",onClear);
  const count=tiny("");
  count.setAttribute("role","status");
  return {node:div("result-tools",input,...controls,clear,count),count,clear,field};
}
function emptyList(list,reset) {
  list.append(div("empty-results",p("当前条件下没有匹配结果。"),btn("清空筛选","secondary",reset)));
}
function summaryCounts(rows,getLabel) {
  const counts=new Map();
  for(const t of rows) {
    const key=getLabel(t);
    if(key) counts.set(key,(counts.get(key)||0)+1);
  }
  return [...counts].map(([k,n])=>k+" "+n+" 项").join("，");
}

function comparisonRows(data, rows) {
  const byTask = new Map(rows.map(t=>[t.task,t]));
  return Object.entries(data.timing_units).map(([id,u])=>{
    const parts = u.tasks.map(k=>byTask.get(k));
    const name = u.label || nameOf(parts[0]);
    return {...u,id,name,parts,added:parts[0].comparison.timing.basis==="GROUP_SHARED"};
  });
}

function exportTimes(items) {
  const lines = [["比较对象","编号","计时口径","老师作业数","新版任务数","成员任务","老师版(秒)","新版整例内(秒)",
    "单项复测(秒)","复测日期","新版对比值(秒)","加速比(老师/新版)","节省秒数(负值为更慢)","耗时结论","任一侧超过20分钟","范围及限制"]];
  for (const u of items) {
    lines.push([u.name,u.id,u.added?"补录组合":u.combined?"组合":"单项",u.jobs,u.tasks.length,u.tasks.join(" / "),seconds(u.teacher),
      seconds(u.full),seconds(u.retest),u.retest_date||"",seconds(u.latest),u.stale||u.verdict==="仅空例"?"":u.ratio.toFixed(6),
      u.stale||u.verdict==="仅空例"?"":seconds(u.teacher-u.latest),u.verdict==="仅空例"?"仅空结果":u.verdict,u.long?"是":"否",(u.stale?"修复前计时，待复测。":"")+u.scope]);
  }
  downloadCsv(lines,"BC009-耗时对比-"+items.length+"组.csv");
}

function comparisonBars(u) {
  const ns = "http://www.w3.org/2000/svg";
  const chart = document.createElementNS(ns,"svg");
  chart.setAttribute("viewBox","0 0 100 20");
  chart.setAttribute("preserveAspectRatio","none");
  chart.setAttribute("aria-hidden","true");
  const max = Math.max(u.teacher,u.latest);
  [u.teacher,u.latest].forEach((value,i)=>{
    const rect=document.createElementNS(ns,"rect");
    rect.setAttribute("width",String(100*value/max));
    rect.setAttribute("height","7");
    rect.setAttribute("y",String(i*12));
    rect.setAttribute("fill",i ? u.stale||u.verdict==="仅空例" ? "#b7873b" : u.latest>u.teacher ? "#bc5335" : "#238575" : "#aebdc9");
    chart.append(rect);
  });
  return chart;
}

function compareEntry(u, expanded) {
  const slow=u.verdict==="慢于原版", pending=u.stale || u.verdict==="仅空例";
  const time = (name,value,sub)=>div("cmp-value",tiny(name),strong(value),sub && tiny(sub));
  const delta = u.latest-u.teacher;
  const title=el("summary","cmp-grid",
    div("cmp-name",strong(u.name),tiny(u.combined ? (u.added?"补录组合":"组合")+" · 老师 "+u.jobs+" 个作业 / 新版 "+u.tasks.length+" 项" : "单项对照")),
    comparisonBars(u),time("老师版",duration(u.teacher)),
    time("新版",duration(u.latest),u.stale?"修复前":u.retest?dateText(u.retest_date)+" 复测":"整例内"),
    time("加速比",pending?"—":ratioText(u.ratio),pending?"暂不判定":delta===0?"持平":(delta>0?"多 ":"省 ")+duration(Math.abs(delta))),
    el("span","badge "+(slow?"fail":pending?"hold":"good"),u.verdict==="仅空例"?"仅空结果":u.verdict),icon("down"));
  const members=div("cmp-parts");
  for (const t of u.parts.slice().sort((a,b)=>b.comparison.timing.full-a.comparison.timing.full)) {
    members.append(link(nameOf(t)+" · "+duration(t.comparison.timing.full),
      taskLink(t),"text"));
  }
  const explain=div("cmp-detail",p(u.scope),
    u.stale && p("老师版与修复前的复测值可作历史对照，修复后尚无整项计时。"),
    u.components && p("老师日志中的内部计时为嵌合 STAR "+duration(u.components.rna_chimeric)+
      "、表达 STAR "+duration(u.components.rna_expression_alignment)+"、Arriba "+duration(u.components.arriba_native_evidence)+
      "。三者有重叠，不能相加或当作独立基准。"),
    tiny("新版整例内去重耗时 "+duration(u.full)+" · 下列任务可查看验收详情"),members);
  const entry=el("details","cmp-entry"+(slow?" cmp-slow":pending?" cmp-pending":""),title,explain);
  entry.open=expanded;
  return entry;
}

const accuracyLabels = {all:"全部任务", pass:"通过", limited:"证据有限", fail:"未通过"};
const clockScope = {all:"全部计时方式", single:"单项计时", group:"组合计时", missing:"缺耗时基准"};
const accuracySort = {number:"按编号",date:"最近核对优先",full:"原整例耗时从长到短",latest:"任务耗时优先复测",ratio:"组内加速比从低到高"};
function accuracyMatch(t,key) {
  const c=t.comparison;
  if(key==="diff") return c.accuracy_verdict==="通过" && !!c.accuracy_note;
  if(key==="exact") return c.accuracy_verdict==="通过" && c.accuracy==="一致";
  return key==="all" || c.accuracy_verdict===accuracyLabels[key];
}
function clockMatch(t,key,data) {
  const u=data.timing_units[t.comparison.timing.unit];
  if(key==="missing") return !u;
  if(key==="single") return u && !u.combined;
  if(key==="group") return u?.combined;
  return true;
}
function taskName(t) {
  return div("result-name",tiny(String(t.number).padStart(2,"0")),div("",strong(nameOf(t)),tiny(t.task)));
}
function record(t,data,expanded,showGap) {
  const r=t.comparison, c=r.timing, gap=r.accuracy_gap, u=data.timing_units[c.unit];
  const row=el("details","result-entry");
  row.open=expanded;
  const note=r.accuracy_note;
  const evidence=div("result-evidence",p(gap?.verified || note || r.evidence));
  if(note) evidence.prepend(el("span","note-label","差异备注"));
  if(gap && !showGap) evidence.append(tiny("待补 · "+gap.needed));
  const title=el("summary","result-grid"+(showGap?" has-gap":""),
    taskName(t),resultBadge(r),evidence,
    showGap ? div("gap-needs",tiny("仍需补充"),p(gap?.needed || r.detail)) :
      div("result-origin",el("span","",r.scope),tiny(r.date)),icon("down"));
  const history=el("details","result-history",el("summary","","历史整例与首轮盲审"),
    div("",strong("历史整例 · "+t.original_label),p(t.original_evidence),
      link("查看原始验收 ↗","/orchestration?view=acceptance&task="+encodeURIComponent(t.task),"text")),
    div("",strong("首轮盲审 · "+data.grades[t.decision]),p(t.reason),
      link("查看当时的证据 ↗","/orchestration?view=blind&group=all&task="+encodeURIComponent(t.task),"text")));
  const clock=div("",strong("计时范围 · "+basis[c.basis]),p("新版整例内 "+duration(c.full)+
      (c.retest?"，"+(c.stale?"修复前":dateText(c.retest_date))+"复测 "+duration(c.retest):"")+
      (c.workers?"（"+c.workers+" 个进程）":"")+"。"));
  if(u) {
    if(u.tasks.length>1) clock.append(p("本项计入「"+u.label+"」，仅按整组判断快慢。"));
    clock.append(link("查看"+(u.combined?"组合":"单项")+"耗时 ↗",timePage+"&unit="+encodeURIComponent(c.unit),"text"));
  } else clock.append(p(c.scope));
  row.append(title,div("result-detail",
    div("",strong("核对详情 · "+r.date),note && p(r.evidence),p(r.detail),r.downstream && p(r.downstream),
      tiny(r.scope+" · "+r.version+" · "+r.ref)),clock,history));
  return row;
}
function renderAccuracy(main,rows,data,params) {
  const legacy=params.get("group");
  let target=rows.find(t=>[t.id,t.task].includes(params.get("task")));
  let query=target?"":(params.get("q")??(["mixcr","hla"].includes(legacy)?legacy:"")).trim();
  let filter=target?"all":option(params.get("accuracy")??legacy,{...accuracyLabels,diff:1,exact:1},"all");
  let clock=target?"all":option(params.get("time")==="fast"?"single":params.get("time"),clockScope,"all");
  let order=option(params.get("sort"),accuracySort,legacy==="long"?"full":"number"), visible=[];
  const download=btn("导出 CSV","secondary",()=>exportRows(visible,data));
  const page=frame(main,data,"accuracy",download);
  const list=div("result-list"), note=div("results-explain");
  const counts=counters("按准确性筛选",accuracyLabels,key=>{filter=key;target=null;refresh();});
  const scope=selectControl("按计时口径筛选",clockScope,clock,value=>{clock=value;target=null;refresh();});
  const sort=selectControl("排序方式",accuracySort,order,value=>{order=value;refresh();});
  const tools=filterTools("搜索任务编号、名称或模块",query,value=>{query=value;target=null;refresh();},reset,scope,sort);
  function reset() {
    filter=clock=scope.value="all";
    target=null;
    query=tools.field.value="";
    order=sort.value="number";
    refresh();
  }
  function orderKey(t) {
    const c=t.comparison.timing;
    if(order==="date") return -Date.parse(t.comparison.date);
    if(order==="full") return -c.full;
    if(order==="latest") return -(c.retest ?? c.full);
    if(order==="ratio") {
      const u=data.timing_units[c.unit];
      return !u||u.stale||u.verdict==="仅空例" ? Infinity : u.ratio;
    }
    return t.number;
  }
  function explain(base) {
    note.className="results-explain";
    if(target) {
      note.replaceChildren(btn("← 全部任务","text",reset),strong(nameOf(target)));
    } else if(filter==="limited") {
      const common=visible.filter(t=>!t.comparison.timing.unit).length;
      note.classList.add("caution");
      const types=summaryCounts(visible,t=>t.comparison.accuracy_gap?.kind);
      note.replaceChildren(strong("待补证据"),el("span","",types||"当前筛选无待补项"),
        visible.length>0 && el("span","sep","其中 "+common+" 项也缺耗时基准"),
        link("查看计时缺口 →",timePage+"&range=missing","text"));
    } else if(filter==="fail") {
      note.replaceChildren(p("未通过表示对照中发现了影响已核结果的差异。"));
    } else {
      const choice=(key,label)=>{
        const button=btn(label+" "+base.filter(t=>accuracyMatch(t,key)).length+" 项","subset",()=>{
          filter=filter===key?"pass":key;refresh();
        });
        button.setAttribute("aria-pressed",String(filter===key));
        return button;
      };
      note.replaceChildren(strong("通过项明细"),choice("exact","一致"),choice("diff","有备注"),
        el("span","sep","备注中的差异未改变本例已核对的最终结果。"));
    }
  }
  function refresh() {
    address(resultsPage,{mode:clock==="missing"&&"accuracy",task:target?.task,accuracy:filter!=="all"&&filter,time:clock!=="all"&&clock,
      sort:order!=="number"&&order,q:query});
    const base=rows.filter(t=>includesQuery(t,query)&&clockMatch(t,clock,data));
    counts.bar.querySelector(".vf-all span").textContent=clock!=="all"||query?"当前范围":"全部任务";
    counts.update(base,target?null:["diff","exact"].includes(filter)?"pass":filter,accuracyMatch);
    visible=target?[target]:base.filter(t=>accuracyMatch(t,filter));
    visible.sort((a,b)=>orderKey(a)-orderKey(b)||a.number-b.number);
    tools.count.textContent=visible.length+" / "+rows.length+" 项";
    tools.clear.hidden=!!target||(!query&&filter==="all"&&clock==="all"&&order==="number");
    download.disabled=!visible.length;
    explain(base);
    const gaps=filter==="limited"||!!target?.comparison.accuracy_gap;
    list.replaceChildren(div("result-grid result-head"+(gaps?" has-gap":""),
      strong("任务"),strong("准确性"),strong(gaps?"已核实":"核对结果与备注"),strong(gaps?"仍需补充":"核对来源")),
      ...visible.map(t=>record(t,data,!!target,gaps)));
    if (!visible.length) emptyList(list,reset);
  }
  page.append(counts.bar,note,tools.node,list);
  refresh();
}

const timeFilters={all:"当前范围",pass:"通过",slow:"慢于原版",pending:"待复测",empty:"仅空结果"};
const ranges={long:"任一侧超过 20 分钟",all:"全部时长"};
const sources={all:"全部口径",combined:"组合对比",single:"单项对比"};
const timeSort={priority:"异常优先",latest:"新版耗时最长",teacher:"老师版耗时最长",ratio:"加速比最低",delta:"多用时间最多"};
function timeMatch(u,k) {return k==="all" || u.verdict===(k==="empty"?"仅空例":timeFilters[k]);}
function durationOrder(u,key) {
  if(key==="ratio") return u.stale||u.verdict==="仅空例"?Infinity:u.ratio;
  if(key==="delta") return u.teacher-u.latest;
  if(key==="teacher") return -u.teacher;
  if(key==="latest") return -u.latest;
  return u.verdict==="慢于原版"?0:u.stale?1:2;
}
function timingGaps(page,missing,download) {
  const notice=div("results-explain caution",strong("缺耗时基准 "+missing.length+" 项"),
    el("span","","只有新版计时，无法计算加速比。"),link("返回耗时对比 →",timePage,"text"));
  const list=div("result-list",div("gap-grid result-head",strong("任务"),strong("新版整例内"),strong("缺少老师版计时的原因"),strong("准确性")));
  for(const t of missing) {
    const c=t.comparison.timing;
    list.append(linkRow(t,c));
  }
  function linkRow(t,c) {
    const a=link("",taskLink(t),"gap-grid gap-line");
    a.append(taskName(t),strong(duration(c.full)),p(c.scope),resultBadge(t.comparison),icon("chevron"));
    return a;
  }
  download.addEventListener("click",()=>downloadCsv([["编号","任务","模块","新版整例内(秒)","缺少基准的原因","准确性验收"],
    ...missing.map(t=>[t.number,t.task,t.label,seconds(t.comparison.timing.full),t.comparison.timing.scope,t.comparison.accuracy_verdict])],
    "BC009-缺耗时基准-"+missing.length+"项.csv"));
  page.append(notice,list);
}
function renderTimings(main,rows,data,params) {
  const units=comparisonRows(data,rows);
  const missing=rows.filter(t=>!t.comparison.timing.unit);
  const old=params.get("range");
  const download=el("button","secondary","导出 CSV");
  const page=frame(main,data,"time",download);
  if(old==="missing") return timingGaps(page,missing,download);
  let target=units.find(u=>u.id===params.get("unit"));
  let range=target?"all":option(old,ranges,old==="combined"||old==="slow"?"all":"long");
  let source=option(params.get("source"),sources,old==="combined"?"combined":"all");
  let filter=option(params.get("status"),timeFilters,old==="slow"?"slow":"all");
  let order=option(params.get("sort"),timeSort,"priority");
  let query=params.get("q")||"", visible=[];
  const list=div("result-list");
  const coverage=div("time-coverage",div("",strong("共 "+units.length+" 组"),
    el("span","",units.filter(u=>!u.combined).length+" 个单项、"+units.filter(u=>u.combined).length+
      " 个组合，共覆盖 "+(rows.length-missing.length)+" 项任务")),
    link("缺基准 "+missing.length+" 项 →",timePage+"&range=missing","text"));
  const hint=div("results-explain time-hint");
  const counts=counters("按耗时结论筛选",timeFilters,k=>{filter=k;target=null;refresh();});
  const durationSelect=selectControl("时长范围",ranges,range,v=>{range=v;target=null;refresh();});
  const sourceSelect=selectControl("计时口径",sources,source,v=>{source=v;target=null;refresh();});
  const sort=selectControl("耗时排序",timeSort,order,v=>{order=v;refresh();});
  const tools=filterTools("搜索模块或组内任务",query,v=>{query=v;target=null;refresh();},reset,durationSelect,sourceSelect,sort);
  function reset(){
    target=null;
    filter=range=source=durationSelect.value=sourceSelect.value="all";
    order=sort.value="priority";
    query=tools.field.value="";
    refresh();
  }
  function refresh() {
    address(timePage,target?{unit:target.id}:{range:range!=="long"&&range,source:source!=="all"&&source,
      status:filter!=="all"&&filter,q:query,sort:order!=="priority"&&order});
    const matchesSourceAndQuery=u=>
      (source==="all"||u.combined===(source==="combined")) &&
      (!query||normalized(u.name).includes(normalized(query))||u.parts.some(t=>includesQuery(t,query)));
    const pool=units.filter(u=>(range==="all"||u.long)&&matchesSourceAndQuery(u));
    counts.update(pool,target?null:filter,timeMatch);
    visible=target?[target]:pool.filter(u=>timeMatch(u,filter));
    visible.sort((a,b)=>durationOrder(a,order)-durationOrder(b,order)||Math.max(b.teacher,b.latest)-Math.max(a.teacher,a.latest));
    download.disabled=!visible.length;
    tools.clear.hidden=!!target||(!query&&range==="all"&&source==="all"&&filter==="all"&&order==="priority");
    tools.count.textContent=visible.length+" / "+units.length+" 组";
    hint.replaceChildren(target?btn("← 全部对比","text",reset):strong(range==="long"?"长耗时组":"全部时长"),
      el("span","",range==="long"?"老师版或新版任一侧超过 20 分钟，优先用单项复测。":"同组并行时间只计一次，空档不计。"),
      el("span","chart-key","老师版"),el("span","chart-key current","新版"));
    list.replaceChildren(div("cmp-grid cmp-head",strong("模块或组合"),strong("组内耗时对比"),strong("老师版"),
      strong("新版"),strong("加速比"),strong("结论")),...visible.map(u=>compareEntry(u,!!target)));
    if(!visible.length) {
      const outside=range==="long" && units.some(u=>!u.long && matchesSourceAndQuery(u) && timeMatch(u,filter));
      if(outside) {
        list.append(div("empty-results",p("符合条件的任务均在 20 分钟以内。"),
          btn("保留筛选，查看全部时长","secondary",()=>{range=durationSelect.value="all";refresh();})));
      } else emptyList(list,reset);
    }
  }
  download.addEventListener("click",()=>exportTimes(visible));
  page.append(coverage,tools.node,counts.bar,hint,list,
    tiny("加速比 = 老师版 ÷ 新版。横条只在同一组内比较。不同组之间也会并行，不能相加推算整例时长。"));
  refresh();
}

function renderTimeline(main,rows,data,params) {
  const w=data.wall;
  const completed=rows.filter(t=>t.comparison.execution==="SUCCEEDED").length;
  let range=params.get("range")==="all"?"all":"long", visible=[];
  const download=btn("导出 CSV","secondary",()=>downloadCsv([["编号","任务","模块","整例版本","开始(秒)","结束(秒)","耗时(秒)"],
    ...visible.map(t=>{const c=t.comparison.timing;return [t.number,t.task,nameOf(t),data.version,seconds(c.offset),
      seconds(c.offset+c.full),seconds(c.full)];})],"BC009-整例甘特图-"+visible.length+"项.csv"));
  const page=frame(main,data,"timeline",download);
  const strip=div("clock-strip",metric("新版执行完成",completed+" / "+rows.length+" 项"),
    metric("老师版整例",duration(w.teacher)),metric("重构新版整例",duration(w.full)),
    metric("历史耗时比 · 参考",(w.teacher/w.full).toFixed(2)+"×"));
  const track=div("chart-list");
  const count=strong("");
  const choice=selectControl("甘特图范围",{long:"新版超过 20 分钟",all:"全部任务"},range,v=>{range=v;refresh();});
  page.append(div("run-clock",strip,p("老师版当时未完成 IGS。这里保留整例实测时间，未计入后续复测。","muted")),
    div("between chart-toolbar",count,choice),p("按新版历史整例的开始时间排列，不用复测替换。并行任务的耗时有重叠，不能相加。","clock-note"),track);
  function refresh() {
    address(historyPage,{range:range!=="long"&&range});
    visible=rows.filter(t=>range==="all"||t.comparison.timing.full>1200)
      .sort((a,b)=>a.comparison.timing.offset-b.comparison.timing.offset);
    count.textContent="新版整例 · "+visible.length+" 项任务";
    const axis=div("chart-axis");
    for(const n of [0,3,6,9,12]) axis.append(tiny(n+"h"));
    track.replaceChildren(div("chart-row chart-header",tiny("任务及开始时间"),axis,tiny("持续时间")));
    for(const t of visible){
      const c=t.comparison.timing;
      const a=link("",taskLink(t),"chart-row");
      const ns="http://www.w3.org/2000/svg";
      const bar=document.createElementNS(ns,"svg"),rect=document.createElementNS(ns,"rect");
      bar.setAttribute("viewBox","0 0 "+w.full+" 16");
      bar.setAttribute("preserveAspectRatio","none");
      bar.setAttribute("aria-hidden","true");
      rect.setAttribute("x",String(c.offset));
      rect.setAttribute("width",String(c.full));
      rect.setAttribute("height","14");
      rect.setAttribute("y","1");
      rect.setAttribute("fill","#238575");
      bar.append(rect);
      a.title=t.label+" · "+duration(c.offset)+" – "+duration(c.offset+c.full);
      a.append(div("",strong(t.number+" "+nameOf(t)),tiny(duration(c.offset))),bar,el("span","",duration(c.full)));
      track.append(a);
    }
  }
  refresh();
}

export function renderResults(main, rows, data, params) {
  const mode=params.get("mode");
  if(mode==="timeline") return renderTimeline(main,rows,data,params);
  if(mode==="time" || params.get("time")==="slow" || params.get("group")==="slow") {
    if(mode!=="time") params.set("range","slow");
    return renderTimings(main,rows,data,params);
  }
  if(!mode && params.get("time")==="missing" && !["accuracy","task","q","group","sort"].some(k=>params.has(k))) {
    return renderTimings(main,rows,data,new URLSearchParams({range:"missing"}));
  }
  return renderAccuracy(main,rows,data,params);
}
