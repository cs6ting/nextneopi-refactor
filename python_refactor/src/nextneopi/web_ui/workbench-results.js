import { el, div, p, tiny, strong, btn, link, search, resultBadge, icon } from "/review-panels.js";

const root="/workbench?view=results";
const href=(mode="",task="")=>root+(mode?"&mode="+mode:"")+(task?"&task="+encodeURIComponent(task):"");
const tabs={accuracy:"准确性验收",tasks:"流程任务图",time:"模块提速",timeline:"复测甘特图",agent:"智能体查证"};
const number=t=>String(t.number).padStart(2,"0");
const minutes=n=>(n/60).toFixed(2);
const timeText=n=>new Date(n).toLocaleTimeString("zh-CN",{timeZone:"Asia/Shanghai",hourCycle:"h23"});
const normalized=s=>String(s||"").toLowerCase().replace(/[\s_.-]/g,"");
const message=(title,detail)=>div("now-empty",strong(title),p(detail,"muted"));
const go=(label,mode,task)=>link(label,href(mode,task),"text");
function csv(rows,filename){
  const quote=x=>'"'+String(x??"").replace(/^(?=\s*[=+@-])/,"'").replaceAll('"','""')+'"';
  const file=new Blob(["\ufeff",rows.map(row=>row.map(quote).join(",")).join("\r\n")],{type:"text/csv;charset=utf-8"});
  const a=link("",URL.createObjectURL(file));
  a.download=filename+".csv";a.click();setTimeout(()=>URL.revokeObjectURL(a.href),1000);
}
function checks(page,rows,data,params,download) {
  const groups={all:"全部任务",pass:"通过",limited:"证据有限",fail:"未通过"};
  const matches=(r,k)=>k==="all"||r.comparison.accuracy_verdict===groups[k]||
    k==="exact"&&r.comparison.accuracy==="一致"||k==="diff"&&r.verified&&r.comparison.accuracy_note;
  let chosen=rows.find(t=>t.task===params.get("task"))?.task;
  let active=chosen?"all":params.get("accuracy")||"all";
  if(![...Object.keys(groups),"diff","exact"].includes(active)) active="all";
  let q=chosen?"":params.get("q")||"", sort=params.get("sort")||"number", visible=[];
  const counts=div("verdict-filters");
  for(const [key,label] of Object.entries(groups)){
    const b=btn(div("",el("span","",label),strong(String(rows.filter(t=>matches(t,key)).length))),"vf-"+key,()=>{
      chosen=null; active=key; q=field.value=""; update();
    });
    b.dataset.key=key;counts.append(b);
  }
  const find=search("搜索任务编号、名称或模块",str=>{chosen=null;q=str;update();});
  const field=find.querySelector("input");field.value=q;
  const order=el("select","",new Option("按任务编号","number"),new Option("按核对日期","date"));
  order.setAttribute("aria-label","排序");order.value=sort==="date"?"date":"number";
  order.onchange=()=>{sort=order.value;update();};
  const list=div("result-list"), info=div("now-tools"), total=tiny("");
  page.append(counts,info,list);
  function update(){
    const url=new URL(root,location.href);
    if(chosen)url.searchParams.set("task",chosen);
    if(q)url.searchParams.set("q",q);
    if(active!=="all")url.searchParams.set("accuracy",active);
    if(sort==="date")url.searchParams.set("sort","date");
    history.replaceState(null,"",url);
    for(const b of counts.children)b.setAttribute("aria-pressed",String(active===b.dataset.key));
    visible=rows.filter(t=>chosen?t.task===chosen:matches(t,active)&&(
      !q||(/^#?\d+$/.test(q)?t.number===Number(q.replace("#","")):
        [t.label,t.task,t.comparison.evidence,...data.tests.filter(x=>x.task===t.task).map(x=>x.label)].some(s=>normalized(s).includes(normalized(q))))));
    if(sort==="date")visible.sort((a,b)=>b.comparison.date.localeCompare(a.comparison.date));
    total.textContent=visible.length+" / "+rows.length+" 项";
    if(chosen)info.replaceChildren(go("返回全部任务",""),strong(data.rows[chosen].label),total);
    else if(!info.contains(find))info.replaceChildren(find,order,go("清空筛选",""),total);
    list.replaceChildren(div("now-row now-labels",strong("任务"),strong("验收结论"),strong("当前核对结果"),strong("依赖关系")));
    if(!visible.length)list.append(message("没有匹配的任务","请选择其他筛选条件。"));
    for(const t of visible){
      const a=t.comparison, detail=el("details","result-entry");
      const description=div("",p(a.evidence));
      const tests=data.tests.filter(o=>o.task===t.task);
      for(const test of tests)description.append(tiny(test.label+"　"+test.proof));
      detail.append(el("summary","now-row",div("",strong(number(t)+"　"+t.label),tiny(t.task)),
        resultBadge(a),description,div("now-more",tiny(t.parents.length+" 项上游"),icon("down"))));
      const more=div("now-detail",strong("核对详情"),p(a.detail),a.downstream&&p(a.downstream));
      if(a.accuracy_gap)more.append(p(a.accuracy_gap.verified),p(a.accuracy_gap.needed,"muted"));
      more.append(div("links",go("查看流程任务图","tasks",t.task),tests.length?go("查看模块复测","time",t.task):null));
      detail.append(more);detail.open=!!chosen;list.append(detail);
    }
  }
  update();
  download.onclick=()=>csv([["编号","任务","名称","准确性验收","核对结果","说明","计划版本"],...visible.map(t=>[t.number,t.task,t.label,
    t.comparison.accuracy_verdict,t.comparison.evidence,t.comparison.detail,data.version])],"验收结果");
}
function graph(page,rows,data,params,download){
  const selected=rows.find(r=>r.task===params.get("task"))||data.rows.pvacseq||rows[0];
  const label=t=>link(number(t)+"　"+t.label,href("tasks",t.task),"now-node");
  const column=(title,ids)=>div("now-branch",tiny(title+"（"+ids.length+"）"),...ids.map(i=>label(data.rows[i])),
     !ids.length&&p("无直接依赖","muted"));
  const list=el("select");list.setAttribute("aria-label","选择任务");
  for(const r of rows)list.append(new Option(number(r)+"　"+r.label,r.task));
  list.value=selected.task;list.onchange=()=>location.assign(href("tasks",list.value));
  const find=search("查找任务",q=>{
    const choices=rows.filter(t=>[number(t),t.task,t.label].some(x=>normalized(x).includes(normalized(q))));
    list.replaceChildren(new Option("选择任务（"+choices.length+"）",""),...choices.map(r=>new Option(number(r)+"　"+r.label,r.task)));
  });
  page.append(div("now-tools",find,list,strong(rows.length+" 项任务，"+data.edges+" 条直接依赖，"+data.outputs+" 个计划输出路径")),
    div("now-flow",column("直接上游",selected.parents),icon("chevron"),
      div("now-center",tiny(selected.stage),el("h2","",selected.label),tiny(selected.task),
        resultBadge(selected.comparison),go("查看核对详情","",selected.task)),
      icon("chevron"),column("直接下游",selected.children)),
    div("now-detail",strong("交付与验收"),p(selected.comparison.evidence),tiny("单线程和多线程计划已逐项核对。当前任务有 "+selected.outputs+" 个计划输出路径。")));
  download.onclick=()=>csv([["编号","任务","名称","上游","下游","计划输出路径数","计划版本"],...rows.map(t=>[t.number,t.task,t.label,t.parents.join(", "),t.children.join(", "),t.outputs,data.version])],"流程任务图");
}
function benchmarks(page,data,params,download){
  const picked=params.get("task");
  const tests=picked?data.tests.filter(x=>x.task===picked):data.tests;
  page.append(div("now-tools",strong("同一病例、相同输入的独立复测"),p("各项与优化前的重构版对照。各次实验的计时范围有重叠，不能相加。","muted"),picked&&go("查看全部复测","time")));
  const rows=div("result-list",div("now-test now-labels",...["复测范围","优化前（分）","优化后（分）","加速比","核对结果"].map(strong)));
  for(const x of tests)rows.append(div("now-test",link(x.label,href("",x.task),"text"),el("span","",minutes(x.before)),el("span","",minutes(x.after)),strong(x.speedup.toFixed(2)+"×"),p(x.proof)));
  if(!tests.length)rows.append(message("该任务暂无独立复测记录","点击“查看全部复测”查看本次已经核实的项目。"));
  page.append(rows,tiny("加速比按未舍入的秒数计算。Germline 原始调用只计变异调用，全模块另含评分和过滤。"));
  download.onclick=()=>csv([["范围","优化前（秒）","优化后（秒）","加速比","结果","记录"],...tests.map(x=>[x.label,x.before,x.after,x.speedup,x.proof,x.receipt])],"模块复测");
}
function timeline(page,data,download){
  const jobs=data.tests.flatMap(t=>["before","after"].map(k=>({label:t.label,task:t.task,kind:k==="before"?"优化前":"优化后",
    start:Date.parse(t["start_"+k]),seconds:t[k],cls:k}))).filter(x=>Number.isFinite(x.start)).sort((a,b)=>a.start-b.start);
  if(!jobs.length){download.hidden=true;page.append(message("暂无完整起止时间","仅展示已核实的复测记录。"));return;}
  const start=jobs[0].start, end=Math.max(...jobs.map(x=>x.start+1000*x.seconds)), span=end-start;
  const head=div("now-axis");for(let n=0;n<5;n++)head.append(tiny(timeText(start+n*span/4).slice(0,5)));
  const body=div("now-scroll",div("now-gantt now-labels",strong("模块与开始时间"),head,strong("耗时")));
  for(const j of jobs){
    const ns="http://www.w3.org/2000/svg",svg=document.createElementNS(ns,"svg"),mark=document.createElementNS(ns,"rect");
    svg.setAttribute("viewBox","0 0 "+span+" 18");svg.setAttribute("preserveAspectRatio","none");
    mark.setAttribute("x",j.start-start);mark.setAttribute("y",2);mark.setAttribute("width",j.seconds*1000);
    mark.setAttribute("height",14);mark.setAttribute("fill",j.cls==="before"?"#98aebe":"#087769");svg.append(mark);
    const a=link("",href("time",j.task),"now-gantt");
    a.append(div("",strong(j.label),tiny(timeText(j.start)+"　"+j.kind)),svg,strong(minutes(j.seconds)+" 分"));
    a.title=timeText(j.start)+" 至 "+timeText(j.start+j.seconds*1000);body.append(a);
  }
  page.append(div("now-tools",strong("单模块复测时间轴"),p("按实测起止时间排列。灰色为优化前，绿色为优化后。这里只展示有起止记录的独立测试。","muted")),body);
  download.onclick=()=>csv([["模块","版本","开始时间","结束时间","持续秒数"],...jobs.map(j=>[j.label,j.kind,timeText(j.start),timeText(j.start+1000*j.seconds),j.seconds])],"复测甘特图");
}
async function trials(page,data,params,download){
  const resp=await fetch("/api/current/trials",{cache:"no-store"});
  if(!resp.ok)throw new Error("未能核实回执");
  const {records}=await resp.json();
  const record=params.has("task")?records.find(x=>x.task===params.get("task")):records[0];
  if(!record){
    download.hidden=true;
    page.append(message("这项任务不在本次查证试验中","请查看该任务的正式结论。"),go("查看当前验收结论","",params.get("task")));
    return;
  }
  const hit=records.filter(x=>x.cited).length;
  const choice=el("select");
  choice.setAttribute("aria-label","选择查证任务");
  for(const row of records)choice.append(new Option(row.label,row.task));
  choice.value=record.task;choice.onchange=()=>location.assign(href("agent",choice.value));
  page.append(div("now-tools",choice,strong("复核试验共 "+records.length+" 项，"+hit+" 项补充了支持结论的新证据，"+(records.length-hit)+" 项判断不变。")),
    div("now-trial",
      div("between",el("h2","",record.label),go("查看当前验收结论","",record.task)),
      div("now-proof",strong("编排智能体"),div("",el("h3","",record.method.name),p(record.action))),
      div("now-proof",strong("本地查证"),p(record.proof||"本次没有找到足以改变判断的新证据。")),
      div("now-proof",strong("验收智能体"),div("",el("h3","",record.decision),p(record.reason))),
      div("now-proof",strong("结论适用范围"),p(record.method.limit))),
    tiny("这是科研智能体的独立查证试验。正式验收请查看准确性验收页。"));
  download.onclick=()=>csv([["任务","查法","回执","复评","范围"],...records.map(r=>[r.label,r.method.name,r.proof,r.decision,r.method.limit])],"科研智能体查证");
}
export async function renderResults(main,params,library){
  const rows=Object.values(library.rows).sort((a,b)=>a.number-b.number);
  const data={...library,rows:Object.fromEntries(rows.map(t=>[t.task,t]))};
  const task=Object.hasOwn(library.rows,params.get("task"))?library.rows[params.get("task")]:null;
  if(task)params.set("task",task.task);
  const mode=Object.hasOwn(tabs,params.get("mode"))?params.get("mode"):"accuracy";
  const download=btn("导出 CSV","secondary",()=>{});
  const title=tabs[mode];
  document.title=title;
  const page=div("collection results current",div("between results-title",
    div("",el("h1","",title),tiny("最近核对 "+data.date)),download));
  main.replaceChildren(page);
  if(params.has("task")&&!Object.hasOwn(data.rows,params.get("task"))){
    download.hidden=true;
    page.append(message("未找到该任务","请返回全部任务，按编号或名称查找。"),go("返回全部任务",""));
    return;
  }
  if(mode==="tasks")graph(page,rows,data,params,download);
  else if(mode==="time")benchmarks(page,data,params,download);
  else if(mode==="timeline")timeline(page,data,download);
  else if(mode==="agent")await trials(page,data,params,download);
  else checks(page,rows,data,params,download);
  page.append(tiny(data.release+"　工作台 "+data.workbench+"　实验验收 "+data.evidence_version));
}
