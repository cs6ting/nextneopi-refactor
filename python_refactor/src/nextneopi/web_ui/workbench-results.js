const WorkbenchResults = (() => {
"use strict";
const { el, div, p, tiny, strong, btn, link, search, resultBadge, icon } = WorkbenchUI;

const root="/workbench?view=results";
const href=(mode="",task="")=>root+(mode?"&mode="+mode:"")+(task?"&task="+encodeURIComponent(task):"");
const tabs={accuracy:"准确性明细",tasks:"任务依赖",history:"历史耗时",time:"优化复测",timeline:"复测甘特图",agent:"查证记录"};
const number=t=>String(t.number).padStart(2,"0");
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
  const groups={all:"全部",pass:"通过",limited:"待补证据",fail:"未通过"};
  const details={exact:"核对一致",diff:"有差异，已通过"};
  const matches=(r,k)=>k==="all"||r.comparison.accuracy_verdict===(k==="limited"?"证据有限":groups[k])||
    k==="exact"&&r.verified&&r.comparison.accuracy==="一致"||k==="diff"&&r.verified&&r.comparison.accuracy!=="一致";
  let chosen=rows.find(t=>t.task===params.get("task"))?.task;
  let active=chosen?"all":params.get("accuracy")||"all";
  if(![...Object.keys(groups),"diff","exact"].includes(active)) active="all";
  let q=chosen?"":params.get("q")||"", sort=params.get("sort")||"number", visible=[];
  let gap=active==="limited"?params.get("gap"):"";
  const counts=div("verdict-filters"), subsets=div("subsets");
  for(const [key,label] of Object.entries(groups)){
    const b=btn(div("",el("span","",label),strong(String(rows.filter(t=>matches(t,key)).length))),"vf-"+key,()=>{
      chosen=null; active=key; gap=q=field.value=""; update();
    });
    b.dataset.key=key;counts.append(b);
  }
  for(const [key,label] of Object.entries(details)){
    const b=btn(label+" "+rows.filter(t=>matches(t,key)).length+" 项","text",()=>{
      chosen=null; active=key; gap=q=field.value=""; update();
    });
    b.dataset.key=key;subsets.append(b);
  }
  const find=search("搜索任务编号、名称或模块",str=>{chosen=null;q=str;update();});
  const field=find.querySelector("input");field.value=q;
  const order=el("select","",new Option("按任务编号","number"),new Option("按核对日期","date"));
  order.setAttribute("aria-label","排序");order.value=sort==="date"?"date":"number";
  order.onchange=()=>{sort=order.value;update();};
  const versions=Object.values(data.history?.versions||{});
  const version=el("select","",new Option("全部记录版本",""),...[...new Set(versions)].sort().map(k=>new Option(k,k)));
  version.setAttribute("aria-label","记录版本");
  version.hidden=!versions.length;
  version.value=versions.includes(params.get("revision"))?params.get("revision"):"";
  version.onchange=()=>update();
  const types=[...new Set(rows.map(t=>t.comparison.scope))];
  const source=el("select","",new Option("全部核对来源",""),...types.map(k=>new Option(k,k)));
  source.setAttribute("aria-label","核对来源");
  source.value=types.includes(params.get("scope")) ? params.get("scope") : "";
  source.onchange=()=>update();
  const list=div("result-list"), info=div("now-tools"), total=tiny("");
  page.append(counts,subsets,info,list);
  function update(){
    const url=new URL(root,location.href);
    if(chosen)url.searchParams.set("task",chosen);
    if(q)url.searchParams.set("q",q);
    if(version.value)url.searchParams.set("revision",version.value);
    if(source.value)url.searchParams.set("scope",source.value);
    if(gap)url.searchParams.set("gap",gap);
    if(active!=="all")url.searchParams.set("accuracy",active);
    if(sort==="date")url.searchParams.set("sort","date");
    history.replaceState(history.state,"",WorkbenchUI.pageAddress(WorkbenchUI.keepEdition(url)));
    const subset=Object.hasOwn(details,active);
    for(const b of counts.children)b.setAttribute("aria-pressed",String(!chosen && (subset?"pass":active)===b.dataset.key));
    for(const b of subsets.children)b.setAttribute("aria-pressed",String(active===b.dataset.key));
    subsets.hidden=!!chosen||!["all","pass","diff","exact"].includes(active);
    counts.hidden=!!chosen;
    visible=rows.filter(t=>chosen?t.task===chosen:matches(t,active)&&(!version.value||data.history.versions[t.task]===version.value)&&(!source.value||source.value===t.comparison.scope)&&(!gap||(t.comparison.accuracy_gap?.kind||"其他")===gap)&&(
      !q||(/^#?\d+$/.test(q)?t.number===Number(q.replace("#","")):
        [t.label,t.task,t.comparison.evidence,...data.tests.filter(x=>x.task===t.task).map(x=>x.label)].some(s=>normalized(s).includes(normalized(q))))));
    if(sort==="date")visible.sort((a,b)=>b.comparison.date.localeCompare(a.comparison.date));
    total.textContent=visible.length+" / "+rows.length+" 项";
    if(chosen)info.replaceChildren(go("返回全部任务",""),strong(data.rows[chosen].label),total);
    else if(!info.contains(find)||info.dataset.gap!==(gap||"")){
      info.dataset.gap=gap||"";
      info.replaceChildren(...[gap?strong(gap):null,find,source,version,order,go("清空筛选",""),total].filter(Boolean));
    }
    list.replaceChildren(div("now-row now-labels",strong("任务"),strong("验收结论"),strong("当前核对结果"),strong("详情")));
    download.disabled=!visible.length;
    if(!visible.length)list.append(message("没有匹配的任务","请选择其他筛选条件。"));
    for(const t of visible){
      const a=t.comparison, detail=el("details","result-entry");
      const description=div("",p(a.evidence),tiny(a.scope+" · "+a.date));
      if(a.accuracy_note)description.append(tiny("通过依据　"+a.accuracy_note));
      const tests=data.history?.runs?[]:data.tests.filter(o=>o.task===t.task);
      if(a.accuracy_gap)description.append(tiny("待补材料　"+a.accuracy_gap.needed));
      detail.append(el("summary","now-row",div("",strong(number(t)+"　"+t.label),tiny(t.task)),
        resultBadge(a),description,div("now-more",tiny("展开"),icon("down"))));
      const more=div("now-detail",strong("核对详情"),p(a.detail),a.downstream&&p(a.downstream));
      const recordVersion=data.history?.versions[t.task];
      more.append(tiny([recordVersion&&"记录版本 "+recordVersion,a.ref].filter(Boolean).join("　·　")));
      if(a.accuracy_gap)more.append(p(a.accuracy_gap.verified),p(a.accuracy_gap.needed,"muted"));
      for(const test of tests)more.append(tiny(test.label+"　"+test.proof));
      more.append(div("links",go("查看任务依赖","tasks",t.task),data.history?.runs?link("查看两轮耗时",href("history")+"&search="+encodeURIComponent(t.task),"text"):null,tests.length?go("查看模块复测","time",t.task):null));
      detail.append(more);detail.open=!!chosen;
      const expand=detail.querySelector(".now-more small");
      const toggle=()=>{expand.textContent=detail.open?"收起":"展开";};
      detail.ontoggle=toggle;toggle();list.append(detail);
    }
  }
  update();
  download.onclick=()=>csv([["编号","任务","名称","准确性验收","核对结果","说明","差异备注","核对日期","来源","记录版本","参考记录"],...visible.map(t=>[t.number,t.task,t.label,
    t.comparison.accuracy_verdict,t.comparison.evidence,t.comparison.detail,t.comparison.accuracy_note,t.comparison.date,t.comparison.scope,data.history?.versions[t.task],t.comparison.ref])],"验收结果-"+(data.history?.date||data.date));
}
function graph(page,rows,data,params,download,navigate){
  const selected=rows.find(r=>r.task===params.get("task"))||data.rows.pvacseq||rows[0];
  const label=t=>link(number(t)+"　"+t.label,href("tasks",t.task),"now-node");
  const column=(title,ids)=>div("now-branch",tiny(title+"（"+ids.length+"）"),...ids.map(i=>label(data.rows[i])),
     !ids.length&&p("无直接依赖","muted"));
  const list=el("select");list.setAttribute("aria-label","选择任务");
  for(const r of rows)list.append(new Option(number(r)+"　"+r.label,r.task));
  list.value=selected.task;list.onchange=()=>navigate(href("tasks",list.value));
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
  download.onclick=()=>csv([["编号","任务","名称","上游","下游","计划输出路径数","计划版本"],...rows.map(t=>[t.number,t.task,t.label,t.parents.join(", "),t.children.join(", "),t.outputs,data.history?.runs?data.evidence_version:data.version])],"流程任务图");
}
function clock(seconds){
  const n=Math.round(seconds);
  return [Math.floor(n/3600),Math.floor(n/60)%60,n%60].map(i=>String(i).padStart(2,"0")).join(":");
}
function runClocks(h){
  const {prior,full}=h.wall;
  const diff=prior-full;
  const pair=div("wall-pair",
    div("",tiny("上轮 · "+h.priorDate.slice(5)),strong(clock(prior))),
    icon("arrow"),div("",tiny("本轮 · "+h.date.slice(5)),strong(clock(full))));
  const changes=div("run-progress",strong((prior/full).toFixed(2)+"×"),
    el("span","",diff>=0?"节省 ":"增加 ",clock(Math.abs(diff))," · ",(100*Math.abs(diff)/prior).toFixed(2),"%"));
  const summary=div("wall-card",pair,changes);
  const report=h.runs[h.reportTask];
  if(report){
    const end=report.start+report.after;
    summary.append(p("本轮 "+clock(end)+" 完成样本汇总，之后用时 "+clock(full-end)+"。","muted"));
  }
  return summary;
}
function runChart(rows,h){
  const span=Math.max(h.wall.prior,h.wall.full);
  const axis=div("now-axis");
  for(let i=0;i<=4;++i)axis.append(tiny(clock(span*i/4)));
  const body=div("now-scroll run-chart",div("now-gantt now-labels",strong("任务 / 本轮起止"),axis,strong("执行耗时")));
  for(const r of rows){
    const ns="http://www.w3.org/2000/svg",svg=document.createElementNS(ns,"svg");
    svg.setAttribute("viewBox","0 0 "+span+" 32");
    svg.setAttribute("preserveAspectRatio","none");
    svg.setAttribute("aria-hidden","true");
    for(const [x,y,w,color] of [[r.start_before,3,r.before,"#a1b2c2"],[r.start,17,r.after,"#087769"]]){
      const rect=document.createElementNS(ns,"rect");
      for(const [key,value] of Object.entries({x,y,width:Math.max(w,span/540),height:11,fill:color}))rect.setAttribute(key,value);
      svg.append(rect);
    }
    const a=link("",href("",r.task),"now-gantt");
    a.append(div("",strong(r.label),r.note&&tiny(r.note),tiny(clock(r.start)+" – "+clock(r.start+r.after))),svg,
      div("run-length",tiny(clock(r.before)),strong(clock(r.after))));
    a.title=r.label+"　上轮 "+clock(r.start_before)+" – "+clock(r.start_before+r.before)+"　本轮 "+clock(r.start)+" – "+clock(r.start+r.after);
    body.append(a);
  }
  return body;
}
function runTable(rows,h){
  const columns=["任务","上轮 "+h.priorDate.slice(5),"本轮 "+h.date.slice(5),"用时变化","上轮 / 本轮","本轮等待"];
  const body=el("tbody");
  const fmt=s=>s<.001?"<0.001 秒":s<1?s.toFixed(3)+" 秒":clock(s);
  for(const r of rows){
    const delta=r.after-r.before;
    const ratio=r.note||Math.min(r.before,r.after)<1?"—":(r.before/r.after).toFixed(2)+"×";
    const change=el("span",delta>0?"longer":"shorter",delta===0?"持平":(delta>0?"+":"−")+fmt(Math.abs(delta)));
    const cells=[div("",go(r.label,"",r.task),r.note&&tiny(r.note)),fmt(r.before),fmt(r.after),change,ratio,fmt(r.wait)];
    body.append(el("tr","",...cells.map((v,i)=>{const td=el("td","",v);td.dataset.label=columns[i];return td;})));
  }
  return div("history-list",el("table","history-table run-table",
    el("thead","",el("tr","",...columns.map(t=>el("th","",t)))),body));
}
function fullRuns(page,data,params,download,mode){
  const chart=mode==="timeline",h=data.history;
  const rows=Object.values(data.rows).map(r=>({...h.runs[r.task],label:r.label,task:r.task,number:r.number}));
  const long=r=>Math.max(r.before,r.after)>1200;
  const filters={long:["超过 20 分钟",long],more:["长任务用时增加",r=>long(r)&&r.after>r.before],
    less:["长任务用时缩短",r=>long(r)&&r.after<r.before],all:["全部",()=>true]};
  let active=Object.hasOwn(filters,params.get("filter"))?params.get("filter"):"long";
  let q=params.get("search")||"";
  const nav=div("history-filters"),count=tiny(""),out=div("run-data");
  const find=search("任务名称或标识",v=>{q=v;update();});
  find.querySelector("input").value=q;
  for(const [id,[label,keep]] of Object.entries(filters)){
    const button=btn(label+" · "+rows.filter(keep).length,"secondary",()=>{active=id;q=find.querySelector("input").value="";update();});
    button.dataset.id=id;nav.append(button);
  }
  const jump=go(chart?"查看耗时表 →":"查看甘特图 →",chart?"history":"timeline");
  if(!chart)page.append(div("history-notes",runClocks(h),div("",strong("本轮执行记录"),...h.notes.map(s=>p(s,"muted")))));
  const hint=chart?"灰色为上轮，绿色为本轮。两轮均从整例开始计时，按本轮启动顺序排列。短任务放大到最小可见宽度。":
    "执行耗时不含等待。等待从依赖就绪时起算。任一轮超过 20 分钟即列入长任务。并行耗时不能相加。";
  page.append(div("between run-help",p(hint,"muted"),jump),nav,div("now-tools",find,count),out);
  function update(){
    const url=new URL(href(mode),location.href);
    if(active!=="long")url.searchParams.set("filter",active);
    if(q)url.searchParams.set("search",q);
    history.replaceState(history.state,"",WorkbenchUI.pageAddress(WorkbenchUI.keepEdition(url)));
    url.searchParams.set("mode",chart?"history":"timeline");jump.href=url.href;
    for(const b of nav.children)b.setAttribute("aria-pressed",String(!q&&b.dataset.id===active));
    const visible=rows.filter(r=>q?[r.label,r.task].some(s=>normalized(s).includes(normalized(q))):filters[active][1](r));
    const sort=chart?(a,b)=>a.start-b.start:active==="more"?(a,b)=>(b.after-b.before)-(a.after-a.before):
      active==="less"?(a,b)=>(b.before-b.after)-(a.before-a.after):(a,b)=>b.after-a.after;
    visible.sort(sort);
    count.textContent=(q?"全表搜索 · ":"")+visible.length+" / "+rows.length+" 项";
    out.replaceChildren(!visible.length?message("没有匹配任务","请更换筛选条件。"):chart?runChart(visible,h):runTable(visible,h));
    download.disabled=!visible.length;
    download.onclick=()=>csv([["任务标识","名称","上轮日期","上轮起点秒","上轮耗时秒","本轮日期","本轮起点秒","本轮耗时秒","本轮等待秒","上轮耗时除以本轮","可比性备注"],...visible.map(
      r=>[r.task,r.label,h.priorDate,r.start_before,r.before,h.date,r.start,r.after,r.wait,r.note||Math.min(r.before,r.after)<1?"":r.before/r.after,r.note])],"两轮整例-"+h.date);
  }
  update();
  page.append(tiny("整例记录　"+h.priorDate+" · "+h.priorRecord+"　/　"+h.date+" · "+h.record+"　各时间差按取整前秒数计算。"));
}

function clocks(h){
  if(h.runs)return runClocks(h);
  const comparison=div("wall-pair",div("",tiny("老师版 · IGS 未完成"),strong(clock(h.wall.teacher))),
    icon("arrow"),div("",tiny("重构版 · "+h.version),strong(clock(h.wall.full))));
  return div("wall-card",comparison,p("历史整例耗时比 "+(h.wall.teacher/h.wall.full).toFixed(2)+"×，仅供参考。后续模块优化未计入整例。","muted"));
}
function past(page,data,params,download){
  const h=data.history;
  if(!h){download.hidden=true;page.append(message("没有可核验的历史记录","当前归档未包含老师版计时。"));return;}
  const label=r=>{
    const tag={germline:"Germline",regtools:"RegTools",varscan:"VarScan",mutect2:"Mutect2",strelka:"Strelka",sequenza:"Sequenza",manta:"Manta"}[r.key] || (r.key.endsWith(".mixcr")?"MiXCR":"");
    return (tag?tag+" · ":"")+r.label;
  };
  const sort=(a,b)=>Math.max(b.teacher,b.latest)-Math.max(a.teacher,a.latest);
  const defs={long:"超过 20 分钟",all:"全部",single:"单项",combined:"组合",exceptions:"需说明"};
  const filter=(r,id)=>({long:r.long,all:true,single:!r.combined,combined:r.combined,exceptions:r.verdict!=="通过"})[id];
  let active=Object.hasOwn(defs,params.get("filter"))?params.get("filter"):"long",q=params.get("search")||"",visible=[];
  const tabs=div("history-filters");
  const body=el("tbody");
  const cols=["模块或组合","老师版","重构版","老师版 / 重构版","计时来源","结论"];
  const table=el("table","history-table",el("thead","",el("tr","",...cols.map(t=>el("th","",t)))),body);
  const origin=r=>r.stale?"修复前":r.retest_date?r.retest_date.slice(5)+" 复测":"整例内";
  const format=n=>(n/60).toFixed(2);
  const main=div("history-list",table);
  const total=tiny("");
  const find=search("搜索模块或组合",v=>{q=v;update();});
  find.querySelector("input").value=q;
  for(const [id,name] of Object.entries(defs)){
    const b=btn(name+" · "+h.units.filter(r=>filter(r,id)).length+" 组","secondary",()=>{active=id;q=find.querySelector("input").value="";update();});
    b.dataset.key=id;tabs.append(b);
  }
  const summary=div("history-notes",clocks(h),div("",strong("单项和组合按相同范围对照"),
    p("优先使用已核实的单项复测。组合内并行时间只计一次，各行不可相加。任一侧超过 20 分钟即列入长耗时筛选。","muted")));
  const missing=h.missing.map(k=>data.rows[k].label).join("、");
  const [older,full]=h.arrivals;
  const notes=div("archive-notes",
    p("老师版将 STAR 与 Arriba 合并计时。Arriba 在 12 月 15 日初版（"+older.version+"）用时 "+format(older.seconds)+" 分钟，在本次整例（"+full.version+"）用时 "+format(full.seconds)+" 分钟，均无老师版单项耗时。"),
    p("RegTools 只有修复前计时，剪接组仅有空结果，两者不计算耗时比。缺可比计时的 "+h.missing.length+" 项为"+missing+"。"));
  page.append(summary,notes,tabs,div("now-tools",find,tiny("单位为分钟，点击模块名看范围"),total),main);
  function update(){
    const u=new URL(href("history"),location.href);
    if(active!=="long")u.searchParams.set("filter",active);
    if(q)u.searchParams.set("search",q);
    history.replaceState(history.state,"",WorkbenchUI.pageAddress(WorkbenchUI.keepEdition(u)));
    for(const b of tabs.children)b.setAttribute("aria-pressed",String(b.dataset.key===active));
    visible=h.units.filter(r=>filter(r,active)&&(!q||[label(r),r.key,...r.tasks,...r.tasks.map(k=>data.rows[k].label)].some(s=>normalized(s).includes(normalized(q))))).sort(sort);
    total.textContent=visible.length+" 组";
    body.replaceChildren();
    for(const r of visible){
      const details=el("details","",el("summary","",label(r)),p(r.scope),
        tiny("老师版 "+r.jobs+" 个作业，重构版 "+r.tasks.length+" 项任务。"+(r.retest_date?"原整例内 "+format(r.full)+" 分钟。":"")),
        ...r.tasks.map(k=>go(data.rows[k].label,"",k)));
      const badge=el("span","badge "+(r.verdict==="通过"?"good":"hold"),r.verdict);
      const values=[details,format(r.teacher),format(r.latest),r.ratio?r.ratio.toFixed(3)+"×":"—",origin(r),badge];
      body.append(el("tr","",...values.map((value,i)=>{const td=el("td","",value);td.dataset.label=cols[i];return td;})));
    }
    download.disabled=!visible.length;
    if(!visible.length){const cell=el("td","","未找到匹配记录，请更换筛选条件。");cell.colSpan=cols.length;body.append(el("tr","",cell));}
  }
  update();
  download.onclick=()=>csv([["历史整例版本",cols[0],"老师版（秒）","重构版（秒）","老师版／重构版",cols[4],cols[5],"范围"],
    ...visible.map(r=>[h.version,label(r),r.teacher,r.latest,r.ratio,origin(r),r.verdict,r.scope])],"历史耗时对比");
}

function duration(seconds) {
  const n=Math.round(seconds);
  return Math.floor(n/60)+"分"+String(n%60).padStart(2,"0")+"秒";
}
function timingTable(tests,details) {
  const body=el("tbody");
  const highest=Math.max(1,...tests.map(r=>r.speedup));
  for(const t of tests){
    const bar=el("progress");
    bar.max=highest;bar.value=t.speedup;
    bar.setAttribute("aria-label","加速比 "+t.speedup.toFixed(2)+" 倍");
    const name=link(t.label,href(details?"":"time",t.task),"bench-link");
    if(t.baseline)name.append(tiny(t.baseline+" → "+t.release));
    const change=t.before-t.after;
    const tr=el("tr","",el("th","",name),el("td","",duration(t.before)),el("td","",strong(duration(t.after))),
      el("td","",change<0?"−"+duration(-change):duration(change)),
      el("td","",div("ratio-cell",bar,strong(t.speedup.toFixed(2)+"×"))));
    if(details)tr.append(el("td","",p(t.proof)));
    body.append(tr);
  }
  const cols=["复测范围","优化前","优化后","节省时间","加速比"];
  if(details)cols.push("结果核对");
  return el("table","bench-table"+(details?" with-proof":""),el("thead","",el("tr","",...cols.map(strongTitle=>el("th","",strongTitle)))),body);
}
function benchmarks(page,data,params,download){
  const picked=params.get("task");
  const tests=data.tests.filter(x=>!picked||x.task===picked).map(x=>{
    const record=data.benchmarks?.rows.find(r=>x.task===r.task&&x.before===r.before&&x.after===r.after);
    return {...x,baseline:record?.baseline,release:record?.release};
  });
  page.append(div("now-tools",strong("重构版优化前后对比"),
    p("同一输入，独立计时。对照组为优化前的重构版。Germline 两组范围有重叠。","muted"),
    picked?go("查看全部复测","time"):go(data.history?.runs?"查看整例甘特图":"查看甘特图","timeline")));
  if(tests.length)page.append(timingTable(tests,true));
  else page.append(message("该任务暂无独立复测记录","点击“查看全部复测”查看已核实的项目。"));
  page.append(tiny("点击模块名查看准确性。节省时间与加速比均按原始秒数计算，显示值分别四舍五入。"));
  download.onclick=()=>csv([["范围","优化前版本","优化后版本","优化前（秒）","优化后（秒）","节省时间（秒）","加速比","结果","记录"],...tests.map(x=>[x.label,x.baseline,x.release,x.before,x.after,x.before-x.after,x.speedup,x.proof,x.receipt])],"模块复测");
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
    a.append(div("",strong(j.label),tiny(timeText(j.start)+"　"+j.kind)),svg,strong(duration(j.seconds)));
    a.title=timeText(j.start)+" 至 "+timeText(j.start+j.seconds*1000);body.append(a);
  }
  page.append(div("now-tools",strong("重构版优化复测 · 北京时间"),p("按实测起止时间排列。灰色为优化前，绿色为优化后。这里只展示有起止记录的独立测试。","muted")),body);
  download.onclick=()=>csv([["模块","版本","开始时间","结束时间","持续秒数"],...jobs.map(j=>[j.label,j.kind,timeText(j.start),timeText(j.start+1000*j.seconds),j.seconds])],"复测甘特图");
}
async function trials(page,data,params,download,navigate,archive){
  if(!archive){
    const resp=await fetch("/api/current/trials",{cache:"no-store"});
    if(!resp.ok)throw new Error("未能核实回执");
    archive=await resp.json();
  }
  const {records}=archive;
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
  choice.value=record.task;choice.onchange=()=>navigate(href("agent",choice.value));
  page.append(div("now-tools",choice,strong("复核试验共 "+records.length+" 项，"+hit+" 项补充了支持结论的新证据，"+(records.length-hit)+" 项判断不变。")),
    div("now-trial",
      div("between",el("h2","",record.label),go("查看当前验收结论","",record.task)),
      div("now-proof",strong("编排智能体"),div("",el("h3","",record.method.name),p(record.action))),
      div("now-proof",strong("本地查证"),p(record.proof||"本次没有找到足以改变判断的新证据。")),
      div("now-proof",strong("验收智能体"),div("",el("h3","",record.decision),p(record.reason))),
      div("now-proof",strong("结论适用范围"),p(record.method.limit))),
    tiny("这是科研智能体的独立查证试验。正式验收请查看准确性明细页。"));
  download.onclick=()=>csv([["任务","查法","回执","复评","范围"],...records.map(r=>[r.label,r.method.name,r.proof,r.decision,r.method.limit])],"科研智能体查证");
}
async function renderResults(main,params,library,navigate,archive){
  const rows=Object.values(library.rows).sort((a,b)=>a.number-b.number);
  const data={...library,rows:Object.fromEntries(rows.map(t=>[t.task,t]))};
  const task=Object.hasOwn(library.rows,params.get("task"))?library.rows[params.get("task")]:null;
  if(task)params.set("task",task.task);
  const mode=Object.hasOwn(tabs,params.get("mode"))?params.get("mode"):"accuracy";
  const download=btn("导出 CSV","secondary",()=>{});
  const title=data.history?.runs && mode==="timeline" ? "整例甘特图" :
    data.history?.runs && mode==="history" ? "两轮整例耗时" : tabs[mode];
  document.title=title;
  const dates=[...new Set(data.tests.map(t=>t.start_after?.slice(0,10)).filter(Boolean))].sort();
  const subtitle=mode==="time"&&dates.length ? dates.join("、")+" 独立复测，与整例分开计时" :
    (mode==="accuracy"?"重构新版与老师版对比　·　":"")+"最近核对 "+data.date;
  const page=div("collection results current",div("between results-title",
    div("",el("h1","",title),tiny(subtitle)),download));
  main.replaceChildren(page);
  if(params.has("task")&&!Object.hasOwn(data.rows,params.get("task"))){
    download.hidden=true;
    page.append(message("未找到该任务","请返回全部任务，按编号或名称查找。"),go("返回全部任务",""));
    return;
  }
  if(mode==="tasks")graph(page,rows,data,params,download,navigate);
  else if(data.history?.runs&&["history","timeline"].includes(mode))fullRuns(page,data,params,download,mode);
  else if(mode==="history")past(page,data,params,download);
  else if(mode==="time")benchmarks(page,data,params,download);
  else if(mode==="timeline")timeline(page,data,download);
  else if(mode==="agent")await trials(page,data,params,download,navigate,archive);
  else checks(page,rows,data,params,download);
  page.append(el("details","version-info",el("summary","","版本信息"),tiny(data.release+"　工作台 "+data.workbench+"　实验验收 "+data.evidence_version)));
}

return {renderResults,timingTable,clocks};
})();
