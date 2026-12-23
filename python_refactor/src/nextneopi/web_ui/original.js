import { candidateTable, node, table } from "/analysis-report.js";

const byId = (id) => document.getElementById(id);
const api = "/api" + location.pathname;
const number = new Intl.NumberFormat("zh-CN");
const percent = new Intl.NumberFormat("zh-CN", { style: "percent", maximumFractionDigits: 1 });
const branch = byId("original-branch");
const kind = byId("original-kind");
const prev = byId("original-prev");
const next = byId("original-next");
const count = byId("original-count");
const tableHost = byId("original-rows");
const columnLabels = {
  gene: "基因或融合", peptide: "短肽序列", hla: "HLA", ic50: "IC50 (nM)", percentile: "百分位",
  vaf: "肿瘤 DNA VAF", tpm: "表达量 (TPM)", ccf: "CCF", munis_mt: "MUNIS 突变型",
  munis_wt: "MUNIS 野生型", score_diff: "MUNIS 分差",
  hla_group: "并列组 ID", tied_hla: "同组并列 HLA", representative: "组内代表",
};
const roles = { tumor_DNA: "肿瘤 DNA", normal_DNA: "正常 DNA", tumor_RNA: "肿瘤 RNA" };
let report;
let page = 1;
let search = "";
let revision = 0;

async function get(url) {
  const reply = await fetch(url);
  if (!reply.ok) throw new Error("读取失败");
  return reply.json();
}

function tile(title, detail) {
  const card = node("div", undefined, "report-insight");
  card.append(node("h3", title), node("p", detail));
  return card;
}

function openBranch(id) {
  branch.value = id;
  resetKind();
  byId("original-candidates").scrollIntoView({ block: "start" });
  branch.focus({ preventScroll: true });
}

function renderOverview() {
  const metrics = [
    ["体细胞变异", report.metrics.variants_total],
    ["编码区变异", report.metrics.variants_coding],
    ["编码区 TMB（变异 / Mb）", report.metrics.TMB_coding],
    ["ASCAT 肿瘤纯度", report.purity.AberrantCellFraction && Number.isFinite(Number(report.purity.AberrantCellFraction))
      ? percent.format(report.purity.AberrantCellFraction) : null],
  ];
  byId("original-metrics").replaceChildren(...metrics.filter(([, value]) => value != null && value !== "NA")
    .map(([title, value]) => tile(title, Number.isFinite(Number(value)) ? number.format(value) : value)));
  byId("original-branches").replaceChildren(...report.branches.map((entry) => {
    const details = Object.entries(entry.tables).map(([key, value]) => `${key === "filtered" ? "筛后" : "全量"} ${number.format(value.count)} 条`);
    if (entry.hla_ties) details.push(`HLA 并列 ${number.format(entry.hla_ties.group_count)} 组`);
    const card = tile(entry.label, details.join(" · "));
    const { all, filtered } = entry.tables;
    if (all && filtered && all.count && filtered.count <= all.count) {
      const bar = node("meter");
      bar.min = 0;
      bar.max = all.count;
      bar.value = filtered.count;
      bar.setAttribute("aria-label", entry.label + "筛后候选比例");
      card.append(bar);
    }
    const button = node("button", "查看候选", "secondary");
    button.type = "button";
    button.addEventListener("click", () => openBranch(entry.id));
    card.append(button);
    return card;
  }));
}

function renderStages() {
  const host = byId("original-evidence");
  if (report.qc.length) {
    host.append(tile("读段质控 · fastp", report.qc.map((item) =>
      `${roles[item.role]} ${number.format(item.before)} → ${number.format(item.after)} 条，筛后 Q30 ${percent.format(item.q30)}`).join("\n")));
  }
  if (report.metrics.variants_total != null || report.ccf_records != null) {
    const lines = [];
    if (report.metrics.variants_total != null) lines.push(`病例汇总记录 ${number.format(report.metrics.variants_total)} 条体细胞变异`);
    if (report.ccf_records != null) lines.push(`克隆性表 ${number.format(report.ccf_records)} 条记录`);
    host.append(tile("体细胞变异与克隆性", lines.join("\n")));
  }
  if (report.hla.length) host.append(tile("HLA 分型", report.hla.join(" · ")));
  if (report.expression_records != null || report.splice_records != null) {
    const lines = [];
    if (report.expression_records != null) lines.push(`表达量表 ${number.format(report.expression_records)} 条记录`);
    if (report.splice_records != null) lines.push(`RegTools 剪接位点表 ${number.format(report.splice_records)} 条记录`);
    host.append(tile("肿瘤 RNA", lines.join("\n")));
  }
  byId("original-trace-note").textContent = report.tasks.length
    ? "任务记录来自 Nextflow 日志。"
    : "阶段信息来自已保存的中间产物。该病例缺少可对应的任务日志。";
  if (report.tasks.length) {
    byId("original-tasks").append(table("分析任务", ["任务", "状态", "耗时"],
      report.tasks.map((task) => [task.name, task.status, task.duration])));
  }
}

async function loadCandidates() {
  const token = ++revision;
  const entry = report.branches.find((item) => item.id === branch.value);
  const item = entry.tables[kind.value];
  const url = `${api}/tables/${branch.value}/${kind.value}`;
  const options = new URLSearchParams({ page, q: search });
  const link = byId("original-tsv");
  link.href = item.download;
  link.download = item.file;
  count.textContent = "正在读取候选…";
  tableHost.replaceChildren();
  prev.disabled = true;
  next.disabled = true;
  try {
    const result = await get(url + "?" + options);
    if (token !== revision) return;
    const label = search ? `「${search}」的搜索结果` : `原表共 ${number.format(item.count)} 条`;
    const lengths = Object.keys(item.lengths).map(Number);
    const range = lengths.length ? ` · 原表短肽长度 ${Math.min(...lengths)}–${Math.max(...lengths)} aa` : "";
    count.textContent = result.rows.length ? `${label} · 第 ${result.page} 页${range}` : `${label} · 无匹配条目`;
    if (result.rows.length) {
      const labels = { ...columnLabels };
      if (entry.id.startsWith("mix-")) labels.hla = "首选 HLA";
      const showTies = entry.hla_ties?.group_count && result.rows.some((row) => row.hla_group);
      const columns = result.columns.filter((key) => key !== "evidence_url" &&
        (showTies || !["hla_group", "tied_hla", "representative"].includes(key)));
      if (showTies) {
        const unit = entry.id.startsWith("mix-") ? "查询" : "变异位点";
        tableHost.append(node("p", `并列按${unit}计数。组内代表取决于输入顺序，筛后表仅显示入选行。同组成员及选择顺序见汇总 JSON。`));
      }
      tableHost.append(candidateTable("候选短肽", columns.map((key) => labels[key] ?? key),
        result.rows, (row) => columns.map((key) => row[key] || "—")));
    }
    prev.disabled = result.page <= 1;
    next.disabled = !result.has_more;
  } catch {
    if (token === revision) count.textContent = "候选表读取失败，请重试。";
  }
}

function resetKind() {
  const entry = report.branches.find((item) => item.id === branch.value);
  kind.replaceChildren(...["filtered", "all"].filter((key) => entry.tables[key]).map((key) => {
    const option = node("option", key === "filtered" ? "筛后候选" : "全量候选");
    option.value = key;
    return option;
  }));
  byId("original-query").value = "";
  search = "";
  page = 1;
  void loadCandidates();
}

branch.addEventListener("change", resetKind);
kind.addEventListener("change", () => { page = 1; void loadCandidates(); });
prev.addEventListener("click", () => { page -= 1; void loadCandidates(); });
next.addEventListener("click", () => { page += 1; void loadCandidates(); });
byId("original-search").addEventListener("submit", (event) => {
  event.preventDefault();
  search = byId("original-query").value.trim();
  page = 1;
  void loadCandidates();
});
byId("original-print").addEventListener("click", () => window.print());

get(api).then((data) => {
  report = data;
  byId("original-title").textContent = `${report.case} 病例报告`;
  byId("original-source").textContent = report.comparison
    ? "本病例已关联另一版结果。打开候选证据，查看同一病例的版本差异。"
    : "查看已发布的分析结果，按分支检索候选短肽并核对来源。";
  if (report.branches.some((entry) => entry.hla_ties)) {
    byId("original-source").textContent += "汇总 JSON 保留 HLA 并列成员、候选标识与选择顺序。";
  }
  const download = byId("original-json");
  download.href = api;
  download.download = `${report.case}-summary.json`;
  renderOverview();
  renderStages();
  for (const entry of report.branches) {
    const option = node("option", entry.label);
    option.value = entry.id;
    branch.append(option);
  }
  byId("original-report").hidden = false;
  resetKind();
  if (["#original-overview", "#original-stages", "#original-candidates"].includes(location.hash)) {
    byId(location.hash.slice(1)).scrollIntoView({ block: "start" });
  }
}).catch(() => {
  byId("original-source").textContent = "报告数据无法读取。";
  const error = byId("original-error");
  error.textContent = "请确认已发布的结果目录可用后刷新页面。";
  error.hidden = false;
});
