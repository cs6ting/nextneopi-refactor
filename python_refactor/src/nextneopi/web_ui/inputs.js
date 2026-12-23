import { node } from "/analysis-report.js";

const byId = (id) => document.getElementById(id);
const form = byId("upstream-form");
const field = (name) => form.elements.namedItem(name);
const labels = { tumor_DNA: "肿瘤 DNA", normal_DNA: "正常 DNA", tumor_RNA: "肿瘤 RNA" };
let maximum = null;

function rolePanel(key, title, parent) {
  const section = node("fieldset", undefined, "intake-role");
  section.setAttribute("aria-describedby", "read-help");
  const rows = node("div");
  const add = node("button", "添加一组读段（FASTQ）", "secondary");
  add.type = "button";
  section.append(node("legend", title), rows, add);
  parent.append(section);
  const role = { key, rows, add, next: 1 };
  add.addEventListener("click", () => addRow(role));
  addRow(role);
  return section;
}

function addRow(role) {
  const index = role.next++;
  const row = node("div", undefined, "lane-row");
  const title = node("div", `第 ${index} 组`, "lane-title");
  if (index !== 1) {
    const remove = node("button", "移除", "lane-remove");
    remove.type = "button";
    remove.setAttribute("aria-label", `移除第 ${index} 组`);
    remove.addEventListener("click", () => row.remove());
    title.append(remove);
  }
  row.append(title);
  for (const [slot, label] of [["r1", "主文件（FASTQ R1 或 BAM）"], ["r2", "配对文件（FASTQ R2，双端时填写）"]]) {
    const wrapper = node("label", label);
    const file = node("input");
    file.type = "file";
    file.name = `${role.key}_${index}_${slot}`;
    file.required = slot === "r1";
    wrapper.append(file);
    row.append(wrapper);
  }
  role.rows.append(row);
  role.add.disabled = role.next > 999;
}

function syncForm() {
  const wes = field("assay").value === "wes";
  byId("capture-kit").hidden = !wes;
  field("capture_kit").disabled = !wes;
  const hasRna = byId("with-rna").checked;
  byId("rna-settings").hidden = !hasRna;
  rnaPanel.disabled = !hasRna;
  field("rna_protocol").disabled = !hasRna;
}

function upload(data) {
  const progress = byId("prepare-progress");
  return new Promise((resolve, reject) => {
    const xhr = new XMLHttpRequest();
    xhr.open("POST", form.getAttribute("action"));
    xhr.responseType = "json";
    xhr.upload.onprogress = (event) => {
      if (event.lengthComputable) progress.value = Math.round(100 * event.loaded / event.total);
    };
    xhr.upload.onload = () => { byId("prepare-status").textContent = "正在检查文件并整理样本清单…"; };
    xhr.onload = () => {
      if (xhr.status === 201 && xhr.response?.cases) resolve(xhr.response);
      else reject(new Error(xhr.response?.error ?? "预检失败，请稍后重试。"));
    };
    xhr.onerror = () => reject(new Error("上传连接中断，请重试。"));
    xhr.send(data);
  });
}

function showResult(result) {
  const [item] = result.cases;
  const details = [item.case_id, result.assay, `已识别 ${result.format}`, item.known_hla ? "已提供 HLA" : "未提供 HLA"];
  if (item.samples.some((sample) => sample.role === "tumor_RNA")) {
    details.push(result.rna_protocol === "tag3" ? "3′ tag-seq" : "常规 RNA-seq");
  }
  if (result.capture_kit) details.push(result.capture_kit);
  byId("prepared-status").textContent = details.join(" · ");
  byId("prepared-rows").replaceChildren(...item.samples.map((sample) => {
    const row = node("tr");
    for (const value of [labels[sample.role], sample.layout === "paired" ? "双端" : "单端", sample.lanes]) row.append(node("td", value));
    return row;
  }));
  const downloads = [["batch.csv", "下载样本清单 CSV"], ["params.json", "下载 Nextflow 参数"], ["summary.json", "下载预检摘要"]];
  byId("prepared-downloads").replaceChildren(...downloads.map(([name, label]) => {
    const link = node("a", label);
    link.href = result.downloads[name];
    return link;
  }));
  byId("prepared-directory").textContent = `输入文件已保存到 ${result.directory}`;
  const section = byId("intake-result");
  section.hidden = false;
  section.scrollIntoView({ block: "start" });
  byId("prepared-title").focus({ preventScroll: true });
}

rolePanel("tumor", "肿瘤 DNA", byId("dna-roles"));
rolePanel("normal", "正常 DNA", byId("dna-roles"));
const rnaPanel = rolePanel("rna", "肿瘤 RNA", byId("rna-role"));
syncForm();
form.addEventListener("change", syncForm);
form.addEventListener("submit", async (event) => {
  event.preventDefault();
  const button = byId("prepare-button");
  if (button.disabled) return;
  const data = new FormData(form);
  let size = 0;
  for (const [name, value] of Array.from(data.entries())) {
    if (value instanceof File && !value.name) data.delete(name);
    else if (value instanceof File) size += value.size;
  }
  const error = byId("prepare-error");
  if (maximum && size >= maximum * 1024 ** 3) {
    error.textContent = `单次网页上传上限为 ${maximum} GiB。较大样本可使用已有 CSV 在计算节点预检。`;
    error.hidden = false;
    return;
  }
  error.hidden = true;
  byId("intake-result").hidden = true;
  button.disabled = true;
  const progress = byId("prepare-progress");
  progress.value = 0;
  progress.hidden = false;
  byId("prepare-status").textContent = "正在上传样本…";
  try {
    showResult(await upload(data));
    byId("prepare-status").textContent = "已完成输入预检。";
  } catch (exc) {
    byId("prepare-status").textContent = "";
    error.textContent = exc.message;
    error.hidden = false;
  } finally {
    progress.hidden = true;
    button.disabled = false;
  }
});

byId("prepare-button").disabled = true;
fetch("/api/workflow").then((reply) => reply.json()).then((data) => {
  if (data.preview_only) {
    form.hidden = true;
    byId("input-title").nextElementSibling.textContent = "本地预览已关闭文件上传。可从分析入口查看合成记录和流程编排。";
  } else if (data.workflow) {
    byId("prepare-button").disabled = false;
  }
  const published = data.original_reports?.[0] ?? data.original_report;
  if (published) {
    const link = byId("original-report-link");
    link.href = data.original_reports?.length > 1 ? "/#original-reports" : published.url;
    link.hidden = false;
  }
  maximum = data.max_upload_gib;
  byId("intake-limit").textContent = `网页每次上传最多 ${maximum} GiB。较大样本可在计算节点使用 CSV 预检。`;
}).catch(() => {});
