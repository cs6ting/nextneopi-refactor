import { node } from "/analysis-report.js";

const statuses = { retained: "已入选", excluded: "未入选", ambiguous: "匹配不唯一", unknown: "待核实" };
const modeLabel = (mode) => mode === "llm" ? "本机模型辅助检索" : "本地证据检索";

function action(text, className) {
  const button = node("button", text, className);
  button.type = "button";
  return button;
}

async function request(url, signal, question) {
  const options = { signal, mode: "same-origin" };
  if (question) {
    options.method = "POST";
    options.headers = { "Content-Type": "application/json" };
    options.body = JSON.stringify({ question });
  }
  let response, payload;
  try {
    response = await fetch(url, options);
    payload = await response.json();
  } catch {
    throw new Error("暂时无法连接证据服务，请稍后重试。");
  }
  if (!response.ok) throw Object.assign(new Error(payload.error || "暂时无法读取证据。"), { status: response.status });
  return payload;
}

function showError(target, error, retry) {
  const message = node("p", error.message, "message");
  message.setAttribute("role", "alert");
  target.replaceChildren(message);
  if (error.status === 409) {
    // A changed table invalidates its row links. Reusing this URL would fail again.
    const reload = action("刷新报告", "secondary");
    reload.addEventListener("click", () => location.reload());
    target.append(reload);
  } else if (retry) {
    const button = action("重新读取", "secondary");
    button.addEventListener("click", retry);
    target.append(button);
  }
}

// Group adjacent fields from one source, preserving their original order.
function fields({ id, title, items }, comparison = false) {
  const block = node("details", undefined, comparison ? "evidence-fields comparison" : "evidence-fields");
  block.open = items.length <= (id === "scores" ? 4 : 7);
  const heading = node("summary", title);
  heading.append(node("small", items.length + " 项"));
  block.append(heading);
  let source, group;
  for (const item of items) {
    if (!group || source !== item.source) {
      group = node("dl");
      source = item.source;
      block.append(group);
      if (source) block.append(node("p", "来源 · " + source, "evidence-source"));
    }
    const key = node("dt", item.label);
    if (item.column && item.column !== item.label) key.append(node("small", item.column, "evidence-column"));
    group.append(key, node("dd", item.value));
  }
  return block;
}

function summary(data) {
  const box = node("section", undefined, "evidence-summary");
  const context = [data.demo ? "演示病例" : "已发布病例", data.case_id, data.branch].filter(Boolean);
  const line = node("div", undefined, "evidence-line");
  const badge = node("span", statuses[data.status] ?? statuses.unknown, "status");
  if (data.status !== "retained") badge.dataset.tone = data.status === "excluded" ? "muted" : "error";
  line.append(node("h3", data.title), badge);
  box.append(node("p", context.join(" · "), "muted"), line);
  if (data.summary) box.append(node("p", data.summary));
  return box;
}

function renderAnswer(target, result, requestedMode) {
  const mode = requestedMode === "llm" && result.mode === "rules"
    ? "本次使用本地证据检索" : modeLabel(result.mode);
  target.replaceChildren(node("strong", mode), node("p", result.answer, "evidence-answer-text"));
  if (!result.citations?.length) return;
  const list = node("ol", undefined, "evidence-citations");
  for (const { label, value, source } of result.citations) {
    const citation = node("li");
    citation.append(node("b", label), "　", node("span", value));
    if (source) citation.append(node("p", source, "evidence-source"));
    list.append(citation);
  }
  target.append(node("h4", "引用记录"), list);
}

function questions(url, data, signal, jump) {
  const section = node("section", undefined, "evidence-questions");
  const heading = node("div", undefined, "evidence-line");
  heading.append(node("h3", "证据问答"), node("small", modeLabel(data.assistant)));
  const hint = data.assistant === "llm"
    ? "仅将问题和字段标签发送给本机模型，以便选择相关记录。请勿输入身份信息。"
    : "未启用模型。仅检索这条候选已保存的记录。";
  const form = node("form");
  const input = node("textarea");
  input.rows = 2;
  input.placeholder = "输入关于这条候选的问题";
  input.maxLength = 300;
  input.autocomplete = "off";
  input.spellcheck = false;
  input.required = true;
  input.setAttribute("aria-label", "关于这条候选的问题");
  const submit = node("button", "提问", "primary");
  submit.type = "submit";
  const suggestions = node("div", undefined, "evidence-prompts");
  for (const question of data.questions ?? []) {
    const suggestion = action(question);
    suggestion.addEventListener("click", () => {
      input.value = question;
      form.requestSubmit();
    });
    suggestions.append(suggestion);
  }
  const answer = node("div", undefined, "evidence-answer");
  answer.setAttribute("role", "status");
  input.addEventListener("input", () => answer.replaceChildren());
  input.addEventListener("keydown", (event) => {
    if (event.key === "Enter" && !event.isComposing && !event.shiftKey) {
      event.preventDefault();
      form.requestSubmit();
    }
  });
  form.append(input, submit);
  section.append(heading, node("p", hint, "muted"));
  if (suggestions.childElementCount) section.append(suggestions);
  section.append(form, answer);
  jump.hidden = false;
  jump.addEventListener("click", () => {
    input.focus({ preventScroll: true });
    section.scrollIntoView({ block: "start" });
  });
  form.addEventListener("submit", async (event) => {
    event.preventDefault();
    if (submit.disabled) return;
    const question = input.value.trim();
    if (!question) {
      input.focus();
      answer.textContent = "请输入问题。";
      return;
    }
    submit.disabled = true;
    input.readOnly = true;
    for (const button of suggestions.children) button.disabled = true;
    answer.textContent = "正在检索证据…";
    try {
      const endpoint = new URL(url);
      endpoint.pathname += "/ask";
      const result = await request(endpoint, signal, question);
      if (!signal.aborted) renderAnswer(answer, result, data.assistant);
    } catch (error) {
      if (!signal.aborted) showError(answer, error);
    } finally {
      input.readOnly = false;
      submit.disabled = false;
      for (const button of suggestions.children) button.disabled = false;
      if (!signal.aborted) answer.scrollIntoView({ block: "nearest" });
    }
  });
  return section;
}

function openEvidence(trigger) {
  const url = new URL(trigger.getAttribute("data-evidence-url"), location.href);
  if (url.origin !== location.origin || !url.pathname.startsWith("/api/")) return;
  const controller = new AbortController();
  const { signal } = controller;
  const dialog = node("dialog", undefined, "evidence-dialog");
  dialog.setAttribute("aria-labelledby", "evidence-heading");
  const header = node("header");
  const heading = node("h2", "候选证据");
  heading.id = "evidence-heading";
  const jump = action("证据问答", "evidence-jump");
  jump.hidden = true;
  const close = action("×", "evidence-close");
  close.setAttribute("aria-label", "关闭候选证据");
  close.autofocus = true;
  const body = node("div", undefined, "evidence-body");
  header.append(heading, jump, close);
  dialog.append(header, body);
  close.addEventListener("click", () => dialog.close());
  dialog.addEventListener("click", (event) => {
    if (event.target === dialog && event.clientX < dialog.getBoundingClientRect().left) dialog.close();
  });
  dialog.addEventListener("close", () => {
    controller.abort();
    dialog.remove();
    if (trigger.isConnected) trigger.focus({ preventScroll: true });
  });
  window.addEventListener("popstate", () => dialog.close(), { signal });
  window.addEventListener("pagehide", () => dialog.close(), { signal });
  document.body.append(dialog);
  dialog.showModal();

  async function load() {
    const pending = node("p", "正在读取候选证据…", "muted");
    pending.setAttribute("role", "status");
    body.replaceChildren(pending);
    try {
      const data = await request(url, signal);
      if (signal.aborted) return;
      body.replaceChildren(summary(data));
      if (data.limitations?.length) {
        const limits = node("aside", undefined, "evidence-limits");
        limits.append(node("h3", "证据局限"));
        for (const note of data.limitations) limits.append(node("p", note));
        body.append(limits);
      }
      if (data.comparison?.items?.length) body.append(fields(data.comparison, true));
      for (const section of data.sections) {
        if (section.items.length) body.append(fields(section));
      }
      body.append(questions(url, data, signal, jump));
    } catch (error) {
      if (!signal.aborted) showError(body, error, load);
    }
  }
  void load();
}

// Candidate rows are replaced on searches, page changes and run retries.
document.addEventListener("click", (event) => {
  const trigger = event.target.closest("button[data-evidence-url]");
  if (trigger) openEvidence(trigger);
});
