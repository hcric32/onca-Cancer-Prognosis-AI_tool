// Runs the real chat.js against a small stand-in for the page and a scripted server.
// Usage: node chat_page.js <chat.js> <scenario>; prints the scenario's result as JSON.
// Used by test_chat_page.py, which skips when node is not installed.
"use strict";
const fs = require("fs");
const vm = require("vm");

class El {
  constructor(tag) {
    Object.assign(this, {
      tagName: tag, children: [], listeners: {}, dataset: {}, hidden: false,
      disabled: false, checked: false, value: "", className: "", own: "",
    });
  }
  set textContent(v) { this.own = String(v); this.children = []; }
  get textContent() { return [this.own, ...this.children.map((c) => c.textContent)].filter(Boolean).join("\n"); }
  appendChild(c) { this.children.push(c); return c; }
  addEventListener(name, f) { (this.listeners[name] = this.listeners[name] || []).push(f); }
  fire(name) { (this.listeners[name] || []).forEach((f) => f({ preventDefault() {}, target: this })); }
}

const wait = (ms) => new Promise((r) => setTimeout(r, ms));

// serve(url, form) returns {status, body, after} (after: ms), or null for a lost connection.
// Page timers run 50 times faster than real ones.
function page(serve, { kind = "analysis", saved = null, form = null } = {}) {
  const ids = {};
  ["", "-form", "-text", "-ask", "-preview", "-notes", "-log", "-status", "-error", "-pending",
    "-pending-body", "-pending-note", "-usage", "-send", "-cancel"].forEach((s) => { ids["chat" + s] = new El("div"); });
  ids.chat.dataset = { kind, name: "n" };
  ids["chat-pending"].hidden = ids["chat-status"].hidden = ids["chat-error"].hidden = true;
  const store = saved ? { ["onca-chat:" + kind + ":n"]: saved } : {};
  const calls = [];
  const fetch = (url, options) => {
    const form = options && options.body ? Object.fromEntries(options.body.entries()) : null;
    if (form) calls.push([url, form]);
    const answer = serve(url, form, calls);
    if (answer === null) return wait(1).then(() => { throw new TypeError("Failed to fetch"); });
    const status = answer.status || 200;
    return wait(answer.after || 1).then(() => ({ ok: status < 400, status, json: async () => answer.body }));
  };
  const window = {
    sessionStorage: {
      getItem: (k) => store[k] || null,
      setItem: (k, v) => { store[k] = v; },
      removeItem: (k) => { delete store[k]; },
    },
    setTimeout: (f, ms) => setTimeout(f, ms / 50),
  };
  const document = {
    getElementById: (id) => ids[id] || null,
    createElement: (tag) => new El(tag),
    querySelectorAll: () => (form ? [form] : []),
  };
  vm.runInNewContext(fs.readFileSync(process.argv[2], "utf8"), { document, window, fetch, FormData, Promise });
  const el = (id) => ids["chat-" + id];
  return {
    el, calls,
    ask(text) { el("text").value = text; el("form").fire("submit"); },
    tick(on) { el("preview").checked = on; el("preview").fire("change"); },
  };
}

const usage = { body: { tokens_in: 0, tokens_out: 0, approx_usd: 0 } };
const turn = (more) => Object.assign(
  { question: "q", lead: [], claims: [], closing: [], removed: [], notes: [], problem: null,
    runs: [], drawings: [], tokens_in: 0, tokens_out: 0 }, more);
const done = { body: { state: "done", result: turn() } };

const scenarios = {
  // Ask, then tick Preview before /chat/open has answered; then ask again.
  async tick_while_opening() {
    const p = page((url, form) => {
      if (url === "/chat/open") return { body: { chat: "c1", notes: [] }, after: 40 };
      if (url.endsWith("/preview")) return { body: { preview: form.on === "true" } };
      if (url.endsWith("/ask")) return { body: { job: "j" } };
      return url.startsWith("/job/") ? done : usage;
    });
    p.ask("first");
    await wait(5);
    p.tick(true);
    await wait(120);
    p.ask("second");
    await wait(60);
    return { calls: p.calls, checked: p.el("preview").checked };
  },
  // The same, but the server cannot turn preview on.
  async tick_while_opening_fails() {
    const p = page((url) => {
      if (url === "/chat/open") return { body: { chat: "c1", notes: [] }, after: 40 };
      if (url.endsWith("/preview")) return { status: 500, body: {} };
      if (url.endsWith("/ask")) return { body: { job: "j" } };
      return url.startsWith("/job/") ? done : usage;
    });
    p.ask("first");
    await wait(5);
    p.tick(true);
    await wait(120);
    return { calls: p.calls, checked: p.el("preview").checked, error: p.el("error").textContent,
      ask_disabled: p.el("ask").disabled };
  },
  // Ticking Preview fails (argv[4]: the status, 0 for a lost connection); then ask, twice.
  async ask_after_failed_preview() {
    const failure = Number(process.argv[4]);
    const p = page((url) => {
      if (url === "/chat/open") return { body: { chat: "c1", notes: [] } };
      if (url.endsWith("/preview")) return failure ? { status: failure, body: {} } : null;
      if (url.endsWith("/ask")) return { body: { job: "j" } };
      return url.startsWith("/job/") ? done : usage;
    });
    p.ask("first");
    await wait(60);
    p.tick(process.argv[5] !== "off");
    await wait(30);
    const sent = p.calls.length;
    p.ask("second");
    await wait(60);
    const out = { sent: p.calls.slice(sent), error: p.el("error").textContent, hidden: p.el("error").hidden,
      text: p.el("text").value, checked: p.el("preview").checked };
    p.ask("second");
    await wait(60);
    return Object.assign(out, { again: p.calls.slice(sent) });
  },
  // Attaching a segments file; the reply's body is argv[4].
  async attach() {
    const form = new El("form");
    const status = new El("span");
    form.dataset = { url: "/analysis/n/input" };
    form.querySelector = (q) => (q === ".input-status" ? status : { files: ["f"] });
    page(() => ({ body: JSON.parse(process.argv[4]) }), { form });
    form.fire("submit");
    await wait(40);
    return status.textContent;
  },
  // Tick while a question is running: the box shows ticked only once the server has it.
  async tick_during_question() {
    const p = page((url, form) => {
      if (url === "/chat/open") return { body: { chat: "c1", notes: [] } };
      if (url.endsWith("/preview")) return { body: { preview: form.on === "true" }, after: 40 };
      if (url.endsWith("/ask")) return { body: { job: "j" } };
      return url.startsWith("/job/") ? { body: { state: "running", elapsed_s: 1 } } : usage;
    });
    p.ask("first");
    await wait(40);
    p.tick(true);
    const before = p.el("preview").checked;
    await wait(80);
    return { calls: p.calls, before, after: p.el("preview").checked };
  },
  // Onca stops answering while a question runs, then answers again.
  // With argv[4] "restarted" it is a new server, which refuses this page (403).
  async server_gone() {
    let gone = false;
    let restarted = false;
    const p = page((url) => {
      if (url === "/chat/open") return { body: { chat: "c1", notes: [] } };
      if (url.endsWith("/ask")) return { body: { job: "j" } };
      if (gone) return null;
      if (restarted) return { status: 403, body: {} };
      return url.startsWith("/job/") ? { body: { state: "running", elapsed_s: 1 } } : usage;
    });
    p.ask("first");
    await wait(50);
    gone = true;
    await wait(400);
    const during = p.el("error").textContent;
    gone = false;
    restarted = process.argv[4] === "restarted";
    await wait(150);
    return { during, after: p.el("error").textContent, status: p.el("status").textContent };
  },
  // The first Send is lost on the way; the request must come back to be answered again.
  async lost_decision() {
    let lost = false;
    const p = page((url) => {
      if (url === "/chat/open") return { body: { chat: "c1", notes: [] } };
      if (url.endsWith("/ask")) return { body: { job: "j" } };
      if (url.endsWith("/decide") && !lost) { lost = true; return null; }
      if (url.endsWith("/decide")) return { body: { ok: true } };
      return url.startsWith("/job/")
        ? { body: { state: "waiting", pending: { model: "m" }, pending_id: "p1", pending_note: "why", elapsed_s: 1 } } : usage;
    });
    p.ask("first");
    await wait(50);
    p.el("send").fire("click");
    await wait(100);
    const again = { shown: !p.el("pending").hidden, note: p.el("pending-note").textContent, error: p.el("error").textContent };
    p.el("send").fire("click");
    await wait(100);
    return { again, decisions: p.calls.filter(([url]) => url.endsWith("/decide")),
      shown: !p.el("pending").hidden, error: p.el("error").textContent };
  },
  // A remembered chat whose turns (argv[4]) are drawn on reload; the log's text.
  async reload() {
    const turns = JSON.parse(process.argv[4]).map(turn);
    const p = page((url) => (url.endsWith("/history")
      ? { body: { turns, busy: false, job: null, preview: false, notes: [] } } : usage), { saved: "c9" });
    await wait(40);
    return p.el("log").textContent.split("\n");
  },
};

scenarios[process.argv[3]]().then((out) => {
  process.stdout.write(JSON.stringify(out), () => process.exit(0));
});
