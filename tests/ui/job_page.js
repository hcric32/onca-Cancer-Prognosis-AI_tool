// Runs the real job.js or analysis.js against a small stand-in for the page and a scripted
// server. Usage: node job_page.js <static folder> <scenario>; prints the result as JSON.
// Used by test_job_page.py, which skips when node is not installed.
"use strict";
const fs = require("fs");
const vm = require("vm");

class El {
  constructor(tag) {
    Object.assign(this, {
      tagName: tag, children: [], listeners: {}, dataset: {}, hidden: false, disabled: false,
      checked: false, own: "", href: "", files: [], parent: null,
    });
    this.raw = "";
  }
  set textContent(v) { this.own = String(v); this.children = []; }
  get textContent() { return [this.own, ...this.children.map((c) => c.textContent)].filter(Boolean).join("\n"); }
  get firstChild() { return this.children[0]; }
  get firstElementChild() { return this.children[0]; }
  // A select's value is that of the chosen option; a value with no option chooses nothing.
  get value() {
    if (this.tagName !== "select") return this.raw;
    const chosen = this.selectedOptions[0];
    return chosen ? chosen.value : "";
  }
  set value(v) {
    this.raw = v;
    if (this.tagName === "select") this.children.forEach((o) => { o.selected = o.value === v; });
  }
  // One option of a select at a time: choosing one lets go of the others.
  get selected() { return this.on === true; }
  set selected(v) {
    if (v && this.parent) this.parent.children.forEach((o) => { o.on = false; });
    this.on = v;
  }
  get selectedOptions() { return this.children.filter((o) => o.selected); }
  appendChild(c) {
    c.parent = this;
    this.children.push(c);
    if (this.tagName === "select" && this.children.length === 1) c.selected = true;
    return c;
  }
  replaceChildren(...cs) { this.children = []; cs.forEach((c) => this.appendChild(c)); }
  closest() { return this; }
  addEventListener(name, f) { (this.listeners[name] = this.listeners[name] || []).push(f); }
  fire(name) { // bubbles, as input, change, click and submit do
    const event = { preventDefault() {}, target: this };
    const result = [];
    for (let el = this; el; el = el.parent) (el.listeners[name] || []).forEach((f) => result.push(f(event)));
    return Promise.all(result);
  }
}

const wait = (ms) => new Promise((r) => setTimeout(r, ms));
const made = (tag, more) => Object.assign(new El(tag), more);

// serve(url) returns {status, body, text, after}, or null for a lost connection.
// Page timers run 50 times faster than real ones.
function run(script, ids, serve, more = {}) {
  const calls = [];
  const fetch = (url) => {
    calls.push(url);
    const answer = serve(url, calls);
    if (answer === null) return wait(1).then(() => { throw new TypeError("Failed to fetch"); });
    const status = answer.status || 200;
    return wait(answer.after || 1).then(() => ({
      ok: status < 400, status, json: async () => answer.body, text: async () => answer.text,
    }));
  };
  const window = { location: { href: "start" }, setTimeout: (f, ms) => setTimeout(f, ms / 50) };
  const document = {
    getElementById: (id) => ids[id] || null,
    createElement: (tag) => new El(tag),
    querySelectorAll: () => [],
  };
  const Option = function (text, value) { return made("option", { own: text, raw: value }); };
  const context = Object.assign({ document, window, fetch, Option, FormData: class {} }, more);
  vm.runInNewContext(fs.readFileSync(process.argv[2] + "/" + script, "utf8"), context);
  return { calls, window };
}

function jobPage(serve) {
  const ids = {};
  ["job-waiting", "job-error", "job-problems", "job-back"].forEach((id) => { ids[id] = made("p", { hidden: true }); });
  ids["job-back"].appendChild(made("a", { own: "Back to the form", href: "/analyse" }));
  ids["job-status"] = made("p", { dataset: { jobId: "j", kind: "analyse" } });
  ids["job-status"].appendChild(made("text", {}));
  ids["job-elapsed"] = ids["job-status"].appendChild(made("span", {}));
  const page = run("job.js", ids, serve);
  const shown = (id) => (ids[id].hidden ? null : ids[id].textContent);
  return Object.assign(page, {
    state: () => ({
      error: shown("job-error"), status: shown("job-status"), list: shown("job-problems"),
      back: shown("job-back"), href: ids["job-back"].children[0].href, at: page.window.location.href,
    }),
  });
}

// The new-analysis form with one chosen file of `size` bytes.
async function sendForm(size) {
  const file = made("input", { files: [{ size }] });
  const button = new El("button");
  const form = made("form", { action: "/analyse", querySelector: () => button, querySelectorAll: () => [file] });
  const ids = { "import-form": form, "import-error": made("p", { hidden: true }) };
  const page = run("job.js", ids, () => ({ body: { job: "j" } }));
  await form.fire("submit");
  return { error: ids["import-error"].hidden ? null : ids["import-error"].textContent, calls: page.calls };
}

// The findings table: the first finding's evidence arrives after the second's.
async function twoFindings(first) {
  const table = new El("table");
  table.querySelectorAll = () => [];
  const panel = new El("div");
  Object.defineProperty(panel, "innerHTML", { set(v) { this.textContent = v; } });
  const ids = {
    "findings-table": table, "kind-filter": made("select", {}), "show-quiet": made("input", {}),
    "evidence-panel": panel, "analysis-main": made("main", { dataset: { name: "a" } }),
  };
  const button = (id) => table.appendChild(made("button", { dataset: { id } }));
  const [slow, quick] = [button("gene:CDKN2A"), button("gene:MYC")];
  run("analysis.js", ids, (url) => (url.includes("MYC") ? { text: "MYC" } : Object.assign({ text: "CDKN2A", after: 40 }, first)));
  slow.fire("click");
  await wait(5);
  quick.fire("click");
  await wait(80);
  return panel.textContent;
}

// The comparison form with two picked analyses, a1 (label "one") and a2 (label "two").
function compareForm() {
  const form = made("form", { action: "/compare" });
  const boxes = ["a1", "a2"].map((v) => made("input", { raw: v, checked: true }));
  const labels = { a1: made("input", { raw: "one" }), a2: made("input", { raw: "two" }) };
  const baseline = new El("select");
  [...boxes, labels.a1, labels.a2, baseline].forEach((el) => { el.parent = form; });
  form.querySelectorAll = (q) => (q.includes("pick") ? boxes : []);
  form.querySelector = (q) => labels[/label:(\w+)/.exec(q)[1]];
  run("job.js", { "compare-form": form, "form-error": new El("p"), baseline }, () => null);
  return {
    boxes, baseline,
    choose(value) { baseline.value = value; baseline.fire("input"); baseline.fire("change"); },
    type(name, value) { labels[name].value = value; labels[name].fire("input"); },
  };
}

// The new-analysis form with `entered` in the sample box, when a file with `samples` is chosen.
async function chooseFile(entered, samples) {
  const sample = made("input", { raw: entered });
  const file = made("input", { files: [{ size: 5 }] });
  const ids = {
    "analyse-form": made("form", { action: "/analyse" }), "form-error": new El("p"), sample, file,
    "sample-picker": new El("select"), "sample-changed": made("p", { hidden: true }),
    build: made("input", { raw: "GRCh38" }),
  };
  run("job.js", ids, () => ({ body: { samples } }), { FormData: class { append() {} } });
  await file.fire("change");
  const said = ids["sample-changed"];
  return {
    sample: sample.value, picker: ids["sample-picker"].value, said: said.hidden ? null : said.textContent,
  };
}

const scenarios = {
  kept_sample: async () => [
    await chooseFile("T2", ["T1", "T2"]),
    await chooseFile("T9", ["T1", "T2"]),
    await chooseFile("", ["T1", "T2"]),
  ],
  late_evidence: () => twoFindings({}),
  late_evidence_error: () => twoFindings({ status: 404 }),
  // Editing the baseline tumour's label, a letter at a time and from empty.
  async baseline_follows_its_tumour() {
    const f = compareForm();
    const seen = [f.baseline.value];
    f.choose("two");
    seen.push(f.baseline.value);
    ["tw", "", "m", "met"].forEach((text) => { f.type("a2", text); seen.push(f.baseline.value); });
    f.boxes[1].checked = false;
    f.boxes[1].fire("change");
    seen.push(f.baseline.value);
    f.choose("one");
    seen.push(f.baseline.value);
    f.choose("");
    f.type("a1", "one more");
    seen.push(f.baseline.value);
    return seen;
  },
  // Onca stops answering while a job runs, then answers again.
  async server_gone() {
    let gone = true;
    const p = jobPage(() => (gone ? null : { body: { state: "running", elapsed_s: 7 } }));
    await wait(60);
    const early = p.state().error;
    await wait(200);
    const during = p.state();
    gone = false;
    await wait(100);
    return { early, during, after: p.state() };
  },
  file_too_large: () => sendForm(200000001),
  file_at_limit: () => sendForm(200000000),
  async finished_with_notes() {
    const p = jobPage(() => ({ body: { state: "done", redirect: "/analysis/a", result: { name: "a", notes: ["one", "two"] } } }));
    await wait(30);
    return p.state();
  },
  async finished() {
    const p = jobPage(() => ({ body: { state: "done", redirect: "/analysis/a", result: { name: "a", notes: [] } } }));
    await wait(30);
    return p.state();
  },
};

scenarios[process.argv[3]]().then((out) => {
  process.stdout.write(JSON.stringify(out), () => process.exit(0));
});
