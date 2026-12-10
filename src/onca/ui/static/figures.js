// Figures: tabs, zoom picker, style panel, vegaEmbed rendering and export.
// Specs always come from the server (/charts); nothing is drawn from numbers computed here.
(function () {
  "use strict";
  var root = document.getElementById("figures");
  if (!root || typeof vegaEmbed === "undefined") return;
  var base = root.dataset.base;
  var actions = JSON.parse(root.dataset.embedActions || "{}");
  var zoom = document.getElementById("zoom-picker");
  var tabs = document.getElementById("figure-tabs");
  var view = document.getElementById("figure-view");
  var problems = document.getElementById("figure-problems");
  var fields = document.getElementById("style-fields");
  var inputs = [];
  var current = "fig1";
  var linked = /^#figures-(fig\d+)$/.exec(window.location.hash);
  if (linked) {
    current = linked[1]; // report links open this figure's tab
    root.scrollIntoView();
  }
  var specs = {};
  var serial = 0;
  var timer = null;

  function settings() {
    var out = [];
    inputs.forEach(function (item) {
      var value = item.read();
      if (String(value) !== String(item.row.default)) out.push(item.row.key + "=" + value);
    });
    return out;
  }

  function query() {
    var params = new URLSearchParams();
    if (zoom && zoom.value) params.set("zoom", zoom.value);
    settings().forEach(function (s) { params.append("set", s); });
    return params;
  }

  function showProblems(list) {
    problems.textContent = list.join(" ");
    problems.hidden = list.length === 0;
  }

  function drawTabs() {
    tabs.textContent = "";
    Object.keys(specs).forEach(function (name) {
      var b = document.createElement("button");
      b.type = "button";
      b.setAttribute("role", "tab");
      b.dataset.fig = name;
      b.textContent = name.replace("fig", "Figure ");
      b.setAttribute("aria-selected", name === current ? "true" : "false");
      b.addEventListener("click", function () { current = name; drawTabs(); drawFigure(); });
      tabs.appendChild(b);
    });
  }

  function drawFigure() {
    view.textContent = "";
    if (!specs[current]) return;
    var div = document.createElement("div");
    div.className = "figure";
    view.appendChild(div);
    vegaEmbed(div, specs[current], { actions: actions }).catch(function () {
      showProblems(["This figure could not be drawn."]);
    });
  }

  function load() {
    var mine = ++serial;
    fetch(base + "/charts?" + query().toString(), { credentials: "same-origin" })
      .then(function (r) {
        return r.json().then(function (body) { return { ok: r.ok, body: body }; });
      })
      .then(function (res) {
        if (mine !== serial) return;
        if (!res.ok) {
          showProblems(res.body.problems || ["The figures could not be drawn."]);
          return;
        }
        showProblems([]);
        specs = res.body.specs;
        if (!specs[current]) current = "fig1";
        drawTabs();
        drawFigure();
      })
      .catch(function () {
        if (mine === serial) showProblems(["The figures could not be drawn."]);
      });
  }

  function later() {
    clearTimeout(timer);
    timer = setTimeout(load, 250);
  }

  function field(row) {
    var label = document.createElement("label");
    label.title = row.meaning + " [" + row.allowed + "]";
    var input;
    var read;
    if (row.kind === "flag") {
      input = document.createElement("input");
      input.type = "checkbox";
      input.checked = row.default === true;
      read = function () { return input.checked ? "true" : "false"; };
    } else if (row.kind === "choice") {
      input = document.createElement("select");
      row.choices.forEach(function (c) {
        var o = document.createElement("option");
        o.value = c;
        o.textContent = c;
        input.appendChild(o);
      });
      input.value = String(row.default);
      read = function () { return input.value; };
    } else if (row.kind === "colour") {
      input = document.createElement("input");
      input.type = "color";
      input.value = String(row.default);
      read = function () { return input.value; };
    } else if (row.kind === "number" || row.kind === "integer") {
      input = document.createElement("input");
      input.type = "number";
      input.step = row.kind === "integer" ? "1" : "any";
      input.value = String(row.default);
      read = function () { return input.value; };
    } else {
      input = document.createElement("input");
      input.type = "text";
      input.value = String(row.default);
      read = function () { return input.value; };
    }
    input.addEventListener("change", later);
    label.appendChild(document.createTextNode(row.key + " "));
    label.appendChild(input);
    var hint = document.createElement("small");
    hint.className = "muted";
    hint.textContent = " " + row.meaning;
    label.appendChild(hint);
    fields.appendChild(label);
    inputs.push({ row: row, read: read, input: input });
  }

  function resetStyle() {
    inputs.forEach(function (item) {
      if (item.row.kind === "flag") item.input.checked = item.row.default === true;
      else item.input.value = String(item.row.default);
    });
    load();
  }

  function exportFigures() {
    var status = document.getElementById("export-status");
    var list = document.getElementById("export-files");
    var body = new URLSearchParams();
    if (zoom && zoom.value) body.set("zoom", zoom.value);
    settings().forEach(function (s) { body.append("set", s); });
    document.querySelectorAll("input[name=export-format]:checked").forEach(function (c) {
      body.append("formats", c.value);
    });
    status.textContent = "Exporting...";
    list.textContent = "";
    fetch(base + "/export", {
      method: "POST",
      credentials: "same-origin",
      headers: { "X-Onca": "1" },
      body: body
    })
      .then(function (r) {
        return r.json().then(function (b) { return { ok: r.ok, body: b }; });
      })
      .then(function (res) {
        if (!res.ok) {
          status.textContent = (res.body.problems || ["Export failed."]).join(" ");
          return;
        }
        status.textContent = "Exported " + res.body.files.length + " files.";
        res.body.files.forEach(function (f) {
          var li = document.createElement("li");
          var a = document.createElement("a");
          a.href = f.url;
          a.textContent = f.name;
          a.download = f.name;
          li.appendChild(a);
          list.appendChild(li);
        });
        res.body.failed.forEach(function (text) {
          var li = document.createElement("li");
          li.className = "error";
          li.textContent = "Not written: " + text;
          list.appendChild(li);
        });
      })
      .catch(function () { status.textContent = "Export failed."; });
  }

  zoom.addEventListener("change", load);
  document.getElementById("style-reset").addEventListener("click", resetStyle);
  document.getElementById("export-button").addEventListener("click", exportFigures);

  fetch("/figure-options", { credentials: "same-origin" })
    .then(function (r) { return r.json(); })
    .then(function (rows) { rows.forEach(field); })
    .catch(function () { showProblems(["The style options could not be loaded."]); })
    .then(load);
})();
