// Findings table: filter by kind, show quiet findings, open one finding's evidence.
(function () {
  "use strict";
  var table = document.getElementById("findings-table");
  if (!table) return;
  var kind = document.getElementById("kind-filter");
  var quiet = document.getElementById("show-quiet");
  var panel = document.getElementById("evidence-panel");
  var name = document.getElementById("analysis-main").dataset.name;

  function apply() {
    table.querySelectorAll("tr.finding").forEach(function (row) {
      var kindOk = !kind.value || row.dataset.kind === kind.value;
      var quietOk = quiet.checked || row.dataset.quiet !== "true";
      row.hidden = !(kindOk && quietOk);
    });
  }
  kind.addEventListener("change", apply);
  quiet.addEventListener("change", apply);
  apply();

  var serial = 0; // only the finding opened last may fill the panel
  table.addEventListener("click", function (event) {
    var button = event.target.closest("button.finding-open");
    if (!button) return;
    var url = "/analysis/" + encodeURIComponent(name) + "/finding/" + encodeURIComponent(button.dataset.id);
    var mine = ++serial;
    fetch(url, { credentials: "same-origin" })
      .then(function (r) {
        if (!r.ok) throw new Error("status " + r.status);
        return r.text();
      })
      .then(function (html) { if (mine === serial) panel.innerHTML = html; })
      .catch(function () {
        if (mine === serial) panel.textContent = "The evidence for this finding could not be loaded.";
      });
  });
})();
