// Write report button on the analysis page: start the job, then show its progress page.
(function () {
  "use strict";
  var form = document.getElementById("report-form");
  if (!form) return;
  var error = document.getElementById("report-error");
  form.addEventListener("submit", async function (event) {
    event.preventDefault();
    error.hidden = true;
    var button = form.querySelector("button[type=submit]");
    button.disabled = true;
    try {
      var response = await fetch(form.action, {
        method: "POST",
        headers: { "X-Onca": "1" },
        credentials: "same-origin",
      });
      var data = {};
      try {
        data = await response.json();
      } catch (err) {
        data = {};
      }
      if (response.ok && data.job) {
        window.location.href = "/job/" + data.job + "/page";
        return;
      }
      error.textContent = data.error || "The request was refused.";
    } catch (err) {
      error.textContent = "Could not reach Onca. Is it still running?";
    }
    error.hidden = false;
    button.disabled = false;
  });
})();
