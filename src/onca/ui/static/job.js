// New-analysis form, results import and job polling. Plain JavaScript, no dependencies.
(function () {
  "use strict";
  const MAX_FILE_BYTES = 200000000; // as in uploads.py

  function show(el, text) {
    el.textContent = text;
    el.hidden = false;
  }

  async function post(url, body) {
    const response = await fetch(url, {
      method: "POST",
      headers: { "X-Onca": "1" },
      body: body,
      credentials: "same-origin",
    });
    let data = {};
    try {
      data = await response.json();
    } catch (err) {
      data = {};
    }
    return { ok: response.ok, data: data };
  }

  function submitJob(form, errorEl, extra) {
    form.addEventListener("submit", async function (event) {
      event.preventDefault();
      errorEl.hidden = true;
      // Checked here too: a browser shows no reply when an upload is refused part-way.
      const tooLarge = Array.from(form.querySelectorAll("input[type=file]")).some(function (input) {
        return Array.from(input.files).some(function (file) { return file.size > MAX_FILE_BYTES; });
      });
      if (tooLarge) {
        show(errorEl, "The file is larger than 200 MB.");
        return;
      }
      const body = new FormData(form);
      if (extra) {
        extra(body);
      }
      const button = form.querySelector("button[type=submit]");
      button.disabled = true;
      try {
        const result = await post(form.action, body);
        if (result.ok && result.data.job) {
          window.location.href = "/job/" + result.data.job + "/page";
          return;
        }
        show(errorEl, result.data.error || "The request was refused.");
      } catch (err) {
        show(errorEl, "Could not reach Onca. Is it still running?");
      }
      button.disabled = false;
    });
  }

  const analyse = document.getElementById("analyse-form");
  if (analyse) {
    submitJob(analyse, document.getElementById("form-error"), function (body) {
      document.querySelectorAll("input[data-param]").forEach(function (input) {
        const value = input.value.trim();
        if (value !== "" && Number(value) !== Number(input.dataset.default)) {
          body.append("set", input.dataset.param + "=" + value);
        }
      });
    });

    const picker = document.getElementById("sample-picker");
    const sample = document.getElementById("sample");
    const changed = document.getElementById("sample-changed");
    picker.addEventListener("change", function () {
      sample.value = picker.value;
      changed.hidden = true;
    });
    document.getElementById("file").addEventListener("change", async function (event) {
      picker.hidden = true;
      changed.hidden = true;
      const file = event.target.files[0];
      if (!file) {
        return;
      }
      const body = new FormData();
      body.append("file", file);
      body.append("build", document.getElementById("build").value);
      try {
        const result = await post("/analyse/samples", body);
        if (result.ok && result.data.samples && result.data.samples.length > 0) {
          picker.replaceChildren();
          result.data.samples.forEach(function (name) {
            const option = document.createElement("option");
            option.value = name;
            option.textContent = name;
            picker.appendChild(option);
          });
          // Keep the sample already entered; say so when this file does not have it.
          const entered = sample.value.trim();
          if (result.data.samples.includes(entered)) {
            picker.value = entered;
          } else {
            sample.value = picker.value;
            if (entered !== "") {
              show(changed, "This file has no sample named " + entered + ". The sample is now " +
                picker.value + ": check it, and the purity and ploidy, before you analyse.");
            }
          }
          picker.hidden = false;
        }
      } catch (err) {
        // The analysis itself reports any problem with the file.
      }
    });
  }

  const compare = document.getElementById("compare-form");
  if (compare) {
    const error = document.getElementById("form-error");
    submitJob(compare, error, function (body) {
      document.querySelectorAll("input[data-param]").forEach(function (input) {
        const value = input.value.trim();
        if (value !== "" && Number(value) !== Number(input.dataset.default)) {
          body.append("set", input.dataset.param + "=" + value);
        }
      });
    });
    const boxes = compare.querySelectorAll("input[name=pick]");
    const baseline = document.getElementById("baseline");
    const labelOf = function (box) {
      return compare.querySelector('input[name="label:' + box.value + '"]').value.trim();
    };
    let chosen = ""; // the baseline's analysis: its label may be edited after it was chosen
    const choose = function () {
      const option = baseline.selectedOptions[0];
      chosen = (option && option.dataset.name) || "";
    };
    baseline.addEventListener("input", choose);
    baseline.addEventListener("change", choose);
    const refresh = function () {
      baseline.replaceChildren(new Option("none (compare every pair)", ""));
      boxes.forEach(function (box) {
        if (box.checked && labelOf(box) !== "") {
          const option = new Option(labelOf(box), labelOf(box));
          option.dataset.name = box.value;
          baseline.appendChild(option);
          option.selected = box.value === chosen;
        }
      });
    };
    compare.addEventListener("input", refresh);
    compare.addEventListener("change", refresh);
    refresh();
  }

  const importForm = document.getElementById("import-form");
  if (importForm) {
    submitJob(importForm, document.getElementById("import-error"), null);
  }

  const status = document.getElementById("job-status");
  if (status) {
    const elapsed = document.getElementById("job-elapsed");
    const errorEl = document.getElementById("job-error");
    const kind = { import: "Importing", compare: "Comparing", report: "Writing the report" }[status.dataset.kind] || "Analysing";
    const waiting = document.getElementById("job-waiting");
    const problems = document.getElementById("job-problems");
    const back = document.getElementById("job-back");
    const stop = function (text) {
      status.hidden = true;
      waiting.hidden = true;
      show(errorEl, text);
      back.hidden = false;
    };
    const list = function (texts) {
      texts.forEach(function (text) {
        const item = document.createElement("li");
        item.textContent = text;
        problems.appendChild(item);
      });
      problems.hidden = texts.length === 0;
    };
    let failedPolls = 0; // in a row
    const poll = async function () {
      let data;
      try {
        const response = await fetch("/job/" + status.dataset.jobId, { credentials: "same-origin" });
        if (response.status === 403) {
          stop("Onca was restarted: open the new link from the terminal.");
          return;
        }
        if (response.status === 404) {
          stop("This job is no longer known to Onca.");
          return;
        }
        if (!response.ok) {
          window.setTimeout(poll, 2000);
          return;
        }
        data = await response.json();
        if (failedPolls >= 3) {
          errorEl.hidden = true;
        }
        failedPolls = 0;
      } catch (err) {
        failedPolls += 1;
        if (failedPolls === 3) {
          show(errorEl, "Could not reach Onca. Is it still running?");
        }
        window.setTimeout(poll, 2000);
        return;
      }
      if (data.state === "done") {
        const notes = (data.result && data.result.notes) || [];
        if (data.redirect && notes.length) {
          // Something the user must read before the page moves on.
          status.textContent = "Finished.";
          list(notes);
          back.firstElementChild.href = data.redirect;
          back.firstElementChild.textContent = "Open the analysis";
          back.hidden = false;
        } else if (data.redirect) {
          window.location.href = data.redirect;
        } else {
          status.textContent = "Finished.";
        }
        return;
      }
      if (data.state === "failed" || data.state === "cancelled") {
        stop(data.error || "The job did not finish.");
        list(data.problems || []);
        return;
      }
      waiting.hidden = data.state !== "waiting";
      elapsed.textContent = Math.floor(data.elapsed_s);
      window.setTimeout(poll, 1000);
    };
    status.firstChild.textContent = kind + "… ";
    poll();
  }
})();
