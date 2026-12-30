// Chat panel: one chat per open page, opened on the first question. Each question is a
// background job polled here; with preview on, the job pauses before every model request and
// the page shows the request with Send / Cancel. Everything shown is text from the server
// (set with textContent); figures are Onca's own Vega-Lite specs fetched from this chat.
(function () {
  "use strict";
  var root = document.getElementById("chat");
  if (!root) return;
  var kind = root.dataset.kind;
  var name = root.dataset.name;
  var form = document.getElementById("chat-form");
  var text = document.getElementById("chat-text");
  var askButton = document.getElementById("chat-ask");
  var previewBox = document.getElementById("chat-preview");
  var notesEl = document.getElementById("chat-notes");
  var log = document.getElementById("chat-log");
  var statusEl = document.getElementById("chat-status");
  var errorEl = document.getElementById("chat-error");
  var pending = document.getElementById("chat-pending");
  var pendingBody = document.getElementById("chat-pending-body");
  var pendingNote = document.getElementById("chat-pending-note");
  var usageEl = document.getElementById("chat-usage");
  var figures = document.getElementById("figures");
  var actions = figures ? JSON.parse(figures.dataset.embedActions || "{}") : false;
  var chatId = null;
  var jobId = null;
  var reopen = false;
  var opening = false; // POST /chat/open is on its way
  var restoring = null; // the id of a remembered chat whose history is on its way
  var previewSaving = false; // a preview change is on its way
  var previewChange = Promise.resolve(true); // the last one: whether it was made
  var previewProblem = ""; // why the last preview change was not made
  var previewSet = false; // the user has used the preview box on this page
  var shownId = null; // the pending request id whose body is on screen
  var decidedId = null; // the last pending request id the user answered
  var storeKey = "onca-chat:" + kind + ":" + name;
  var failedPolls = 0; // polls in a row that did not reach Onca
  var UNREACHABLE = "Could not reach Onca. Is it still running?";
  var RESTARTED = "Onca was restarted: open the new link from the terminal.";

  // The chat id lives in this tab's sessionStorage, so a reload (or a tab closed and reopened
  // in the same server run) finds its chat again; a second tab has its own. Storage may be
  // unavailable, in which case a reload simply starts a new chat.
  function remember(id) {
    try {
      if (id) window.sessionStorage.setItem(storeKey, id);
      else window.sessionStorage.removeItem(storeKey);
    } catch (err) { /* no storage */ }
  }

  function remembered() {
    try { return window.sessionStorage.getItem(storeKey); } catch (err) { return null; }
  }

  function el(tag, cls, content) {
    var node = document.createElement(tag);
    if (cls) node.className = cls;
    if (content !== undefined) node.textContent = content;
    return node;
  }

  function showError(message) {
    errorEl.textContent = message;
    errorEl.hidden = !message;
  }

  function post(url, body) {
    return fetch(url, {
      method: "POST",
      headers: { "X-Onca": "1" },
      body: body,
      credentials: "same-origin",
    }).then(function (r) {
      return r.json().catch(function () { return {}; }).then(function (data) {
        return { ok: r.ok, status: r.status, data: data };
      });
    });
  }

  function restarted(status) {
    if (status === 403) {
      showError(RESTARTED);
      return true;
    }
    return false;
  }

  function setNotes(list) {
    notesEl.textContent = "";
    (list || []).forEach(function (n) { notesEl.appendChild(el("li", null, n)); });
  }

  // A new chat is opened on the next question (after input is attached).
  // While a question is being answered the reset waits until it is done.
  function reset() {
    if (jobId || opening) { reopen = true; return; }
    reopen = false;
    if (chatId) log.appendChild(el("p", "muted", "A new chat starts with the next question."));
    chatId = null;
    remember(null);
    setNotes([]);
  }

  // Preview is kept by the server and read before every request, so a change also applies to a
  // question that is running. Until the server has confirmed it, the box shows the old value:
  // it never shows a preview that is not in effect. Resolves to whether the change was made.
  function setPreview(on) {
    var id = chatId || restoring;
    if (!id) return Promise.resolve(true); // no chat yet: the box is sent with the question
    previewSaving = true;
    previewBox.checked = !on;
    var body = new FormData();
    body.append("on", on ? "true" : "false");
    previewChange = post("/chat/" + id + "/preview", body)
      .then(function (res) {
        if (res.ok) { previewBox.checked = res.data.preview === true; return true; }
        previewProblem = res.status === 403 ? RESTARTED : previewFailed(on);
        showError(previewProblem);
        return false;
      })
      .catch(function () {
        previewProblem = previewFailed(on);
        showError(previewProblem);
        return false;
      })
      .then(function (done) { previewSaving = false; return done; });
    return previewChange;
  }

  // The chat id once any preview change under way has been made; null (send nothing) when it
  // could not be made, which is said on the page. Asking again then sends the question with the
  // preview the box shows.
  function previewSettled(id) {
    return previewChange.then(function (done) {
      previewChange = Promise.resolve(true);
      if (done || !id) return id;
      showError("Your question was not sent. " + previewProblem +
        (previewProblem === RESTARTED ? "" : " Ask again to send it."));
      return null;
    });
  }

  function previewFailed(on) {
    return on
      ? "Preview could not be turned on: requests are still sent without it."
      : "Preview could not be turned off: it is still on.";
  }

  function openChat() {
    if (chatId) return Promise.resolve(chatId);
    var body = new FormData();
    body.append("kind", kind);
    body.append("name", name);
    var preview = previewBox.checked;
    body.append("preview", preview ? "true" : "false");
    opening = true;
    return post("/chat/open", body).then(function (res) {
      if (restarted(res.status)) return null;
      setNotes(res.data.notes);
      if (!res.ok) {
        showError(res.data.error || "The chat could not be started.");
        return null;
      }
      chatId = res.data.chat;
      remember(chatId);
      // The box was changed while the chat was opening: apply it before anything is sent.
      if (previewBox.checked !== preview) setPreview(previewBox.checked);
      return chatId;
    }).then(
      function (id) { opening = false; return id; },
      function (err) { opening = false; throw err; }
    );
  }

  function lines(parent, items, prefix) {
    (items || []).forEach(function (line) { parent.appendChild(el("p", null, prefix + line)); });
  }

  function diffList(card, title, items, show) {
    if (!items || !items.length) return;
    card.appendChild(el("h4", null, title));
    var ul = el("ul");
    items.forEach(function (item) { ul.appendChild(el("li", null, show(item))); });
    card.appendChild(ul);
  }

  function runCard(run) {
    var card = el("div", "chat-card");
    card.appendChild(el("h3", null, "Re-run " + run.name + " (exploratory)"));
    card.appendChild(el("p", null, "Scope: " + run.scope));
    card.appendChild(el("p", "muted", "Re-run " + run.name + " saved in " + run.folder));
    var keys = Object.keys(run.settings || {});
    card.appendChild(el("p", null, "Settings changed: " + (keys.length
      ? keys.map(function (k) { return k + " = " + run.settings[k]; }).join("; ")
      : "none")));
    if (run.note) card.appendChild(el("p", "muted", run.note));
    var diff = run.diff;
    if (!diff) {
      if (!run.note) card.appendChild(el("p", "muted", "No diff: the original analysis has no evidence to compare with."));
      return card;
    }
    if (diff.tumours) {
      comparisonDiff(card, diff);
      return card;
    }
    tumourDiff(card, diff);
    return card;
  }

  function words(code) {
    return code === null || code === undefined ? "none" : String(code).replace(/_/g, " ");
  }

  // A comparison re-run: the verdicts that changed, then each re-run tumour's own changes.
  function comparisonDiff(card, diff) {
    var verdict = function (v, confidence) { return words(v) + (confidence ? " (" + confidence + ")" : ""); };
    diffList(card, "Verdicts changed", diff.verdict_changes, function (c) {
      return c.pair + " " + c.finding + ": " + verdict(c.before, c.confidence_before) + " → " +
        verdict(c.after, c.confidence_after);
    });
    if (!diff.verdict_changes.length) {
      card.appendChild(el("p", null, "No verdict changed among the re-run findings."));
    }
    var counts = [];
    if (diff.more_verdict_changes) counts.push(diff.more_verdict_changes + " more verdict change(s) not listed");
    if (diff.verdicts_not_rerun) {
      counts.push(diff.verdicts_not_rerun + " verdict(s) changed only because their finding was not re-run");
    }
    if (counts.length) card.appendChild(el("p", "muted", counts.join("; ")));
    Object.keys(diff.tumours).forEach(function (key) {
      var part = el("div");
      part.appendChild(el("h4", null, "Tumour " + key));
      tumourDiff(part, diff.tumours[key]);
      card.appendChild(part);
    });
  }

  function tumourDiff(card, diff) {
    var change = function (c) { return c.finding + ": " + words(c.before) + " → " + words(c.after); };
    diffList(card, "Calls changed", diff.calls_changed, change);
    diffList(card, "Borderline changed", diff.borderline_changed, change);
    diffList(card, "Values moved", diff.values_moved, change);
    diffList(card, "Only in the original", diff.only_in_original, String);
    diffList(card, "Only in the re-run", diff.only_in_rerun, String);
    var counts = [];
    if (diff.not_rerun) counts.push(diff.not_rerun + " finding(s) not re-run");
    if (diff.more) counts.push(diff.more + " more change(s) not listed");
    if (counts.length) card.appendChild(el("p", "muted", counts.join("; ")));
    if (diff.note) card.appendChild(el("p", "muted", diff.note));
  }

  function drawingCard(drawing) {
    var card = el("div", "chat-card");
    var what = drawing.figures.join(", ") + (drawing.run ? " of re-run " + drawing.run : "");
    card.appendChild(el("h3", null, "Drawn: " + what + (drawing.zoom ? " (" + drawing.zoom + ")" : "")));
    card.appendChild(el("p", "muted", "Figure files saved in " + drawing.folder));
    drawing.figures.forEach(function (fig) {
      var div = el("div", "chat-figure");
      card.appendChild(div);
      fetch(drawing.urls[fig], { credentials: "same-origin" })
        .then(function (r) { if (!r.ok) throw new Error("figure"); return r.json(); })
        .then(function (spec) {
          if (typeof vegaEmbed === "undefined") throw new Error("vega");
          return vegaEmbed(div, spec, { actions: actions });
        })
        .catch(function () { div.textContent = "This figure could not be drawn."; });
    });
    return card;
  }

  function showTurn(view) {
    var turn = el("div", "chat-turn");
    turn.appendChild(el("p", "chat-question", "You: " + view.question));
    lines(turn, view.lead, "! ");
    if (view.claims.length) {
      var ul = el("ul", "chat-claims");
      view.claims.forEach(function (c) { ul.appendChild(el("li", null, c)); });
      turn.appendChild(ul);
    }
    lines(turn, view.closing, "");
    (view.removed || []).forEach(function (r) {
      turn.appendChild(el("p", "muted", "[removed: not grounded - " + r + "]"));
    });
    (view.notes || []).forEach(function (n) { turn.appendChild(el("p", "muted", "Note: " + n)); });
    if (view.problem) turn.appendChild(el("p", null, view.problem));
    (view.runs || []).forEach(function (run) { turn.appendChild(runCard(run)); });
    (view.drawings || []).forEach(function (d) { turn.appendChild(drawingCard(d)); });
    turn.appendChild(el("p", "muted small", "Tokens: " + view.tokens_in + " in, " + view.tokens_out + " out"));
    log.appendChild(turn);
  }

  function refreshUsage() {
    if (!chatId) return;
    fetch("/chat/" + chatId + "/usage", { credentials: "same-origin" })
      .then(function (r) { return r.ok ? r.json() : null; })
      .then(function (u) {
        if (!u) return;
        var cost = u.approx_usd === null ? "unknown" : "US$" + u.approx_usd.toFixed(4);
        usageEl.textContent = "This chat: " + u.tokens_in + " tokens in, " + u.tokens_out +
          " tokens out; approximate cost " + cost + ".";
      })
      .catch(function () {});
  }

  function finish(message) {
    jobId = null;
    statusEl.hidden = true;
    pending.hidden = true;
    askButton.disabled = false;
    if (message) showError(message);
    if (reopen) reset();
  }

  function poll() {
    if (!jobId) return;
    fetch("/job/" + jobId, { credentials: "same-origin" })
      .then(function (r) {
        if (failedPolls >= 3) showError("");
        failedPolls = 0;
        if (r.status === 403) { finish(RESTARTED); return null; }
        if (r.status === 404) { finish("This question is no longer known to Onca."); return null; }
        return r.ok ? r.json() : {};
      })
      .then(function (data) {
        if (data === null) return;
        if (data.state === "done") {
          if (data.result) showTurn(data.result);
          refreshUsage();
          finish("");
          return;
        }
        if (data.state === "failed" || data.state === "cancelled") {
          finish(data.error || "The question was not answered.");
          return;
        }
        // Each waiting request has its own id: the body on screen is always the request
        // with that id, and a request already answered (a poll that was in flight) is not
        // shown again.
        if (data.state === "waiting" && data.pending && data.pending_id &&
            data.pending_id !== decidedId) {
          if (data.pending_id !== shownId) {
            pendingBody.textContent = JSON.stringify(data.pending, null, 2);
            pendingNote.textContent = data.pending_note || "";
            shownId = data.pending_id;
          }
          pending.hidden = false;
        } else {
          pending.hidden = true;
        }
        if (data.elapsed_s !== undefined) {
          statusEl.textContent = "Answering… " + Math.floor(data.elapsed_s) + " s";
        }
        window.setTimeout(poll, 1000);
      })
      .catch(function () {
        failedPolls += 1;
        if (failedPolls === 3) showError(UNREACHABLE); // and keep trying
        window.setTimeout(poll, 2000);
      });
  }

  function decide(send) {
    if (!jobId || !shownId || pending.hidden) return;
    pending.hidden = true;
    var answered = shownId;
    decidedId = answered;
    var body = new FormData();
    body.append("send", send ? "true" : "false");
    body.append("pending_id", shownId);
    var undo = function () { // not received: the next poll shows the request again
      if (decidedId === answered) decidedId = null;
      showError("Your choice did not reach Onca. Please choose again.");
    };
    showError("");
    post("/job/" + jobId + "/decide", body)
      .then(function (res) { if (!res.ok && res.status >= 500) undo(); })
      .catch(undo);
  }

  document.getElementById("chat-send").addEventListener("click", function () { decide(true); });
  document.getElementById("chat-cancel").addEventListener("click", function () { decide(false); });
  previewBox.addEventListener("change", function () {
    if (previewSaving) { previewBox.checked = !previewBox.checked; return; }
    previewSet = true;
    setPreview(previewBox.checked);
  });

  form.addEventListener("submit", function (event) {
    event.preventDefault();
    var question = text.value.trim();
    if (!question || jobId) return;
    showError("");
    askButton.disabled = true;
    openChat()
      .then(previewSettled)
      .then(function (id) {
        if (!id) { askButton.disabled = false; return; }
        var body = new FormData();
        body.append("text", question);
        body.append("preview", previewBox.checked ? "true" : "false");
        return post("/chat/" + id + "/ask", body).then(function (res) {
          if (restarted(res.status)) { askButton.disabled = false; return; }
          if (!res.ok) {
            showError(res.data.error || "The question was refused.");
            askButton.disabled = false;
            return;
          }
          text.value = "";
          jobId = res.data.job;
          statusEl.textContent = "Answering…";
          statusEl.hidden = false;
          poll();
        });
      })
      .catch(function () {
        showError(UNREACHABLE);
        askButton.disabled = false;
      });
  });

  // Reopened page: show the turns this chat has answered, and wait for one still running.
  var restored = 0;
  function restore(saved) {
    if (!chatId) restoring = saved;
    fetch("/chat/" + saved + "/history", { credentials: "same-origin" })
      .then(function (r) {
        if (r.status === 403) { showError(RESTARTED); return null; }
        if (r.status === 404) { remember(null); return null; }
        return r.ok ? r.json() : null;
      })
      .then(function (data) {
        restoring = null;
        if (!data) { askButton.disabled = false; return; }
        if (!chatId) {
          chatId = saved;
          if (!previewSet) previewBox.checked = !!data.preview;
          setNotes(data.notes);
        }
        data.turns.slice(restored).forEach(showTurn);
        restored = data.turns.length;
        refreshUsage();
        if (data.busy && data.job) {
          // A turn is running (perhaps waiting at preview): follow its job, as after asking.
          jobId = data.job;
          askButton.disabled = true;
          statusEl.textContent = "Answering…";
          statusEl.hidden = false;
          poll();
        } else if (data.busy) {
          askButton.disabled = true;
          statusEl.textContent = "A question is still being answered…";
          statusEl.hidden = false;
          window.setTimeout(function () { restore(saved); }, 2000);
        } else {
          statusEl.hidden = true;
          askButton.disabled = false;
        }
      })
      .catch(function () { restoring = null; askButton.disabled = false; });
  }

  var saved = remembered();
  if (saved) restore(saved);

  document.querySelectorAll("form.input-form").forEach(function (inputForm) {
    var inputStatus = inputForm.querySelector(".input-status");
    inputForm.addEventListener("submit", function (event) {
      event.preventDefault();
      var file = inputForm.querySelector("input[type=file]").files[0];
      if (!file) return;
      var body = new FormData();
      body.append("file", file);
      inputStatus.textContent = "Checking…";
      post(inputForm.dataset.url, body)
        .then(function (res) {
          if (restarted(res.status)) { inputStatus.textContent = ""; return; }
          if (res.ok) {
            inputStatus.textContent = "Attached. Re-runs are on from the next question." +
              (res.data.note ? " " + res.data.note : "");
            reset();
          } else {
            inputStatus.textContent = res.data.error || "The file was not attached.";
          }
        })
        .catch(function () { inputStatus.textContent = "Could not reach Onca. Is it still running?"; });
    });
  });
})();
