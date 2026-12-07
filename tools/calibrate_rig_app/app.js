/* Calibration Assistant front end. No libraries, no network except the local app server.
   All text from files is inserted as text (never as HTML). */
"use strict";

const TOKEN = document.querySelector('meta[name="ca-token"]').content;
const main = document.getElementById("main");
const side = document.getElementById("side");
let poll = null;               // interval of the campaign view
let current = null;            // data of the campaign being shown
let renderId = 0;              // a slow load must not overwrite a newer page
const ui = {chosen: new Set(), browsing: "", anyway: false, review: {}, notice: "", fresh: false};

// ---------------------------------------------------------------- helpers
function h(tag, attrs, ...children) {
  const el = tag === "svg" || (attrs && attrs.svg) ? document.createElementNS("http://www.w3.org/2000/svg", tag)
                                                   : document.createElement(tag);
  for (const [k, v] of Object.entries(attrs || {})) {
    if (k === "svg" || v === null || v === undefined || v === false) continue;
    if (k.startsWith("on")) el.addEventListener(k.slice(2), v);
    else if (k === "value") el.value = v;
    else if (k === "checked" || k === "disabled" || k === "selected") el[k] = !!v;
    else el.setAttribute(k === "cls" ? "class" : k, v === true ? "" : v);
  }
  for (const c of children.flat(3)) {
    if (c === null || c === undefined || c === false) continue;
    el.append(c instanceof Node ? c : document.createTextNode(String(c)));
  }
  return el;
}
const s = (tag, attrs, ...children) => h(tag, {...attrs, svg: true}, ...children);

async function api(path, body) {
  const opts = {headers: {"X-CA-Token": TOKEN}};
  if (body !== undefined) {
    opts.method = "POST";
    opts.headers["Content-Type"] = "application/json";
    opts.body = JSON.stringify(body);
  }
  let res;
  try { res = await fetch(path, opts); }
  catch (e) { throw {error: "The program is not answering. Start the Calibration Assistant again (double-click its icon).", details: String(e)}; }
  let data = {};
  try { data = await res.json(); } catch (e) { data = {error: "The program sent an unreadable answer.", details: "HTTP " + res.status}; }
  if (!res.ok) throw data.error ? data : {error: "Request failed (" + res.status + ").", details: ""};
  return data;
}

function showError(e) {
  const box = document.getElementById("error");
  const message = e && e.error ? e.error : "Something went wrong in this page.";
  const details = e && e.details ? e.details : String((e && e.stack) || e || "");
  const text = `Calibration Assistant problem\n${new Date().toISOString()}\nPage: ${location.hash}\n${message}\n\n${details}`;
  box.replaceChildren(h("div", {cls: "row"},
    h("div", {cls: "grow"}, h("b", {}, message)),
    h("button", {type: "button", onclick: ev => copyText(text, ev.target)}, "Copy details for support"),
    h("button", {type: "button", onclick: () => { box.hidden = true; }}, "Close")));
  box.hidden = false;
  window.scrollTo(0, 0);
}
function clearError() { document.getElementById("error").hidden = true; }

async function copyText(text, button) {
  try { await navigator.clipboard.writeText(text); }
  catch (e) {
    const area = h("textarea", {rows: 10, cols: 80});
    area.value = text; button.after(area); area.select(); document.execCommand("copy");
  }
  button.textContent = "Copied";
}

/* a button that runs an async action, is disabled meanwhile, and reports problems */
function act(label, fn, attrs) {
  return h("button", {type: "button", ...attrs, onclick: async ev => {
    const b = ev.currentTarget;
    b.disabled = true; clearError();
    try { await fn(b); } catch (e) { showError(e); }
    b.disabled = false;
  }}, label);
}
const go = hash => { if (location.hash === hash) route(); else location.hash = hash; };
const card = (...c) => h("div", {cls: "card"}, ...c);
const when = t => t ? new Date(t).toLocaleString() : "";
const duration = sec => sec == null ? "" : sec < 90 ? `${sec} s` : sec < 5400 ? `${Math.round(sec / 60)} min` : `${(sec / 3600).toFixed(1)} h`;
const STATUS_TONE = {done: "good", checked: "good", review: "borderline", answer: "borderline", more: "borderline", failed: "bad", busy: "plain", new: "plain"};
const badge = (text, tone) => h("span", {cls: "badge " + (tone || "plain")}, text);

function page(...content) {
  main.replaceChildren(...content.flat(Infinity).filter(Boolean));
}
/* a short confirmation shown on the next page (or this one), gone after the following navigation */
function setNotice(text) { ui.notice = text; ui.fresh = true; }
const notice = () => ui.notice ? h("div", {cls: "card good", role: "status"}, ui.notice) : null;
function stopPolling() { if (poll) { clearInterval(poll); poll = null; } }

// ---------------------------------------------------------------- home
async function viewHome() {
  const mine = renderId;
  const data = await api("/api/home");
  if (mine !== renderId) return;
  document.getElementById("demo").hidden = !data.demo;
  const list = data.campaigns.map(c => card(h("div", {cls: "row"},
    h("div", {cls: "grow"}, h("b", {}, c.name), h("div", {cls: "muted small"}, `${c.folders} · last change ${when(c.updated)}`)),
    badge(c.word, STATUS_TONE[c.code]),
    h("a", {cls: "button", href: `#c/${c.id}`}, "Open"))));
  const setupNote = h("div", {id: "setupnote"});
  page(h("h1", {}, "What would you like to do?"),
    notice(),
    setupNote,
    card(h("div", {cls: "row"},
      h("button", {type: "button", cls: "primary big", onclick: () => { ui.chosen.clear(); go("#new"); }}, "Start a new calibration"),
      h("span", {cls: "muted"}, "You choose the folders with your recordings. They are never changed."))),
    h("h2", {}, "Continue a calibration"),
    list.length ? list : card(h("p", {cls: "muted"}, "Nothing yet.")),
    h("p", {cls: "muted small"}, `Results are saved in ${data.results_dir} (change this in 'Setup check').`));
  api("/api/setup").then(setup => {
    if (mine !== renderId || setup.ok) return;
    setupNote.replaceChildren(h("div", {cls: "warnbox"}, "Something this program needs is missing. ",
      h("a", {href: "#setup"}, "Open the setup check")));
  }).catch(showError);
}

// ---------------------------------------------------------------- folder chooser
async function viewChoose(cid) {
  const mine = renderId;
  const [data, home] = await Promise.all([api("/api/browse?path=" + encodeURIComponent(ui.browsing)), api("/api/home")]);
  if (mine !== renderId) return;
  const open = p => { ui.browsing = p; clearError(); route(); };
  const toggle = (p, on) => { on ? ui.chosen.add(p) : ui.chosen.delete(p); route(); };
  const rows = data.dirs.map(d => h("div", {cls: "f"},
    h("input", {type: "checkbox", checked: ui.chosen.has(d.path), "aria-label": "Use " + d.name, onchange: ev => toggle(d.path, ev.target.checked)}),
    h("button", {type: "button", cls: "link grow", style: "text-align:left", onclick: () => open(d.path)}, "📁 " + d.name)));
  const here = data.path;
  page(h("h1", {}, cid ? "Add more recordings" : "Choose your recordings"),
    h("p", {}, "Tick one or more folders. A ticked folder includes everything inside it. Click a folder name to look inside."),
    card(h("div", {cls: "row"}, h("span", {cls: "muted"}, "Go to:"),
      data.roots.map(r => h("button", {type: "button", onclick: () => open(r.path)}, r.name)))),
    here ? card(
      h("div", {cls: "row"},
        h("button", {type: "button", onclick: () => open(data.parent || "")}, "⬆ Up"),
        h("span", {cls: "mono grow"}, here),
        h("label", {}, h("input", {type: "checkbox", checked: ui.chosen.has(here), onchange: ev => toggle(here, ev.target.checked)}), " Use this whole folder")),
      h("p", {cls: "muted"}, `Directly in this folder: ${data.videos} video file(s), ${data.sounds} sound file(s), ${data.others} other file(s).`),
      h("div", {cls: "folders"}, rows.length ? rows : h("div", {cls: "f muted"}, "No folders inside."))) : null,
    cid ? null : card(h("h3", {}, "Where to save the results"),
      h("p", {}, "Results will be saved in: ", h("span", {cls: "mono"}, home.results_dir)),
      h("p", {cls: "muted small"}, "To change it, open the folder you want in the list above, then press the button. " +
        "Pick a folder with plenty of free space (about 5–20 GB per calibration). Your recordings are never changed."),
      here ? act("Save results in the folder shown above", async () => {
        await api("/api/config", {results_dir: here}); setNotice("Results will be saved in " + here); route();
      }) : null),
    card(h("h3", {}, `Ticked (${ui.chosen.size})`),
      [...ui.chosen].map(p => h("div", {cls: "row"}, h("span", {cls: "mono grow"}, p),
        h("button", {type: "button", cls: "link", onclick: () => toggle(p, false)}, "remove"))),
      h("div", {cls: "row", style: "margin-top:.7em"},
        act(cid ? "Add these folders" : "Use these folders", async () => {
          const paths = [...ui.chosen];
          if (cid) { await api("/api/add_folders", {id: cid, paths}); go(`#c/${cid}/recordings`); }
          else { const r = await api("/api/new", {paths}); go(`#c/${r.id}/recordings`); }
          ui.chosen.clear();
        }, {cls: "primary", disabled: !ui.chosen.size}),
        h("a", {href: cid ? `#c/${cid}` : "#home"}, "Cancel"))));
}

// ---------------------------------------------------------------- campaign
const TABS = [["recordings", "1. Recordings"], ["check", "2. Check my data"], ["run", "3. Calculate"], ["review", "4. Your review"], ["results", "5. Results"]];

function defaultTab(d) {
  if (d.status.code === "review") return "review";
  if (d.status.code === "done") return "results";
  if (d.busy && d.run && d.run.action === "precheck") return "check";
  if (d.stages.some(x => !["S0_discover"].includes(x.id) && x.status !== "pending")) return "run";
  if (d.precheck) return "check";
  return "recordings";
}

async function viewCampaign(cid, tab) {
  const mine = renderId;
  const d = await api("/api/campaign?id=" + cid);
  if (mine !== renderId) return;
  current = d;
  const chosen = tab || defaultTab(d);
  document.getElementById("demo").hidden = !d.demo;
  const views = {recordings: tabRecordings, check: tabCheck, run: tabRun, review: tabReview, results: tabResults};
  page(h("div", {cls: "row"}, h("h1", {cls: "grow"}, d.name), badge(d.status.word, STATUS_TONE[d.status.code])),
    h("div", {id: "progress"}, progressBox(d)),
    notice(),
    h("div", {cls: "card next"}, h("b", {}, "What to do next: "), d.next),
    h("div", {cls: "tabs"}, TABS.map(([id, label]) => h("a", {href: `#c/${cid}/${id}`, cls: id === chosen ? "on" : ""}, label))),
    (views[chosen] || tabRecordings)(d));
  side.hidden = false;
  side.replaceChildren(checklist(d));
  stopPolling();
  let signature = runSignature(d);
  poll = setInterval(async () => {
    if (mine !== renderId) return;
    try {
      const r = await api("/api/run?id=" + cid);
      if (mine !== renderId) return;
      const now = runSignature(r);
      if (now !== signature) { signature = now; route(); return; }
      current.run = r.run; current.busy = r.busy;
      const box = document.getElementById("progress");
      if (box) box.replaceChildren(...[progressBox(current)].flat().filter(Boolean));
    } catch (e) { stopPolling(); showError(e); }
  }, 2500);
}
// the page is redrawn only when the work starts, ends or reaches another step (so typing is not lost)
const runSignature = d => JSON.stringify([d.busy, d.run && d.run.run_id, d.run && d.run.state, d.run && d.run.progress && d.run.progress.stage]);

function progressBox(d) {
  const run = d.run;
  if (!d.busy) {
    if (run && ["failed", "cancelled", "busy"].includes(run.state))
      return h("div", {cls: "card bad"}, h("b", {}, run.message || "The last calculation did not finish."),
        run.detail ? h("div", {}, h("button", {type: "button", onclick: ev => copyText(`${run.message}\n${run.detail}`, ev.target)}, "Copy details for support")) : null);
    return null;
  }
  const p = (run && run.progress) || {};
  const stage = d.stages.find(x => x.id === p.stage);
  const title = stage ? stage.title : run && run.action === "precheck" ? "Checking your data" : "Working";
  const fraction = typeof p.fraction === "number" && p.fraction > 0 && p.fraction < 1 ? p.fraction : null;
  return card(h("div", {cls: "row"}, h("span", {cls: "spinner"}), h("b", {cls: "grow"}, title),
      h("span", {cls: "muted"}, run && run.elapsed_s != null ? `running for ${duration(run.elapsed_s)}` : "running"),
      run && ["starting", "running"].includes(run.state) ? act("Stop", async () => {
        if (!confirm("Stop the calculation? You can press Continue later to resume.")) return;
        await api("/api/stop", {id: d.id}); route();
      }) : null),
    h("div", {cls: "bar" + (fraction === null ? " unknown" : "")}, h("div", fraction === null ? {} : {style: `width:${100 * fraction}%`})),
    h("div", {cls: "muted small"}, p.message || "Working…"),
    stage ? h("div", {cls: "muted small"}, `This step usually takes ${stage.hint} (rough guess).`) : null);
}

// ---------------------------------------------------------------- tab: recordings
function tabRecordings(d) {
  const f = d.found;
  const buttons = h("div", {cls: "row"},
    h("button", {type: "button", disabled: d.busy, onclick: () => { ui.chosen.clear(); go(`#add/${d.id}`); }}, "Add folders"),
    act("Look at the recordings again", async () => { await api("/api/look", {id: d.id}); route(); }, {disabled: d.busy}),
    h("a", {cls: "button primary", href: `#c/${d.id}/check`}, "Next: check my data"));
  const folders = card(h("h3", {}, "Chosen folders"), d.paths.map(p => h("div", {cls: "mono"}, p)));
  if (!f) return [folders, card(h("p", {}, d.busy ? "Reading your files…" : "The recordings have not been read yet.")), buttons];
  const unknown = new Map();
  for (const v of f.videos) if (!v.rig_id) unknown.set(v.camera_key, v);
  const summary = `${f.clickers.length} clicker recording(s), ${f.boards.length} checkerboard set(s), ${f.counts.skipped_files || 0} file(s) ignored (notes, system files).`;
  return [folders,
    card(h("h3", {}, "What was found"), h("p", {}, summary),
      f.clickers.length ? h("div", {cls: "scroll"}, h("table", {},
        h("tr", {}, ["Clicker recording (folder)", "Camera", "Setting", "Videos", "Sound files"].map(x => h("th", {}, x))),
        f.clickers.map(c => h("tr", {}, h("td", {}, c.folder), h("td", {}, c.camera), h("td", {}, c.setting),
          h("td", {}, c.videos.map(v => v.name).join(", ")), h("td", {}, c.sounds.join(", ")))))) : null,
      f.boards.length ? h("div", {cls: "scroll"}, h("table", {},
        h("tr", {}, ["Checkerboard: camera", "Setting", "Videos"].map(x => h("th", {}, x))),
        f.boards.map(b => h("tr", {}, h("td", {}, b.camera), h("td", {}, b.setting), h("td", {}, b.videos))))) : null,
      f.skipped.length ? h("details", {}, h("summary", {}, `Ignored files (${f.skipped.length})`),
        h("ul", {}, f.skipped.map(x => h("li", {}, `${x.name}: ${x.reason}`)))) : null),
    unknown.size ? card(h("h3", {}, "Cameras the program does not know"),
      [...unknown.entries()].map(([key, v]) => h("div", {cls: "row"}, h("span", {cls: "grow"}, `e.g. ${v.name}`),
        h("a", {cls: "button primary", href: `#rig/${d.id}/${encodeURIComponent(key)}`}, "Describe this rig")))) : null,
    Object.keys(d.rigs).length ? card(h("h3", {}, "Rigs used"),
      Object.entries(d.rigs).map(([rid, rig]) => h("div", {cls: "row"},
        h("span", {cls: "grow"}, `${rig.label || (rig.camera || {}).name || rid}`),
        h("a", {href: `#rig/${d.id}/edit:${encodeURIComponent(rid)}`}, "Rig settings")))) : null,
    buttons];
}

// ---------------------------------------------------------------- tab: check my data
function tabCheck(d) {
  const pc = d.precheck;
  const run = act(pc && pc.status === "done" ? "Check my data again" : "Check my data",
    async () => { await api("/api/precheck", {id: d.id, force: !!(pc && pc.status === "done")}); route(); },
    {cls: pc && pc.status === "done" ? "" : "primary big", disabled: d.busy});
  const intro = card(h("p", {}, "This looks at your checkerboard and clicker recordings and says whether they cover the picture well enough. Nothing is calibrated or installed."), run);
  if (!pc) return [intro];
  if (pc.status !== "done") return [intro, card(h("p", {}, pc.status === "running" ? "The check is running…" : (pc.message || "The check did not finish. Read the checklist.")))];
  const cards = pc.cards.map(c => h("div", {cls: "card " + c.tone},
    h("div", {cls: "row"}, h("b", {cls: "grow"}, c.title), badge(c.words, c.tone)),
    c.instructions.length ? [h("h3", {}, "What to record"), h("ul", {}, c.instructions.map(x => h("li", {}, x)))] : null,
    c.missing.length ? [h("h3", {}, "What is missing"), h("ul", {}, c.missing.map(x => h("li", {}, x)))] : null,
    c.notes.map(n => h("p", {cls: "muted small"}, n))));
  const red = pc.overall === "insufficient";
  const cont = act("Continue to full calibration", async () => { await api("/api/continue", {id: d.id}); go(`#c/${d.id}/run`); },
    {cls: "primary", disabled: d.busy || (red && !ui.anyway)});
  return [intro,
    h("p", {cls: "muted small"}, `Checked ${when(pc.finished)}`), cards,
    card(h("div", {cls: "row"},
      cont,
      act("I'll record more", async () => { const r = await api("/api/park", {id: d.id}); setNotice(r.message); go("#home"); }, {disabled: d.busy})),
      red ? h("label", {cls: "warnbox", style: "display:block"},
        h("input", {type: "checkbox", checked: ui.anyway, onchange: ev => { ui.anyway = ev.target.checked; cont.disabled = d.busy || !ui.anyway; }}),
        " Continue anyway. I understand the result may be wrong or only provisional.") : null),
    pc.report_url ? card(h("div", {cls: "row"}, h("h3", {cls: "grow"}, "Pictures and coverage maps"),
        h("a", {href: pc.report_url, target: "_blank", rel: "noopener"}, "Open in a new tab")),
      h("iframe", {cls: "report", src: pc.report_url, title: "Data check report"})) : null];
}

// ---------------------------------------------------------------- tab: calculate
const ICONS = {done: ["✓", "good"], skipped: ["–", "plain"], needs_person: ["!", "borderline"], failed: ["✗", "bad"], pending: ["○", "plain"]};
function tabRun(d) {
  const started = d.stages.some(x => x.id !== "S0_discover" && x.status !== "pending");
  const finished = d.status.code === "done";
  const list = h("ul", {cls: "stages"}, d.stages.map(x => {
    const running = d.busy && ((d.run && d.run.progress && d.run.progress.stage === x.id) || x.status === "running");
    const [icon, tone] = ICONS[x.status] || ICONS.pending;
    return h("li", {}, h("span", {cls: "icon " + tone}, running ? h("span", {cls: "spinner"}) : icon),
      h("div", {cls: "grow"}, h("div", {}, x.title),
        x.message ? h("div", {cls: "muted small"}, x.message) : null,
        !x.message && x.status === "pending" ? h("div", {cls: "muted small"}, `usually ${x.hint} (rough guess)`) : null));
  }));
  const forms = d.busy ? [] : d.checklist.filter(i => i.form).map(i => inlineForm(d, i));
  return [card(h("div", {cls: "row"},
      act(finished ? "Run again (only what changed)" : started ? "Continue" : "Start", async () => { await api("/api/continue", {id: d.id}); route(); },
        {cls: "primary big", disabled: d.busy}),
      h("span", {cls: "muted"}, "The program stops by itself when it needs you."),
      h("a", {href: "#ai/" + d.id}, "AI settings for this calibration"))),
    forms.length ? [h("h2", {}, "Questions for you"), forms] : null,
    scopeCard(d),
    card(list)];
}

// T30c: which pictures to review, chosen per calibration (with a per-session choice) before the AI pre-marks and the review
const SCOPE_WORDS = {all: "Review everything", gated: "Only the clicks the fit can use"};
function scopeCard(d) {
  const s3 = d.stages.find(x => x.id === "S3_prepare");
  if (!s3 || s3.status !== "done") return null;
  const box = card(h("p", {cls: "muted"}, "Counting the pictures…"));
  api("/api/review_scope?id=" + d.id).then(o => box.replaceChildren(...scopeForm(d, o))).catch(showError);
  return box;
}
function scopeForm(d, o) {
  if (!o.sessions.length) return [h("p", {}, "No clicker recording is prepared yet.")];
  const first = o.default || (o.sessions.find(x => !x.own_choice) || o.sessions[0]).choice;
  const radios = {};
  const radio = v => { radios[v] = h("input", {type: "radio", name: "scope", value: v, checked: first === v, onchange: () => refresh()});
    return h("label", {style: "display:block"}, radios[v], " ", SCOPE_WORDS[v]); };
  const campaignChoice = () => radios.gated && radios.gated.checked ? "gated" : "all";
  const minutes = m => m ? `about ${m.ai} min with AI suggestions, ${m.manual} min by hand` : "";
  const rows = o.sessions.map(x => {
    const sel = h("select", {disabled: x.frozen || d.busy, onchange: () => refresh()},
      h("option", {value: "", selected: !x.own_choice}, "Same as above"),
      ["all", "gated"].map(v => h("option", {value: v, selected: x.own_choice && x.choice === v}, SCOPE_WORDS[v])));
    const total = h("td", {});
    return {x, sel, total, tr: h("tr", {}, h("td", {}, x.label),
      h("td", {}, x.n_gated != null ? `${x.n_gated} of ${x.n_all}` : `${x.n_all ?? "?"} (no sound check available)`),
      h("td", {}, x.frozen ? h("span", {}, SCOPE_WORDS[x.choice], badge("reviewed: stays", "plain")) : sel), total)};
  });
  const sum = h("p", {});
  function chosen(r) { return r.x.frozen ? r.x.choice : (r.sel.value || campaignChoice()); }
  function refresh() {
    let n = 0, ai = 0, manual = 0;
    for (const r of rows) {
      const c = r.x.n_gated == null ? "all" : chosen(r);
      const m = r.x.minutes[c]; const k = c === "all" ? r.x.n_all : r.x.n_gated;
      r.total.textContent = `${k ?? "?"} pictures, ${minutes(m)}`;
      n += k || 0; ai += m ? m.ai : 0; manual += m ? m.manual : 0;
    }
    sum.textContent = `In total ${n} pictures: about ${ai} min with AI suggestions, about ${manual} min by hand.`;
  }
  const msg = h("p", {role: "status"});
  const save = act("Save this choice", async () => {
    const sessions = {};
    for (const r of rows) if (!r.x.frozen) sessions[r.x.session_id] = r.sel.value || null;
    const res = await api("/api/review_scope", {id: d.id, default: campaignChoice(), sessions});
    msg.replaceChildren(badge(res.ok ? "Saved" : "Not saved", res.ok ? "good" : "bad"), " " + res.message);
  }, {cls: "primary", disabled: d.busy});
  setTimeout(refresh, 0);
  return [h("h3", {}, "Which pictures do you want to check?"),
    h("p", {}, o.explanation),
    radio("all"), radio("gated"),
    h("div", {cls: "scroll"}, h("table", {}, h("tr", {}, ["Recording", "Pictures with a usable click", "Choice", "Your review"].map(t => h("th", {}, t))),
      rows.map(r => r.tr))),
    sum, h("div", {cls: "row"}, save, h("span", {cls: "muted small"}, "Choose before you press Continue; a reviewed recording keeps its choice.")), msg];
}

function inlineForm(d, item) {
  const f = item.form;
  const head = [h("b", {}, item.title), h("p", {cls: "muted small"}, item.detail)];
  const send = async (path, body) => { await api(path, {id: d.id, ...body}); route(); };
  if (f.kind === "new_rig")
    return card(head, h("a", {cls: "button primary", href: `#rig/${d.id}/${encodeURIComponent(f.camera_key)}`}, "Describe this rig"));
  if (f.kind === "pick_setting") {
    const rig = d.rigs[f.rig_id] || {camera: {settings: []}};
    const sel = h("select", {}, f.choices.map(id => {
      const set = (rig.camera.settings || []).find(x => x.id === id) || {};
      return h("option", {value: id}, set.label || id);
    }));
    return card(head, h("div", {cls: "row"}, sel, act("Use this setting", () => send("/api/setting", {recording_id: f.recording_id, setting_id: sel.value}), {cls: "primary"})));
  }
  const exclude = () => act("Continue without this recording", () => send("/api/exclude", {session_id: f.session_id, excluded: true}));
  if (f.kind === "exclude_session") return card(head, exclude());
  if (f.kind === "sync") {
    const videos = ((d.found || {}).clickers || []).find(c => c.session_id === f.session_id);
    const files = (videos && videos.videos) || [];
    const clap = (label, hint, selected) => {
      const file = files.length > 1 ? h("select", {"aria-label": "Video file"}, files.map((v, k) => h("option", {value: v.path, selected: k === selected}, v.name))) : null;
      const tv = h("input", {type: "text", inputmode: "decimal", placeholder: hint[0], size: 8, "aria-label": label + " in the video, seconds"});
      const tr = h("input", {type: "text", inputmode: "decimal", placeholder: hint[1], size: 8, "aria-label": label + " in the sound file, seconds"});
      return {row: h("div", {cls: "row"}, h("b", {}, label), file, "seen in the video at", tv, "s, heard in the sound file at", tr, "s"),
        filled: () => tv.value.trim() || tr.value.trim(),
        event: () => ({t_video_s: tv.value, t_rec_s: tr.value, video_file: file ? file.value : (files[0] && files[0].path)})};
    };
    const first = clap("First clap", ["e.g. 12.5", "e.g. 74.2"], 0);
    const last = clap("Clap at the end (optional)", ["", ""], files.length - 1);
    const off = h("input", {type: "text", inputmode: "decimal", placeholder: "e.g. -61.7", size: 8});
    return card(head,
      h("h3", {}, "Either: mark a clap or flash"),
      h("p", {cls: "muted small"}, "Times in seconds from the start of that video and of the sound recording. A second clap near the end makes the timing more exact."),
      first.row, last.row,
      h("p", {}, act("Use these claps", () => send("/api/sync", {session_id: f.session_id, method: "marked_event",
        events: [first.event(), ...(last.filled() ? [last.event()] : [])]}), {cls: "primary"})),
      h("h3", {}, "Or: type the time difference"),
      h("div", {cls: "row"}, "video time = sound time +", off, "s",
        act("Use this offset", () => send("/api/sync", {session_id: f.session_id, method: "offset", offset_s: off.value}))),
      h("p", {}, exclude()));
  }
  return card(head, h("p", {}, item.action));
}

// ---------------------------------------------------------------- tab: review
function tabReview(d) {
  if (!d.reviews.length) return [card(h("p", {}, "There is nothing to review yet. The pictures are prepared during step 3."))];
  const name = h("input", {type: "text", value: d.reviewer_typed || ui.reviewer || "", placeholder: "Your name", autocomplete: "name"});
  name.addEventListener("input", () => { ui.reviewer = name.value; });
  if (!ui.reviewer) api("/api/home").then(x => { if (!name.value) { name.value = x.reviewer; ui.reviewer = x.reviewer; } }).catch(showError);
  const left = d.reviews.filter(r => !r.done);
  const frames = left.reduce((a, r) => a + (r.n_frames || 0), 0);
  const minutes = left.reduce((a, r) => a + (r.minutes || 0), 0);
  return [card(h("h3", {}, left.length ? `Your turn: confirm the clicker in ${frames} pictures (about ${minutes} min)` : "All reviews are done."),
      h("p", {}, "Mark the clicker where you can see it; leave pictures without a clicker unmarked. Orange circles are suggestions: accept or move them. Your marks are saved after every key press, so you can stop and come back."),
      h("div", {cls: "field"}, h("label", {}, "Your name"), name),
      !left.length ? h("div", {}, act("Continue the calculation", async () => { await api("/api/continue", {id: d.id}); go(`#c/${d.id}/run`); }, {cls: "primary", disabled: d.busy})) : null),
    d.reviews.map(r => {
      const open = ui.review[r.session_dir];
      const msg = h("p", {cls: "warnbox", hidden: true, role: "status"});
      return card(h("div", {cls: "row"},
          h("div", {cls: "grow"}, h("b", {}, r.label),
            h("div", {cls: "muted small"}, `${r.n_frames ?? "?"} pictures${r.minutes ? `, about ${r.minutes} min` : ""}${r.ai ? " · " + r.ai : ""}`)),
          r.done ? badge("Reviewed", "good") : badge("Waiting for you", "borderline"),
          act(open ? "Close review" : r.done ? "Open review again" : "Open review", async () => {
            if (open) { delete ui.review[r.session_dir]; route(); return; }
            const res = await api("/api/review/open", {id: d.id, session_dir: r.session_dir, reviewer: name.value});
            ui.review[r.session_dir] = res; route();
          }, {disabled: d.busy}),
          !r.done || open ? act(r.done ? "Save review again" : "Finish review", async () => {
            const res = await api("/api/review/finish", {id: d.id, session_dir: r.session_dir, reviewer: name.value});
            if (res.ok) { delete ui.review[r.session_dir]; setNotice(res.message); route(); }
            else { msg.textContent = res.message; msg.hidden = false; }
          }, {cls: "primary", disabled: d.busy}) : null),
        msg,
        open && open.demo ? h("div", {cls: "warnbox"}, open.message) : null,
        open && open.url ? [h("p", {}, "Click inside the picture first so the keys work, or ",
            h("a", {href: open.url, target: "_blank", rel: "noopener"}, "open the review in a new tab (recommended)"), "."),
          h("iframe", {cls: "review", src: open.url, title: "Review " + r.label, onload: ev => ev.target.focus()})] : null);
    })];
}

// ---------------------------------------------------------------- tab: results
function tabResults(d) {
  const r = d.results;
  const profiles = r.profiles.map(p => {
    const fitted = p.status === "fitted";
    return h("div", {cls: "card " + (fitted ? "good" : "borderline")},
      h("div", {cls: "row"}, h("b", {cls: "grow"}, p.title),
        badge(fitted ? "Passed every check" : p.status === "provisional" ? "Provisional" : (p.status || "not installed"), fitted ? "good" : "borderline"),
        badge(p.installed ? "Installed" : "Not installed", p.installed ? "good" : "plain")),
      p.reasons.length ? [h("h3", {}, "Why provisional"), h("ul", {}, p.reasons.map(x => h("li", {}, x)))] : null,
      p.file ? h("div", {cls: "muted small mono"}, p.file) : null);
  });
  const todo = d.checklist.filter(i => i.level !== "PASS")
    .flatMap(i => i.card ? i.card.actions.map(a => `${i.title}: ${a}`) : [`${i.title}: ${i.action}`]);
  if (!r.report_url) return [profiles, card(h("p", {}, "The report is written at the end of step 3."))];
  const frame = h("iframe", {cls: "report", src: r.report_url, title: "Calibration report"});
  return [r.final ? null : h("div", {cls: "warnbox"}, "This report is from an earlier run; press Continue in step 3 to update it."),
    profiles,
    todo.length ? card(h("h3", {}, "What to record or check next"), h("ul", {}, todo.map(x => h("li", {}, x)))) : null,
    smokeCard(d),
    card(h("div", {cls: "row"}, h("h3", {cls: "grow"}, "Final report"),
        act("Print / save as PDF", () => {     // the report is on its own origin (T28/I17): print it in its own tab
          window.open(r.report_url, "_blank", "noopener");
          setNotice("The report opened in a new tab. Print it there (Ctrl+P, or Cmd+P on a Mac) and choose 'Save as PDF' to keep a file.");
          route();
        }),
        act("Open report folder", () => api("/api/open_folder", {id: d.id, which: "report"})),
        h("a", {href: r.report_url, target: "_blank", rel: "noopener"}, "Open in a new tab")),
      frame)];
}

/* optional S8: dolphin spot check of the installed profile on one recording */
function smokeCard(d) {
  if (!d.results.profiles.some(p => p.installed)) return null;
  const folder = h("input", {type: "text", size: 60, placeholder: "/path/to/a/dolphin/recording/folder"});
  const force = h("input", {type: "checkbox"});
  const checks = d.results.spotchecks || [];
  return card(h("h3", {}, "Optional: test on a dolphin recording"),
    h("p", {cls: "muted small"}, "Finds the dolphin's clicks in one recording and shows about 30 video pictures with a dot " +
      "where the new calibration places the sound. You tick whether each dot is on a dolphin. Not needed for the " +
      "calibration itself. It takes a few minutes and a few GB of memory."),
    h("div", {cls: "row"}, folder, act("Run the test", async () => {
      await api("/api/test_recording", {id: d.id, folder: folder.value, force: force.checked});
      setNotice("The test is running; the pictures appear here when it is done."); route();
    })),
    h("label", {cls: "small"}, force, " Use the calibration even if the recording was made before it, or with another " +
      "camera setting (only if the camera and hydrophones have not moved)"),
    checks.map(c => [h("div", {cls: "row"}, h("b", {cls: "grow"}, c.title), h("span", {cls: "small"}, c.text),
        h("a", {href: c.url, target: "_blank", rel: "noopener"}, "Open in a new tab")),
      h("iframe", {cls: "report", src: c.url, title: "Spot check " + c.title})]),
    checks.length ? h("div", {cls: "row"}, h("span", {cls: "muted small grow"}, "After ticking, update the final report so it shows the result."),
      act("Update the report", async () => { await api("/api/continue", {id: d.id}); setNotice("The report is being updated."); route(); })) : null);
}

// ---------------------------------------------------------------- checklist side panel
const LEVELS = {FAIL: ["Problem", "bad"], MISSING: ["Needed", "borderline"], WARN: ["Check", "borderline"], PASS: ["OK", "good"]};
/* one camera setting: its verdict, at most 3 actions, and where the details are */
function settingCard(d, i) {
  const c = i.card, tone = (LEVELS[i.level] || LEVELS.WARN)[1];
  const final = c.report && /report[\/\\]index\.html$/.test(c.report);
  return h("div", {cls: "item setting " + tone}, h("div", {cls: "row"}, h("span", {cls: "title grow"}, i.title), badge(c.verdict, tone)),
    h("div", {cls: "small"}, i.detail),
    c.actions.length ? h("ol", {cls: "small actions"}, c.actions.map(a => h("li", {}, a))) : null,
    c.report ? h("a", {cls: "small", href: `#c/${d.id}/${final ? "results" : "check"}`}, "Details in the report") : null);
}
function checklist(d) {
  const one = i => {
    if (i.card) return settingCard(d, i);
    const [word, tone] = LEVELS[i.level] || LEVELS.WARN;
    let button = null;
    if (i.form && i.form.kind === "new_rig") button = h("a", {cls: "button", href: `#rig/${d.id}/${encodeURIComponent(i.form.camera_key)}`}, "Describe this rig");
    else if (i.form) button = h("a", {cls: "button", href: `#c/${d.id}/run`}, "Answer");
    else if (i.session_dir) button = h("a", {cls: "button", href: `#c/${d.id}/review`}, "Open review");
    else if (i.path) button = h("a", {cls: "button", href: `#c/${d.id}/results`}, "See the report");
    else if (i.verdict) button = h("a", {cls: "button", href: `#c/${d.id}/check`}, "See the data check");
    return h("div", {cls: "item"}, badge(word, tone), " ", h("span", {cls: "title"}, i.title),
      h("div", {cls: "small"}, i.detail),
      i.level !== "PASS" ? h("div", {cls: "small"}, h("b", {}, "Next: "), i.action) : null,
      button,
      i.detail_technical ? h("div", {}, h("button", {type: "button", cls: "link small", onclick: ev => copyText(`${i.title}\n${i.detail}\n${i.detail_technical}`, ev.target)}, "Copy details for support")) : null);
  };
  const open = d.checklist.filter(i => i.card || i.level !== "PASS");     // every camera setting is shown
  const ok = d.checklist.filter(i => !i.card && i.level === "PASS");
  return card(h("h3", {}, "Checklist"),
    open.length ? open.map(one) : h("p", {cls: "muted"}, d.checklist.length ? "Nothing needs your attention." : "Nothing yet."),
    ok.length ? h("details", {}, h("summary", {}, `${ok.length} item(s) OK`), ok.map(one)) : null);
}

// ---------------------------------------------------------------- rig wizard
const slugRig = t => (t || "").trim().replace(/[^A-Za-z0-9_.-]+/g, "_").replace(/^_+|_+$/g, "").toLowerCase();
const toCm = m => Number((m * 100).toFixed(4));
const clone = o => JSON.parse(JSON.stringify(o));

async function viewRig(cid, key) {
  const mine = renderId;
  const editing = key.startsWith("edit:") ? decodeURIComponent(key.slice(5)) : null;
  const camera = editing ? null : decodeURIComponent(key);
  const [presets, camp] = await Promise.all([api("/api/presets"), api("/api/campaign?id=" + cid)]);
  const template = editing ? camp.rigs[editing]
    : (await api(`/api/rig/template?id=${cid}&camera_key=${encodeURIComponent(camera)}`)).template;
  if (mine !== renderId) return;
  if (!template) throw {error: "This rig is not part of the calibration."};
  const presetSel = h("select", {}, presets.presets.map(p => h("option", {value: p.rig_id}, `${p.label}${p.source === "yours" ? " (saved by you)" : ""}`)));
  const presetCard = editing ? null : card(h("h3", {}, "Is it a rig you already use?"),
    h("div", {cls: "row"}, presetSel, act("Use this rig", async () => {
      const r = await api("/api/rig/save", {id: cid, preset_id: presetSel.value, camera_key: camera});
      if (!r.ok) throw {error: r.problems.join(" ")};
      go(`#c/${cid}/recordings`);
    }, {cls: "primary"})), h("p", {cls: "muted small"}, "Otherwise describe a new rig below."));
  page(h("h1", {}, editing ? "Rig settings" : "Describe this rig"), presetCard, rigForm(cid, camera, template));
  side.hidden = true;
}

function rigForm(cid, camera, template) {
  const original = clone(template);
  const arr = original.array || {};
  const state = {
    sensors: (arr.sensors || []).map(x => ({id: x.id, x: toCm(x.position_m[0]), y: toCm(x.position_m[1]), z: toCm(x.position_m[2]), ch: x.recorder_channel, orig: x.position_m})),
    reference: arr.reference || null,
  };
  if (!state.sensors.length) state.sensors = [1, 2, 3].map(i => ({id: "h" + i, x: "", y: "", z: "", ch: i}));
  const cam = original.camera || {name: "", settings: []};
  const rec = arr.recorder || {};
  const sync = original.sync || {method: "camera_audio"};
  const F = {
    name: h("input", {type: "text", value: cam.name || "", placeholder: "e.g. GoPro on frame 1"}),
    label: h("input", {type: "text", value: original.label || "", placeholder: "optional description", size: 36}),
    rigId: h("input", {type: "text", value: original.rig_id === "my_rig" ? "" : original.rig_id, placeholder: "made from the camera name"}),
    settings: (cam.settings || []).map(set => ({set, input: h("input", {type: "text", value: set.label || "", placeholder: "e.g. Wide, stabilisation off"})})),
    recName: h("input", {type: "text", value: rec.name || "", placeholder: "e.g. Zoom F6"}),
    nch: h("input", {type: "number", min: 1, step: 1, value: rec.n_channels ?? ""}),
    sync: h("select", {}, [["camera_audio", "The camera records sound (automatic)"], ["marked_event", "I clap or flash once, then mark it"], ["offset", "I type the time offset"],
      ["sync_tone", "A sync tone goes into the camera and one recorder channel"]]
      .map(([v, t]) => h("option", {value: v, selected: sync.method === v}, t))),
    offset: h("input", {type: "number", step: "any", value: sync.offset_s ?? ""}),
    toneCh: h("input", {type: "number", min: 1, step: 1, value: sync.recorder_channel ?? ""}),
    perRec: h("input", {type: "checkbox", checked: sync.mode === "per_recording"}),
    source: h("select", {}, [["clicker", "Clicker"], ["pinger", "Pinger"], ["tap", "Tapping"], ["other", "Other short sound"]]
      .map(([v, t]) => h("option", {value: v, selected: (original.source || {}).kind === v}, t))),
    moved: h("input", {type: "checkbox", checked: !!(original.mount || {}).remount_declared}),
    movedOn: h("input", {type: "date", "aria-label": "Date of the move or re-mounting",
      value: (original.mount || {}).remount_declared ? (original.mount.mounted_on || "") : ""}),
  };
  const table = h("tbody", {});
  const refSel = h("select", {});
  const problems = h("div", {});
  const sketch = h("div", {cls: "sketches"});
  const offsetField = h("div", {cls: "field"}, h("label", {}, "Offset (video time − sound time, s)"), F.offset);
  const toneField = h("div", {cls: "field"}, h("label", {}, "Recorder channel of the sync tone"), F.toneCh);

  function number(v) { const x = parseFloat(String(v).replace(",", ".")); return Number.isFinite(x) ? x : null; }
  function build() {
    const rig = clone(original);
    const name = F.name.value.trim();
    rig.rig_id = F.rigId.value.trim() || slugRig(name) || "my_rig";
    rig.label = F.label.value.trim();
    rig.camera = {...rig.camera, name, settings: F.settings.map(({set, input}) => ({...set, label: input.value.trim()}))};
    const sensors = state.sensors.map(x => {
      const pos = ["x", "y", "z"].map((a, k) => {
        const v = number(x[a]);
        if (v === null) return null;
        return x.orig && toCm(x.orig[k]) === v ? x.orig[k] : v / 100;   // keep unchanged values exact
      });
      return {id: x.id.trim(), position_m: pos, recorder_channel: number(x.ch)};
    });
    const geometry = JSON.stringify(sensors.map(x => x.position_m));
    const same = geometry === JSON.stringify((arr.sensors || []).map(x => x.position_m));
    rig.array = {...rig.array, sensors, reference: state.reference,
      array_id: same && arr.array_id ? arr.array_id : "array_" + rig.rig_id,
      recorder: {...(rig.array || {}).recorder, name: F.recName.value.trim(), n_channels: number(F.nch.value)}};
    rig.sync = {method: F.sync.value};
    if (F.sync.value === "offset" && number(F.offset.value) !== null) rig.sync.offset_s = number(F.offset.value);
    if (F.sync.value === "sync_tone") {   // keep a tone band set in the rig file; the channel comes from the form
      if (sync.band_hz) rig.sync.band_hz = sync.band_hz;
      rig.sync.recorder_channel = number(F.toneCh.value);
    }
    if (F.perRec.checked) rig.sync.mode = "per_recording";
    rig.source = {...(rig.source || {}), kind: F.source.value};
    rig.mount = {...(rig.mount || {}), remount_declared: F.moved.checked};
    if (F.moved.checked) rig.mount.mounted_on = F.movedOn.value || null;
    return rig;
  }

  let timer = null;
  function changed() {
    offsetField.hidden = F.sync.value !== "offset";
    toneField.hidden = F.sync.value !== "sync_tone";
    drawSketch(sketch, state);
    clearTimeout(timer);
    timer = setTimeout(async () => {
      try {
        const r = await api("/api/rig/check", {rig: build(), id: cid, camera_key: camera});
        problems.replaceChildren(r.problems.length
          ? h("div", {cls: "warnbox"}, h("b", {}, "Still to fix:"), h("ul", {}, r.problems.map(p => h("li", {}, p))))
          : h("p", {cls: "good"}, "✓ The rig description is complete."),
          ...(r.warnings || []).map(w => h("div", {cls: "warnbox", role: "alert"}, w)));
      } catch (e) { showError(e); }
    }, 400);
  }
  function refOptions() {
    if (!state.sensors.some(x => x.id === state.reference)) state.reference = state.sensors.length ? state.sensors[state.sensors.length - 1].id : null;
    refSel.replaceChildren(...state.sensors.map(x => h("option", {value: x.id, selected: x.id === state.reference}, x.id)));
  }
  function rows() {
    table.replaceChildren(...state.sensors.map((x, i) => {
      const cell = (field, type, width) => h("td", {}, h("input", {type, step: "any", value: x[field] ?? "", style: `width:${width}`,
        "aria-label": `${field} of sensor ${i + 1}`, oninput: ev => { const was = x.id; x[field] = ev.target.value;
          if (field === "id") { if (state.reference === was) state.reference = x.id; refOptions(); } changed(); }}));
      return h("tr", {}, cell("id", "text", "6em"), cell("x", "number", "7em"), cell("y", "number", "7em"), cell("z", "number", "7em"), cell("ch", "number", "5em"),
        h("td", {}, h("button", {type: "button", cls: "link", onclick: () => { state.sensors.splice(i, 1); rows(); refOptions(); changed(); }}, "remove")));
    }));
  }
  refSel.addEventListener("change", () => { state.reference = refSel.value; changed(); });
  for (const el of [F.name, F.label, F.rigId, F.recName, F.nch, F.offset, F.toneCh, F.movedOn, ...F.settings.map(x => x.input)]) el.addEventListener("input", changed);
  for (const el of [F.sync, F.source, F.moved, F.perRec]) el.addEventListener("change", changed);
  rows(); refOptions(); changed();

  const field = (label, ...el) => h("div", {cls: "field"}, h("label", {}, label), ...el);
  return [
    card(h("h3", {}, "Camera"),
      field("Camera name", F.name), field("Description", F.label), field("Short rig name", F.rigId),
      F.settings.map(({set, input}) => field("Name of the recording mode", input,
        h("span", {}, Object.entries(set.match || {}).map(([k, v]) => h("span", {cls: "chip"}, `${k}: ${v}`)))))),
    card(h("h3", {}, "Hydrophones / microphones"),
      h("p", {cls: "muted small"}, "Positions in centimetres, seen from behind the array looking where the camera looks: x to the right, y up, z forward. Any point can be the zero."),
      h("div", {cls: "scroll"}, h("table", {}, h("thead", {}, h("tr", {}, ["Name", "x (cm)", "y (cm)", "z (cm)", "Recorder channel", ""].map(t => h("th", {}, t)))), table)),
      h("p", {}, h("button", {type: "button", onclick: () => {
        const n = state.sensors.length + 1;
        state.sensors.push({id: "h" + n, x: "", y: "", z: "", ch: n}); rows(); refOptions(); changed();
      }}, "Add a sensor")),
      field("Reference sensor", refSel), field("Sound recorder", F.recName), field("Channels in the sound files", F.nch),
      sketch),
    card(h("h3", {}, "Recording"),
      field("How video and sound are lined up", F.sync), offsetField, toneField,
      h("div", {cls: "row"}, h("label", {}, F.perRec, " Each video file has its own sound file (the recordings stop and start again)")),
      field("Calibration sound", F.source)),
    card(h("h3", {}, "Moved or re-mounted?"),
      h("div", {cls: "row"}, h("label", {}, F.moved, " Yes, the camera or hydrophones were moved or re-mounted on"), F.movedOn),
      h("p", {cls: "muted small"}, "Tick this if they were moved, or taken off and put back, since the last calibration. A changed position is then expected and does not by itself make the result provisional. The clicker must be recorded after that date.")),
    card(problems, h("div", {cls: "row"}, act("Save this rig", async () => {
      const r = await api("/api/rig/save", {id: cid, rig: build(), camera_key: camera});
      if (!r.ok) { problems.replaceChildren(h("div", {cls: "warnbox"}, h("ul", {}, r.problems.map(p => h("li", {}, p))))); return; }
      go(`#c/${cid}/recordings`);
    }, {cls: "primary"}), h("a", {href: `#c/${cid}/recordings`}, "Cancel")))];
}

function drawSketch(box, state) {
  const pts = state.sensors.map(x => ({id: x.id, p: ["x", "y", "z"].map(a => parseFloat(x[a])), ref: x.id === state.reference}))
    .filter(x => x.p.every(Number.isFinite));
  const mean = [0, 1, 2].map(k => pts.length ? pts.reduce((a, q) => a + q.p[k], 0) / pts.length : 0);
  const span = Math.max(5, ...pts.map(q => Math.max(...q.p.map((v, k) => Math.abs(v - mean[k])))));
  const view = (title, h1, v1, arrow) => {
    const X = q => 110 + (q.p[h1] - mean[h1]) / span * 75, Y = q => 115 - (q.p[v1] - mean[v1]) / span * 75;
    const cam = arrow === "up" ? [s("line", {cls: "cam", x1: 110, y1: 115, x2: 110, y2: 48}), s("path", {cls: "cam", d: "M110 38 l-6 12 h12 z"})]
      : arrow === "right" ? [s("line", {cls: "cam", x1: 110, y1: 115, x2: 178, y2: 115}), s("path", {cls: "cam", d: "M188 115 l-12 -6 v12 z"})]
      : [s("circle", {cls: "cam", cx: 110, cy: 115, r: 4})];
    return s("svg", {viewBox: "0 0 220 220", role: "img", "aria-label": title},
      s("line", {cls: "axis", x1: 10, y1: 115, x2: 210, y2: 115}), s("line", {cls: "axis", x1: 110, y1: 25, x2: 110, y2: 205}),
      s("text", {x: 8, y: 16}, title), cam,
      pts.map(q => [s("circle", {cls: q.ref ? "ref" : "sensor", cx: X(q), cy: Y(q), r: 6}), s("text", {x: X(q) + 8, y: Y(q) - 6}, q.id)]));
  };
  box.replaceChildren(view("From behind (x right, y up)", 0, 1, "into"), view("From above (z = camera view)", 0, 2, "up"),
    view("From the left side (z →)", 2, 1, "right"),
    h("p", {cls: "muted small"}, "Green: where the camera looks. Red: reference sensor."));
}

// ---------------------------------------------------------------- AI settings
async function viewAI(cid, refresh) {
  const mine = renderId;
  const d = await api("/api/ai" + (refresh ? "?refresh=1" : ""));
  if (mine !== renderId) return;
  const choice = d.choice;
  const mode = typeof choice === "string" ? choice : "choose";
  const radio = (v, text) => h("label", {style: "display:block"}, h("input", {type: "radio", name: "mode", value: v, checked: mode === v, onchange: update}), " ", text);
  const toolSel = h("select", {onchange: () => fill()}, d.harnesses.map(x => h("option", {value: x.id, selected: choice.harness === x.id}, x.label)));
  const model = h("input", {type: "text", list: "models", placeholder: "default"});
  const models = h("datalist", {id: "models"});
  const effort = h("select", {});
  const command = h("input", {type: "text", value: d.command, size: 60, placeholder: "my-agent --images {images_dir} --prompt {prompt_file} --out {out_csv}"});
  const commandField = h("div", {cls: "field"}, h("label", {}, "Command"), command,
    h("span", {cls: "muted small"}, "Placeholders: {prompt_file} {images_dir} {out_csv} {model} {effort}"));
  const toolState = h("p", {cls: "muted"});
  const chooser = card(
    h("div", {cls: "field"}, h("label", {}, "AI tool"), toolSel), toolState,
    h("div", {cls: "field"}, h("label", {}, "Model"), model, models),
    h("div", {cls: "field"}, h("label", {}, "Effort"), effort), commandField);
  function fill() {
    const t = d.harnesses.find(x => x.id === toolSel.value);
    toolState.textContent = t.message;
    models.replaceChildren(...(t.models || []).map(m => h("option", {value: m})));
    model.value = choice.harness === t.id ? (choice.model || "") : "";
    model.placeholder = t.default_model || "default";
    const efforts = (t.model_efforts || {})[model.value || t.default_model] || t.efforts || [];
    effort.replaceChildren(h("option", {value: ""}, t.default_effort ? `default (${t.default_effort})` : "default"),
      ...efforts.map(e => h("option", {value: e, selected: choice.harness === t.id && choice.effort === e}, e)));
    commandField.hidden = t.id !== "command";
  }
  const selected = () => document.querySelector('input[name="mode"]:checked').value;
  const value = () => selected() === "choose" ? {harness: toolSel.value, model: model.value.trim() || null, effort: effort.value || null} : selected();
  const cmd = () => selected() === "choose" && toolSel.value === "command" ? command.value : null;
  function update() { chooser.hidden = selected() !== "choose"; }
  const result = h("p", {});
  const send = h("input", {type: "checkbox"});
  page(h("h1", {}, "AI pre-marking"),
    card(h("p", {}, "An AI tool can suggest where the clicker is in each picture before your review. You always check and confirm; the AI never decides. It is optional."),
      h("h3", {}, "Found on this computer"),
      d.harnesses.filter(x => x.id !== "command").map(x => h("div", {}, badge(x.ready ? "ready" : "not ready", x.ready ? "good" : "plain"), " ", x.message)),
      h("p", {cls: "muted"}, d.default_message),
      h("button", {type: "button", cls: "link", onclick: () => { page(h("p", {}, "Checking…")); viewAI(cid, true).catch(showError); }}, "Check again")),
    card(radio("default", "Automatic (recommended): Codex with its newest Terra model, else Claude Code with Haiku, else mark by hand"),
      radio("choose", "Choose the tool and model"), radio("off", "Off: I mark every picture myself")),
    chooser,
    card(h("div", {cls: "row"},
        act("Save", async () => {
          const r = await api("/api/ai", {choice: value(), command: cmd(), id: cid || null});
          result.textContent = r.message;
        }, {cls: "primary"}),
        act("Test", async () => {
          result.textContent = "Testing…";
          const r = await api("/api/ai/test", {choice: value(), command: cmd(), send: send.checked});
          result.replaceChildren(badge(r.ok ? "OK" : "Not working", r.ok ? "good" : "bad"), " " + r.message);
        }),
        h("label", {}, send, " also send a tiny test message (uses a few AI tokens)"),
        h("a", {href: cid ? `#c/${cid}/run` : "#home"}, "Back")), result));
  fill(); update();
}

// ---------------------------------------------------------------- setup check
async function viewSetup(refresh) {
  const mine = renderId;
  page(h("h1", {}, "Setup check"), card(h("p", {}, h("span", {cls: "spinner"}), " Checking what is installed…")));
  const d = await api("/api/setup" + (refresh ? "?refresh=1" : ""));
  if (mine !== renderId) return;
  const results = h("input", {type: "text", value: d.results_dir, size: 60});
  page(h("h1", {}, "Setup check"),
    card(h("p", {}, d.ok ? "Everything the program needs is installed." : "Some things are missing. The person who installs software on this computer can fix them with the commands below, then press 'Check again'."),
      h("p", {cls: "muted small"}, `Operating system: ${d.os} · program folder: ${d.repo}`)),
    d.checks.map(c => h("div", {cls: "card " + (c.ok ? "good" : c.required ? "bad" : "borderline")},
      h("div", {cls: "row"}, h("b", {cls: "grow"}, c.name), badge(c.ok ? "OK" : c.required ? "Missing" : "Optional", c.ok ? "good" : c.required ? "bad" : "borderline")),
      h("div", {}, c.message),
      c.command ? [h("code", {cls: "cmd"}, c.command), h("button", {type: "button", onclick: ev => copyText(c.command, ev.target)}, "Copy command")] : null,
      c.url ? h("div", {}, h("a", {href: c.url, target: "_blank", rel: "noopener noreferrer"}, "How to install")) : null)),
    card(h("h3", {}, "Where results are saved"),
      h("p", {cls: "muted small"}, "Calibrations can take many GB. Never choose a folder inside your recordings."),
      h("div", {cls: "row"}, results, act("Save", async () => { await api("/api/config", {results_dir: results.value}); route(); }))),
    h("p", {}, h("button", {type: "button", onclick: () => viewSetup(true).catch(showError)}, "Check again"), " ", h("a", {href: "#home"}, "Back to Home")));
}

// ---------------------------------------------------------------- router
async function route() {
  renderId += 1;
  stopPolling();
  const [view, a, b] = location.hash.replace(/^#/, "").split("/");
  if (view !== "c") side.hidden = true;
  try {
    if (view === "new") await viewChoose(null);
    else if (view === "add") await viewChoose(a);
    else if (view === "c") await viewCampaign(a, b);
    else if (view === "rig") await viewRig(a, location.hash.replace(/^#/, "").split("/").slice(2).join("/"));
    else if (view === "ai") await viewAI(a);
    else if (view === "setup") await viewSetup();
    else await viewHome();
  } catch (e) { showError(e); }
}
window.addEventListener("hashchange", () => {
  if (ui.fresh) ui.fresh = false; else ui.notice = "";
  clearError(); window.scrollTo(0, 0); route();
});
document.getElementById("quit").addEventListener("click", async () => {
  if (!confirm("Close the Calibration Assistant? A calculation that is running goes on by itself.")) return;
  try { await api("/api/quit", {}); } catch (e) { showError(e); return; }
  renderId += 1; stopPolling(); side.hidden = true;
  page(card(h("p", {}, "The program has stopped. You can close this tab.")));
});
route();
