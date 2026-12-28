// A new simulation: the study, the device, the settings, and a check of all three before it runs.
// The texts of the device and of the settings are the truth; the forms only change values in them.
import { h, fill, api, seconds, elementTable } from "/static/common.js";
import * as T from "/static/tasktext.js";
import * as N from "/static/names.js";

const UNITS = { Ec: "GHz", Ej: "GHz", Ej_max: "GHz", f: "GHz", g: "GHz", kappa_int: "GHz", kappa_ext: "GHz", rabi_per_amp: "GHz", T1: "ns", Tphi: "ns", flux_offset: "Phi0" };

export function newPage(main, go, query) {
  let studies = [], twins = [], info = { scqo: [] }, stopped = false, timer = null, asked = 0;
  const s = { study: null, example: "", task: "", device: null, own: null, summary: null, links: {}, check: null, moved: false, dropped: [], names: null, sample: null, measured: null, based: null };
  const view = { device: "form", task: "form" };
  const box = { study: h("div", { class: "body" }), device: h("div"), measured: h("div"), task: h("div"), side: h("div", { class: "side" }) };
  const title = h("input", { placeholder: "what this one is for" }), note = h("textarea", { rows: 2 }), by = h("input", { value: localStorage.getItem("scq_by") || "" });
  const verdict = h("div"), levels = h("div"), run = h("button", { class: "primary go", disabled: true, onclick: submit }, "Run");
  const rest = h("div", { hidden: true }, box.device, box.measured, box.task);
  fill(main, h("h1", {}, "New simulation"), h("div", { class: "columns" }, h("div", {}, h("section", { class: "step" }, h("header", {}, h("h2", {}, "1. What to compute")), box.study), rest), box.side));

  // ---- start ----
  async function init() {
    try {
      [studies, twins, info] = await Promise.all([api("/studies"), api("/twins"), api("/info")]);
      if (stopped) return;
      drawStudies();
      if (query.get("explored") && sessionStorage.getItem("scq_carry")) box.study.append(h("p", { class: "good", style: "margin: 10px 0 0" }, "The device of your exploration is ready. Pick what to compute with it."));
      if (query.get("simulation")) {
        await start({ simulation: query.get("simulation") });
        s.based = query.get("simulation");
        if (query.get("latest") && s.sample) await getLatest();
      } else if (query.get("explored") && sessionStorage.getItem("scq_carry")) s.carry = JSON.parse(sessionStorage.getItem("scq_carry"));
      else if (query.get("study")) await pickStudy(query.get("study"));
    } catch (err) { fill(box.study, h("div", { class: "error" }, err.message)); }
  }
  const meta = () => studies.find((x) => x.name === s.study);

  function drawStudies() {
    fill(box.study, h("div", { class: "studies" }, studies.map((x) => h("button", { class: "study" + (x.name === s.study ? " on" : ""), "aria-pressed": x.name === s.study ? "true" : "false", onclick: () => pickStudy(x.name) },
      h("b", {}, x.title), h("span", {}, x.question), h("span", {}, "Needs " + x.needs)))));
  }
  const pickStudy = (name) => start({ study: name, example: studies.find((x) => x.name === name).examples[0].name }, true);

  /** Load a starting point. A twin that was chosen stays chosen, with the new task fitted to it. */
  async function start(q, keep = false) {
    const x = await api("/start?" + new URLSearchParams(q));
    if (stopped) return;
    const twin = s.carry ? { device: { ...s.carry.device, text: s.carry.device.text || "", carried: true }, summary: s.carry.summary } : keep && s.device && s.device.kind === "twin" ? { device: s.device, summary: s.full } : null;
    Object.assign(s, { study: x.study, example: q.example || "", task: x.task, own: { device: x.device, query: q }, device: x.device, full: x.summary, summary: x.summary, links: N.links(x.task, x.summary), moved: false, dropped: [], measured: null,
      based: q.simulation || null, sample: x.sample || null, setup: x.setup || null, names: x.sample ? { simulation: q.simulation } : null });
    if (x.title && !title.value) title.value = x.title;
    if (twin) useDevice(twin.device, twin.summary);
    if (s.carry) await takeCarry();
    rest.hidden = false;
    drawStudies(); drawDevice(); drawMeasured(); drawTask(); drawSide(); check();
  }

  /** The device and the biases of an exploration, in the settings of the chosen study. */
  async function takeCarry() {
    const c = s.carry, reached = new Set(N.modelled(s.task));
    if (c.device.kind === "twin") Object.assign(s.device, { text: (await api("/twin?" + new URLSearchParams({ path: c.device.path, version: c.device.version }))).text });
    if (c.device.names) Object.assign(s, { names: c.device.names, sample: c.sample });
    const at = T.sections(c.task).find((x) => x.name === "at"), own = T.sections(s.task).some((x) => x.name === "idle" && x.on);
    for (const e of own || !at ? [] : at.entries) {
      const l = s.full.controls.find((x) => x.name === e.key);
      if (l ? l.reach.some((y) => reached.has(y)) : reached.has(e.key)) s.task = T.setKey(s.task, "at", e.key, e.value);
    }
  }

  /** Take another device and put its elements into the settings. */
  function useDevice(device, summary) {
    const names = N.modelled(s.task), known = names.every((n) => s.full.elements.some((e) => e.name === n));
    const map = known ? N.match(names, s.full, summary) : null;
    if (map) { const r = N.substitute(s.task, s.links, map, summary); s.task = r.text; s.links = r.links; }
    // a value measured on another chip says nothing about this one
    const same = known && summary.chip === s.full.chip;
    if (!same) s.dropped = [];
    for (const name of same ? [] : meta().measured) {
      const p = T.sections(s.task).find((x) => x.name === name && x.on);
      if (p) { s.task = T.setSectionOn(s.task, p.line, false); s.dropped.push(name); }
    }
    const t = twins.find((x) => x.path === device.path);
    Object.assign(s, { device, full: summary, summary, moved: s.moved || !same, sample: t && t.scqo || null, names: t && t.scqo ? { twin: t.path } : null });
    if (!same) s.measured = null;
  }

  // ---- 2. device ----
  const label = (d) => d.kind === "simulation" ? "the device of the earlier simulation" : d.from || "typed in";
  function drawDevice() {
    const d = s.device, isTwin = d.kind === "twin", fixed = d.kind !== "text";
    const src = h("select", { "aria-label": "device", onchange: async (e) => {
      const v = e.target.value;
      s.carry = null;
      if (v === "own") await start(s.own.query);
      else await pickTwin(v, twins.find((t) => t.path === v).head);
    } }, s.carry ? h("option", { value: "carry" }, "from the exploration") : null, h("option", { value: "own" }, s.own.device.kind === "simulation" ? "from the earlier simulation" : "from the example: " + s.own.device.from.split("/").pop()),
      twins.map((t) => h("option", { value: t.path, title: t.path, disabled: !!t.error }, t.error ? `${t.path} (cannot be read)` : `twin ${t.chip} (${t.path.split(/[\\/]/).slice(-3).join("/")})`)));
    src.value = s.carry ? "carry" : isTwin ? d.path : "own";
    const t = isTwin ? twins.find((x) => x.path === d.path) : null;
    const version = t ? h("select", { "aria-label": "version", onchange: (e) => pickTwin(d.path, e.target.value) }, t.versions.map((v) => h("option", { value: v.id, title: v.notes }, v.id + (v.created ? ", " + v.created.slice(0, 10) : "") + (v.id === t.head ? " (current)" : "")))) : null;
    if (version) version.value = d.version;
    const body = h("div", { class: "body" });
    fill(box.device, h("section", { class: "step" }, h("header", {}, h("h2", {}, "2. Device"), src, version, h("span", { class: "grow" }), toggle("device", drawDevice)), body));
    if (!twins.length) body.append(h("p", { class: "muted", style: "margin-top: 0" }, "To compute with the parameters of a real chip, list its twin in the configuration of this server."));
    const old = d.kind === "simulation" ? twins.find((x) => x.path === d.from.from && d.from.source === "twin" && x.head !== d.from.version) : null;
    if (old) body.append(h("p", { class: "warning", style: "margin-top: 0" }, `That simulation used ${d.from.version} of its twin, which is now at ${old.head}. `, h("button", { class: "link", onclick: () => pickTwin(old.path, old.head) }, "Use " + old.head)));
    if (fixed) body.append(h("p", { style: "margin-top: 0" }, h("span", { class: "muted" }, isTwin ? "These values are used as they are, with their uncertainties. " : "Unchanged from the earlier simulation. "),
      h("button", { class: "link", onclick: () => { s.device = { kind: "text", text: d.text, from: isTwin ? `${d.path} ${d.version}` : "simulation " + d.id }; drawDevice(); check(); } }, "Change values")));
    else if (d.from) body.append(h("p", { class: "muted", style: "margin-top: 0" }, "Starts from " + d.from + ". Change any value."));
    body.append(view.device === "text" ? editor(d.text, fixed, (v) => { d.text = v; check(); }) : h("div", {}, form(d.text, { fixed, design: true, change: (v, again) => { d.text = v; if (again) drawDevice(); check(); } })));
  }
  async function pickTwin(path, version) {
    try {
      const x = await api("/twin?" + new URLSearchParams({ path, version }));
      if (s.device.kind === "twin" && s.device.path === path) Object.assign(s, { device: { ...s.device, version, text: x.text }, full: x.summary, summary: x.summary });
      else useDevice({ kind: "twin", path, version, text: x.text }, x.summary);
      redraw();
    } catch (err) { alert(err.message); drawDevice(); }
  }
  const redraw = () => { drawDevice(); drawMeasured(); drawTask(); check(); };

  // ---- 3. measured values ----
  let setups = null, offer = null;
  const wanted = () => s.sample && info.scqo.length > 0;
  function drawMeasured() {
    offer = null;
    if (!wanted()) { setups = null; return fill(box.measured); }
    const line = h("div", { class: "bar", style: "margin: 0" }, h("span", { class: "muted" }, "Looking for " + s.sample + "..."));
    fill(box.measured, h("section", { class: "step" }, h("header", {}, h("h2", {}, "3. Measured values"), h("span", { class: "muted" }, "optional")), h("div", { class: "body" }, line, h("div", { id: "offer" }))));
    const sample = s.sample;
    setups = api("/setups?" + new URLSearchParams({ sample })).then((x) => {
      if (stopped || s.sample !== sample) return null;
      if (!x.setups.length) { fill(line, h("span", { class: "muted" }, x.errors.join(". ") || "SCQO has no setup of " + sample + ".")); return null; }
      const pick = h("select", { "aria-label": "setup" }, x.setups.map((y, i) => h("option", { value: i }, `${y.source}: ${sample}, ${y.cooldown}${y.active ? "" : " (ended)"}, ${y.setup}${y.latest_run_at ? ", last run " + y.latest_run_at.slice(0, 16).replace("T", " ") : ", no runs"}`)));
      // the setup of the simulation this starts from, else the one taken last time, else the first: the last one that ran
      const last = s.setup || JSON.parse(localStorage.getItem("scq_setup " + sample) || "null");
      const at = last ? x.setups.findIndex((y) => ["source", "cooldown", "setup"].every((k) => y[k] === last[k])) : -1;
      pick.value = Math.max(0, at);
      fill(line, pick, h("button", { onclick: getLatest }, "Get the latest values"), x.errors.length ? h("span", { class: "muted" }, x.errors.join(". ")) : null);
      return { list: x.setups, pick };
    }, (err) => { fill(line, h("span", { class: "muted" }, err.message)); return null; });
  }
  async function getLatest() {
    const into = document.getElementById("offer"), x = await setups;
    if (!x || !into) return;
    fill(into, h("p", { class: "muted" }, "Reading..."));
    const from = x.list[x.pick.value];
    localStorage.setItem("scq_setup " + s.sample, JSON.stringify({ source: from.source, cooldown: from.cooldown, setup: from.setup }));
    try { offer = await api("/measured", { ...request(), names: s.names, from }); } catch (err) { return fill(into, h("div", { class: "error", style: "margin-top: 8px" }, err.message)); }
    if (!stopped) drawOffer(into);
  }
  const show = (v, unit) => v === null || v === undefined ? "" : typeof v !== "number" ? String(v) : unit === "V" ? v.toFixed(5) : v.toFixed(6);
  const step = (r) => typeof r.now !== "number" || r.new === null ? "" : r.now === r.new ? "same" : ((d) => (d > 0 ? "+" : "") + (r.unit === "V" ? (1e3 * d).toFixed(2) + " mV" : (1e3 * d).toFixed(3) + " MHz"))(r.new - r.now);
  function drawOffer(into) {
    const run = (id) => id ? h("a", { href: `${offer.url.replace(/\/$/, "")}/run/${id}`, target: "_blank", title: id }, id.slice(4, 6) + "-" + id.slice(6, 8) + " " + id.slice(9, 11) + ":" + id.slice(11, 13)) : null;
    const already = offer.rows.filter((r) => r.use === "yes" && r.now === r.new);
    const rows = offer.rows.filter((r) => !already.includes(r)).map((r) => ({ r, tick: h("input", { type: "checkbox", checked: r.use === "yes", disabled: r.use === "no" || r.new === null, "aria-label": r.section + " " + r.key, onchange: count }) }));
    const go = h("button", { class: "primary", onclick: () => {
      const used = rows.filter((x) => x.tick.checked).map((x) => x.r);
      for (const r of used) s.task = T.setKey(s.task, r.section, r.key, String(r.new));
      s.measured = { source: offer.source, url: offer.url, values: offer.values, used: [...already, ...used] };
      s.dropped = s.dropped.filter((n) => !used.some((r) => r.section === n));
      fill(into, h("p", { class: "good", style: "margin: 8px 0 0" }, `${used.length} value${used.length === 1 ? "" : "s"} put into the settings, read ${offer.values.read_at.slice(0, 16).replace("T", " ")}.`));
      drawTask(); check();
    } });
    function count() { const n = rows.filter((x) => x.tick.checked).length; go.textContent = n ? `Put ${n} value${n === 1 ? "" : "s"} into the settings` : "Nothing to change"; go.disabled = !n; }
    const same = already.length ? h("p", { class: "muted" }, `Already as measured: ${already.map((r) => r.key).join(", ")}.`) : null;
    if (!rows.length) {
      s.measured = { source: offer.source, url: offer.url, values: offer.values, used: already };
      return fill(into, h("p", { class: "good", style: "margin: 8px 0 0" }, already.length ? "The settings already have the latest values." : "SCQO has nothing for these settings."), same);
    }
    fill(into, h("table", { style: "margin: 8px 0" }, h("thead", {}, h("tr", {}, ["", "setting", "now", "measured", "change", "run", ""].map((x) => h("th", {}, x)))),
      h("tbody", {}, rows.map(({ r, tick }) => h("tr", {}, h("td", {}, tick), h("td", {}, h("span", { class: "muted" }, r.section + " "), r.key), h("td", { class: "num" }, show(r.now, r.unit)),
        h("td", { class: "num" }, show(r.new, r.unit), r.new === null ? "" : " " + r.unit), h("td", { class: "num" }, step(r)), h("td", { class: "num" }, run(r.run)),
        h("td", { class: "muted" }, r.note, (r.others || []).map((o) => h("div", {}, `Not used: ${o.field} ${(o.value * 1e-9).toFixed(6)}. ${o.note}`))))))),
      same, h("p", { class: "muted" }, "Only values that a run measured with every flux line where it stands now are used; the newest one counts."), go);
    count();
  }

  // ---- 4. settings ----
  function drawTask() {
    const ex = meta().examples, body = h("div", { class: "body" });
    const pick = ex.length > 1 || !s.example ? h("select", { "aria-label": "start from", onchange: (e) => e.target.value && start({ study: s.study, example: e.target.value }, true) },
      s.example ? null : h("option", { value: "" }, "from the earlier simulation"), ex.map((x) => h("option", { value: x.name, title: x.about }, "from " + x.name))) : null;
    if (pick) pick.value = s.example;
    fill(box.task, h("section", { class: "step" }, h("header", {}, h("h2", {}, (wanted() ? "4" : "3") + ". Settings"), pick, h("span", { class: "grow" }), toggle("task", drawTask)), body));
    const about = (ex.find((x) => x.name === s.example) || {}).about;
    if (about) body.append(h("p", { class: "muted", style: "margin-top: 0" }, about));
    if (s.moved) body.append(h("p", { class: "warning", style: "margin-top: 0" }, (s.measured ? "Bias and frequency are the measured ones where you took them; everything else is still from the example: check the ranges." :
      "The elements were fitted to the device you chose, but the numbers are still those of the example: check bias, frequencies and ranges.") +
      (s.dropped.length ? ` Switched off, because it holds values measured on the other device: ${s.dropped.join(", ")}.` : "")));
    const chosen = N.modelled(s.task);
    body.append(h("div", { class: "group" }, h("div", { class: "name" }, "Elements"), h("div", { class: "elements" }, chosen.map((n) => {
      const there = s.full.elements.some((e) => e.name === n);
      return h("label", {}, h("select", { class: there ? "" : "missing", onchange: (e) => { const r = N.choose(s.task, s.links, n, e.target.value, s.full); s.task = r.text; s.links = r.links; drawTask(); check(); } },
        there ? null : h("option", { value: n, selected: true }, n + " (not in this device)"), s.full.elements.map((e) => h("option", { value: e.name, selected: e.name === n }, optionText(e)))));
    }))));
    body.append(view.task === "text" ? editor(s.task, false, (v) => { s.task = v; check(); }, () => drawTask()) : form(s.task, { change: (v, again) => { s.task = v; if (again) drawTask(); check(); } }));
  }
  const optionText = (e) => e.name + (e.f01 !== undefined ? `  ${e.f01.toFixed(3)} GHz${e.type === "tunable_transmon" ? " at 0 V" : ""}` : e.f !== undefined ? `  ${e.f.toFixed(3)} GHz` : "");

  const toggle = (which, draw) => h("span", { class: "switch" }, ["form", "text"].map((v) => h("button", { class: view[which] === v ? "on" : "", "aria-pressed": view[which] === v ? "true" : "false", onclick: () => { view[which] = v; draw(); } }, v === "form" ? "Form" : "Text")));
  function editor(text, fixed, change, leave) {
    const e = h("textarea", { class: "code", rows: Math.min(34, text.split("\n").length + 1), spellcheck: "false", readonly: fixed, oninput: () => change(e.value), onchange: leave });
    e.value = text;
    return e;
  }

  // ---- the form of a text ----
  function form(text, { change, fixed = false, design = false }) {
    let now = text;
    const set = (v, again = false) => { now = v; change(v, again); };
    const parts = T.sections(text), out = [], many = parts.filter((p) => p.name.startsWith("elements.")).length > 4;
    for (const p of parts) {
      if (!p.entries.length && !p.array && (p.name === "" || design)) continue;
      const rows = p.entries.map((e) => field(e, p));
      const tools = fixed ? null : [p.on ? null : h("button", { class: "link", onclick: () => set(T.setSectionOn(now, p.line, true), true) }, "use this"),
        p.array && p.on ? [h("button", { class: "link", onclick: () => set(T.duplicate(now, p.line), true) }, "add another"), h("button", { class: "link", onclick: () => set(T.removeSection(now, p.line), true) }, "remove")] : null];
      const name = design ? p.name.replace(/^(elements|couplings|controls)\./, "") : p.name + (p.array ? ` ${p.index}` : "");
      if (design && p.name !== "chip") {
        const e = s.full.elements.find((x) => "elements." + x.name === p.name), sort = p.name.split(".")[0].replace(/s$/, "");
        out.push(h("details", { class: "group", open: !many }, h("summary", {}, name + " ", h("span", { class: "muted" }, e ? optionText(e).slice(e.name.length) : sort)), h("div", {}, rows)));
      } else out.push(h("div", { class: "group" + (p.on ? "" : " off") }, h("div", { class: "name" }, name, h("span", { class: "muted" }, [p.comment, ...(p.name ? p.comments : [])].filter(Boolean).join(" ")), tools), p.on ? rows : null));
    }
    return h("div", {}, out);

    function field(e, p) {
      const line = e.line, put = (raw) => { const it = e.last !== e.line; set(T.setValue(now, line, raw), it); };
      const unit = design ? UNITS[e.key] || (p.name.endsWith(".M") ? "Phi0/V" : "") : "";
      return h("div", { class: "field" + (e.on ? "" : " off") }, h("label", {}, e.key),
        h("div", { class: "input" }, e.on ? input(e, put, fixed) : h("button", { class: "link", disabled: fixed, onclick: () => set(T.setOn(now, line, true), true) }, "use this"), unit ? h("small", {}, unit) : null),
        h("span", { class: "muted" }, e.on ? e.comment : [e.value, e.comment].filter(Boolean).join("  ")));
    }
  }

  function input(e, put, fixed) {
    const v = e.value, k = T.kind(v), name = e.key;
    const plain = (x, f) => h("input", { value: x, disabled: fixed, "aria-label": name, spellcheck: "false", oninput: (ev) => f(ev.target.value.trim()) });
    if (k === "string") {
      const x = v.slice(1, -1), quoted = (y) => put(JSON.stringify(y));
      const same = T.choices(e.comment) || [s.full.elements, s.full.couplings, s.full.controls].map((l) => l.map((y) => y.name)).find((l) => l.includes(x));
      if (!same || fixed) return plain(x, quoted);
      return h("select", { "aria-label": name, onchange: (ev) => quoted(ev.target.value) }, [...new Set([x, ...same])].map((y) => h("option", { value: y, selected: y === x }, y)));
    }
    if (k === "bool") return h("input", { type: "checkbox", checked: v === "true", disabled: fixed, "aria-label": name, onchange: (ev) => put(String(ev.target.checked)) });
    if (k === "number") return plain(v, put);
    if (k === "axis" || k === "belief") {
      const t = T.inline(v), one = (key) => { const i = t.findIndex((x) => x[0] === key); return i < 0 ? null : plain(t[i][1], (y) => { t[i][1] = y; put(T.inlineText(t)); }); };
      return k === "axis" ? [one("min"), h("small", {}, "to"), one("max"), h("small", {}, "points"), one("length")] : [one("value"), t.some((x) => x[0] === "sigma") ? [h("small", {}, "+/-"), one("sigma")] : null];
    }
    if (k === "range") {
      const t = T.inline(v), i = t.findIndex((x) => x[0] === "range"), ends = t[i][1].slice(1, -1).split(",").map((x) => x.trim());
      const one = (j) => plain(ends[j], (y) => { ends[j] = y; t[i][1] = `[${ends.join(", ")}]`; put(T.inlineText(t)); });
      return [one(0), h("small", {}, "to"), one(1)];
    }
    return plain(v, put);
  }

  // ---- check and run ----
  const request = () => {
    const d = s.device;
    return { study: s.study, task: s.task, device: d.kind === "text" ? { kind: "text", text: d.text, from: d.from, names: s.names || {} } : d.kind === "twin" ? { kind: "twin", path: d.path, version: d.version } : { kind: "simulation", id: d.id } };
  };
  function check() {
    clearTimeout(timer);
    run.disabled = true;
    timer = setTimeout(async () => {
      const mine = ++asked;
      try {
        const c = await api("/check", request());
        if (stopped || mine !== asked) return;
        if (c.device) s.summary = c.device;
        fill(verdict, c.ok ? h("div", { class: "good" }, "The settings are complete.") : h("div", { class: "error" }, h("b", {}, c.part === "device" ? "Device: " : "Settings: "), c.error));
        fill(levels, h("h2", { style: "margin-top: 14px" }, "Device at the operating point"), elementTable(s.summary, N.modelled(s.task)));
        run.disabled = !c.ok;
      } catch (err) { if (!stopped && mine === asked) fill(verdict, h("div", { class: "error" }, err.message)); }
    }, 350);
  }
  function drawSide() {
    const t = meta().seconds;
    fill(box.side, verdict, levels, h("label", { class: "line" }, "Title", title), h("label", { class: "line" }, "Note", note), h("label", { class: "line" }, "Your name", by), run,
      h("p", { class: "muted" }, t ? `Earlier runs of this kind took ${t[0] === t[1] ? seconds(t[0]) : seconds(t[0]) + " to " + seconds(t[1])}. The size of the sweep and of the model decides.` : "This kind has not run here yet. The bundled examples take seconds to a few minutes."));
  }
  async function submit() {
    run.disabled = true;
    localStorage.setItem("scq_by", by.value.trim());
    try { go("/simulation/" + (await api("/simulations", { ...request(), title: title.value, note: note.value, by: by.value, measured: s.measured, based_on: s.based })).id); }
    catch (err) { fill(verdict, h("div", { class: "error" }, err.message)); run.disabled = false; }
  }

  init();
  return () => { stopped = true; clearTimeout(timer); };
}
