// Moving a bias or a parameter and seeing at once what the model says, beside what was measured.
import { h, fill, api, shortNumber } from "/static/common.js";
import { panel, legend } from "/static/chart.js";
import { scaled, withError } from "/static/twin.js";

const NAMES = { f01: "f01", alpha: "anharmonicity", chi: "chi", f_r: "resonator", zz: "ZZ", g01: "direct exchange", f12: "f12" };
const small = (q) => ["chi", "zz", "alpha", "g01"].includes(q.split(" ")[0]);
const axisLabel = (q) => `${NAMES[q.split(" ")[0]] || q.split(" ")[0]} ${q.split(" ").slice(1).join(" ")} (${small(q) ? "MHz" : "GHz"})`;

export function explorePage(main, go, query) {
  let stopped = false, twins = [], devices = [], busy = false, again = false, timer = null;
  const s = { device: null, info: null, at: {}, ng: {}, changes: {}, axis: null, wide: false, shown: new Set() };
  const side = h("div", { class: "controls" }), out = h("div", { class: "stack" });
  fill(main, h("h1", {}, "Explore"), h("div", { class: "explore" }, side, out));
  const key = (d) => d.kind === "twin" ? d.path + " " + d.version : d.name;

  async function init() {
    [twins, devices] = await Promise.all([api("/twins"), api("/devices")]);
    if (stopped) return;
    const good = twins.filter((t) => !t.error), t = good.find((x) => x.path === query.get("path")) || good[0];
    s.device = t ? { kind: "twin", path: t.path, version: query.get("version") || t.head } : { kind: "device", name: devices[0].name };
    await pickDevice(s.device, query.get("subject"));
  }
  async function pickDevice(d, subject) {
    s.device = d;
    s.subjects = d.kind === "twin" ? (await api("/twin/view?" + new URLSearchParams({ path: d.path, version: d.version }))).subjects.map((x) => x.id) : devices.find((x) => x.name === d.name).subjects;
    await pickSubject(s.subjects.includes(subject) ? subject : s.subjects[0]);
  }
  async function pickSubject(id) {
    const x = await api("/explore/start", { device: s.device, subject: id });
    if (stopped) return;
    s.info = x;
    s.at = Object.fromEntries(x.lines.map((l) => [l.name, l.at]));
    s.ng = Object.fromEntries(x.ng.map((n) => [n.name, n.at]));
    s.changes = {};
    s.axis = x.lines.length ? { line: x.lines[0].name } : { ng: x.ng[0].name };
    s.wide = false;
    s.shown = new Set(x.measured.length ? x.measured.slice(0, 3) : x.asks.slice(0, 2));
    const q = { subject: id };
    if (s.device.kind === "twin") Object.assign(q, { path: s.device.path, version: s.device.version });
    history.replaceState({}, "", "/explore?" + new URLSearchParams(q));
    drawSide();
    ask();
  }

  // ---- what is asked ----
  const line = () => s.info.lines.find((l) => l.name === s.axis.line);
  function range() {
    if (s.axis.ng) return [0, 0.5];
    const l = line(), r = (!s.wide && l.measured) || l.full || l.measured || [l.at - 0.2, l.at + 0.2];
    return [Math.min(r[0], s.at[l.name]), Math.max(r[1], s.at[l.name])];
  }
  function request() {
    const [min, max] = range(), at = { ...s.at };
    for (const n of s.info.ng) if (!n.known || s.ng[n.name] !== n.at) at[n.name] = { ng: s.ng[n.name] };
    return { device: s.device, subject: s.info.id, at, asks: s.info.asks, changes: s.changes, axis: { ...s.axis, min, max, points: 121 } };
  }
  /** One request at a time; when something moved meanwhile, one more with the latest. */
  async function ask() {
    if (busy) { again = true; return; }
    busy = true;
    const r = request();
    try { const x = await api("/explore", r); if (!stopped) drawOut(x, r); } catch (err) { if (!stopped) fill(out, h("div", { class: "error" }, err.message)); }
    busy = false;
    if (again && !stopped) { again = false; ask(); }
  }

  // ---- controls ----
  function slider(name, value, min, max, unit, set, note, reset) {
    const step = (max - min) / 1000, num = h("input", { type: "number", step: "any", value: shortNumber(value, 7), "aria-label": name }), bar = h("input", { type: "range", min, max, step, value, "aria-label": name });
    const put = (v, from) => { if (!isFinite(v)) return; if (from !== num) num.value = shortNumber(v, 7); if (from !== bar) bar.value = v; set(v); ask(); if (back) back.hidden = v === reset; };
    bar.addEventListener("input", () => put(Number(bar.value), bar));
    num.addEventListener("input", () => num.value !== "" && put(Number(num.value), num));
    const back = reset === undefined ? null : h("button", { class: "link", hidden: value === reset, onclick: () => put(reset, null), title: "back to " + reset }, "reset");
    const e = h("div", { class: "slider" }, h("label", {}, name), num, h("small", {}, unit), back || h("span"), bar, note ? h("div", { class: "muted" }, note) : null);
    e.put = put;
    return e;
  }
  let bars = {};
  function drawSide() {
    const x = s.info, dev = h("select", { "aria-label": "device", onchange: (e) => { const [k, v] = [e.target.value.slice(0, 1), e.target.value.slice(1)]; run(pickDevice(k === "t" ? { kind: "twin", path: v, version: twins.find((t) => t.path === v).head } : { kind: "device", name: v })); } },
      h("optgroup", { label: "twins" }, twins.filter((t) => !t.error).map((t) => h("option", { value: "t" + t.path, title: t.path }, `${t.chip} (${t.path.split(/[\\/]/).slice(-2).join("/")})`))), h("optgroup", { label: "example devices" }, devices.map((d) => h("option", { value: "d" + d.name }, d.name))));
    dev.value = s.device.kind === "twin" ? "t" + s.device.path : "d" + s.device.name;
    const t = s.device.kind === "twin" ? twins.find((y) => y.path === s.device.path) : null;
    const ver = t ? h("select", { "aria-label": "version", onchange: (e) => run(pickDevice({ ...s.device, version: e.target.value }, x.id)) }, t.versions.map((y) => h("option", { value: y.id }, y.id + (y.id === t.head ? " (current)" : "")))) : null;
    if (ver) ver.value = s.device.version;
    const sub = h("select", { "aria-label": "what to look at", onchange: (e) => run(pickSubject(e.target.value)) }, s.subjects.map((id) => h("option", { value: id }, id.replace(" ", " and "))));
    sub.value = x.id;
    const against = h("select", { "aria-label": "axis", onchange: (e) => { const [k, v] = e.target.value.split(":"); s.axis = { [k]: v }; drawSide(); ask(); } }, x.lines.map((l) => h("option", { value: "line:" + l.name }, `bias ${l.name}`)), x.ng.map((n) => h("option", { value: "ng:" + n.name }, `ng of ${n.name}`)));
    against.value = s.axis.line ? "line:" + s.axis.line : "ng:" + s.axis.ng;
    const l = line(), both = l && l.measured && l.full;
    bars = {};
    const biases = x.lines.map((y) => { const r = y.full || y.measured || [y.at - 0.3, y.at + 0.3]; return bars[y.name] = slider(y.name, s.at[y.name], Math.min(r[0], y.at), Math.max(r[1], y.at), "V", (v) => { s.at[y.name] = v; }, null, y.at); });
    const ngs = x.ng.map((n) => bars["ng " + n.name] = slider("ng of " + n.name, s.ng[n.name], 0, 0.5, "", (v) => { s.ng[n.name] = v; }, n.known ? null : "not known; between 0 and 0.5", n.at));
    const params = x.movable.map((p) => slider(p.key, s.changes[p.key] ?? p.value, p.min, p.max, p.unit, (v) => { if (v === p.value) delete s.changes[p.key]; else s.changes[p.key] = v; changed(); }, p.sigma ? withError(p.value, p.sigma) : null, p.value));
    const undo = h("button", { class: "link", hidden: true, onclick: () => { for (const [i, p] of x.movable.entries()) if (p.key in s.changes) params[i].put(p.value, null); } }, "reset all");
    const changed = () => { undo.hidden = !Object.keys(s.changes).length; };
    changed();
    fill(side, h("label", { class: "line" }, "Device", dev), ver ? h("label", { class: "line" }, "Version", ver) : null, h("label", { class: "line" }, "Look at", sub),
      h("div", { class: "muted", style: "margin: 6px 0" }, x.fit ? `Model of the fit ${x.fit.name ? '"' + x.fit.name + '"' : x.fit.version}: ` : t && s.device.version !== "design" ? "Never calibrated on its own. Model: " : "Model: ", Object.entries(x.model).map(([k, v]) => k + " " + v).join(", ")),
      h("label", { class: "line" }, "Against", against), both ? h("label", { class: "check" }, h("input", { type: "checkbox", checked: s.wide, onchange: (e) => { s.wide = e.target.checked; ask(); } }), " the whole flux period, not only where it was measured") : null,
      h("h2", {}, "Bias"), biases, ngs.length ? [h("h2", {}, "Offset charge"), ngs] : null,
      h("h2", {}, "What if", " ", undo), h("div", { class: "muted" }, "Moving these does not change the twin."), params);
  }
  const run = (p) => p.catch((err) => { if (!stopped) fill(out, h("div", { class: "error" }, err.message)); });
  const moveTo = (v) => { const n = s.axis.line || "ng " + s.axis.ng, [a, b] = s.moving || range(); bars[n].put(Math.min(b, Math.max(a, Number(v.toPrecision(5)))), null); };

  // ---- answers ----
  function drawOut(x, r) {
    const now = s.axis.line ? s.at[s.axis.line] : s.ng[s.axis.ng], label = s.axis.line ? `${s.axis.line} (V)` : `ng of ${s.axis.ng}`, moved = !!x.before;
    const value = (v, q) => v === null ? "no name (crossing)" : small(q) ? scaled(v, "GHz") : v.toFixed(5) + " GHz";
    const tiles = h("div", { class: "tiles" }, x.asks.map((q, i) => h("button", { class: "tile pick" + (s.shown.has(q) ? " on" : ""), "aria-pressed": s.shown.has(q) ? "true" : "false", title: "show or hide its chart", onclick: () => { s.shown.has(q) ? s.shown.delete(q) : s.shown.add(q); drawOut(x, r); } },
      h("b", {}, value(x.here[i], q)), h("span", {}, `${NAMES[q.split(" ")[0]]} ${q.split(" ").slice(1).join(" ")}`), h("small", {}, moved && x.here[i] !== null && x.here_before[i] !== null ? Math.abs(x.here[i] - x.here_before[i]) < 1e-10 ? "same" : `${x.here[i] > x.here_before[i] ? "+" : ""}${scaled(x.here[i] - x.here_before[i], "GHz")}` : x.spread ? "+/- " + scaled(x.spread[i], "GHz") : ""))));
    const shown = x.asks.map((q, i) => [q, i]).filter(([q]) => s.shown.has(q)), onLine = s.axis.line ? x.records : [];
    const point = (p, y) => ({ x: p.at[s.axis.line] ?? 0, y, err: p.sigma, off: p.verdict === "off", title: `measured, ${p.file.slice(0, 15)}`, note: p.now === null ? "" : `predicted - measured: ${scaled(p.now - p.value, p.unit)}, ${((p.now - p.value) / p.sigma).toFixed(1)} x its error` });
    const curves = (i) => [{ name: moved ? "with your changes" : "model", values: x.curves[i], kind: "now" }, ...(moved ? [{ name: "as in the twin", values: x.before[i], kind: "before" }] : [])];
    const anyOff = onLine.some((p) => p.verdict === "off");
    const width = Math.round(Math.min(1000, Math.max(340, out.clientWidth || 760)));          // one unit is one pixel, so the text keeps its size
    const parts = shown.map(([q, i], n) => {
      const mine = onLine.filter((p) => p.question === q), k = small(q) ? 1e3 : 1, rest = mine.filter((p) => p.now !== null);
      const span = Math.max(...rest.map((p) => Math.abs(p.now - p.value)), 0);
      const last = n === shown.length - 1 && !rest.length;
      return h("div", {}, panel({ x: x.x, xLabel: last ? label : null, y: { label: axisLabel(q), scale: k }, curves: curves(i), points: mine.map((p) => point(p, p.value)), at: now, onAt: moveTo, key: false, height: 200, width }),
        rest.length ? panel({ x: x.x, xLabel: n === shown.length - 1 ? label : null, y: { label: `difference (${span < 1e-4 ? "kHz" : "MHz"})`, scale: span < 1e-4 ? 1e6 : 1e3 }, points: rest.map((p) => ({ ...point(p, p.now - p.value) })), at: now, onAt: moveTo, key: false, zero: true, height: 120, width }) : null);
    });
    const save = async () => { try { const c = await api("/explore/case", r); go("/simulation/" + (await api("/simulations", { study: c.study, task: c.task, device: c.device, title: `${s.info.id} against ${label}`, note: moved ? "With " + Object.entries(r.changes).map(([a, b]) => `${a} = ${shortNumber(b, 7)}`).join(", ") : "", by: localStorage.getItem("scq_by") || "" })).id); } catch (err) { alert(err.message); } };
    const carry = async () => { try { sessionStorage.setItem("scq_carry", JSON.stringify(await api("/explore/case", r))); go("/new?explored=1"); } catch (err) { alert(err.message); } };
    const measured = onLine.filter((p) => s.shown.has(p.question));
    fill(out, h("div", { class: "bar", style: "margin: 0" }, h("span", { class: "muted" }, s.axis.line ? `At ${s.axis.line} = ${now.toFixed(4)} V` : `At ng = ${now.toFixed(3)}`, moved ? ". The small numbers are the change your values make." : x.spread ? ". The small numbers are the version's uncertainty." : "."), h("span", { class: "grow" }),
      h("button", { onclick: carry }, "Take this device to a new simulation"), h("button", { onclick: save }, "Save as a simulation")), tiles,
      legend(curves(0), measured.map((p) => ({ off: p.verdict === "off" }))), parts,
      h("p", { class: "muted" }, "Click or drag in a chart to move the bias. ", s.axis.line && s.device.kind === "twin" ? s.info.n_records ? "Measurements are drawn where they were taken; the lower charts show prediction minus measurement, each at its own biases." : "Nothing was measured on this yet." : "", anyOff ? " A cross marks one that does not fit this version." : ""),
      measured.length ? h("details", {}, h("summary", {}, "Measurements as a table"), h("table", {}, h("thead", {}, h("tr", {}, ["", label, "measured", "error", "predicted", "difference", "from"].map((y) => h("th", {}, y)))), h("tbody", {}, measured.map((p) => h("tr", { class: p.verdict === "off" ? "offrow" : "" }, h("td", {}, p.question), h("td", { class: "num" }, (p.at[s.axis.line] ?? 0).toFixed(4)), h("td", { class: "num" }, value(p.value, p.question)), h("td", { class: "num" }, scaled(p.sigma, p.unit)), h("td", { class: "num" }, value(p.now, p.question)), h("td", { class: "num" }, p.now === null ? "" : scaled(p.now - p.value, p.unit)), h("td", { class: "muted", title: p.file }, p.file.slice(0, 15))))))) : null);
  }
  run(init());
  return () => { stopped = true; clearTimeout(timer); };
}
