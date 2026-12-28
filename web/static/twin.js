// A twin: how well one version describes its measurements, what it says about each parameter, and its history.
import { h, fill, api, shortNumber, when } from "/static/common.js";
import { strip } from "/static/chart.js";

const SMALL = new Set(["chi", "zz", "alpha", "kappa", "g01"]);
/** GHz as MHz or kHz, ns as us: the unit a difference is read in. */
export function scaled(v, unit) {
  if (v === null || v === undefined) return "";
  if (unit === "GHz") { const m = Math.abs(v) * 1e3; return m >= 0.1 || m === 0 ? (v * 1e3).toFixed(m >= 10 ? 1 : m >= 1 ? 2 : 3) + " MHz" : (v * 1e6).toFixed(2) + " kHz"; }
  if (unit === "ns") return (v / 1e3).toFixed(2) + " us";
  return shortNumber(v, 4) + (unit ? " " + unit : "");
}
/** A value to the second digit of its error. */
export const withError = (v, e) => { const d = Math.min(12, Math.max(0, 1 - Math.floor(Math.log10(e)))); return `${v.toFixed(d)} +/- ${e.toFixed(d)}`; };
const absolute = (v, unit, q) => v === null || v === undefined ? "" : unit === "GHz" && !SMALL.has(q.split(" ")[0]) ? v.toFixed(6) + " GHz" : scaled(v, unit);
const VERDICT = { fits: "fits", off: "does not fit", unsure: "not known well enough", unfitted: "never calibrated", none: "no prediction" };

export function twinPage(main, go, query) {
  let stopped = false, twins = [], view = null;
  const head = h("div"), body = h("div");
  fill(main, head, body);
  fill(body, h("p", { class: "muted" }, "Loading..."));

  async function init() {
    twins = await api("/twins");
    if (stopped) return;
    const good = twins.filter((t) => !t.error);
    if (!good.length) return fill(main, h("h1", {}, "Twins"), h("div", { class: "empty" }, twins.length ? twins.map((t) => h("div", { class: "error" }, t.path + ": " + t.error)) : "No twin is listed in the configuration of this server."));
    await show(query.get("path") || good[0].path, query.get("version"));
  }
  async function show(path, version) {
    fill(body, h("p", { class: "muted" }, "Comparing the twin with its measurements..."));
    const q = { path };
    if (version) q.version = version;
    try { view = await api("/twin/view?" + new URLSearchParams(q)); } catch (err) { return fill(body, h("div", { class: "error" }, err.message)); }
    if (stopped) return;
    history.replaceState({}, "", "/twins?" + new URLSearchParams({ path, version: view.version }));
    draw();
  }

  function draw() {
    const v = view, tw = h("select", { "aria-label": "twin", onchange: (e) => show(e.target.value) }, twins.map((t) => h("option", { value: t.path, disabled: !!t.error, title: t.path }, t.error ? t.path + " (cannot be read)" : t.chip + ", " + t.path.split(/[\\/]/).slice(-3).join("/"))));
    tw.value = v.path;
    const ver = h("select", { "aria-label": "version", onchange: (e) => show(v.path, e.target.value) }, [...v.versions].reverse().map((x) => h("option", { value: x.id }, x.id + (x.id === v.head ? " (current)" : ""))));
    ver.value = v.version;
    fill(head, h("div", { class: "head" }, h("h1", {}, v.chip), tw, ver, h("span", { class: "grow" }), h("a", { class: "button", href: "/explore?" + new URLSearchParams({ path: v.path, version: v.version }) }, "Explore this twin")),
      v.version !== v.head ? h("p", { class: "warning" }, `This is not the current version. The twin is at ${v.head}.`) : null);
    fill(body, h("div", { class: "stack", style: "margin-top: 12px" }, fit(v), parameters(v), past(v)));
  }

  // ---- how well it fits ----
  function fit(v) {
    const groups = new Map();
    for (const r of v.records) { if (!groups.has(r.question)) groups.set(r.question, []); groups.get(r.question).push(r); }
    const n = (list, x) => list.filter((r) => r.verdict === x).length, all = v.records, judged = n(all, "fits") + n(all, "off") + n(all, "unsure");
    const tile = (x, name, cls) => h("div", { class: "tile" }, h("b", { class: cls }, x), h("span", {}, name));
    const worst = (rs) => rs.filter((r) => r.pull !== null).reduce((a, r) => !a || Math.abs(r.pull) > Math.abs(a.pull) ? r : a, null);
    const rank = (rs) => (n(rs, "off") ? 0 : n(rs, "unsure") ? 1 : n(rs, "unfitted") ? 2 : n(rs, "none") === rs.length ? 4 : 3);
    const rows = [...groups].map(([q, rs]) => ({ q, rs, k: rank(rs), w: worst(rs) })).sort((a, b) => a.k - b.k || (b.w ? Math.abs(b.w.pull) : 0) - (a.w ? Math.abs(a.w.pull) : 0));
    const state = (rs) => ["off", "unsure", "unfitted", "none", "fits"].filter((x) => n(rs, x)).map((x) => h("div", { class: "state " + x }, n(rs, x) === rs.length ? (rs.length > 1 && x === "fits" ? "all fit" : VERDICT[x]) : n(rs, x) + " " + (x === "fits" ? (n(rs, x) > 1 ? "fit" : "fits") : x === "off" && n(rs, x) > 1 ? "do not fit" : VERDICT[x])));
    const subject = (q) => { const t = q.split(" ").slice(1); return (v.subjects.find((s) => s.id === t.join(" ")) || v.subjects.find((s) => t.some((e) => s.elements.includes(e)) && s.stage) || v.subjects.find((s) => t.some((e) => s.elements.includes(e))) || {}).id; };
    return h("section", {}, h("h2", {}, "How well it describes the measurements"),
      h("div", { class: "tiles" }, tile(`${n(all, "fits")} of ${judged}`, "measurements fit"), tile(n(all, "off"), "do not fit", n(all, "off") ? "bad" : ""), n(all, "unsure") ? tile(n(all, "unsure"), "not known well enough") : null,
        n(all, "unfitted") ? tile(n(all, "unfitted"), "of elements never calibrated") : null, n(all, "none") ? tile(n(all, "none"), "without a prediction") : null),
      h("table", { class: "fit" }, h("thead", {}, h("tr", {}, ["", "measured", "", "difference / error", "largest difference", ""].map((x) => h("th", {}, x)))), h("tbody", {}, rows.map(({ q, rs, w }) => {
        const more = h("tr", { hidden: true }, h("td", { colspan: 6 })), open = h("button", { class: "link", "aria-expanded": "false", onclick: () => { more.hidden = !more.hidden; open.setAttribute("aria-expanded", String(!more.hidden)); if (!more.hidden && !more.firstChild.firstChild) more.firstChild.append(list(rs)); } }, q);
        const id = subject(q);
        return [h("tr", {}, h("td", {}, open), h("td", { class: "num" }, rs.length), h("td", {}, state(rs)), h("td", {}, w && !n(rs, "unfitted") ? strip(rs.filter((r) => r.pull !== null).map((r) => r.pull), rs.filter((r) => r.pull !== null).map((r) => r.verdict === "off")) : null),
          h("td", { class: "num" }, w ? [scaled(w.predicted - w.value, w.unit), h("span", { class: "muted" }, `  ${Math.abs(w.pull) < 100 ? Math.abs(w.pull).toFixed(1) : Math.round(Math.abs(w.pull))} x its error`)] : ""),
          h("td", {}, id && w ? h("a", { href: "/explore?" + new URLSearchParams({ path: v.path, version: v.version, subject: id }) }, "explore") : null)), more];
      }))),
      h("p", { class: "muted" }, "Each measurement is compared in the model it was fitted with. It fits when prediction and measurement differ by less than 3 times the measurement's error (the band in the small charts). ",
        "One that the version was not fitted to must also be further off than the version's own uncertainty before it counts as not fitting."));
  }
  function list(rs) {
    // the biases that changed, the element's own first
    const names = rs[0].question.split(" ").slice(1), own = (l) => names.some((e) => l.startsWith(e + "_"));
    const lines = [...new Set(rs.flatMap((r) => Object.keys(r.at)))].filter((l) => new Set(rs.map((r) => JSON.stringify(r.at[l]))).size > 1).sort((a, b) => own(b) - own(a) || a.localeCompare(b));
    return h("table", {}, h("thead", {}, h("tr", {}, [...lines.map((l) => l + (typeof rs[0].at[l] === "number" ? " (V)" : "")), "measured", "error", "predicted", "difference", "x error", "", "from"].map((x) => h("th", {}, x)))),
      h("tbody", {}, [...rs].sort((a, b) => lines.length ? (a.at[lines[0]] ?? 0) - (b.at[lines[0]] ?? 0) : 0).map((r) => h("tr", { class: r.verdict === "off" ? "offrow" : "" }, lines.map((l) => h("td", { class: "num" }, typeof r.at[l] === "number" ? r.at[l].toFixed(4) : JSON.stringify(r.at[l] ?? ""))),
        h("td", { class: "num" }, absolute(r.value, r.unit, r.question)), h("td", { class: "num" }, scaled(r.sigma, r.unit)), h("td", { class: "num" }, absolute(r.predicted, r.unit, r.question)), h("td", { class: "num" }, r.predicted === null ? "" : scaled(r.predicted - r.value, r.unit)),
        h("td", { class: "num" }, r.pull === null ? "" : r.pull.toFixed(1)), h("td", {}, r.verdict === "none" ? r.problem : VERDICT[r.verdict], r.fitted ? null : r.verdict === "fits" || r.verdict === "off" || r.verdict === "unsure" ? h("span", { class: "muted" }, " (not used in the fit)") : null), h("td", { class: "muted", title: r.file }, r.file.slice(0, 15))))));
  }

  // ---- parameters ----
  function parameters(v) {
    const by = new Map();
    for (const p of v.parameters) { if (!by.has(p.of)) by.set(p.of, []); by.get(p.of).push(p); }
    const number = (p) => p.range ? `${shortNumber(p.range[0], 5)} to ${shortNumber(p.range[1], 5)}` : p.value === undefined ? "" : p.sigma ? withError(p.value, p.sigma) : shortNumber(p.value, 7);
    const known = (p) => p.fit ? `fitted in ${v.stages[p.fit - 1].version}${v.stages[p.fit - 1].name ? ", " + v.stages[p.fit - 1].name : ""}` : p.range ? "only a range" : p.sigma ? "design value" : "assumed exactly";
    return h("section", {}, h("h2", {}, "Parameters"), h("table", {}, h("thead", {}, h("tr", {}, ["", "", "value", "unit", "how it is known", "design value", "moved from the design by", "source"].map((x) => h("th", {}, x)))),
      h("tbody", {}, [...by].flatMap(([of, ps]) => ps.map((p, i) => h("tr", {}, h("td", {}, i ? "" : [h("b", {}, of), " ", h("span", { class: "muted" }, p.type.replace("_", " "))]), h("td", {}, p.name), h("td", { class: "num" }, number(p)), h("td", { class: "muted" }, p.unit),
        h("td", { class: p.fit ? "" : "muted" }, known(p)), h("td", { class: "num muted" }, v.version === "design" ? "" : number(p.design)), h("td", { class: "num" }, p.moved === null ? "" : [Math.abs(p.moved) > 3 ? h("b", {}, p.moved.toFixed(1)) : p.moved.toFixed(1), " sigma"]), h("td", { class: "muted" }, p.source)))))));
  }

  // ---- history ----
  function past(v) {
    return h("section", {}, h("h2", {}, "Fits behind this version"), v.stages.length ? h("table", {}, h("thead", {}, h("tr", {}, ["version", "fit", "model", "fitted", "measurements", "chi2 per degree of freedom"].map((x) => h("th", {}, x)))),
      h("tbody", {}, v.stages.map((s) => h("tr", {}, h("td", {}, s.version), h("td", {}, s.name), h("td", { class: "muted" }, s.model), h("td", {}, s.free.map((f) => s.locals.includes(f) ? f + " (this fit only)" : f).join(", ")), h("td", { class: "num" }, s.n_records), h("td", { class: "num" }, s.chi2_red === null ? "-" : s.chi2_red.toFixed(2)))))) : h("p", { class: "muted" }, "These are design values; nothing was fitted."),
      h("h2", { style: "margin-top: 16px" }, "Versions"), h("table", {}, h("tbody", {}, [...v.versions].reverse().map((x) => h("tr", {}, h("td", {}, x.id === v.version ? h("b", {}, x.id) : h("button", { class: "link", onclick: () => show(v.path, x.id) }, x.id), x.id === v.head ? " (current)" : ""), h("td", { class: "num" }, when(x.created)), h("td", { class: "muted" }, x.parent ? "from " + x.parent : "design values"), h("td", {}, x.notes))))));
  }
  init().catch((err) => fill(body, h("div", { class: "error" }, err.message)));
  return () => { stopped = true; };
}
