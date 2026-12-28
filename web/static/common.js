// Helpers of every page. Text always goes in as text, never as HTML.

export function h(tag, attrs = {}, ...children) {
  const e = document.createElement(tag);
  for (const [k, v] of Object.entries(attrs || {})) {
    if (v === null || v === undefined || v === false) continue;
    if (k.startsWith("on")) e.addEventListener(k.slice(2), v);
    else if (k === "value" || k === "checked" || k === "disabled" || k === "selected" || k === "open") e[k] = v;
    else e.setAttribute(k, v === true ? "" : v);
  }
  add(e, children);
  return e;
}
function add(e, children) {
  for (const c of children.flat(Infinity)) if (c !== null && c !== undefined && c !== false) e.append(c.nodeType ? c : String(c));
}
export function fill(e, ...children) { e.replaceChildren(); add(e, children); return e; }

export async function api(path, body) {
  const r = await fetch("/api" + path, body === undefined ? {} : { method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify(body) });
  const x = await r.json().catch(() => ({ error: `The server answered ${r.status}.` }));
  if (!r.ok) throw new Error(x.error || `The server answered ${r.status}.`);
  return x;
}

export function seconds(s) {
  if (s === null || s === undefined || !isFinite(s)) return "";
  if (s < 60) return `${s < 10 ? s.toFixed(1) : Math.round(s)} s`;
  const m = Math.floor(s / 60);
  return m < 60 ? `${m} min ${Math.round(s % 60)} s` : `${Math.floor(m / 60)} h ${m % 60} min`;
}
export const bytes = (n) => (n < 1e3 ? `${n} B` : n < 1e6 ? `${(n / 1e3).toFixed(0)} kB` : n < 1e9 ? `${(n / 1e6).toFixed(1)} MB` : `${(n / 1e9).toFixed(2)} GB`);
export const when = (t) => (t || "").replace("T", " ").slice(0, 16);
export const since = (t) => (Date.now() - new Date(t).getTime()) / 1000;
export const STATUS = { queued: "waiting", running: "running", done: "done", failed: "failed", cancelled: "cancelled", interrupted: "interrupted" };
export const badge = (s) => h("span", { class: "badge " + s }, STATUS[s] || s);

/** Where the parameters came from, in a few words. */
export function origin(d) {
  if (!d) return "";
  const base = (d.from || "").split(/[\\/]/).filter(Boolean);
  if (d.source === "twin") return `twin ${d.version}`;
  if (d.source === "example") return `example ${base[base.length - 1] || ""}`;
  return "typed in";
}
export const shortNumber = (x, digits = 6) => (typeof x === "number" ? String(Number(x.toPrecision(digits))) : String(x));

/** What the elements are at the operating point: those in `names`, or all when there are few. */
export function elementTable(summary, names) {
  const shown = summary.elements.length <= 6 ? summary.elements : summary.elements.filter((e) => names.includes(e.name));
  return h("div", {}, h("div", { class: "muted", style: "margin-bottom: 4px" }, "Each element by itself; its couplings shift it a little."), h("table", {}, h("thead", {}, h("tr", {}, h("th", {}, "element"), h("th", {}, "type"), h("th", { class: "right" }, "f01 or f (GHz)"), h("th", { class: "right" }, "anharm. (MHz)"))),
    h("tbody", {}, shown.map((e) => h("tr", { title: e.unknown || "" }, h("td", {}, e.name), h("td", { class: "muted" }, e.type.replace("_", " ")),
      e.unknown ? h("td", { colspan: 2, class: "muted" }, "unknown: " + e.unknown) :
        [h("td", { class: "right num" }, (e.f01 ?? e.f).toFixed(4)), h("td", { class: "right num" }, e.alpha === undefined ? "" : (1e3 * e.alpha).toFixed(1))])))));
}
