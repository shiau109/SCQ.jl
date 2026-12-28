// One panel: curves over a common x, measured points on them, a crosshair with every value at that x, and a
// mark at the present x that can be dragged. No scales library: linear axes with round ticks.
import { h } from "/static/common.js";

const NS = "http://www.w3.org/2000/svg";
function s(tag, attrs, ...kids) {
  const e = document.createElementNS(NS, tag);
  for (const [k, v] of Object.entries(attrs || {})) if (v !== undefined && v !== null) e.setAttribute(k, v);
  for (const c of kids.flat()) if (c) e.append(c);
  return e;
}

/** Round ticks covering [lo, hi], about `n` of them. */
export function ticks(lo, hi, n = 5) {
  if (!(hi > lo)) return [lo];
  const raw = (hi - lo) / n, p = 10 ** Math.floor(Math.log10(raw)), step = [1, 2, 2.5, 5, 10].find((m) => m * p >= raw * 0.999) * p, out = [];
  for (let k = Math.ceil(lo / step - 1e-9); k * step <= hi + step * 1e-9; k++) out.push(Math.abs(k * step) < step * 1e-9 ? 0 : k * step);
  return out;
}
/** Decimals that tell neighbouring ticks apart. */
export const decimals = (list) => list.length < 2 ? 3 : Math.min(8, Math.max(0, Math.ceil(-Math.log10(Math.abs(list[1] - list[0])) + 0.05 - (String(+(Math.abs(list[1] - list[0])).toPrecision(2)).replace(/0|\./g, "").startsWith("25") ? -1 : 0))));

/**
 * Options: x (values of the curves), xLabel, y { label, scale }, curves [{ name, values, kind: "now" | "before" }],
 * points [{ x, y, err, off, title, note }], at (the present x), onAt(x), height, zero (keep 0 in view), key (draw a legend).
 */
export function panel({ x, xLabel, y, curves = [], points = [], at, onAt, height = 190, zero = false, key = true, width = 760 }) {
  const k = y.scale || 1, L = 74, R = 14, T = 10, B = xLabel ? 38 : 20, W = width, H = height;
  const [x0, x1] = [x[0], x[x.length - 1]], inside = points.filter((p) => p.x >= x0 && p.x <= x1 && p.y !== null);
  const all = [...curves.flatMap((c) => c.values), ...inside.flatMap((p) => [p.y - (p.err || 0), p.y + (p.err || 0)])].filter((v) => v !== null && isFinite(v)).map((v) => v * k);
  if (zero) all.push(0);
  let lo = Math.min(...all), hi = Math.max(...all);
  if (!all.length) { lo = 0; hi = 1; }
  const pad = (hi - lo || Math.abs(hi) * 1e-3 || 1) * 0.08;
  lo -= pad; hi += pad;
  const X = (v) => L + ((v - x0) / (x1 - x0)) * (W - L - R), Y = (v) => T + (1 - (v * k - lo) / (hi - lo)) * (H - T - B);
  const yt = ticks(lo, hi, Math.max(3, Math.round((H - T - B) / 38))), xt = ticks(x0, x1, Math.max(3, Math.round(W / 110))), yd = decimals(yt), xd = decimals(xt);
  const path = (v) => { let d = "", up = false; v.forEach((q, i) => { if (q === null || !isFinite(q)) { up = false; return; } d += `${up ? "L" : "M"}${X(x[i]).toFixed(1)} ${Y(q).toFixed(1)}`; up = true; }); return d; };
  const svg = s("svg", { viewBox: `0 0 ${W} ${H}`, class: "panel", role: "img", "aria-label": y.label });
  for (const t of yt) svg.append(s("line", { x1: L, x2: W - R, y1: Y(t / k), y2: Y(t / k), class: t === 0 && zero ? "axis" : "grid" }), text(L - 7, Y(t / k) + 4, t.toFixed(yd), "end"));
  svg.append(s("line", { x1: L, x2: W - R, y1: H - B, y2: H - B, class: "axis" }));
  for (const t of xt) svg.append(s("line", { x1: X(t), x2: X(t), y1: H - B, y2: H - B + 4, class: "axis" }), text(X(t), H - B + 16, t.toFixed(xd), "middle"));
  if (xLabel) svg.append(text((L + W - R) / 2, H - 5, xLabel, "middle", "name"));
  svg.append(text(0, 0, y.label, "middle", "name", `translate(13 ${T + (H - T - B) / 2}) rotate(-90)`));
  for (const c of [...curves].sort((a) => (a.kind === "before" ? -1 : 1))) svg.append(s("path", { d: path(c.values), class: "curve " + c.kind }));
  for (const p of inside) {
    const cx = X(p.x), cy = Y(p.y);
    if (p.err && Math.abs(Y(p.y - p.err) - Y(p.y + p.err)) > 10) svg.append(s("line", { x1: cx, x2: cx, y1: Y(p.y - p.err), y2: Y(p.y + p.err), class: "err" + (p.off ? " off" : "") }));
    svg.append(p.off ? s("path", { d: `M${cx - 4.5} ${cy - 4.5}l9 9m0 -9l-9 9`, class: "off" }) : s("circle", { cx, cy, r: 4, class: "dot" }));
  }
  const mark = s("g", { class: "mark" });
  if (at !== undefined && at >= x0 && at <= x1) mark.append(s("line", { x1: X(at), x2: X(at), y1: T, y2: H - B }), s("path", { d: `M${X(at) - 6} ${T - 8}h12l-6 9z` }));
  svg.append(mark);
  // hover: the crosshair snaps to the curve, the tooltip lists every curve and the nearest point
  const cross = s("line", { y1: T, y2: H - B, class: "cross", visibility: "hidden" }), tip = h("div", { class: "tip", hidden: true });
  svg.append(cross);
  const box = h("div", { class: "plot" }, svg, tip);
  const where = (e) => { const r = svg.getBoundingClientRect(); return x0 + (((e.clientX - r.left) / r.width) * W - L) / (W - L - R) * (x1 - x0); };
  const digits = Math.min(9, yd + 2);
  function hover(e) {
    const v = Math.min(x1, Math.max(x0, where(e))), i = Math.round(((v - x0) / (x1 - x0)) * (x.length - 1)), px = X(x[i]);
    cross.setAttribute("x1", px); cross.setAttribute("x2", px); cross.setAttribute("visibility", "visible");
    const r = svg.getBoundingClientRect(), mx = ((e.clientX - r.left) / r.width) * W, my = ((e.clientY - r.top) / r.height) * H;
    let near = null, best = 24;
    for (const p of inside) { const d = Math.hypot(X(p.x) - mx, Y(p.y) - my); if (d < best) { best = d; near = p; } }
    tip.replaceChildren(h("div", { class: "muted" }, x[i].toFixed(xd + 2) + " " + (xLabel || "").replace(/^.*\((.*)\)$/, "$1")),
      ...curves.map((c) => h("div", {}, h("span", { class: "stroke " + c.kind }), h("b", {}, c.values[i] === null ? "no name (crossing)" : (c.values[i] * k).toFixed(digits)), " ", h("span", { class: "muted" }, c.name))),
      ...(near ? [h("div", { class: "near" }, h("span", { class: near.off ? "cross-key" : "dot-key" }), h("b", {}, (near.y * k).toFixed(digits)), " ", h("span", { class: "muted" }, near.title)), near.note ? h("div", { class: "muted" }, near.note) : null] : []).filter(Boolean));
    tip.hidden = false;
    const left = (px / W) * r.width;
    tip.style.left = (left > r.width / 2 ? left - tip.offsetWidth - 12 : left + 12) + "px";
    tip.style.top = "8px";
  }
  svg.addEventListener("pointermove", (e) => { hover(e); if (onAt && e.buttons === 1) onAt(where(e)); });
  svg.addEventListener("pointerleave", () => { cross.setAttribute("visibility", "hidden"); tip.hidden = true; });
  if (onAt) { svg.classList.add("drag"); svg.addEventListener("pointerdown", (e) => { svg.setPointerCapture(e.pointerId); onAt(where(e)); }); }
  return key ? h("div", {}, legend(curves, inside), box) : box;
}

function text(x, y, t, anchor, cls = "tick", transform) {
  const e = s("text", { x, y, "text-anchor": anchor, class: cls, transform });
  e.textContent = t;
  return e;
}

export function legend(curves, points) {
  const entries = [...curves.map((c) => h("span", {}, h("span", { class: "stroke " + c.kind }), c.name)),
    points.some((p) => !p.off) ? h("span", {}, h("span", { class: "dot-key" }), "measured") : null, points.some((p) => p.off) ? h("span", {}, h("span", { class: "cross-key" }), "measured, does not fit") : null].filter(Boolean);
  return entries.length > 1 ? h("div", { class: "legend" }, entries) : null;
}

/** A row of small marks for the pulls of one group of records: 0 in the middle, 3 sigma as a band. */
export function strip(pulls, off) {
  const W = 220, H = 26, top = Math.max(4, ...pulls.map(Math.abs)), scale = Math.min(top, 12), Y = (p) => H / 2 - (Math.max(-scale, Math.min(scale, p)) / scale) * (H / 2 - 4);
  return s("svg", { viewBox: `0 0 ${W} ${H}`, class: "strip", "aria-hidden": "true" }, s("rect", { x: 0, width: W, y: Y(3), height: Y(-3) - Y(3), class: "band" }), s("line", { x1: 0, x2: W, y1: H / 2, y2: H / 2, class: "axis" }),
    pulls.map((p, i) => { const x = 6 + (i + 0.5) * ((W - 12) / pulls.length); return off[i] ? s("path", { d: `M${x - 3} ${Y(p) - 3}l6 6m0 -6l-6 6`, class: "off" }) : s("circle", { cx: x, cy: Y(p), r: 2.2, class: "dot" }); }));
}
