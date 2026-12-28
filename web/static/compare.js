// Two simulations of one study side by side: what was different going in, and what came out.
import { h, fill, api, when, shortNumber } from "/static/common.js";
import { flat } from "/static/tasktext.js";

export function comparePage(main, go, query) {
  const ids = [query.get("a"), query.get("b")];
  let stopped = false;
  fill(main, h("h1", {}, "Comparison"), h("p", { class: "muted" }, "Loading..."));
  Promise.all(ids.map((id) => api("/simulations/" + id))).then((two) => { if (!stopped) draw(two); }, (err) => fill(main, h("h1", {}, "Comparison"), h("div", { class: "error" }, err.message)));

  function draw([a, b]) {
    const name = (d) => h("a", { href: "/simulation/" + d.record.id }, d.record.title || d.record.device.chip), head = (first) => h("thead", {}, h("tr", {}, h("th", {}, first), h("th", {}, name(a)), h("th", {}, name(b)), h("th", {}, "difference")));
    const number = (x) => typeof x === "number" ? x : typeof x === "string" && x.trim() !== "" && isFinite(x) ? Number(x) : null;
    const gap = (x, y) => { const p = number(x), q = number(y); return p === null || q === null ? "" : (q > p ? "+" : "") + shortNumber(q - p, 4); };
    const differing = (x, y) => [...new Set([...Object.keys(x), ...Object.keys(y)])].filter((k) => x[k] !== y[k]).map((k) => h("tr", {}, h("td", {}, k), h("td", { class: "num" }, x[k] ?? "-"), h("td", { class: "num" }, y[k] ?? "-"), h("td", { class: "num" }, gap(x[k], y[k]))));
    const table = (first, rows, none) => rows.length ? h("table", {}, head(first), h("tbody", {}, rows)) : h("p", { class: "muted" }, none);
    const values = (d) => Object.fromEntries((d.datasets || []).filter((s) => s.value !== null).flatMap((s) => (Array.isArray(s.value) ? s.value.map((v, i) => [`${s.name} ${i + 1}`, v]) : [[s.name, s.value]]).map(([k, v]) => [k + (s.unit ? ` (${s.unit})` : ""), v])));
    const va = values(a), vb = values(b), figures = [...new Set([...a.figures, ...b.figures])];
    const picture = (d, f) => d.figures.includes(f) ? h("a", { href: `/files/${d.record.id}/${f}`, target: "_blank" }, h("img", { class: "figure", src: `/files/${d.record.id}/${f}`, alt: f.split("/").pop() })) : h("p", { class: "muted" }, "no such figure");
    fill(main, h("h1", {}, "Comparison"),
      a.record.study !== b.record.study ? h("div", { class: "warning" }, "These are two different kinds of simulation.") : null,
      h("div", { class: "pair" }, [a, b].map((d) => h("div", {}, h("h2", {}, name(d)), h("div", { class: "muted" }, when(d.record.created), `, ${d.record.device.chip} ${d.record.device.version}`)))),
      h("div", { class: "stack", style: "margin-top: 14px" }, figures.map((f) => h("div", { class: "pair" }, picture(a, f), picture(b, f))),
        h("section", {}, h("h2", {}, "Settings that differ"), table("setting", differing(flat(a.task), flat(b.task)), "The settings are the same.")),
        h("section", {}, h("h2", {}, "Parameters that differ"), table("parameter", differing(flat(a.device_text || ""), flat(b.device_text || "")), "The device is the same.")),
        h("section", {}, h("h2", {}, "Numbers"), table("result", [...new Set([...Object.keys(va), ...Object.keys(vb)])].map((k) => h("tr", {}, h("td", {}, k), h("td", { class: "num" }, va[k] === undefined ? "-" : shortNumber(va[k])), h("td", { class: "num" }, vb[k] === undefined ? "-" : shortNumber(vb[k])), h("td", { class: "num" }, gap(va[k], vb[k])))), "Neither has single numbers in results.h5."))));
  }
  return () => { stopped = true; };
}
