// The list of simulations, and what is running.
import { h, fill, api, seconds, when, since, badge, origin, STATUS } from "/static/common.js";

export function listPage(main, go) {
  const filters = JSON.parse(sessionStorage.getItem("scq_filters") || "{}");
  let all = [], studies = {}, timer = null, stopped = false;
  const active = h("div"), table = h("div"), count = h("span", { class: "muted" });
  const pick = (key, label) => h("select", { onchange: (e) => set(key, e.target.value), "aria-label": label }, h("option", { value: "" }, label));
  const boxes = { study: pick("study", "any study"), chip: pick("chip", "any device"), source: pick("source", "any parameters"), status: pick("status", "any status"), via: pick("via", "from anywhere") };
  const words = h("input", { type: "search", placeholder: "title, note, name", value: filters.words || "", oninput: (e) => set("words", e.target.value), "aria-label": "search" });
  function set(k, v) { filters[k] = v; sessionStorage.setItem("scq_filters", JSON.stringify(filters)); draw(); }

  fill(main, h("div", { class: "head" }, h("h1", {}, "Simulations"), h("span", { class: "grow" }), h("a", { class: "button primary", href: "/new" }, "New simulation")),
    active, h("div", { class: "bar" }, words, Object.values(boxes), count), table);
  fill(table, h("p", { class: "muted" }, "Loading..."));

  const title = (r) => r.title || (studies[r.study] || {}).title || r.study;
  function options(box, key, values, name = (x) => x) {
    const now = filters[key] || "";
    fill(box, box.firstChild, [...new Set([...values, now].filter(Boolean))].sort().map((v) => h("option", { value: v }, name(v))));
    box.value = now;
  }

  function draw() {
    const running = all.filter((r) => r.status === "running"), waiting = all.filter((r) => r.status === "queued").sort((a, b) => a.position - b.position);
    fill(active, running.map((r) => h("div", { class: "active" }, badge("running"), h("a", { href: "/simulation/" + r.id }, title(r)),
      h("span", { class: "muted num" }, `${r.phase || ""}, ${seconds(since(r.started))}`), waiting.length ? h("span", { class: "muted" }, `${waiting.length} waiting`) : null)));
    options(boxes.study, "study", all.map((r) => r.study), (s) => (studies[s] || {}).title || s);
    options(boxes.chip, "chip", all.map((r) => r.device.chip));
    options(boxes.source, "source", all.map((r) => r.device.source), (s) => ({ twin: "from a twin", example: "bundled example", typed: "typed in" })[s] || s);
    options(boxes.status, "status", all.map((r) => r.status), (s) => STATUS[s] || s);
    options(boxes.via, "via", all.map((r) => r.via), (s) => ({ web: "from this page", import: "imported", scqo: "from SCQO" })[s] || s);
    const w = (filters.words || "").toLowerCase().split(/\s+/).filter(Boolean);
    const shown = all.filter((r) => (!filters.study || r.study === filters.study) && (!filters.chip || r.device.chip === filters.chip) &&
      (!filters.source || r.device.source === filters.source) && (!filters.status || r.status === filters.status) && (!filters.via || r.via === filters.via) &&
      w.every((x) => [title(r), r.note, r.by, r.id, r.device.chip].join(" ").toLowerCase().includes(x)));
    count.textContent = shown.length === all.length ? `${all.length} in all` : `${shown.length} of ${all.length}`;
    if (!all.length) return fill(table, h("div", { class: "empty" }, "No simulation yet. ", h("a", { href: "/new" }, "Start the first one"), "."));
    fill(table, h("table", {}, h("thead", {}, h("tr", {}, ["", "simulation", "device", "parameters", "status", "submitted", "took", "by"].map((x) => h("th", {}, x)))),
      h("tbody", {}, shown.map((r) => h("tr", { class: "row", onclick: (e) => { if (!e.target.closest("a")) go("/simulation/" + r.id); } },
        h("td", { class: "thumb" }, r.thumbnail ? h("img", { src: `/files/${r.id}/${r.thumbnail}`, alt: "", loading: "lazy" }) : null),
        h("td", {}, h("div", { class: "title" }, h("a", { href: "/simulation/" + r.id }, title(r))),
          h("div", { class: "muted" }, r.title ? ((studies[r.study] || {}).title || r.study) + (r.note ? ". " : "") : "", r.note.length > 90 ? r.note.slice(0, 90) + "..." : r.note)),
        h("td", {}, r.device.chip), h("td", {}, origin(r.device)),
        h("td", {}, badge(r.status), r.status === "queued" ? h("span", { class: "muted" }, ` no. ${r.position ?? ""}`) : null),
        h("td", { class: "num" }, when(r.created)), h("td", { class: "num" }, r.status === "running" ? seconds(since(r.started)) : seconds(r.seconds)), h("td", {}, r.by))))),
      shown.length ? null : h("div", { class: "empty" }, "Nothing matches."));
  }

  async function refresh() {
    try { all = await api("/simulations"); if (!stopped) draw(); } catch (err) { if (!stopped) fill(active, h("div", { class: "error" }, "The list could not be read. " + err.message)); }
    if (!stopped) timer = setTimeout(refresh, all.some((r) => r.status === "running" || r.status === "queued") ? 2000 : 15000);
  }
  api("/studies").then((s) => { studies = Object.fromEntries(s.map((x) => [x.name, x])); refresh(); }, refresh);
  return () => { stopped = true; clearTimeout(timer); };
}
