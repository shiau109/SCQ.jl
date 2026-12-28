// One simulation: its figures, what it was computed from, its log and its files.
import { h, fill, api, seconds, bytes, when, since, badge, origin, elementTable, shortNumber } from "/static/common.js";
import { modelled } from "/static/names.js";

export function simulationPage(main, go, id) {
  let timer = null, stopped = false, was = null, studies = {}, scqo = false, named = false, same = [];
  const head = h("div"), body = h("div");
  fill(main, head, body);
  fill(body, h("p", { class: "muted" }, "Loading..."));
  const act = (path, then) => async () => { try { await api(`/simulations/${id}/${path}`, {}); await then(); } catch (err) { alert(err.message); } };

  function header(r) {
    const live = r.status === "running" || r.status === "queued", study = (studies[r.study] || {}).title || r.study;
    const edit = () => {
      const t = h("input", { value: r.title, placeholder: study, style: "width: 340px" }), n = h("textarea", { rows: 2, placeholder: "note", style: "width: 100%; max-width: 700px" });
      n.value = r.note;
      fill(head, h("form", { class: "bar", onsubmit: async (e) => { e.preventDefault(); try { await api(`/simulations/${id}/annotate`, { title: t.value, note: n.value }); was = null; load(); } catch (err) { alert(err.message); } } },
        t, h("button", { class: "primary" }, "Save"), h("button", { type: "button", onclick: () => header(r) }, "Keep as it was"), n));
      t.focus();
    };
    fill(head, h("div", { class: "head" }, h("h1", {}, r.title || study), badge(r.status),
      live ? h("span", { class: "muted num" }, r.status === "running" ? `${r.phase || ""}, ${seconds(since(r.started))}` : "starts when the ones before it are done") : null,
      h("span", { class: "grow" }),
      live ? h("button", { class: "danger", onclick: act("cancel", load) }, "Cancel") : null,
      h("a", { class: "button", href: "/new?simulation=" + id }, "Start a new one from this"),
      named && scqo ? h("a", { class: "button", href: `/new?simulation=${id}&latest=1` }, "Again with the latest values") : null,
      h("button", { onclick: edit }, "Rename or add a note"),
      live ? null : h("button", { class: "danger", onclick: () => { if (confirm("Remove this simulation from the list? Its files move to the folder \"deleted\" of the data directory.")) act("remove", () => go("/"))(); } }, "Remove")),
      h("div", { class: "muted" }, r.title ? study : ""), r.note ? h("p", { style: "margin: 6px 0; white-space: pre-wrap; max-width: 80ch" }, r.note) : null);
  }

  function facts(d) {
    const r = d.record, c = r.code || {}, none = h("span", { class: "muted" }, "not recorded");
    const rows = [["Device", r.device.chip], ["Parameters", [origin(r.device), r.device.source === "typed" && r.device.from ? h("div", { class: "muted" }, "started from " + r.device.from) : null,
        r.device.source === "twin" ? h("div", { class: "muted" }, r.device.from) : null, r.device.simulation ? h("div", {}, "same as ", h("a", { href: "/simulation/" + r.device.simulation }, "an earlier simulation")) : null]],
      ["Asked for", [when(r.created), r.by ? " by " + r.by : "", r.via === "import" ? " (imported from the command line)" : ""]],
      ["Took", r.seconds !== undefined ? seconds(r.seconds) : r.status === "running" ? seconds(since(r.started)) : r.status === "queued" ? "" : none],
      ["SCQ.jl", c.scq ? `${c.scq}, commit ${c.commit}${c.modified ? " with changes that are not committed" : ""}` : r.status === "queued" ? "" : none],
      ["Computed on", c.host ? `${c.host}, ${c.threads} threads, Julia ${c.julia}` : r.status === "queued" ? "" : none]];
    if (r.based_on) rows.splice(2, 0, ["Started from", [h("a", { href: "/simulation/" + r.based_on }, "an earlier simulation"), ", ", h("a", { href: `/compare?a=${r.based_on}&b=${id}` }, "compare")]]);
    const m = r.measured;
    if (m) rows.splice(2, 0, ["Measured values", h("details", {}, h("summary", {}, `${m.used.length} from ${m.source}`, h("span", { class: "muted" }, `, ${m.device} ${m.cooldown} ${m.setup}, read ${when(m.read_at)}`)),
      h("table", {}, h("tbody", {}, m.used.map((u) => h("tr", {}, h("td", {}, h("span", { class: "muted" }, u.section + " "), u.key), h("td", { class: "num right" }, `${shortNumber(u.new, 9)} ${u.unit}`),
        h("td", {}, u.run ? h("a", { href: `${m.url.replace(/\/$/, "")}/run/${u.run}`, target: "_blank", title: u.run }, "run") : ""))))))]);
    const others = same.filter((x) => x.id !== id);
    if (r.status === "done" && others.length) rows.push(["Compare with", h("select", { "aria-label": "compare with", onchange: (e) => e.target.value && go(`/compare?a=${e.target.value}&b=${id}`) }, h("option", { value: "" }, "another one..."),
      others.map((x) => h("option", { value: x.id }, `${x.title || x.device.chip}, ${when(x.created)}`)))]);
    return h("section", {}, h("h2", {}, "How it was computed"), h("dl", { class: "facts" }, rows.map(([a, b]) => [h("dt", {}, a), h("dd", {}, b)])));
  }

  function results(d) {
    const r = d.record, sets = d.datasets || [];
    return h("div", { class: "stack" },
      r.error ? h("div", { class: "error" }, r.error) : null,
      r.warning ? h("div", { class: "warning" }, r.warning) : null,
      r.device.warning ? h("div", { class: "warning" }, r.device.warning) : null,
      d.figures.map((f) => h("a", { href: `/files/${id}/${f}`, target: "_blank", style: "display: block" }, h("img", { class: "figure", src: `/files/${id}/${f}`, alt: f.split("/").pop() }))),
      d.log ? h("details", { open: r.status !== "done" }, h("summary", {}, "Log"), h("pre", { style: "max-height: 420px" }, d.log)) : null,
      sets.length ? h("details", { open: true }, h("summary", {}, "Numbers in results.h5"), h("div", {}, h("table", {}, h("thead", {}, h("tr", {}, ["name", "size", "unit", "value"].map((x) => h("th", {}, x)))),
        h("tbody", {}, sets.map((s) => h("tr", {}, h("td", {}, s.name), h("td", { class: "num muted" }, s.size.length ? s.size.join(" x ") : "single"), h("td", {}, s.unit),
          h("td", { class: "num" }, s.value === null ? "" : Array.isArray(s.value) ? s.value.map((x) => shortNumber(x)).join(", ") : shortNumber(s.value)))))))) : null,
      d.n_files ? h("details", {}, h("summary", {}, `Files `, h("span", { class: "muted" }, `${d.n_files}, ${bytes(d.bytes)}`)), h("div", {}, h("table", {}, h("tbody", {}, d.files.map((f) =>
        h("tr", {}, h("td", {}, h("a", { href: `/files/${id}/${f.path}` }, f.path.replace(/^output\//, ""))), h("td", { class: "right num" }, bytes(f.bytes)))))),
        d.n_files > d.files.length ? h("div", { class: "muted" }, `and ${d.n_files - d.files.length} more in the directory`) : null)) : null);
  }

  function side(d) {
    return h("div", { class: "stack" }, facts(d),
      d.device ? h("section", {}, h("h2", {}, "Device at the operating point"), elementTable(d.device, modelled(d.task))) : d.device_error ? h("div", { class: "warning" }, d.device_error) : null,
      h("details", { open: true }, h("summary", {}, "Settings"), h("pre", { style: "max-height: 460px" }, d.task)),
      d.device_text ? h("details", {}, h("summary", {}, "All parameters"), h("pre", { style: "max-height: 460px" }, d.device_text)) : null,
      h("details", {}, h("summary", {}, "On disk"), h("div", { class: "muted", style: "overflow-wrap: anywhere" }, d.directory, h("p", {}, "It is a complete case: run.jl and export.jl of the study work on it from the command line."))));
  }

  async function load() {
    clearTimeout(timer);
    try {
      const d = await api("/simulations/" + id), r = d.record;
      if (stopped) return;
      named = !!d.names;
      if (!same.length) same = (await api("/simulations")).filter((x) => x.study === r.study && x.status === "done");
      if (stopped) return;
      document.title = (r.title || (studies[r.study] || {}).title || r.study) + " - SCQ.jl";
      const live = r.status === "running" || r.status === "queued", state = JSON.stringify([r, d.log.length]);
      if (state !== was) {
        header(r);
        fill(body, h("div", { class: "columns" }, results(d), side(d)));
        const log = body.querySelector("details pre");
        if (live && log) log.scrollTop = log.scrollHeight;
        was = state;
      } else if (live) header(r);
      if (live) timer = setTimeout(load, 1000);
    } catch (err) {
      if (!stopped) fill(body, h("div", { class: "error" }, err.message));
    }
  }
  Promise.all([api("/studies"), api("/info")]).then(([s, i]) => { studies = Object.fromEntries(s.map((x) => [x.name, x])); scqo = i.scqo.length > 0; }).finally(load);
  return () => { stopped = true; clearTimeout(timer); };
}
