// Moving a task from the device it was written for to another one: which element stands for which,
// and the control lines and couplings that follow. No DOM here; tested with node.
import { rename, namesIn, sections } from "./tasktext.js";

/** The elements a task models, in file order. */
export const modelled = (text) => sections(text).filter((s) => s.name === "model" && s.on).flatMap((s) => s.entries.filter((e) => e.on).map((e) => e.key));

const fits = (from, to) => from === to || (from === "transmon" && to === "tunable_transmon");

/** What each control line and coupling named in the task belongs to, from the device it was written for. */
export function links(text, summary) {
  const used = namesIn(text), out = {};
  for (const c of summary.controls) if (used.has(c.name)) out[c.name] = { sort: "control", type: c.type, on: [c.element] };
  for (const c of summary.couplings) if (used.has(c.name)) out[c.name] = { sort: "coupling", on: [...c.between] };
  return out;
}

/** The control line or coupling of `summary` that belongs to `link`, or null. */
function find(link, summary) {
  const same = (a, b) => a.length === b.length && a.every((x) => b.includes(x));
  const c = link.sort === "control" ? summary.controls.find((x) => x.type === link.type && x.element === link.on[0]) : summary.couplings.find((x) => same(x.between, link.on));
  return c ? c.name : null;
}

/**
 * Put other elements into the task: `map` is { name in the task: element of the device }. Returns the
 * new text and links. A line or coupling the device does not have keeps its name (the check names it).
 */
export function substitute(text, link, map, summary) {
  const all = { ...map }, next = {};
  for (const [name, l] of Object.entries(link)) {
    const moved = { ...l, on: l.on.map((e) => map[e] ?? e) }, found = find(moved, summary);
    if (found && found !== name) all[name] = found;
    next[found || name] = moved;
  }
  return { text: rename(text, all), links: next };
}

/** One element changed; when the new one is already in the task, the two change places. */
export function choose(text, link, from, to, summary) {
  return substitute(text, link, modelled(text).includes(to) ? { [from]: to, [to]: from } : { [from]: to }, summary);
}

/**
 * Elements of `now` that can stand for those the task models in `before`: the types fit, and every
 * two that are coupled in `before` are coupled in `now`. The same names are preferred. Null when the
 * device has no such group.
 */
export function match(names, before, now) {
  const type = (s, n) => (s.elements.find((e) => e.name === n) || {}).type;
  const coupled = (s, a, b) => s.couplings.some((c) => c.between.includes(a) && c.between.includes(b));
  const map = {};
  function place(i) {
    if (i === names.length) return true;
    const n = names[i], able = now.elements.map((e) => e.name).filter((e) => fits(type(before, n), type(now, e)) && !Object.values(map).includes(e));
    able.sort((a, b) => (b === n) - (a === n));
    for (const e of able) {
      if (names.slice(0, i).some((m) => coupled(before, m, n) && !coupled(now, map[m], e))) continue;
      map[n] = e;
      if (place(i + 1)) return true;
      delete map[n];
    }
    return false;
  }
  return place(0) ? map : null;
}
