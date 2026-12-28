// The text of a task or a design as a list of lines that a form can show and change. The text stays
// the truth: a change replaces one value in its line, so comments, order and spacing survive.
// No DOM here; tested with node (web/test/tasktext.test.mjs).

const KEY = '[A-Za-z0-9_.-]+|"[^"]*"';
const ENTRY = new RegExp(`^(\\s*)(${KEY})(\\s*=\\s*)(.*)$`);
const HEADER = /^\s*(\[\[?)\s*([^\]]+?)\s*\]\]?\s*(#.*)?$/;
const OFF_ENTRY = new RegExp(`^#\\s?(${KEY})\\s*=\\s*(["'\\[{+\\-0-9.]|true|false).*$`);
const OFF_HEADER = /^#\s?(\[\[?)\s*([A-Za-z0-9_.-]+)\s*\]\]?\s*(#.*)?$/;

/** Where the comment of `s` starts (a # outside quotes), or its length; and how deep brackets are at the end. */
function scan(s) {
  let quote = "", depth = 0;
  for (let i = 0; i < s.length; i++) {
    const c = s[i];
    if (quote) { if (c === "\\" && quote === '"') i++; else if (c === quote) quote = ""; }
    else if (c === '"' || c === "'") quote = c;
    else if (c === "#") return { end: i, depth };
    else if (c === "[" || c === "{") depth++;
    else if (c === "]" || c === "}") depth--;
  }
  return { end: s.length, depth };
}

const uncomment = (line) => line.replace(/^#\s?/, "");

/**
 * Items in file order:
 *   { type: "header", name, array, on, line, comment }
 *   { type: "entry", key, value, comment, on, line, last }    line..last: the lines it covers
 *   { type: "comment", text, line }
 * `on: false` is a line that is commented out but would be valid: an option that is not used.
 */
export function parse(text) {
  const lines = text.replace(/\r\n/g, "\n").split("\n"), items = [];
  for (let i = 0; i < lines.length; i++) {
    let line = lines[i], on = true;
    if (!line.trim()) continue;
    if (OFF_HEADER.test(line) || OFF_ENTRY.test(line)) { on = false; line = uncomment(line); }
    let m = HEADER.exec(line);
    if (m && !ENTRY.test(line)) {
      items.push({ type: "header", name: m[2], array: m[1] === "[[", on, line: i, comment: clean(m[3]) });
      continue;
    }
    m = ENTRY.exec(line);
    if (m) {
      let raw = m[4], last = i, s = scan(raw);
      while (on && s.depth > 0 && last + 1 < lines.length) {       // an array over several lines
        raw = raw.slice(0, s.end) + " " + lines[++last].trim();
        s = scan(raw);
      }
      items.push({ type: "entry", key: m[2], value: raw.slice(0, s.end).trim(), comment: clean(raw.slice(s.end)), on, line: i, last });
      continue;
    }
    if (line.trim().startsWith("#")) items.push({ type: "comment", text: clean(line), line: i });
    else items.push({ type: "bad", text: line, line: i });
  }
  return items;
}

const clean = (c) => (c || "").trim().replace(/^#+\s?/, "").trim();

/** Items grouped by section: [{ name, array, on, comment, line, index, entries, comments }]; name "" is the top of the file. */
export function sections(text) {
  const out = [{ name: "", array: false, on: true, comment: "", line: -1, index: 0, entries: [], comments: [] }], seen = {};
  for (const it of parse(text)) {
    const s = out[out.length - 1];
    if (it.type === "header") {
      const n = it.array ? (seen[it.name] = (seen[it.name] || 0) + 1) : 0;
      out.push({ name: it.name, array: it.array, on: it.on, comment: it.comment, line: it.line, index: n, entries: [], comments: [] });
    } else if (it.type === "entry") s.entries.push(it);
    else if (it.type === "comment") s.comments.push(it.text);
  }
  return out;
}

/** The text with the value of the entry at `line` replaced; the comment keeps its column when it fits. */
export function setValue(text, line, value) {
  const lines = text.replace(/\r\n/g, "\n").split("\n");
  const it = parse(text).find((x) => x.type === "entry" && x.line === line);
  if (!it) throw new Error("no entry at line " + (line + 1));
  const raw = lines[line], m = ENTRY.exec(it.on ? raw : uncomment(raw));
  const head = (it.on ? "" : raw.slice(0, raw.length - uncomment(raw).length)) + m[1] + m[2] + m[3];
  let tail = "";
  if (it.last === line) {
    const s = scan(m[4]);
    if (s.end < m[4].length) {
      const column = head.length + s.end;
      tail = " ".repeat(Math.max(2, column - head.length - value.length)) + m[4].slice(s.end);
    }
  } else if (it.comment) tail = "  # " + it.comment;
  lines.splice(line, it.last - line + 1, head + value + tail);
  return lines.join("\n");
}

/** Switch the optional entry at `line` on or off. */
export function setOn(text, line, on) {
  const lines = text.replace(/\r\n/g, "\n").split("\n");
  const it = parse(text).find((x) => x.type === "entry" && x.line === line);
  for (let i = line; i <= (it ? it.last : line); i++) lines[i] = on ? uncomment(lines[i]) : "# " + lines[i];
  return lines.join("\n");
}

/** Switch a whole section on or off: its header and its entries, up to the next header. */
export function setSectionOn(text, line, on) {
  const lines = text.replace(/\r\n/g, "\n").split("\n");
  const items = parse(text), at = items.findIndex((x) => x.type === "header" && x.line === line);
  if (at < 0) throw new Error("no section at line " + (line + 1));
  for (let i = at; i < items.length && (i === at || items[i].type !== "header"); i++) {
    const it = items[i];
    if (it.type !== "header" && it.type !== "entry" || it.on === on) continue;
    for (let l = it.line; l <= (it.last ?? it.line); l++) lines[l] = on ? uncomment(lines[l]) : "# " + lines[l];
  }
  return lines.join("\n");
}

/** Where a section that a task does not have yet goes: after these. */
const ORDER = ["model", "at", "anchor", "field"];

/**
 * Set `key` of `[section]` to a number, wherever that takes: an entry that is there, one that is switched off,
 * a new entry, or a new section. A section that is switched off comes back without its old entries. An entry
 * such as { f01 = 4.67, by = "flux_offset" } keeps what else it says.
 */
export function setKey(text, section, key, value) {
  text = text.replace(/\r\n/g, "\n");
  let s = sections(text).find((x) => x.name === section && !x.array);
  if (!s) {
    const before = sections(text).filter((x) => x.on && ORDER.indexOf(x.name) >= 0 && ORDER.indexOf(x.name) < Math.max(1, ORDER.indexOf(section)));
    const lines = text.split("\n"), at = before.length ? extent(text, before[before.length - 1].line)[1] : lines.length;
    lines.splice(at, 0, "", `[${section}]`, `${key} = ${value}`);
    return lines.join("\n");
  }
  if (!s.on) {
    const lines = text.split("\n");
    lines[s.line] = uncomment(lines[s.line]);
    text = lines.join("\n");
    s = sections(text).find((x) => x.name === section && !x.array);
  }
  const e = s.entries.find((x) => x.key === key && x.on) || s.entries.find((x) => x.key === key);
  if (e) {
    if (!e.on) text = setOn(text, e.line, true);
    const t = inline(e.value), i = t ? t.findIndex((x) => x[0] === "f01") : -1;
    if (i >= 0) t[i][1] = value;
    return setValue(text, e.line, i >= 0 ? inlineText(t) : value);
  }
  const lines = text.split("\n"), on = s.entries.filter((x) => x.on), last = on.length ? on[on.length - 1] : null;
  const width = last ? (/^\s*(\S+\s*)=/.exec(lines[last.line]) || ["", ""])[1].length : 0;
  lines.splice((last ? last.last : s.line) + 1, 0, `${key.padEnd(Math.max(width, key.length + 1))}= ${value}`);
  return lines.join("\n");
}

/** Every value of a text as { "section.key": value }, sections that repeat numbered; to compare two texts. */
export function flat(text) {
  const out = {};
  for (const s of sections(text)) if (s.on) for (const e of s.entries) if (e.on) out[(s.name ? s.name + (s.array ? " " + s.index : "") + "." : "") + e.key] = e.value;
  return out;
}

/** The lines [from, to) of the section whose header is at `line`, without trailing blank lines. */
function extent(text, line) {
  const lines = text.split("\n");
  const next = parse(text).find((x) => x.type === "header" && x.line > line);
  let to = next ? next.line : lines.length;
  while (to > line + 1 && (!lines[to - 1].trim() || (next && lines[to - 1].startsWith("#")))) to--;
  return [line, to];
}

/** Repeat the [[section]] at `line` after itself. */
export function duplicate(text, line) {
  text = text.replace(/\r\n/g, "\n");
  const lines = text.split("\n"), [a, b] = extent(text, line);
  lines.splice(b, 0, "", ...lines.slice(a, b));
  return lines.join("\n");
}

export function removeSection(text, line) {
  text = text.replace(/\r\n/g, "\n");
  const lines = text.split("\n"), [a, b] = extent(text, line);
  lines.splice(a, b - a + (lines[b] !== undefined && !lines[b].trim() ? 1 : 0));
  return lines.join("\n");
}

/** Names replaced all at once (so q1 and q2 can be swapped); whole names only, not in comments of their own line. */
export function rename(text, map) {
  return text.split("\n").map((l) => {
    const off = OFF_HEADER.test(l) || OFF_ENTRY.test(l), body = off ? uncomment(l) : l;
    const end = scan(body).end, pre = l.slice(0, l.length - body.length);
    return pre + body.slice(0, end).replace(/[A-Za-z_][A-Za-z0-9_]*/g, (w) => (Object.hasOwn(map, w) ? map[w] : w)) + body.slice(end);
  }).join("\n");
}

/** The names that stand in a task, comments left out. */
export function namesIn(text) {
  const out = new Set();
  for (const it of parse(text)) {
    if (!it.on) continue;
    const s = it.type === "entry" ? it.key + " " + it.value : it.type === "header" ? it.name : "";
    for (const w of s.match(/[A-Za-z_][A-Za-z0-9_]*/g) || []) out.add(w);
  }
  return out;
}

/** An inline table as [[key, raw value], ...], or null. */
export function inline(raw) {
  const m = /^\{(.*)\}$/s.exec(raw.trim());
  if (!m) return null;
  const out = [];
  let part = "", depth = 0, quote = "";
  for (const c of m[1] + ",") {
    if (quote) { if (c === quote) quote = ""; part += c; continue; }
    if (c === '"') quote = c;
    if (c === "[" || c === "{") depth++;
    if (c === "]" || c === "}") depth--;
    if (c === "," && depth === 0) {
      if (part.trim()) {
        const k = part.indexOf("=");
        if (k < 0) return null;
        out.push([part.slice(0, k).trim(), part.slice(k + 1).trim()]);
      }
      part = "";
    } else part += c;
  }
  return out;
}

export const inlineText = (pairs) => "{ " + pairs.map(([k, v]) => `${k} = ${v}`).join(", ") + " }";

const NUMBER = /^[+-]?(\d[\d_]*)(\.\d[\d_]*)?([eE][+-]?\d+)?$/;
export const isNumber = (s) => NUMBER.test(s.trim());

/** What kind of input suits a value: string, bool, number, axis, belief, range, or raw. */
export function kind(raw) {
  if (/^"[^"\\]*"$/.test(raw)) return "string";
  if (raw === "true" || raw === "false") return "bool";
  if (isNumber(raw)) return "number";
  const t = inline(raw);
  if (t) {
    const keys = t.map((x) => x[0]), has = (...k) => k.every((x) => keys.includes(x));
    if (has("min", "max", "length") && t.length === 3) return "axis";
    if (has("value") && isNumber(t.find((x) => x[0] === "value")[1])) return "belief";
    if (has("range") && /^\[[^,\[\]]+,[^,\[\]]+\]$/.test(t.find((x) => x[0] === "range")[1])) return "range";
  }
  return "raw";
}

/** The choices a comment lists, as in "square | two_step | three_step", or null. */
export function choices(comment) {
  const m = /^([A-Za-z0-9_.]+(?:\s*\|\s*[A-Za-z0-9_.]+)+)(?:\s|;|,|\(|$)/.exec(comment);
  return m ? m[1].split("|").map((s) => s.trim()) : null;
}
