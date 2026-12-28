// node --test web/test/
import test from "node:test";
import assert from "node:assert/strict";
import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";
import * as T from "../static/tasktext.js";

const root = path.join(path.dirname(fileURLToPath(import.meta.url)), "..", "..");
const files = [];
(function walk(d) {
  for (const f of fs.readdirSync(d, { withFileTypes: true })) {
    if (f.name === "output") continue;
    const p = path.join(d, f.name);
    if (f.isDirectory()) walk(p);
    else if (/^(task|design|paper_.*)\.toml$/.test(f.name)) files.push(p);
  }
})(path.join(root, "studies"));
for (const d of fs.readdirSync(path.join(root, "devices"))) {
  const p = path.join(root, "devices", d, "design.toml");
  if (fs.existsSync(p)) files.push(p);
}
const read = (p) => fs.readFileSync(p, "utf8").replace(/\r\n/g, "\n");
const entry = (t, key) => T.parse(t).find((x) => x.type === "entry" && x.key === key);

test("every bundled file is understood, and setting a value to itself changes nothing", () => {
  assert.ok(files.length > 15);
  for (const f of files) {
    const t = read(f);
    for (const it of T.parse(t)) {
      assert.notEqual(it.type, "bad", `${f}:${it.line + 1}`);
      if (it.type === "entry" && it.last === it.line) assert.equal(T.setValue(t, it.line, it.value), t, `${f}:${it.line + 1}`);
    }
  }
});

test("a changed value keeps the key, the comment and its column", () => {
  const t = '[run]\nt_end   = 400.0      # ns\nname = "a # b"  # text\n';
  assert.equal(T.setValue(t, 1, "50"), '[run]\nt_end   = 50         # ns\nname = "a # b"  # text\n');
  assert.equal(entry(t, "name").value, '"a # b"');
  assert.equal(T.setValue(t, 1, "123456789012"), '[run]\nt_end   = 123456789012  # ns\nname = "a # b"  # text\n');
});

test("an array over several lines is one entry and becomes one line", () => {
  const t = "[a]\nx = [1,  # one\n  2,\n]\ny = 3\n";
  assert.equal(entry(t, "x").last, 3);
  assert.equal(T.setValue(t, 1, "[4]"), "[a]\nx = [4]\ny = 3\n");
});

test("options that are commented out can be switched on and off", () => {
  const t = "[sweep]\nng = [0.25]\n# ej_ec_ratio = { min = 20, max = 60, length = 41 }\n# only words = here\n";
  const e = entry(t, "ej_ec_ratio");
  assert.equal(e.on, false);
  const on = T.setOn(t, e.line, true);
  assert.equal(entry(on, "ej_ec_ratio").on, true);
  assert.equal(T.setOn(on, e.line, false), t);
  assert.equal(T.parse(t).filter((x) => x.type === "comment").length, 1);
  const s = '[a]\nx = 1\n\n# [sweep]\n# parameter = "modulate.freq"\n# values    = [1]\n', head = T.sections(s)[2];
  assert.deepEqual([head.name, head.on, head.entries.length], ["sweep", false, 2]);
  const all = T.setSectionOn(s, head.line, true);
  assert.equal(all, '[a]\nx = 1\n\n[sweep]\nparameter = "modulate.freq"\nvalues    = [1]\n');
  assert.equal(T.setSectionOn(all, head.line, false), s);
});

test("[[sections]] are repeated and removed", () => {
  const t = "[run]\ndt = 1\n\n[[gate]]\nt_on = 0\n\n[[gate]]\nt_on = 5\n";
  const at = T.sections(t).filter((s) => s.name === "gate");
  assert.deepEqual(at.map((s) => s.index), [1, 2]);
  assert.equal(T.duplicate(t, at[0].line), "[run]\ndt = 1\n\n[[gate]]\nt_on = 0\n\n[[gate]]\nt_on = 0\n\n[[gate]]\nt_on = 5\n");
  assert.equal(T.removeSection(t, at[0].line), "[run]\ndt = 1\n\n[[gate]]\nt_on = 5\n");
});

test("names are renamed whole, at once, and not in comments", () => {
  const t = 'q1 = "Charge(10, 4)"  # q1 moves\nq2 = 1\nq1_z = 0.0\npair = ["q1", "q2"]';
  assert.equal(T.rename(t, { q1: "q2", q2: "q1" }), 'q2 = "Charge(10, 4)"  # q1 moves\nq1 = 1\nq1_z = 0.0\npair = ["q2", "q1"]');
  assert.ok(T.namesIn(t).has("q1_z") && !T.namesIn(t).has("moves"));
});

test("the kind of a value", () => {
  const k = { '"a"': "string", true: "bool", "-1.5e-3": "number", "{ min = 1, max = 2, length = 3 }": "axis",
    "{ value = 0.2, sigma = 0.01 }": "belief", "{ range = [0.0, 0.5] }": "range", "[1, 2]": "raw", "{ c = 1.0 }": "raw", "{ f01 = 4.6, by = \"Ej\" }": "raw" };
  for (const [v, want] of Object.entries(k)) assert.equal(T.kind(v), want, v);
  assert.deepEqual(T.choices("square | two_step | three_step"), ["square", "two_step", "three_step"]);
  assert.equal(T.choices('or "ng"'), null);
  assert.equal(T.inlineText(T.inline("{ min = 1, max = 2, length = 3 }")), "{ min = 1, max = 2, length = 3 }");
});

test("a value is put where its key is, or makes a place for itself", () => {
  const t = '# about\n[model]\nq1 = "Charge(10, 4)"\n\n[at]    # biases\nq1_z = 0.0   # V\nq2_z = { flux = 1 }\n\n# [anchor]\n# q1 = 5.18\n# q2 = { f01 = 4.67, by = "flux_offset" }\n\n[gate]\nedge = 8\n';
  assert.ok(T.setKey(t, "at", "q1_z", "-0.1129").includes("q1_z = -0.1129  # V\n"));
  assert.ok(T.setKey(t, "at", "c_z", "0.06").includes("q2_z = { flux = 1 }\nc_z  = 0.06\n\n# [anchor]"));
  const a = T.setKey(t, "anchor", "q1", "4.8016");
  assert.ok(a.includes('\n[anchor]\nq1 = 4.8016\n# q2 = { f01'), a);                    // the old value of q2 stays off
  assert.ok(T.setKey(a, "anchor", "q2", "5.1826").includes('q2 = { f01 = 5.1826, by = "flux_offset" }\n\n[gate]'));
  const f = T.setKey(t, "field", "f_r", "4.9");
  assert.ok(f.includes("q2_z = { flux = 1 }\n\n[field]\nf_r = 4.9\n"), f);
  const bare = T.setKey('[model]\nq1 = "x"\n\n[sweep]\nn = 1\n', "at", "q1_z", "0.1");
  assert.equal(bare, '[model]\nq1 = "x"\n\n[at]\nq1_z = 0.1\n\n[sweep]\nn = 1\n');
});

test("two texts are compared by section and key", () => {
  assert.deepEqual(T.flat("[a]\nx = 1 # c\n# y = 2\n[[g]]\nt = 1\n[[g]]\nt = 2\n"), { "a.x": "1", "g 1.t": "1", "g 2.t": "2" });
});
