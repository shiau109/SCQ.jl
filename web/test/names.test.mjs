// node --test web/test/names.test.mjs
import test from "node:test";
import assert from "node:assert/strict";
import { modelled, links, substitute, choose, match } from "../static/names.js";

const el = (name, type = "tunable_transmon") => ({ name, type }), line = (e) => ({ name: e + "_z", type: "flux_line", element: e, reach: [e] });
const pair = (a, b, name = `${a}_${b}`) => ({ name, between: [a, b] });
const example = { elements: [el("c"), el("q1"), el("q2")], controls: ["q1", "q2", "c"].map(line), couplings: [pair("q1", "c"), pair("q2", "c"), pair("q1", "q2")] };
const chip = { elements: ["c12", "c23", "q1", "q2", "q3"].map((n) => el(n)).concat(el("r1", "resonator")), controls: ["q1", "q2", "q3", "c12", "c23"].map(line),
  couplings: [pair("q1", "c12"), pair("q2", "c12"), pair("q1", "q2"), pair("q2", "c23"), pair("q3", "c23"), pair("q2", "q3"), pair("q1", "r1")] };
const task = '[model]\nq1 = "Charge(10, 4)"\nq2 = "Charge(10, 3)"\nc  = "Charge(10, 3)"\n\n[at]\nc_z = 0.26\n\n[gate]\nmoving = "q1"\nvia = "q2_c"\n';

test("the coupler of the example becomes the coupler of the same two qubits", () => {
  const m = match(modelled(task), example, chip);
  assert.deepEqual(m, { q1: "q1", q2: "q2", c: "c12" });
  const r = substitute(task, links(task, example), m, chip);
  assert.ok(r.text.includes("c12_z = 0.26") && r.text.includes('via = "q2_c12"') && r.text.includes('c12  = "Charge(10, 3)"'));
});

test("elements changed one after another take their lines and couplings along", () => {
  let r = substitute(task, links(task, example), match(modelled(task), example, chip), chip);
  r = choose(r.text, r.links, "q1", "q3", chip);
  r = choose(r.text, r.links, "c12", "c23", chip);
  assert.deepEqual(modelled(r.text), ["q3", "q2", "c23"]);
  assert.ok(r.text.includes("c23_z = 0.26") && r.text.includes('via = "q2_c23"') && r.text.includes('moving = "q3"'));
  r = choose(r.text, r.links, "q3", "q2", chip);
  assert.deepEqual(modelled(r.text), ["q2", "q3", "c23"]);
  assert.ok(r.text.includes('moving = "q2"') && r.text.includes('via = "q3_c23"'));
});

test("no such group in the device", () => {
  assert.equal(match(["q1", "q2", "c"], example, { ...chip, couplings: [] }), null);
  assert.equal(match(["a"], { elements: [el("a")], couplings: [] }, { elements: [el("a", "transmon")], couplings: [] }), null);
  assert.deepEqual(match(["a"], { elements: [el("a", "transmon")], couplings: [] }, { elements: [el("b")], couplings: [] }), { a: "b" });
});
