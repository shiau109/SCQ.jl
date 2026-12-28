// Which page to show for an address.
import { fill, api, h } from "/static/common.js";
import { listPage } from "/static/list.js";
import { simulationPage } from "/static/simulation.js";
import { newPage } from "/static/new.js";
import { comparePage } from "/static/compare.js";

const main = document.getElementById("main");
let leave = null;

function show() {
  if (leave) leave();
  const p = location.pathname, m = /^\/simulation\/([^/]+)$/.exec(p);
  for (const a of document.querySelectorAll("nav a[data-nav]")) a.classList.toggle("here", a.dataset.nav === (p === "/new" ? "new" : p === "/" ? "list" : ""));
  document.title = p === "/compare" ? "Comparison - SCQ.jl" : p === "/new" ? "New simulation - SCQ.jl" : "Simulations - SCQ.jl";
  fill(main);
  window.scrollTo(0, 0);
  leave = p === "/compare" ? comparePage(main, new URLSearchParams(location.search)) : p === "/new" ? newPage(main, go, new URLSearchParams(location.search)) : m ? simulationPage(main, go, m[1]) : listPage(main, go);
}

function go(path) { history.pushState({}, "", path); show(); }

document.addEventListener("click", (e) => {
  const a = e.target.closest("a[href]");
  if (!a || a.target || e.ctrlKey || e.metaKey || e.shiftKey || e.button) return;
  const u = new URL(a.href);
  if (u.origin !== location.origin || u.pathname.startsWith("/files/")) return;
  e.preventDefault();
  go(u.pathname + u.search);
});
addEventListener("popstate", show);

api("/info").then((x) => {
  document.getElementById("where").textContent = `SCQ.jl ${x.version} on ${x.host}`;
  const n = document.getElementById("notice");
  if (x.changed) { n.hidden = false; fill(n, "The code of SCQ.jl changed after this server started. Restart the server, so that settings are checked by the code that computes them."); }
}, () => {});
show();
