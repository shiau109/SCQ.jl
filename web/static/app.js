// Which page to show for an address.
import { fill, api, h } from "/static/common.js";
import { listPage } from "/static/list.js";
import { simulationPage } from "/static/simulation.js";
import { newPage } from "/static/new.js";
import { comparePage } from "/static/compare.js";
import { twinPage } from "/static/twin.js";
import { explorePage } from "/static/explore.js";

const PAGES = { "/": ["list", "Simulations", listPage], "/new": ["new", "New simulation", newPage], "/twins": ["twins", "Twins", twinPage], "/explore": ["explore", "Explore", explorePage], "/compare": ["", "Comparison", comparePage] };

const main = document.getElementById("main");
let leave = null;

function show() {
  if (leave) leave();
  const m = /^\/simulation\/([^/]+)$/.exec(location.pathname), [nav, title, page] = m ? ["", "Simulation"] : PAGES[location.pathname] || PAGES["/"];
  for (const a of document.querySelectorAll("nav a[data-nav]")) a.classList.toggle("here", a.dataset.nav === nav);
  document.title = title + " - SCQ.jl";
  fill(main);
  window.scrollTo(0, 0);
  leave = m ? simulationPage(main, go, m[1]) : page(main, go, new URLSearchParams(location.search));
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
