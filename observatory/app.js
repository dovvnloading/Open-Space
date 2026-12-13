import { dedication, linkStudy, renderDedication } from "./dedication.js";
import { openImageDesk } from "./image-desk.js";
import { archiveEntry, prepareArchiveIndex } from "./archive-view.js";
import { hydrateIcons, icon } from "./icons.js";
import {
  esc,
  badge,
  renderAudit,
  renderCredits,
  renderTarget,
  renderRecord,
  moveObservationPage,
} from "./evidence-view.js";

const $ = (selector) => document.querySelector(selector);
const repoURL = "https://github.com/dovvnloading/Open-Space";
let plates = {};
let plateView = "context";
const pageSize = 15;
const searchIndex = new Map();
let renderedArchiveHash;
let reflectArchiveFilters;
let catalogFailed = false;
let catalog,
  records = [],
  targets = [],
  slide = 0,
  activeView = "deck";
let disposeUniverse,
  routeCounter = 0,
  dialogTrigger,
  lastEntryView,
  modalKey;
const filters = { q: "", status: "", topic: "", sort: "recent", page: 1 };

function text(id, value) {
  document.getElementById(id).textContent = value;
}
function dateLabel(iso) {
  if (!iso) return "";
  return new Intl.DateTimeFormat("en", {
    day: "2-digit",
    month: "short",
    year: "numeric",
    timeZone: "UTC",
  }).format(new Date(iso));
}
function showPlate(index) {
  if (!targets.length) return;
  slide = (index + targets.length) % targets.length;
  const target = targets[slide],
    plate = plates[target.id];
  for (const [i, button] of $("#target-index").querySelectorAll("button").entries())
    button.setAttribute("aria-pressed", String(i === slide));
  $(".hero").dataset.target = target.id;
  $("#hero-art").src = "./assets/" + plate.file;
  text("hero-metric-label", target.measurements[0].label);
  text("hero-metric", target.measurements[0].value);
  updatePlateView(target, plate);
  text("hero-name", plate.name);
  text("hero-field", plate.field);
  $("#inspect-plate").href = "#plate/" + target.id;
  $("#inspect-plate span").textContent = target.id === "sun" ? "View image sequence" : "Inspect image";
  text("hero-sub", target.subtitle);
  text("hero-summary", target.summary);
  text("instrument", target.instrument);
  text("epoch", target.epoch);
  text("disposition", target.status);
  $("#hero-simulator").href = "#universe?target=" + encodeURIComponent(target.id);
  $("#hero-detail").href = "#target/" + target.id;
  $("#slide-count").innerHTML =
    String(slide + 1).padStart(2, "0") + " <em>/ " + String(targets.length).padStart(2, "0") + "</em>";
}
function updatePlateView(target, plate) {
  const figureMode = plateView === "figure";
  $(".hero").dataset.view = plateView;
  $(".art-stage").hidden = figureMode;
  $("#plate-figure").hidden = !figureMode;
  $("#inspect-plate").hidden = figureMode;
  for (const button of document.querySelectorAll("[data-plate-view]")) {
    button.setAttribute("aria-pressed", String(button.dataset.plateView === plateView));
  }
  const credit = $("#plate-credit");
  if (figureMode) {
    const fig = target.figure;
    const figureImage = $("#plate-figure-image");
    figureImage.src = "./" + fig.src;
    figureImage.alt = fig.alt;
    $("#plate-figure-link").href = "#target/" + target.id;
    credit.href = "#target/" + target.id;
    credit.textContent = "Inspect figure and method";
  } else {
    credit.href = "#credits";
    credit.textContent = plate.kind + " · " + plate.credit;
  }
}

function renderCard(target) {
  const p = plates[target.id];
  return `<a class="field-card" href="#target/${esc(target.id)}">
    <div class="card-art" data-plate="${esc(target.id)}"><img src="./assets/${esc(p.file)}" alt="" width="1280" height="533"><span class="card-origin">${esc(p.kind)}</span></div>
    <div class="card-copy"><span class="card-type">${esc(p.field.toUpperCase())}</span><h3>${esc(target.title)}</h3><p>${esc(target.summary)}</p><div class="card-tail">${esc(target.instrument)}${badge(target.status)}${icon("arrow")}</div></div></a>`;
}
function newest(a, b) {
  return (Date.parse(b.updatedAt) || 0) - (Date.parse(a.updatedAt) || 0) || a.title.localeCompare(b.title);
}
function resultRow(record, detail) {
  const spotlight = targets.find((target) => target.recordId === record.id);
  const url = spotlight ? "#target/" + spotlight.id : "#record/" + encodeURIComponent(record.id);
  if (detail) return archiveEntry(record, url, dateLabel(record.updatedAt));
  return `<a class="result-row" href="${esc(url)}"><span class="row-icon">${icon("book")}</span><div class="row-content"><small>${esc(record.topic)}</small><h3>${esc(record.title)}</h3></div>${badge(record.status)}<span class="row-date">${esc(dateLabel(record.updatedAt))}</span>${icon("right")}</a>`;
}
function fillFilters(element, values) {
  for (const value of Array.from(new Set(values)).sort()) element.add(new Option(value, value));
}
function prepareCatalog() {
  records = catalog.records;
  targets = catalog.spotlights.filter((target) => Object.hasOwn(plates, target.id));
  for (const record of records) {
    const target = targets.find((item) => item.recordId === record.id);
    searchIndex.set(
      record.id,
      [
        dedication(record),
        record.title,
        record.summary,
        record.status,
        record.topic,
        record.path,
        ...record.links.map((link) => link.label),
        target?.target,
        target?.title,
        target?.instrument,
        target?.summary,
      ]
        .join(" ")
        .toLowerCase(),
    );
  }
  linkStudy($("#scott-wesney"), catalog);
  $("#target-index").innerHTML = targets.map((target, i) =>
    `<button type="button" data-index="${i}" aria-label="Show ${esc(plates[target.id].name)}" title="${esc(plates[target.id].name)}"></button>`
  ).join("");
  showPlate(0);
  $("#cards").innerHTML = targets
    .filter((t) => t.id !== "mars")
    .map(renderCard)
    .join("");
  $("#recent-list").innerHTML = [...records]
    .sort(newest)
    .slice(0, 4)
    .map((r) => resultRow(r, false))
    .join("");
  fillFilters(
    $("#status-filter"),
    records.map((r) => r.status),
  );
  fillFilters(
    $("#topic-filter"),
    records.map((r) => r.topic),
  );
  reflectArchiveFilters = prepareArchiveIndex(records, (key, value) => {
    document.getElementById(key + "-filter").value = value;
    updateFilter();
  });
  text("snapshot-date", dateLabel(catalog.revisionDate) + " UTC");
  const revision = catalog.revision;
  $("#revision").innerHTML =
    `<a href="${esc(catalog.repository)}/commit/${esc(revision)}" rel="noopener" target="_blank">Revision ${esc(revision.slice(0, 7))}</a>`;
}
function archiveHash() {
  const params = new URLSearchParams();
  for (const [key, value] of Object.entries(filters)) {
    if (value && !(key === "page" && value === 1) && !(key === "sort" && value === "recent"))
      params.set(key, String(value));
  }
  return "#archive" + (params.size ? "?" + params : "");
}
function readFilters(search) {
  const params = new URLSearchParams(search);
  filters.q = params.get("q") || "";
  for (const [key, id] of [
    ["status", "status-filter"],
    ["topic", "topic-filter"],
  ]) {
    const value = params.get(key);
    filters[key] = [...document.getElementById(id).options].some((o) => o.value === value) ? value : "";
  }
  filters.sort = params.get("sort") === "title" ? "title" : "recent";
  filters.page = Math.max(1, parseInt(params.get("page"), 10) || 1);
  $("#query").value = filters.q;
  $("#status-filter").value = filters.status;
  $("#topic-filter").value = filters.topic;
  $("#sort").value = filters.sort;
}
function renderArchive() {
  const words = filters.q.toLowerCase().trim().split(/\s+/).filter(Boolean);
  const matchingText = words.length
    ? records.filter(record => words.every(word => searchIndex.get(record.id).includes(word)))
    : records;
  const found = matchingText
    .filter(record => (!filters.status || record.status === filters.status) && (!filters.topic || record.topic === filters.topic))
    .sort(filters.sort === "title" ? (a, b) => a.title.localeCompare(b.title) : newest);
  reflectArchiveFilters?.(matchingText, found, filters);
  $("#clear-archive").hidden = !(filters.q || filters.status || filters.topic);
  const pages = Math.max(1, Math.ceil(found.length / pageSize));
  filters.page = Math.min(filters.page, pages);
  renderedArchiveHash = archiveHash();
  const start = (filters.page - 1) * pageSize;
  text(
    "results-count",
    found.length +
      (found.length === 1 ? " record" : " records") +
      (found.length ? " · " + (start + 1) + "–" + Math.min(start + pageSize, found.length) : ""),
  );
  $("#result-list").innerHTML = found.length
    ? found
        .slice(start, start + pageSize)
        .map((r) => resultRow(r, true))
        .join("")
    : '<div class="empty">No investigations match these filters.<br><button type="button" id="reset-filters">Clear filters</button></div>';
  $("#pagination").innerHTML =
    pages > 1
      ? `<button class="pager" data-page="-1" ${filters.page === 1 ? "disabled" : ""}>Previous</button><span>Page ${filters.page} of ${pages}</span><button class="pager" data-page="1" ${filters.page === pages ? "disabled" : ""}>Next</button>`
      : "";
}
function updateFilter() {
  filters.q = $("#query").value;
  filters.status = $("#status-filter").value;
  filters.topic = $("#topic-filter").value;
  filters.sort = $("#sort").value;
  filters.page = 1;
  history.replaceState(history.state, "", archiveHash());
  renderArchive();
}
function showView(view) {
  activeView = view;
  $("#deck").hidden = view !== "deck";
  $("#archive").hidden = view !== "archive";
  $("#scott-wesney").hidden = view !== "scott-wesney";
  for (const a of document.querySelectorAll("[data-nav]")) {
    if (a.dataset.nav === view) a.setAttribute("aria-current", "page");
    else a.removeAttribute("aria-current");
  }
  document.title =
    (view === "archive" ? "Research archive" : view === "scott-wesney" ? "In memory of Scott Wesney" : "Observation deck") + " · Open Space Observatory";
}
function closeOverlay() {
  if (history.state?.fromDeckSite) history.back();
  else location.hash = activeView === "archive" ? archiveHash() : "#deck";
}
function renderDossier(key, target, record) {
  const panel = $("#dossier");
  const body = $("#dossier-body");
  if (panel.open && modalKey === key) return;
  modalKey = key;
  const imageId = key.startsWith("plate/") ? key.slice(6) : "";
  const isImage = Object.hasOwn(plates, imageId);
  panel.classList.toggle("image-reader", isImage);
  text(
    "reader-label",
    isImage ? "Image collection" : key === "credits"
      ? "Observatory credits"
      : key === "audit"
        ? "Archive checks"
        : target
          ? "Featured investigation"
          : "Archive record",
  );
  if (isImage) body.replaceChildren(openImageDesk(imageId, plates));
  else if (key === "credits") body.innerHTML = renderCredits(plates, catalog);
  else if (key === "audit") body.innerHTML = renderAudit(catalog);
  else if (target)
    body.innerHTML = renderTarget(
      target,
      records.find((r) => r.id === target.recordId),
      catalog,
    );
  else if (record) body.innerHTML = renderRecord(record, catalog);
  else
    body.innerHTML =
      '<div class="dialog-padding"><h2 id="dossier-title">Record unavailable</h2><p>This identifier does not appear in this catalog revision.</p><a class="plain-link" href="#archive">Browse the research archive</a></div>';
  if (!panel.open) {
    dialogTrigger = document.activeElement;
    panel.showModal();
  } else {
    const heading = $("#dossier-title");
    heading.tabIndex = -1;
    heading.focus({preventScroll:true});
  }
  panel.scrollTop = 0;
  document.title = $("#dossier-title").textContent + " · Open Space Observatory";
}
async function route() {
  const generation = ++routeCounter;
  let restoreFocus;
  let [path, search] = location.hash.slice(1).split("?");
  if (!path || path === "main") path = "deck";
  if (disposeUniverse && path !== "universe") {
    disposeUniverse();
    disposeUniverse = null;
  }
  const [kind, key] = path.split("/");
  if (
    !catalog &&
    !catalogFailed &&
    ["universe", "archive", "target", "record", "plate", "audit", "credits"].includes(kind)
  )
    return;
  if (!["target", "record", "plate", "credits", "audit"].includes(kind) && $("#dossier").open) {
    $("#dossier").close();
    $("#dossier-body").replaceChildren();
    modalKey = null;
    restoreFocus = dialogTrigger;
    dialogTrigger = null;
  }
  if (kind === "universe") {
    if (disposeUniverse) {
      disposeUniverse();
      disposeUniverse = null;
    }
    try {
      const params = new URLSearchParams(search);
      const research = !search || params.has("target") || params.get("view") === "research";
      const module = await import(research ? "./research-flight.js" : "./universe.js");
      if (generation !== routeCounter) return;
      document.title = "Universe simulator · Open Space Observatory";
      function changeMode(hash, state) {
        history.replaceState({ ...history.state, ...state }, "", hash);
        route();
      }
      disposeUniverse = research
        ? module.mountResearchFlight($("#universe-host"), {
            catalog, plates, requested: params.get("target"),
            onClose: closeOverlay,
            onGenerated: researchTarget => changeMode(history.state?.generatedHash || "#universe?view=galaxy&at=G001-S00229", { researchTarget }),
          })
        : module.mountUniverse($("#universe-host"), {
            locationSearch: search, onClose: closeOverlay,
            onResearch: generatedHash => changeMode("#universe?target=" + encodeURIComponent(history.state?.researchTarget || "mars"), { generatedHash }),
          });
    } catch (error) {
      showNotice("The universe simulator could not open.", error);
    }
    return;
  }
  if (["target", "record", "plate", "credits", "audit"].includes(kind)) {
    if (kind !== "credits" && !catalog) return;
    const target = kind === "target" ? targets.find((t) => t.id === key) : undefined;
    const record =
      kind === "record" ? records.find((r) => r.id === key || r.aliases?.includes(key)) : undefined;
    renderDossier(path, target, record);
    return;
  }
  const view = ["archive", "scott-wesney"].includes(kind) ? kind : "deck";
  showView(view);
  if (view === "archive") {
    readFilters(search);
    if (renderedArchiveHash !== archiveHash()) renderArchive();
  }
  if (lastEntryView !== view) {
    window.scrollTo(0, 0);
    if (lastEntryView) $("#main").focus({ preventScroll: true });
  } else if (restoreFocus?.isConnected) restoreFocus.focus({ preventScroll: true });
  lastEntryView = view;
}
function showNotice(message, error) {
  const notice = $("#notice");
  notice.hidden = false;
  notice.innerHTML =
    esc(message) +
    ' <button type="button">Reload</button> · <a class="plain-link" href="' +
    repoURL +
    '">Visit the repository</a>';
  notice.querySelector("button").onclick = () => location.reload();
  console.error(message, error);
}
hydrateIcons();
renderDedication($("#scott-wesney"));
showView(location.hash === "#scott-wesney" ? "scott-wesney" : "deck");

$(".plate-controls").addEventListener("click", (event) => {
  const button = event.target.closest("[data-plate-view]");
  if (!button || !targets.length) return;
  plateView = button.dataset.plateView;
  updatePlateView(targets[slide], plates[targets[slide].id]);
});
$("#target-index").onclick = (event) => {
  const button = event.target.closest("[data-index]");
  if (button) showPlate(Number(button.dataset.index));
};
$("#previous").onclick = () => showPlate(slide - 1);
$("#next").onclick = () => showPlate(slide + 1);
$("#clear-archive").onclick = () => {
  $("#query").value = "";
  $("#status-filter").value = "";
  $("#topic-filter").value = "";
  updateFilter();
  $("#query").focus();
};
$("#filters").onsubmit = (e) => {
  e.preventDefault();
  updateFilter();
};
$("#query").addEventListener("input", updateFilter);
for (const id of ["#status-filter", "#topic-filter", "#sort"]) $(id).addEventListener("change", updateFilter);
$("#pagination").addEventListener("click", (e) => {
  const button = e.target.closest("[data-page]");
  if (!button || button.disabled) return;
  const nextPage = filters.page + Number(button.dataset.page);
  const params = new URLSearchParams(archiveHash().split("?")[1]);
  params.set("page", nextPage);
  history.pushState({ fromDeckSite: true }, "", "#archive?" + params);
  route();
  $("#results-count").setAttribute("tabindex", "-1");
  $("#results-count").focus({ preventScroll: true });
  $(".archive-toolbar").scrollIntoView({ block: "start" });
});
$("#result-list").addEventListener("click", (e) => {
  if (e.target.id === "reset-filters") {
    history.replaceState(history.state, "", "#archive");
    route();
    $("#query").focus();
  }
});
$(".close-dialog").onclick = closeOverlay;
$("#dossier").addEventListener("cancel", (e) => {
  e.preventDefault();
  closeOverlay();
});
$("#dossier").addEventListener("click", (e) => {
  const pageButton = e.target.closest(".table-reader [data-step]");
  if (pageButton) moveObservationPage(pageButton);
  if (e.target === $("#dossier")) closeOverlay();
});
document.addEventListener("click", (e) => {
  const a = e.target.closest("a[href^='#']");
  if (!a || e.defaultPrevented || e.button || e.ctrlKey || e.metaKey || e.shiftKey || e.altKey) return;
  const hash = a.getAttribute("href");
  if (hash === "#main") {
    e.preventDefault();
    $("#main").focus();
    $("#main").scrollIntoView();
    return;
  }
  e.preventDefault();
  if (location.hash === hash) return;
  if (/^#(?:target\/|record\/|plate\/|audit$|credits$|universe(?:\?|$))/.test(hash)) a.focus({ preventScroll: true });
  if (hash.startsWith("#plate/") && location.hash.startsWith("#plate/")) {
    history.replaceState(history.state, "", hash);
    route();
    const current = document.querySelector(".desk-plates [aria-current]");
    if (current) current.focus({preventScroll:true});
    return;
  }
  history.pushState({ fromDeckSite: true }, "", hash);
  route();
});
window.addEventListener("hashchange", route);
async function start() {
  try {
    const loadJSON = async (path) => {
      const response = await fetch(path);
      if (!response.ok) throw Error(path + " HTTP " + response.status);
      return response.json();
    };
    [catalog, plates] = await Promise.all([
      loadJSON("./data/catalog.json"),
      loadJSON("./assets/plates.json"),
    ]);
    prepareCatalog();
    await route();
  } catch (error) {
    catalogFailed = true;
    showNotice("The research catalog could not load.", error);
    if (/^#universe(?:\?|$)/.test(location.hash)) await route();
  }
}
start();

import("./universe.js")
  .then(({ drawUniversePreview, universeSize }) => {
    drawUniversePreview($("#universe-preview"));
    const total = (universeSize.galaxies * universeSize.systemsPerGalaxy).toLocaleString("en-US");
    text(
      "sim-scale",
      `Fly to a research target and open its observations in flight. The generated universe also holds ${total} model star systems.`,
    );
  })
  .catch((error) => console.warn("Universe preview unavailable", error));
