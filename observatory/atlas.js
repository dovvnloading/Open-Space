import { topicName } from "./archive-view.js";
import { dedication } from "./dedication.js";
import { badge, esc } from "./evidence-view.js";
import { icon } from "./icons.js";

// A thematic index, independent of the sky coordinates used by the research viewer.

const groups = [
  ["mars", "Moon & Mars", /^The Moon/],
  ["rings", "Solar system", /^(Asteroids|Planets, moons)/],
  ["spiral", "Galaxies", /^Galaxies/],
  ["binary", "Stars", /^(Stars|White dwarfs)/],
  ["sun", "Sun & Earth", /^(The Sun|Earth|Rivers)/],
  ["horizon", "Black holes & bursts", /^Neutron/],
  ["ocean", "Exoplanets", /^Planets around/],
  ["survey", "Surveys & more", /.*/],
];
export const groupNames = new Map(groups.map(([id, name]) => [id, name]));
export function groupFor(record) {
  return groups.find(([, , pattern]) => pattern.test(record.topic))[0];
}
const storageKey = "open-space.saved";
export function mountAtlas({ records, href, match, navigate }) {
  const $ = (s) => document.querySelector(s);
  const field = $("#atlas-objects"),
    input = $("#atlas-search"),
    list = $("#atlas-list"),
    savedButton = $("#atlas-saved"),
    reader = $("#reader-save");
  const saved = new Set();
  const available = new Set(records.map((r) => r.id));
  try {
    const stored = JSON.parse(localStorage.getItem(storageKey) || "[]");
    if (Array.isArray(stored)) for (const id of stored) if (available.has(id)) saved.add(id);
  } catch {
    $("#save-warning").hidden = false;
  }
  const counts = new Map();
  for (const r of records) {
    const id = groupFor(r);
    counts.set(id, (counts.get(id) || 0) + 1);
  }
  field.innerHTML = groups
    .filter(([id]) => counts.has(id))
    .map(
      ([id, name]) => `
 <button data-group="${id}" aria-pressed="false" aria-label="${esc(name)}, ${counts.get(id)} investigations">
 <span class="atlas-body"><img alt="" src="./assets/${id === "mars" ? "mars-viking.jpg" : `atlas/${id}.webp`}"></span>
 <span class="atlas-name">${esc(name)} <small>${counts.get(id)}</small></span>
 </button>`,
    )
    .join("");
  $("#atlas-total").textContent = records.length + " investigations";
  let group = "",
    onlySaved = false,
    lastKey,
    dirty = false;
  const mobile = matchMedia("(max-width: 860px)");
  function address() {
    const params = new URLSearchParams();
    if (group) params.set("group", group);
    if (onlySaved) params.set("saved", "1");
    if (input.value) params.set("q", input.value);
    return "#explore" + (params.size ? "?" + params : "");
  }
  function row(r) {
    const marked = saved.has(r.id);
    return `<article class="atlas-entry">
 <a href="${esc(href(r))}"><div>${badge(r.status)}<span>${esc(topicName(r.topic))}</span></div>
 <h3>${esc(r.title)}</h3>${dedication(r) ? `<span class="dedication-link">${icon("star")}${esc(dedication(r))}</span>` : ""}</a>
 <button data-save="${esc(r.id)}" aria-label="Save ${esc(r.title)}" aria-pressed="${marked}">${icon("bookmark")}</button>
 </article>`;
  }
  function render(reset = true) {
    $("#explore").classList.toggle("atlas-focused", !!(group || onlySaved || input.value));
    const name = groupNames.get(group);
    $("#collection-title").textContent = name || (onlySaved ? "Reading list" : "Investigations");
    const results = match(input.value).filter(
      (r) => (!group || groupFor(r) === group) && (!onlySaved || saved.has(r.id)),
    );
    $("#atlas-count").textContent =
      results.length +
      (results.length === 1 ? " record" : " records") +
      (input.value || group || onlySaved ? "" : " · Latest first");
    $("#atlas-reset").hidden = !(group || onlySaved || input.value);
    const archive = $("#atlas-archive");
    const subjects = new Set(records.filter((r) => groupFor(r) === group).map((r) => r.topic));
    const params = new URLSearchParams(address().split("?")[1]);
    if (subjects.size === 1) {
      params.delete("group");
      params.set("topic", [...subjects][0]);
    }
    archive.href = "#archive" + (params.size ? "?" + params : "");
    archive.hidden = onlySaved;
    archive.firstChild.textContent = group || input.value ? "Filter in archive" : "Full archive";
    for (const b of field.children) b.setAttribute("aria-pressed", String(b.dataset.group === group));
    savedButton.setAttribute("aria-pressed", String(onlySaved));
    savedButton.querySelector("span").textContent = saved.size || "";
    const top = list.scrollTop;
    list.innerHTML = results.length
      ? results.map(row).join("")
      : `<div class="atlas-empty">${onlySaved && !saved.size ? "Your reading list is empty. Use the bookmark beside a title to save it here." : "No investigations found."}<button>Show all investigations</button></div>`;
    list.scrollTop = reset ? 0 : top;
    lastKey = address();
    dirty = false;
  }
  function select(next, savedOnly = false, retainSearch = false) {
    group = next;
    onlySaved = savedOnly;
    if (!retainSearch) input.value = "";
    navigate(address());
    if (mobile.matches && group) $("#atlas-reset").focus({ preventScroll: true });
  }
  field.onclick = (e) => {
    const b = e.target.closest("[data-group]");
    if (b) select(b.dataset.group === group ? "" : b.dataset.group, false, true);
  };
  savedButton.onclick = () => select("", !onlySaved);
  $("#atlas-reset").onclick = () => select("");
  $(".atlas-find").onclick = (e) => {
    e.preventDefault();
    input.focus({ preventScroll: true });
    $(".atlas-results").scrollIntoView({ block: "start" });
  };
  input.oninput = () => {
    history.replaceState(history.state, "", address());
    render();
    if (mobile.matches && !$("#explore").classList.contains("atlas-focused"))
      input.scrollIntoView({ block: "center" });
    else window.scrollTo(0, 0);
  };
  function reflect(button, id) {
    const marked = saved.has(id);
    button.setAttribute("aria-pressed", String(marked));
    if (button === reader) reader.querySelector("span").textContent = marked ? "Saved" : "Save";
  }
  function toggle(button) {
    const id = button.dataset.save;
    if (saved.has(id)) saved.delete(id);
    else saved.add(id);
    try {
      localStorage.setItem(storageKey, JSON.stringify([...saved]));
    } catch {
      $("#save-warning").hidden = false;
    }
    reflect(button, id);
    savedButton.querySelector("span").textContent = saved.size || "";
    for (const b of list.querySelectorAll("[data-save]")) if (b.dataset.save === id) reflect(b, id);
    if (onlySaved) {
      if (button === reader) {
        dirty = true;
        return;
      }
      const index = [...list.children].indexOf(button.closest("article"));
      render(false);
      (
        list.children[Math.min(index, list.childElementCount - 1)]?.querySelector("button") || savedButton
      ).focus({ preventScroll: true });
    }
  }
  reader.onclick = () => toggle(reader);
  list.onclick = (e) => {
    const b = e.target.closest("button");
    if (!b) return;
    if (b.dataset.save) toggle(b);
    else select("");
  };
  return {
    reader(id) {
      reader.hidden = !id;
      if (id) {
        reader.dataset.save = id;
        reflect(reader, id);
      }
    },
    show(search) {
      const params = new URLSearchParams(search);
      group = groupNames.has(params.get("group")) ? params.get("group") : "";
      onlySaved = params.get("saved") === "1";
      input.value = params.get("q") || "";
      const changed = lastKey !== address();
      if (changed || dirty) render(changed);
      if (changed) window.scrollTo(0, 0);
    },
  };
}
