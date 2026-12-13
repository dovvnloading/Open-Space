import { icon } from "./icons.js";

const study = "results/star-quasar-alignments/README.md";

export function fieldChart(record) {
  return {
    src: "assets/gaia-field.svg",
    alt: "Gaia field around the 2109 pair, with north up and east left.",
    caption:
      "The central ring marks the star and the quasar at J2016.0. Dotted circles mark 2, 4 and 6 arcminutes. Symbol sizes and colors are illustrative.",
    credit: "Gaia DR3 · Open Space",
    url: new URL("plate-reference.csv", record.url).href,
    type: "field-chart",
  };
}

export function dedication(record) {
  return record?.path === study ? "In memory of Scott Wesney" : "";
}

// Gaia DR3, epoch J2016.0. Keep these inputs traceable to the two rows of
// gaia-2109.csv. Use the same tangent plane as event_grid in forecast.py.
export const foreground = {
  ra: 273.1544830647426,
  dec: 49.93468897784075,
  pmra: 41.82556294275802,
  pmdec: -0.5038814177355937,
};
export const background = { ra: 273.156167301803, dec: 49.93468348341723 };

export function fieldPointing(record) {
  return {
    raDeg: background.ra,
    decDeg: background.dec,
    frame: "ICRS · J2016.0",
    label: "Quasar at the chart center",
    source: {
      url: new URL("gaia-2109.csv", record.url).href,
      label: "Gaia DR3 positions and motion",
    },
  };
}

export function alignment(year) {
  const dt = year - 2016;
  const east =
    (foreground.ra - background.ra) * 3600 * Math.cos((foreground.dec * Math.PI) / 180) +
    (foreground.pmra * dt) / 1000;
  const north = (foreground.dec - background.dec) * 3600 + (foreground.pmdec * dt) / 1000;
  return { east, north, separation: Math.hypot(east, north) };
}

// East is left, north up. A uniform scale keeps the two coordinates comparable.
// This view omits annual parallax. The text gives the geocentric forecast separately.
function connectChart(section) {
  const slider = section.querySelector("input");
  const position = section.querySelector(".moving-star");
  const output = section.querySelector("output");
  const ticks = section.querySelectorAll("[data-year]");
  const scene = section.querySelector(".sightline");
  function draw() {
    const { east, north, separation } = alignment(Number(slider.value));
    position.style.left = 12 - east * 19 + "%";
    position.style.top = 50 - north * 19 * 3 + "%";
    output.textContent = "J" + slider.value + "  ·  " + separation.toFixed(3) + "″";
    slider.setAttribute("aria-valuetext", slider.value + ", " + separation.toFixed(3) + " arcseconds apart");
    scene.setAttribute(
      "aria-label",
      "Projected separation at " + slider.value + " is " + separation.toFixed(3) + " arcseconds.",
    );
    for (const tick of ticks) tick.setAttribute("aria-pressed", String(tick.dataset.year === slider.value));
  }
  for (const tick of ticks)
    tick.onclick = () => {
      slider.value = tick.dataset.year;
      draw();
    };
  slider.oninput = draw;
  draw();
}

export function linkStudy(section, catalog) {
  const record = catalog.records.find(dedication);
  if (!record) return;
  const links = {
    report: "#record/" + record.id,
    motion: fieldPointing(record).source.url,
    positions: fieldChart(record).url,
  };
  for (const anchor of section.querySelectorAll("[data-study]")) {
    anchor.href = links[anchor.dataset.study];
    anchor.hidden = false;
  }
}

// The tribute and its local charts work while the research catalog loads.
export function renderDedication(section) {
  section.innerHTML = `
    <header class="remembrance">
      <div class="lights" aria-hidden="true"><i></i><i></i></div>
      <p>In memory of my brother</p>
      <h1 id="dedication-name">Scott Wesney</h1>
      <div class="ornament" aria-hidden="true">${icon("star")}</div>
    </header>
    <article class="shell alignment">
      <div class="story">
        <div class="eyebrow"><span class="small-line"></span>June 2109 · Prediction</div>
        <h2>A star and a quasar</h2>
        <p>One light comes from a star in our own galaxy. The other comes from a quasar far beyond it. In June 2109, we may see them shine from almost the same point in the sky.</p>
        <p>On a photographic plate from 1950, you can already pick out the star. Decades later, Gaia measured its motion. The star moves east by about 42 thousandths of an arcsecond each year.</p>
        <p>From Earth, the closest approach is predicted for <strong>22 June 2109</strong>. The model gives a gap of 22.54 milliarcseconds, with a central 95% range of 13.62–32.53. New images can test the prediction as the years pass.</p>
        <a class="btn secondary" data-study="report" hidden>Read the investigation ${icon("arrow")}</a>
      </div>
      <figure class="alignment-figure">
        <div class="chart-head"><label for="alignment-year">Year of projection</label><output for="alignment-year"></output></div>
        <div class="sightline" role="img">
          <div class="fixed-quasar"><span>Quasar</span></div>
          <div class="moving-star"><span>Star</span></div>
          <div class="scale-bar">1″</div>
        </div>
        <input type="range" min="2016" max="2113" value="2016" id="alignment-year" aria-describedby="alignment-caption">
        <div class="chart-years" role="group" aria-label="Jump to year">${[2016, 2030, 2040, 2109].map((year) => `<button type="button" data-year="${year}">${year}</button>`).join("")}</div>
        <figcaption id="alignment-caption">Move the year slider to follow the star. The slider steps through Julian years (J) and shows the gap in arcseconds (″) from the Solar System’s center of mass. It holds the quasar fixed. The June forecast also accounts for Earth’s orbit. The light symbols are enlarged.</figcaption>
        <a class="text-link" data-study="motion" hidden target="_blank" rel="noopener">Gaia DR3 positions and motion ${icon("external")}</a>
      </figure>
    </article>
    <section class="shell keepsake" aria-labelledby="sky-title">
      <a href="./assets/scott-wesney.svg" target="_blank" rel="noopener" aria-label="Open Scott Wesney’s full-size chart">
        <img width="1440" height="1920" src="./assets/scott-wesney.svg" loading="lazy" alt="Scott Wesney’s dedication above a circular chart of the Gaia field">
      </a>
      <div class="story">
        <div class="eyebrow">Gaia DR3 · J2016.0</div>
        <h2 id="sky-title">The sky around the pair</h2>
        <p>This chart is for Scott. It places each of the 197 sources in the study’s reference field at its catalog position. At the very center, inside the small gold ring, are the two lights.</p>
        <p>North is up and east is left. The dotted circles mark distances of 2, 4 and 6 arcminutes from the quasar. Colors and sizes are illustrative.</p>
        <a class="btn secondary" href="./assets/scott-wesney.svg" download="Scott-Wesney.svg">Download the star chart ${icon("download")}</a>
        <a class="text-link" data-study="positions" hidden target="_blank" rel="noopener">Reference positions ${icon("external")}</a>
      </div>
    </section>`;
  connectChart(section);
}
