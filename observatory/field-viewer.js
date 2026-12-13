import { icon } from "./icons.js";

// Source samples are 0.25 arcseconds on the quasar's tangent plane.
// Zooming changes only the crop. The plate itself is always the same JPEG.
export function attachPhotograph(section) {
  const modal = document.createElement("dialog");
  modal.className = "sky-view";
  modal.setAttribute("aria-labelledby", "sky-view-title");
  modal.innerHTML = `
    <header><h2 id="sky-view-title">A star and a quasar</h2>
      <button type="button" aria-label="Close photograph" data-exit>${icon("x")}</button>
    </header>
    <div class="sky-window">
      <canvas tabindex="0" aria-label="North-up Pan-STARRS1 mosaic. Drag or use arrow keys to pan, plus and minus to zoom."></canvas>
      <span class="sky-scale"></span>
      <span class="sky-direction">N ↑ · E ←</span>
      <span class="sky-marker" aria-hidden="true"></span>
      <span class="sky-label">Quasar</span><span class="sky-label">Star</span>
      <span class="sky-error" hidden>Photograph unavailable</span>
    </div>
    <div class="sky-tools">
      <button type="button" data-full>Full field</button>
      <button type="button" data-pair>The pair</button>
      <button type="button" data-out aria-label="Zoom out">−</button>
      <button type="button" data-in aria-label="Zoom in">+</button>
    </div>
    <p>Pan-STARRS1 Surveys · STScI · i, r, g composite</p>
    <p>Drag to pan. Color and contrast are stretched. Dark cores in bright stars can be gaps in the survey data.</p>
    <a class="text-link" href="./assets/scott-field.jpg" target="_blank" rel="noopener">Open 3000 × 3000 image ${icon("external")}</a>`;
  section.append(modal);
  const find = (s) => modal.querySelector(s);
  const canvas = find("canvas");
  const context = canvas.getContext("2d");
  const plate = new Image();
  const labels = modal.querySelectorAll(".sky-label");
  const size = 3000;
  let x, y, span, drag;
  function draw() {
    if (!modal.open || !plate.naturalWidth) return;
    if (!context) {
      find(".sky-error").hidden = false;
      return;
    }
    const half = span / 2;
    x = Math.min(size - half, Math.max(half, x));
    y = Math.min(size - half, Math.max(half, y));
    const resolution = Math.round(canvas.clientWidth * Math.min(3, devicePixelRatio));
    if (resolution !== canvas.width || resolution !== canvas.height) canvas.width = canvas.height = resolution;
    context.imageSmoothingQuality = "high";
    context.drawImage(plate, x - half, y - half, span, span, 0, 0, resolution, resolution);
    const scale = [1, 2, 5, 10, 20, 30, 60, 120].filter(s => s * 4 <= span / 5).pop();
    find(".sky-scale").textContent = scale >= 60 ? scale / 60 + "′" : scale + "″";
    find(".sky-scale").style.width = 400 * scale / span + "%";
    const centerY = 50 + (1500 - y) * 100 / span;
    const centerX = 50 + (1508 - x) * 100 / span;
    const marker = find(".sky-marker");
    marker.hidden = span < 250;
    marker.style.left = centerX + "%";
    marker.style.top = centerY + "%";
    marker.style.width = 3200 / span + "%";
    labels.forEach((label, i) => {
      const left = centerX + (i ? 800 : -800) / span;
      label.hidden = span > 90 || left < 10 || left > 90 || centerY < 22 || centerY > 78;
      label.style.left = left + "%";
      label.style.top = centerY + (i ? -16 : 16) + "%";
    });
    find("[data-in]").disabled = span <= 48;
    find("[data-out]").disabled = span === size;
  }
  function reset(pair) {
    x = pair ? 1508 : 1500;
    y = 1500;
    span = pair ? 64 : size;
    draw();
  }
  function zoom(by) {
    span = Math.max(48, Math.min(size, span * by));
    draw();
  }
  plate.onload = draw;
  plate.onerror = () => { find(".sky-error").hidden = false; };
  const observer = new ResizeObserver(draw);
  for (const button of section.querySelectorAll("[data-photo]")) {
    button.onclick = () => {
      if (!plate.src) plate.src = "./assets/scott-field.jpg";
      modal.showModal();
      observer.observe(canvas);
      reset(button.dataset.photo === "pair");
    };
  }
  modal.onclose = () => { observer.disconnect(); drag = null; };
  modal.onclick = e => {
    if (e.target !== modal) return;
    const box = modal.getBoundingClientRect();
    if (e.clientX < box.left || e.clientX > box.right || e.clientY < box.top || e.clientY > box.bottom)
      modal.close();
  };
  find("[data-exit]").onclick = () => modal.close();
  find("[data-full]").onclick = () => reset(false);
  find("[data-pair]").onclick = () => reset(true);
  find("[data-in]").onclick = () => zoom(.5);
  find("[data-out]").onclick = () => zoom(2);
  canvas.onkeydown = e => {
    const step = span / 8;
    switch (e.key) {
      case "ArrowLeft": x -= step; break;
      case "ArrowRight": x += step; break;
      case "ArrowUp": y -= step; break;
      case "ArrowDown": y += step; break;
      case "+": case "=": zoom(.5); break;
      case "-": zoom(2); break;
      default: return;
    }
    e.preventDefault();
    draw();
  };
  canvas.onpointerdown = e => {
    if (!e.isPrimary) return;
    drag = [x, y, e.clientX, e.clientY];
    canvas.setPointerCapture(e.pointerId);
  };
  canvas.onpointermove = e => {
    if (!drag || !e.isPrimary) return;
    x = drag[0] + (drag[2] - e.clientX) * span / canvas.clientWidth;
    y = drag[1] + (drag[3] - e.clientY) * span / canvas.clientHeight;
    draw();
  };
  canvas.onlostpointercapture = () => { drag = null; };
}
