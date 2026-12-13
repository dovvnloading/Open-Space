// Both engines own their event listeners and history. Switching modes keeps
// the same header geometry and gives each button a stable accessible name.
export function simulatorIdentity(active, switchable = true) {
  const research = active === "research";
  const flights = "Research<em> flights</em>";
  const model = "Generated<em> universe</em>";
  return (
    `<div class="sim-identity">
    <img src="./assets/mark.svg" width="36" height="36" alt="">
    <strong>Universe simulator</strong>
  </div>` +
    (switchable
      ? `<div class="sim-modes" role="group" aria-label="Simulator mode">
    ${
      research
        ? `<span aria-current="true">${flights}</span>`
        : `<button type="button" data-act="researchFlights" aria-label="Research flights">${flights}</button>`
    }
    ${
      research
        ? `<button type="button" data-generated aria-label="Generated universe">${model}</button>`
        : `<span aria-current="true">${model}</span>`
    }
  </div>`
      : "")
  );
}

// A distant dust layer behind the interactive scene, drawn once per frame.
// The calibrated images and the model bodies are always drawn above it.
export function skyLayer(refresh, signal) {
  const image = new Image();
  image.addEventListener("load", refresh, { once: true, signal });
  image.src = "./assets/sidereal.webp";
  return (ctx, width, height, opacity) => {
    if (!image.naturalWidth) return;
    const fit = Math.max(width / image.naturalWidth, height / image.naturalHeight);
    const w = image.naturalWidth * fit,
      h = image.naturalHeight * fit;
    ctx.save();
    ctx.globalAlpha = opacity;
    ctx.drawImage(image, (width - w) / 2, (height - h) / 2, w, h);
    ctx.restore();
  };
}
