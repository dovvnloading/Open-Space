import test from "node:test";
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { alignment, foreground, background, dedication, fieldChart, fieldPointing } from "../observatory/dedication.js";

const read = (path) => readFileSync(new URL("../" + path, import.meta.url), "utf8");
const source = "results/star-quasar-alignments/";
const catalog = JSON.parse(read("observatory/data/catalog.json"));
function table(path) {
  const [keys, ...lines] = read(source + path)
    .trim()
    .split(/\r?\n/);
  return lines.map((line) => {
    const columns = line.split(",");
    return Object.fromEntries(keys.split(",").map((key, i) => [key, columns[i]]));
  });
}

test("only the dedicated investigation links to Scott Wesney's chart", () => {
  const matches = catalog.records.filter(dedication);
  assert.equal(matches.length, 1);
  const record = matches[0];
  assert.ok(read(record.path).includes(dedication(record)));
  const pointing = fieldPointing(record);
  assert.equal(pointing.raDeg, background.ra);
  assert.equal(pointing.decDeg, background.dec);
  assert.equal(pointing.source.url, catalog.repository + "/blob/" + catalog.revision + "/" + source + "gaia-2109.csv");
  assert.equal(
    fieldChart(record).url,
    catalog.repository + "/blob/" + catalog.revision + "/" + source + "plate-reference.csv",
  );
});

test("the motion plot uses the frozen Gaia inputs and reproduces published barycentric separations", () => {
  const inputs = table("gaia-2109.csv");
  for (const [id, expected] of [
    ["2124576942440058752", foreground],
    ["2124576942438079872", background],
  ]) {
    const row = inputs.find((item) => item.source_id === id);
    assert.equal(Number(row.ref_epoch), 2016);
    for (const key of Object.keys(expected)) assert.equal(Number(row[key]), expected[key]);
  }
  assert.equal(alignment(2016).separation.toFixed(2), "3.90");
  assert.equal(alignment(2030).separation.toFixed(3), "3.317");
  assert.equal(alignment(2040).separation.toFixed(3), "2.899");
  assert.ok(alignment(2109).east < 0 && alignment(2110).east > 0);
  assert.ok(alignment(2109).north < 0);
});

test("both field renderings preserve all reference sources, north up and east left", () => {
  const rows = table("plate-reference.csv");
  assert.equal(rows.length, 197);
  for (const file of ["gaia-field.svg", "scott-wesney.svg"]) {
    const svg = read("observatory/assets/" + file);
    const sources = new Map(
      [...svg.matchAll(/id="gaia-(\d+)" transform="translate\(([-.\d]+) ([-.\d]+)\)"/g)].map(
        ([, id, x, y]) => [id, [+x, +y]],
      ),
    );
    assert.equal(sources.size, rows.length);
    for (const { source_id, ra, dec } of rows) {
      const [x, y] = sources.get(source_id);
      // Local linear approximation limits the error at the edge of the six-arcminute field.
      assert.ok(Math.abs(x + (ra - background.ra) * Math.cos((dec * Math.PI) / 180) * 4800) < 0.01);
      assert.ok(Math.abs(y + (dec - background.dec) * 4800) < 1);
    }
    assert.equal(Math.hypot(...sources.get("2124576942438079872")), 0);
  }
});

test("the charts embed the full survey mosaic and the same close-up used on the page", () => {
  const asset = (name) => readFileSync(new URL("../observatory/assets/" + name, import.meta.url));
  const field = asset("scott-field.jpg").toString("base64");
  const detail = asset("scott-pair.png").toString("base64");
  for (const file of ["gaia-field.svg", "scott-wesney.svg"]) {
    const svg = asset(file).toString();
    assert.ok(svg.includes('href="data:image/jpeg;base64,' + field + '"'));
    if (file === "scott-wesney.svg") assert.ok(svg.includes('href="data:image/png;base64,' + detail + '"'));
  }
  const receipts = JSON.parse(asset("scott-field.json"));
  for (const tile of ["049", "059"]) {
    for (const band of "gri") {
      const input = receipts[tile + "-" + band];
      const url = new URL(input.url);
      assert.equal(Number(url.searchParams.get("ra")), background.ra);
      assert.equal(Number(url.searchParams.get("dec")), background.dec);
      assert.ok(url.searchParams.get("red").endsWith("2335." + tile + ".stk." + band + ".unconv.fits"));
      assert.match(input.pixels_sha256, /^[a-f0-9]{64}$/);
    }
  }
});
