"""Draw the dedication's two vector charts. Run with fonttools[woff] installed."""
import csv
import math
from pathlib import Path

from fontTools.pens.svgPathPen import SVGPathPen
from fontTools.ttLib import TTFont

SITE = Path(__file__).resolve().parents[1]
SOURCES = SITE.parent / "results/star-quasar-alignments/plate-reference.csv"
ASSETS = SITE / "assets"
QUASAR = "2124576942438079872"
STAR = "2124576942440058752"
GOLD = "#edc991"
PAPER = "#fff5e5"


def lettering(text, baseline, size, face="instrument-serif", tracking=0):
    """Outline the lettering so the downloadable SVG can travel without fonts."""
    font = TTFont(ASSETS / f"fonts/{face}.woff2")
    scale = size / font["head"].unitsPerEm
    glyphs = font.getGlyphSet()
    offset = 0
    paths = []
    for char in text:
        glyph = glyphs[font.getBestCmap()[ord(char)]]
        pen = SVGPathPen(glyphs)
        glyph.draw(pen)
        if char != " ":
            paths.append(f'<path transform="translate({offset:.2f})" d="{pen.getCommands()}"/>')
        offset += glyph.width + tracking / scale
    x = 720 - (offset * scale - tracking) / 2
    return (f'<g aria-label="{text}" transform="translate({x:.2f} {baseline}) scale({scale} -{scale})">'
            + "".join(paths) + "</g>")


def plate():
    """Gnomonic projection about the quasar. North up, east left, 80 units per arcminute."""
    with SOURCES.open(encoding="utf8", newline="") as handle:
        rows = {r["source_id"]: r for r in csv.DictReader(handle)}
    center = rows[QUASAR]
    dec0 = math.radians(float(center["dec"]))
    scale = math.degrees(1) * 60 * 80
    stars = []
    for identifier, row in rows.items():
        dec = math.radians(float(row["dec"]))
        da = math.radians(float(row["ra"]) - float(center["ra"]))
        z = math.sin(dec0) * math.sin(dec) + math.cos(dec0) * math.cos(dec) * math.cos(da)
        x = -scale * math.cos(dec) * math.sin(da) / z
        y = -scale * (math.cos(dec0) * math.sin(dec) - math.sin(dec0) * math.cos(dec) * math.cos(da)) / z
        assert math.hypot(x, y) < 500
        r = 1.7 + (19 - float(row["phot_g_mean_mag"])) ** 1.32 * 0.36
        color = PAPER if float(row["bp_rp"] or 1) > 0.85 else "#b5d9ff"
        if identifier in (STAR, QUASAR):
            r, color = 2.4, GOLD if identifier == STAR else "#b5d9ff"
        flare = ""
        if r > 3.7:
            flare = f'<use href="#flare" transform="scale({r:.3f})"/>'
        stars.append(f'<g id="gaia-{identifier}" transform="translate({x:.3f} {y:.3f})" fill="{color}">'
                     f'{flare}<circle r="{r:.3f}"/></g>')
    ticks = []
    for degree in range(360):
        tip = 535 if degree % 30 == 0 else 525 if degree % 5 == 0 else 516
        ticks.append(f'<path transform="rotate({degree})" d="M0 -509V-{tip}"/>')
    return f"""<defs>
    <radialGradient id="ink"><stop stop-color="#20334d"/><stop offset="1" stop-color="#080f1b"/></radialGradient>
    <radialGradient id="bloom"><stop stop-color="#ffdeae" stop-opacity=".63"/><stop offset=".35" stop-color="#ffdda4" stop-opacity=".12"/><stop offset="1" stop-color="#ffc790" stop-opacity="0"/></radialGradient>
    <g id="flare"><circle r="6" fill="url(#bloom)"/><path d="M0 -4L.2 -.2 4 0 .2 .2 0 4 -.2 .2 -4 0 -.2 -.2Z"/></g>
    </defs>
    <circle r="547" fill="url(#ink)" stroke="#977855"/>
    <g fill="none" stroke="{GOLD}">
      <circle r="540"/><circle r="500" stroke-opacity=".5"/>
      <g stroke-opacity=".72">{''.join(ticks)}</g>
      <g stroke-opacity=".2" stroke-dasharray="3 7">
        <circle r="160"/><circle r="320"/><circle r="480"/>
        <path d="M0 -500V500M-500 0H500M-354 -354L354 354M-354 354L354 -354"/>
      </g>
      <circle r="21" fill="url(#bloom)"/><path d="M0 -35V-17M0 35V17M-35 0H-17M35 0H17"/>
    </g>
    <g font-family="Georgia,serif" font-size="26" text-anchor="middle" fill="{GOLD}">
      <text y="-568">N</text><text y="586">S</text><text x="-576" y="9">E</text><text x="576" y="9">W</text>
    </g>
    {chr(10).join(stars)}"""


def render():
    field = plate()
    title = "<title>Scott Wesney · A star and a quasar</title>"
    desc = ("<desc>Gaia DR3 reference field at J2016.0. North up, east left. The central reticle "
            "marks the foreground star and background quasar. Dotted circles at 2, 4 and 6 arcminutes.</desc>")
    chart = f"""<svg xmlns="http://www.w3.org/2000/svg" viewBox="-600 -600 1200 1200" width="1200" height="1200">
    {title}{desc}
    {field}
</svg>
"""
    poster = f"""<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1440 1920" width="1440" height="1920">
    {title}{desc}
    <rect width="1440" height="1920" fill="#080e18"/>
    <g fill="none" stroke="#ab8a60"><rect x="40" y="40" width="1360" height="1840"/>
      <rect x="49" y="49" width="1342" height="1822" stroke-opacity=".46"/>
      <path d="M573 116H678M762 116H867M573 1748H867"/>
    </g>
    <g fill="{GOLD}">
      <path d="M720 88Q722 114 745 116Q722 118 720 144Q718 118 695 116Q718 114 720 88Z"/>
      {lettering("IN MEMORY OF MY BROTHER", 204, 22, "plex-mono", 7)}
      <g fill="{PAPER}">{lettering("Scott Wesney", 343, 149)}</g>
      <g transform="translate(720 985)">{field}</g>
      {lettering("A star and a quasar", 1665, 56)}
      <g fill="{PAPER}">{lettering("GAIA DR3   /   J2016.0   /   RINGS AT 2, 4, 6 ARCMIN", 1715, 18, "plex-mono", 2)}</g>
      {lettering("OPEN SPACE OBSERVATORY", 1818, 19, "plex-mono", 6)}
    </g>
</svg>
"""
    for name, content in (("gaia-field", chart), ("scott-wesney", poster)):
        (ASSETS / f"{name}.svg").write_text(content, encoding="utf8", newline="\n")


if __name__ == "__main__":
    render()
