"""Draw the dedication's two vector charts. Run with fonttools[woff] installed."""
import base64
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


def photo(filename):
    mime = 'png' if filename.endswith('.png') else 'jpeg'
    payload = base64.b64encode((ASSETS / filename).read_bytes()).decode('ascii')
    return f"data:image/{mime};base64,{payload}"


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
        radius = 3.8 + max(0, 18 - float(row["phot_g_mean_mag"])) * 0.87
        if identifier in (STAR, QUASAR):
            radius = 2.3
        stars.append(f'<g id="gaia-{identifier}" transform="translate({x:.3f} {y:.3f})">'
                     f'<circle r="{radius:.2f}"/></g>')
    ticks = []
    for degree in range(360):
        tip = 534 if degree % 30 == 0 else 525 if degree % 5 == 0 else 516
        ticks.append(f'<path transform="rotate({degree})" d="M0 -509V-{tip}"/>')
    return f"""<defs>
      <clipPath id="aperture"><circle r="500"/></clipPath>
      <radialGradient id="bezel"><stop offset=".9" stop-color="#162435"/><stop offset="1" stop-color="#080e18"/></radialGradient>
    </defs>
    <circle r="548" fill="url(#bezel)" stroke="#977855"/>
    <image x="-500" y="-500" width="1000" height="1000" clip-path="url(#aperture)" href="{photo('scott-field.jpg')}"/>
    <g fill="none" stroke="{GOLD}">
      <circle r="540"/><circle r="500" stroke-opacity=".6"/>
      <g stroke-opacity=".76">{''.join(ticks)}</g>
      <g stroke-opacity=".42" stroke-dasharray="2 6" stroke-width=".9">
        <circle r="160"/><circle r="320"/><circle r="480"/>
      </g>
      <g stroke-opacity=".38" stroke-width=".62">
        {chr(10).join(stars)}
      </g>
      <circle r="17" stroke-width="1.4"/>
      <path d="M0 -32V-13M0 32V13M-32 0H-13M32 0H13"/>
    </g>
    <g font-family="Georgia,serif" font-size="26" text-anchor="middle" fill="{GOLD}">
      <text y="-564">N</text><text y="583">S</text><text x="-574" y="9">E</text><text x="574" y="9">W</text>
    </g>"""


def render():
    field = plate()
    title = "<title>Scott Wesney · A star and a quasar</title>"
    desc = ("<desc>Pan-STARRS1 i, r, g survey mosaic with 197 Gaia DR3 positions at J2016.0. "
            "North up, east left. Rings at 2, 4 and 6 arcminutes. The central circle marks the pair.</desc>")
    chart = f"""<svg xmlns="http://www.w3.org/2000/svg" viewBox="-600 -600 1200 1200" width="3600" height="3600">
    {title}{desc}
    {field}
</svg>
"""
    poster = f"""<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1440 1920" width="4320" height="5760">
    {title}{desc}
    <rect width="1440" height="1920" fill="#080e18"/>
    <g fill="none" stroke="#ab8a60"><rect x="40" y="40" width="1360" height="1840"/>
      <rect x="49" y="49" width="1342" height="1822" stroke-opacity=".46"/>
      <path d="M573 100H678M762 100H867M500 1740H940"/>
    </g>
    <g fill="{GOLD}">
      <path d="M720 73Q722 98 745 100Q722 102 720 127Q718 102 695 100Q718 98 720 73Z"/>
      {lettering("IN MEMORY OF MY BROTHER", 161, 21, "plex-mono", 7)}
      <g fill="{PAPER}">{lettering("Scott Wesney", 287, 139)}</g>
      <g transform="translate(720 908)">{field}</g>
      <clipPath id="detail"><circle cx="720" cy="1612" r="100"/></clipPath>
      <image href="{photo('scott-pair.png')}" x="620" y="1512" width="200" height="200" clip-path="url(#detail)"/>
      <g fill="none" stroke="{GOLD}">
        <circle cx="720" cy="1612" r="100"/><circle cx="720" cy="1612" r="106" opacity=".35"/>
        <path d="M538 1612H645M795 1612H902"/>
      </g>
      <g transform="translate(-317 0)">
        {lettering("BACKGROUND", 1599, 16, "plex-mono", 4)}
        <g fill="{PAPER}">{lettering("Quasar", 1654, 57)}</g>
      </g>
      <g transform="translate(317 0)">
        {lettering("FOREGROUND", 1599, 16, "plex-mono", 4)}
        <g fill="{PAPER}">{lettering("Star", 1654, 57)}</g>
      </g>
      <g fill="{PAPER}">{lettering("PAN-STARRS1   /   GAIA DR3   /   DETAIL 16 ARCSEC", 1789, 18, "plex-mono", 2)}</g>
      {lettering("OPEN SPACE OBSERVATORY", 1839, 17, "plex-mono", 6)}
    </g>
</svg>
"""
    for name, content in (("gaia-field", chart), ("scott-wesney", poster)):
        (ASSETS / f"{name}.svg").write_text(content, encoding="utf8", newline="\n")


if __name__ == "__main__":
    render()
