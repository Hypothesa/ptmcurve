#!/usr/bin/env python3
"""Generate the ptmcurve marks (SVG) in docs/assets/brand/. Needs only the standard library.

The mark draws what ptmcurve does: a smooth posterior curve with its 90 % and 50 % bands (teal) through only three
observations of a PTM site (the amber P), with the curve's velocity as a tangent arrow, on a copper time axis. Navy
tile, copper accent and the orange-to-red course through white observation dots are the visual language shared with
the sibling projects PhosKinTime, KinOpt, TFOpt and PhosKinTime-Vis. The wordmark's letters "ptmcurve" are drawn
here as monoline strokes (original shapes, no font outlines), so they render identically everywhere; the subtitle is
SVG text in the viewer's sans-serif font. All shapes are original; no third-party logo, glyph or font file is used.

Usage:
    python3 tools/build_brand.py
Rasters (logo-512.png, apple-touch-icon.png, favicon.ico) are made from the SVGs with Inkscape when it is on PATH.
"""
import argparse
import math
import shutil
import struct
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "docs" / "assets" / "brand"
NAVY, GRID, COPPER = "#1f2a44", "#34415f", "#c4692f"
ORANGE, AMBER, RED, TEAL, BLUE, EDGE = "#ff9f1c", "#ffbf69", "#e71d36", "#2ec4b6", "#3a8fd6", "#8fa3c7"
SUBTITLE = "Curves with uncertainty for sparse PTM time series"
SUBTITLE_FONT = "'Segoe UI', 'Helvetica Neue', Helvetica, Arial, sans-serif"


def curve(t):
    """The drawn posterior mean on the 512 canvas: a rise and a slow return, x from 104 to 420."""
    x = 104 + 316 * t
    y = 360 - 190 * math.exp(-((t - 0.38) / 0.24) ** 2) + 40 * t
    return x, y


def band_path(half_width):
    """Closed band around the curve; wider between the observations than at them."""
    obs = (0.0, 0.38, 1.0)
    pts_up, pts_dn = [], []
    for i in range(41):
        t = i / 40
        x, y = curve(t)
        w = half_width * (0.35 + 0.65 * min(abs(t - o) for o in obs) / 0.31)
        pts_up.append((x, y - w))
        pts_dn.append((x, y + w))
    ring = pts_up + pts_dn[::-1]
    return "M" + "L".join(f"{x:.1f} {y:.1f}" for x, y in ring) + "Z"


def mean_path(n=41):
    return "M" + "L".join("{:.1f} {:.1f}".format(*curve(i / (n - 1))) for i in range(n))


def mark(prefix="m"):
    """The full mark on a 512 x 512 canvas (returns inner SVG)."""
    grid = (f'<g clip-path="url(#{prefix}-tile)"><rect width="512" height="512" fill="{NAVY}"/>'
            f'<path d="M64 0V512M0 64H512M256 0V512M0 256H512M448 0V512M0 448H512" stroke="{GRID}" '
            f'stroke-width="3" fill="none"/></g>')
    axis = (f'<path d="M84 96V432H440" fill="none" stroke="{COPPER}" stroke-width="16" stroke-linecap="round" '
            f'stroke-linejoin="round"/>'
            + "".join(f'<path d="M{x:.0f} 432V452" stroke="{COPPER}" stroke-width="12" stroke-linecap="round"/>'
                      for x in (curve(0)[0], curve(0.38)[0], curve(1)[0])))
    bands = (f'<path d="{band_path(64)}" fill="{TEAL}" opacity="0.28"/>'
             f'<path d="{band_path(30)}" fill="{TEAL}" opacity="0.5"/>')
    mean = f'<path d="{mean_path()}" stroke="url(#{prefix}-wave)" stroke-width="18" fill="none" stroke-linecap="round"/>'
    # velocity: the tangent at a point just before the peak, where it leaves the curved mean visibly
    t0, h = 0.27, 1e-3
    (x0, y0), (x1, y1) = curve(t0), curve(t0 + h)
    dx, dy = x1 - x0, y1 - y0
    n = math.hypot(dx, dy)
    ux, uy = dx / n, dy / n
    tip = (x0 + 120 * ux, y0 + 120 * uy)
    px, py = -uy, ux
    head = (f"M{tip[0]:.1f} {tip[1]:.1f}L{tip[0] - 32 * ux + 18 * px:.1f} {tip[1] - 32 * uy + 18 * py:.1f}"
            f"L{tip[0] - 32 * ux - 18 * px:.1f} {tip[1] - 32 * uy - 18 * py:.1f}Z")
    shaft = f"M{x0:.1f} {y0:.1f}L{tip[0] - 26 * ux:.1f} {tip[1] - 26 * uy:.1f}"
    velocity = (f'<path d="{shaft}" stroke="{NAVY}" stroke-width="17" stroke-linecap="round"/>'
                f'<path d="{head}" fill="#ffffff" stroke="{NAVY}" stroke-width="6" stroke-linejoin="round"/>'
                f'<path d="{shaft}" stroke="#ffffff" stroke-width="9" stroke-linecap="round"/>'
                f'<circle cx="{x0:.1f}" cy="{y0:.1f}" r="9" fill="{NAVY}" stroke="#ffffff" stroke-width="5"/>')
    dots = "".join('<circle cx="{:.1f}" cy="{:.1f}" r="15" fill="#ffffff" stroke="{}" stroke-width="6"/>'
                   .format(*curve(t), NAVY) for t in (0.0, 0.38, 1.0))
    phosphate = (f'<circle cx="400" cy="128" r="44" fill="{AMBER}" stroke="{NAVY}" stroke-width="8"/>'
                 f'<path d="M388 152V104H405a14 14 0 0 1 0 28H388" fill="none" stroke="{NAVY}" stroke-width="11" '
                 f'stroke-linecap="round" stroke-linejoin="round"/>')
    return (f'<defs><linearGradient id="{prefix}-wave" gradientUnits="userSpaceOnUse" x1="104" y1="0" x2="420" y2="0">'
            f'<stop offset="0" stop-color="{ORANGE}"/><stop offset="0.55" stop-color="{AMBER}"/>'
            f'<stop offset="1" stop-color="{RED}"/></linearGradient>'
            f'<clipPath id="{prefix}-tile"><rect width="512" height="512" rx="104"/></clipPath></defs>'
            f'{grid}{axis}{bands}{mean}{velocity}{dots}{phosphate}')


def favicon():
    """Simplified mark that stays legible at 16 px: tile, band, curve, three observations, copper axis."""
    s = 64 / 512

    def p(t):
        x, y = curve(t)
        return x * s, y * s

    band = "M" + "L".join(f"{x * s:.1f} {y * s:.1f}" for x, y in
                          [(curve(i / 20)[0], curve(i / 20)[1] - 40) for i in range(21)]
                          + [(curve(i / 20)[0], curve(i / 20)[1] + 40) for i in range(20, -1, -1)]) + "Z"
    line = "M" + "L".join("{:.1f} {:.1f}".format(*p(i / 20)) for i in range(21))
    dots = "".join('<circle cx="{:.1f}" cy="{:.1f}" r="3.6" fill="#ffffff"/>'.format(*p(t)) for t in (0.0, 0.38, 1.0))
    return (f'<rect width="64" height="64" rx="14" fill="{NAVY}"/>'
            f'<path d="M10 11V54H56" fill="none" stroke="{COPPER}" stroke-width="3.5" stroke-linecap="round" '
            f'stroke-linejoin="round"/>'
            f'<path d="{band}" fill="{TEAL}" opacity="0.45"/>'
            f'<path d="{line}" stroke="{ORANGE}" stroke-width="4.5" fill="none" stroke-linecap="round"/>{dots}')


# Monoline glyphs, x-height 54 (top y = 58), baseline y = 112, descender to 134, ascender to 40.
GLYPHS = {
    "p": (lambda x: f"M{x + 6} 58V136M{x + 6} 85a23 27 0 1 0 46 0a23 27 0 1 0 -46 0", 60),
    "t": (lambda x: f"M{x + 14} 40V98q0 14 14 14h8M{x + 2} 60H{x + 34}", 42),
    "m": (lambda x: f"M{x + 6} 58V112M{x + 6} 78q0 -20 18 -20q18 0 18 20V112M{x + 42} 78q0 -20 18 -20q18 0 18 20V112",
          86),
    "c": (lambda x: f"M{x + 48} 66q-8 -8 -20 -8q-24 0 -24 27q0 27 24 27q12 0 20 -8", 56),
    "u": (lambda x: f"M{x + 6} 58V90q0 22 22 22q22 0 22 -22M{x + 50} 58V112", 58),
    "r": (lambda x: f"M{x + 6} 58V112M{x + 6} 82q0 -24 30 -24", 42),
    "v": (lambda x: f"M{x + 2} 58L{x + 26} 112L{x + 50} 58", 54),
    "e": (lambda x: f"M{x + 6} 86H{x + 50}q0 -28 -22 -28q-24 0 -24 27q0 27 26 27q14 0 20 -8", 58),
}


def letters(text, x, color, width=15):
    """``text`` as stroked monoline glyphs starting at ``x``; returns (svg, advance width)."""
    parts, pen = [], x
    for ch in text:
        draw, advance = GLYPHS[ch]
        parts.append(draw(pen))
        pen += advance
    return (f'<path d="{"".join(parts)}" fill="none" stroke="{color}" stroke-width="{width}" '
            f'stroke-linecap="round" stroke-linejoin="round"/>'), pen - x


def svg(view_w, view_h, body, label):
    return (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {view_w} {view_h}" role="img" '
            f'aria-label="{label}">{body}</svg>\n')


def wordmark(ink, accent, sub):
    a, wa = letters("ptm", 196, ink)
    b, wb = letters("curve", 196 + wa + 8, accent)
    c = (f'<text x="198" y="176" font-family="{SUBTITLE_FONT}" font-size="30" font-weight="600" '
         f'fill="{sub}">{SUBTITLE}</text>')
    width = round(max(196 + wa + 8 + wb, 198 + 0.56 * 30 * len(SUBTITLE)) + 12)
    icon = f'<g transform="translate(0 6) scale({168 / 512})">{mark("w")}</g>'
    return svg(width, 184, icon + a + b + c, f"ptmcurve: {SUBTITLE}")


def svgs() -> dict:
    """Every SVG mark, by file name (what ``main`` writes)."""
    return {
        "logo.svg": svg(512, 512, mark(), "ptmcurve"),
        "favicon.svg": svg(64, 64, favicon(), "ptmcurve"),
        "wordmark-light.svg": wordmark(NAVY, "#12857b", "#a3531f"),
        "wordmark-dark.svg": wordmark("#f4f6fb", TEAL, "#e8935c"),
    }


def rasters():
    """PNG and ICO versions, if Inkscape is available."""
    inkscape = shutil.which("inkscape")
    if not inkscape:
        print("inkscape not found: rasters not written")
        return
    for name, src, size in (("logo-512.png", "logo.svg", 512), ("apple-touch-icon.png", "logo.svg", 180),
                            ("favicon-16.png", "favicon.svg", 16), ("favicon-32.png", "favicon.svg", 32),
                            ("favicon-48.png", "favicon.svg", 48)):
        subprocess.run([inkscape, str(OUT / src), "-w", str(size), "-h", str(size), "-o", str(OUT / name)],
                       check=True, capture_output=True)
    # ICO container with PNG entries (16, 32, 48)
    images = [(s, (OUT / f"favicon-{s}.png").read_bytes()) for s in (16, 32, 48)]
    head = bytearray(6 + 16 * len(images))
    struct.pack_into("<HHH", head, 0, 0, 1, len(images))
    offset = len(head)
    for i, (s, data) in enumerate(images):
        struct.pack_into("<BBBBHHII", head, 6 + 16 * i, s, s, 0, 0, 1, 32, len(data), offset)
        offset += len(data)
    (OUT / "favicon.ico").write_bytes(bytes(head) + b"".join(d for _, d in images))
    for s in (16, 32, 48):
        (OUT / f"favicon-{s}.png").unlink()


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--no-rasters", action="store_true", help="write only the SVGs")
    args = ap.parse_args(argv)
    OUT.mkdir(parents=True, exist_ok=True)
    for name, text in svgs().items():
        (OUT / name).write_text(text)
    # The HTML figures inline the favicon; the crate package holds only src/.
    (ROOT / "src" / "plot" / "favicon.svg").write_text(svgs()["favicon.svg"])
    if not args.no_rasters:
        rasters()
    print("wrote", ", ".join(sorted(p.name for p in OUT.iterdir())))


if __name__ == "__main__":
    main()
