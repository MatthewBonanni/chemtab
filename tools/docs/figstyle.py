"""Shared style of the documentation figures, the same as Mallard's: each figure is drawn twice,
for the light and the dark theme of the website, as SVG with a transparent background and real text.

A figure is a function draw(P) -> matplotlib Figure, where P is the theme's palette; save(name, draw)
writes docs/images/<name>-light.svg and <name>-dark.svg. The pages show them with

    ![alt](images/<name>-light.svg#gh-light-mode-only)
    ![alt](images/<name>-dark.svg#gh-dark-mode-only)

which GitHub and the website (docs/assets/extra.css) both honor. Text is Helvetica and math ($...$)
Computer Modern, both embedded as outlines, under an invisible text layer that keeps every label
selectable, searchable, and readable by screen readers.
"""

import html
import os
import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib import font_manager  # noqa: E402
from matplotlib._mathtext_data import tex2uni  # noqa: E402
from matplotlib.colors import ListedColormap  # noqa: E402
from matplotlib.textpath import TextToPath  # noqa: E402

OUT = Path(__file__).resolve().parents[2] / "docs" / "images"

# Okabe and Ito's colorblind-safe categorical palette (Okabe and Ito, Color Universal Design, 2008)
OKABE_ITO = dict(
    black="#000000",
    orange="#E69F00",
    sky="#56B4E9",
    green="#009E73",
    yellow="#F0E442",
    blue="#0072B2",
    vermillion="#D55E00",
    purple="#CC79A7",
)


def _part(name: str, lo: float, hi: float, label: str) -> str:
    """Register the part [lo, hi] of a sequential map under label, for cmap= and plt.get_cmap."""
    if label not in matplotlib.colormaps:
        part = plt.get_cmap(name)(np.linspace(lo, hi, 256))
        matplotlib.colormaps.register(ListedColormap(part, name=label))
    return label


# Sequential maps skip the end that vanishes into each theme's background: viridis's yellow on
# white, its dark purple on the dark page.
VIRIDIS_LIGHT = _part("viridis", 0.0, 0.88, "viridis-light")
VIRIDIS_DARK = _part("viridis", 0.25, 1.0, "viridis-dark")

# Every color a figure uses is one of these keys. Categories take Okabe-Ito colors only; blue is
# Okabe-Ito's blue on the light page and its sky blue on the dark one, where the blue is too dark to
# read. Fields take cmap, a part of viridis (or of another map of its family: cividis, plasma,
# inferno, magma); signed fields a diverging map (RdBu, coolwarm).
# Series are told apart by line styles, markers, or labels on the plot as well as by color.
LIGHT = dict(
    name="light",
    bg="#ffffff",
    fg="#1f1a1d",
    muted="#6b6166",
    line="#3b3338",
    mesh="#c9bfc4",
    faint="#ece6e9",
    panel="#f6f1f3",
    orange=OKABE_ITO["orange"],
    vermillion=OKABE_ITO["vermillion"],
    blue=OKABE_ITO["blue"],
    green=OKABE_ITO["green"],
    purple=OKABE_ITO["purple"],
    cmap=VIRIDIS_LIGHT,
)

DARK = dict(
    name="dark",
    bg="#171114",
    fg="#ece4e7",
    muted="#a99ea3",
    line="#cfc6ca",
    mesh="#4d4247",
    faint="#2a2126",
    panel="#211a1e",
    orange=OKABE_ITO["orange"],
    vermillion=OKABE_ITO["vermillion"],
    blue=OKABE_ITO["sky"],
    green=OKABE_ITO["green"],
    purple=OKABE_ITO["purple"],
    cmap=VIRIDIS_DARK,
)

THEMES = (LIGHT, DARK)

# The branches of an S-curve, everywhere: color, line style and marker each tell them apart
BURNING, UNSTABLE, EXTINGUISHED = 0, 1, 2
BRANCHES = (BURNING, UNSTABLE, EXTINGUISHED)
BRANCH_NAMES = {BURNING: "burning", UNSTABLE: "unstable", EXTINGUISHED: "extinguished"}
BRANCH_STYLES = {BURNING: "-", UNSTABLE: "--", EXTINGUISHED: ":"}
BRANCH_MARKERS = {BURNING: "o", UNSTABLE: "s", EXTINGUISHED: "v"}


def branch_colors(P):
    """The branches' colors: vermillion, blue and gray."""
    return {BURNING: P["vermillion"], UNSTABLE: P["blue"], EXTINGUISHED: P["muted"]}


# Two series compared on one plot (two sources, two transport models, two mechanisms): the first
# blue with filled markers or solid lines, the second orange with open markers or dashed lines
PAIR = ("blue", "orange")

# Text in Helvetica, math in Computer Modern, every glyph an outline (svg.fonttype = "path"), so the
# figures look the same in every browser; generate them where Helvetica is installed.
FONTS = ["Helvetica"]

# Also write PNGs on the site's backgrounds into this directory, for review
PREVIEW = os.environ.get("CHEMTAB_FIGURE_PREVIEW")


def _rc(P):
    return {
        "font.family": FONTS,
        "mathtext.fontset": "cm",
        "font.size": 13,
        "svg.fonttype": "path",
        "svg.hashsalt": "chemtab",
        "text.color": P["fg"],
        "axes.labelcolor": P["fg"],
        "axes.edgecolor": P["muted"],
        "axes.facecolor": "none",
        "axes.titlesize": 14,
        "axes.labelsize": 13,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.color": P["muted"],
        "ytick.color": P["muted"],
        "xtick.labelcolor": P["fg"],
        "ytick.labelcolor": P["fg"],
        "xtick.labelsize": 12,
        "ytick.labelsize": 12,
        "legend.frameon": False,
        "legend.fontsize": 13,
        "figure.facecolor": "none",
        "savefig.facecolor": "none",
        "savefig.transparent": True,
        "lines.linewidth": 1.8,
        "hatch.color": P["muted"],
    }


def _require_fonts():
    props = font_manager.FontProperties(family=FONTS[0])
    found = Path(font_manager.findfont(props, fallback_to_default=False))
    if "helvetica" not in found.name.lower():
        raise SystemExit(f"Helvetica is not installed (found {found}); generate the figures where it is")


def save(name, draw, out=OUT):
    """Draw the figure once per theme and write both SVGs into out."""
    _require_fonts()
    out.mkdir(parents=True, exist_ok=True)
    for P in THEMES:
        with plt.rc_context(_rc(P)):
            fig = draw(P)
            path = out / f"{name}-{P['name']}.svg"
            fig.savefig(
                path, format="svg", bbox_inches="tight", pad_inches=0.04, metadata={"Date": None}, dpi=150
            )
            path.write_text(add_text_layer(path.read_text()))
            if PREVIEW:
                bg = "#ffffff" if P["name"] == "light" else "#171114"
                fig.savefig(
                    Path(PREVIEW) / f"{name}-{P['name']}.png",
                    dpi=110,
                    bbox_inches="tight",
                    pad_inches=0.1,
                    facecolor=bg,
                    transparent=False,
                )
            plt.close(fig)
    print(f"wrote {name}-{{light,dark}}.svg")


# matplotlib writes each outlined label as its string in a comment, then a group placing the glyphs:
# translate to the baseline origin, an optional rotation, and scale(fontsize / FONT_SCALE) with y up.
LABEL = re.compile(
    r'<!-- (?P<text>.*?) -->\s*<g style="[^"]*" transform="(?P<place>translate\([^)]*\)(?: rotate\([^)]*\))?)'
    r' scale\((?P<scale>[-0-9.e]+) -[-0-9.e]+\)">(?P<body>.*?)\n\s*</g>\n',
    re.S,
)
GLYPH = re.compile(r'<path id="([^"]+)"(?: d="([^"]*)")?(?: transform="scale\(([-0-9.e]+)\)")?')
USE = re.compile(
    r'<use xlink:href="#([^"]+)"'
    r'(?: transform="translate\(([-0-9.e]+) [-0-9.e]+\)(?: scale\(([-0-9.e]+)\))?")?'
)
TEXT_FONTS = "Helvetica, Arial, sans-serif"
ACCENTS = {"tilde", "dot", "ddot", "hat", "bar", "vec", "check", "breve", "acute", "grave"}
SUPERSCRIPT = str.maketrans("0123456789-+=()n", "⁰¹²³⁴⁵⁶⁷⁸⁹⁻⁺⁼⁽⁾ⁿ")


def plain(text):
    """A label as the reader sees it: mathtext between $ signs becomes Unicode (Greek letters, accents,
    superscripts), everything else is unchanged."""
    parts = text.split("$")
    return "".join(_math(p) if i % 2 else p for i, p in enumerate(parts))


def _math(tex):
    tokens = re.findall(r"\\[A-Za-z]+|\\.|[{}^_]|[^\\{}^_]", tex)
    return _group(tokens, 0, len(tokens))[0]


def _group(tokens, i, end, single=False):
    out = ""
    while i < end:
        t = tokens[i]
        i += 1
        if t == "}":
            break
        if t == "{":
            piece, i = _group(tokens, i, end)
        elif t in "^_":
            piece, i = _group(tokens, i, end, single=True)
            if t == "^" and all(c in "0123456789-+=()n−" for c in piece):
                piece = piece.replace("−", "-").translate(SUPERSCRIPT)
        elif t.startswith("\\") and t[1:] in ACCENTS:
            base, i = _group(tokens, i, end, single=True)
            piece = base + chr(tex2uni[t[1:]])
        elif t.startswith("\\") and len(t) > 2:
            piece = chr(tex2uni[t[1:]]) if t[1:] in tex2uni else ""
        elif t.startswith("\\"):
            piece = t[1:]
        else:
            piece = "−" if t == "-" else t
        if piece == " " and single:
            continue
        out += piece
        if single:
            break
    return out, i


def _extent(d, scale):
    xs = [float(x) * float(scale or 1) for x in re.findall(r"([-0-9.e]+) [-0-9.e]+", d)]
    return (min(xs), max(xs)) if xs else None


def add_text_layer(svg):
    """Put each outlined label's string over its glyphs as an invisible <text> of the same position,
    size, and width, so the figure's text can be selected, searched, and read aloud."""
    glyphs = {gid: _extent(d, scale) for gid, d, scale in GLYPH.findall(svg)}

    def layer(m):
        scale = float(m["scale"])
        spans = [
            (float(x or 0) + glyphs[gid][0] * float(s or 1), float(x or 0) + glyphs[gid][1] * float(s or 1))
            for gid, x, s in USE.findall(m["body"])
            if glyphs[gid]
        ]
        x0 = min(a for a, _ in spans) * scale
        x1 = max(b for _, b in spans) * scale
        text = html.escape(plain(html.unescape(m["text"])), quote=False)
        return (
            m[0] + f'<text transform="{m["place"]}" x="{x0:.4g}" y="0" textLength="{x1 - x0:.4g}" '
            f'lengthAdjust="spacingAndGlyphs" font-family="{TEXT_FONTS}" '
            f'font-size="{scale * TextToPath.FONT_SCALE:.4g}" fill-opacity="0">{text}</text>\n'
        )

    return LABEL.sub(layer, svg)


def label(ax, x, y, text, P, color=None, size=13, box=False, **kw):
    """Text on a plot; box puts it on the page background (over a mesh); kw passes ha, va, rotation..."""
    kw.setdefault("ha", "center")
    kw.setdefault("va", "center")
    if box:
        kw["bbox"] = dict(boxstyle="round,pad=0.25", facecolor=P["bg"], edgecolor="none", alpha=0.9)
    return ax.text(x, y, text, color=color or P["fg"], fontsize=size, **kw)


def bare(ax):
    """An axis with equal aspect and nothing but the drawing."""
    ax.set_aspect("equal")
    ax.axis("off")
    return ax
