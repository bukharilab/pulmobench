"""Figure: the ranking task and the three hand-built scorers on one graph fragment.
Same palette and symbols as pulmobench_overview_figure.py."""
import math

PW, PH = 800, 600            # one panel
W, H = 2 * PW, 2 * PH        # 2 x 2 panels, no legend
PURPLE, GREEN, CORAL, GREY = "#B57EDC", "#A3D46E", "#D4705E", "#A8A8A8"
C_DEG, C_MECH, C_ANA = "#5FB85A", "#E8963C", "#6E6EF0"
DARK, RED, EDGE, FAINT = "#111111", "#C0392B", "#555555", "#D9D9D9"
RED = "#9B111E"
F = 'font-family="Helvetica, Arial, DejaVu Sans, sans-serif"'
o = [f'<rect width="{W}" height="{H}" fill="#ffffff"/>']


def t(x, y, s, size=26, w="normal", c=DARK, a="middle", it=False):
    st = ' font-style="italic"' if it else ""
    o.append(f'<text x="{x}" y="{y}" {F} font-size="{size}" font-weight="{w}" fill="{c}" text-anchor="{a}"{st}>{s}</text>')


def circ(x, y, r, fill, stroke=DARK, sw=3, dash=None):
    d = f' stroke-dasharray="{dash}"' if dash else ""
    o.append(f'<circle cx="{x}" cy="{y}" r="{r}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"{d}/>')


def line(x1, y1, x2, y2, c=EDGE, sw=3, dash=None):
    d = f' stroke-dasharray="{dash}"' if dash else ""
    o.append(f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="{c}" stroke-width="{sw}" stroke-linecap="round"{d}/>')


# ---- one fragment, drawn in every panel (local coordinates) ----
R = 24
N = {
    "c":  (110, 300, PURPLE), "x": (670, 300, CORAL),
    "g1": (390, 150, GREEN), "g2": (390, 230, GREEN), "g3": (240, 165, GREEN),
    "z":  (240, 85, GREY),                                   # disease of g3, not x
    "y1": (300, 360, GREY), "y2": (430, 490, GREY),         # shared indications
    "y3": (170, 480, GREY), "y4": (55, 420, GREY),          # other indications of c
    "a1": (560, 400, PURPLE), "a2": (595, 500, PURPLE), "a3": (735, 420, PURPLE),
    "w":  (745, 525, GREY),                                  # indication of a3 only
}
E = {  # name: (u, v, kind)   kind: dg, gx, gx_kd, dx
    "c-g1": ("c", "g1", "dg"), "c-g2": ("c", "g2", "dg"), "c-g3": ("c", "g3", "dg"),
    "g1-x": ("g1", "x", "gx"), "g2-x": ("g2", "x", "gx_kd"), "g3-z": ("g3", "z", "gx"),
    "c-y1": ("c", "y1", "dx"), "c-y2": ("c", "y2", "dx"), "c-y3": ("c", "y3", "dx"), "c-y4": ("c", "y4", "dx"),
    "a1-y1": ("a1", "y1", "dx"), "a1-x": ("a1", "x", "dx"),
    "a2-y2": ("a2", "y2", "dx"), "a2-x": ("a2", "x", "dx"),
    "a3-x": ("a3", "x", "dx"), "a3-w": ("a3", "w", "dx"),
}


def panel(ox, oy, title, counted, score, full=False, hc=EDGE, kd_label=False):
    P = lambda k: (ox + N[k][0], oy + N[k][1])
    t(ox + 30, oy + 48, title, 30, "bold", a="start")
    for e, (u, v, kind) in E.items():
        (x1, y1), (x2, y2) = P(u), P(v)
        ang = math.atan2(y2 - y1, x2 - x1)
        sx, sy = x1 + R * math.cos(ang), y1 + R * math.sin(ang)
        ex, ey = x2 - R * math.cos(ang), y2 - R * math.sin(ang)
        on = full or e in counted
        if kind == "gx_kd":
            c = RED
        elif e in counted:
            c = hc
        else:
            c = EDGE if full else FAINT
        line(sx, sy, ex, ey, c, 6 if e in counted else (3.5 if full else 2.5))
    # the held-out answer
    (cx, cy), (xx, xy) = P("c"), P("x")
    line(cx + R, cy, xx - R, xy, DARK, 3, "3,8")
    t((cx + xx) / 2 + 60, cy + 30, "held out", 22, c="#555555", it=True)
    for k, (x, y, col) in N.items():
        circ(ox + x, oy + y, R + (4 if k in ("c", "x") else 0), col, DARK, 3.5)
    lab = lambda k: k if k in ("c", "x") else {"g": "g", "a": "d"}.get(k[0], "y")
    for k, (x, y, col) in N.items():
        t(ox + x, oy + y + 8, lab(k), 24, "bold", DARK, it=True)
    if kd_label:
        (x1, y1), (x2, y2) = P("g2"), P("x")
        ang = math.degrees(math.atan2(y2 - y1, x2 - x1))
        mx, my = x1 + 0.45 * (x2 - x1), y1 + 0.45 * (y2 - y1) + 26
        o.append(f'<text x="{mx}" y="{my}" {F} font-size="20" font-style="italic" fill="{RED}" text-anchor="middle" transform="rotate({ang:.1f} {mx} {my})">known-drug</text>')
    t(ox + PW / 2, oy + PH - 18, score, 26)


panel(0, 0, "a  Task: rank candidate c for disease x", [], "the edge c–x is the answer, and no scorer reads it", full=True, kd_label=True)
panel(PW, 0, "b  Degree", ["c-y1", "c-y2", "c-y3", "c-y4"], "score = 4: other diseases c is approved for", hc=C_DEG)
panel(0, PH, "c  Mechanistic", ["c-g1", "g1-x", "c-g2", "g2-x"],
      "score = 2 paths;  1 without known-drug evidence", hc=C_MECH, kd_label=True)
panel(PW, PH, "d  Analogue", ["c-y1", "a1-y1", "a1-x", "c-y2", "a2-y2", "a2-x"],
      "score = 2: indications c shares with drugs for x", hc=C_ANA)

# frame lines between panels
line(PW, 20, PW, H - 20, FAINT, 2)
line(20, PH, W - 20, PH, FAINT, 2)

svg = f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}">' + "".join(o) + "</svg>"
open("pulmobench_scorers.svg", "w").write(svg)
