import math
W, H = 1975, 600
BLUE, GREEN, ORANGE, GREY = "#5E7FB5", "#8FB88A", "#E2A84B", "#B8BDC4"
LBLUE, LGREEN, DGREY = "#AFC6E4", "#CFE3C9", "#7E8288"
DARK, RED, OK, ARROW, EDGE, HALO = "#3A3F4A", "#C0392B", "#2E7D4F", "#6B84AE", "#6B6F78", "#F1D7A6"
F = 'font-family="Helvetica, Arial, DejaVu Sans, sans-serif"'
o = [f'<rect width="{W}" height="{H}" fill="#ffffff"/>']
def t(x, y, s, size=26, w="normal", c=DARK, a="middle"):
    o.append(f'<text x="{x}" y="{y}" {F} font-size="{size}" font-weight="{w}" fill="{c}" text-anchor="{a}">{s}</text>')
def rect(x, y, w, h, fill, r=6, stroke=DARK, sw=3):
    o.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{r}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>')
def circ(x, y, r, fill, stroke=DARK, sw=3, dash=None, op=1):
    d = f' stroke-dasharray="{dash}"' if dash else ""
    o.append(f'<circle cx="{x}" cy="{y}" r="{r}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"{d} opacity="{op}"/>')
def line(x1, y1, x2, y2, c=EDGE, sw=3, dash=None, op=1):
    d = f' stroke-dasharray="{dash}"' if dash else ""
    o.append(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{c}" stroke-width="{sw}" stroke-linecap="round"{d} opacity="{op}"/>')
def head(x2, y2, ang, c, L=18, w=10):
    bx, by = x2 - L*math.cos(ang), y2 - L*math.sin(ang)
    p2 = (bx + w*math.sin(ang), by - w*math.cos(ang)); p3 = (bx - w*math.sin(ang), by + w*math.cos(ang))
    o.append(f'<polygon points="{x2},{y2} {p2[0]},{p2[1]} {p3[0]},{p3[1]}" fill="{c}"/>')
def block(x1, x2, y):
    o.append(f'<polygon points="{x1},{y-14} {x2-34},{y-14} {x2-34},{y-30} {x2},{y} {x2-34},{y+30} {x2-34},{y+14} {x1},{y+14}" fill="{ARROW}" stroke="{DARK}" stroke-width="3" stroke-linejoin="round"/>')
def curve(x1, y1, cx, cy, x2, y2, c=DARK, sw=3.5):
    o.append(f'<path d="M{x1},{y1} Q{cx},{cy} {x2},{y2}" fill="none" stroke="{c}" stroke-width="{sw}"/>')
    head(x2, y2, math.atan2(y2-cy, x2-cx), c, 16, 9)

# ---- the shared symbols ----
def node(x, y, kind, r=18, ring=False):
    c = {"d": ORANGE, "g": GREEN, "x": BLUE}[kind]
    if ring:   # recorded target
        circ(x, y, r + 9, "none", DARK, 2.5)
    circ(x, y, r, c)
def tag(x, y, s=1.0):   # edge names a source
    w, h = 18*s, 22*s
    o.append(f'<path d="M{x-w/2},{y-h/2} L{x+w/2-5*s},{y-h/2} L{x+w/2},{y-h/2+5*s} L{x+w/2},{y+h/2} L{x-w/2},{y+h/2} Z" fill="#ffffff" stroke="{DARK}" stroke-width="2"/>')
    line(x-w/4, y, x+w/4, y, DARK, 1.6); line(x-w/4, y+5*s, x+w/4, y+5*s, DARK, 1.6)
def edge(a, b, kind="plain", sw=3, src=False, ra=18, rb=18, arrow=False):
    (x1, y1), (x2, y2) = a, b
    ang = math.atan2(y2-y1, x2-x1)
    sx, sy = x1 + ra*math.cos(ang), y1 + ra*math.sin(ang)
    ex, ey = x2 - rb*math.cos(ang), y2 - rb*math.sin(ang)
    c, dash, op = {"plain": (EDGE, None, 1), "kd": (RED, None, 1), "removed": (RED, "7,7", 0.45)}[kind]
    if arrow:
        line(sx, sy, ex - 12*math.cos(ang), ey - 12*math.sin(ang), c, sw, dash, op); head(ex, ey, ang, c, 18, 10)
    else:
        line(sx, sy, ex, ey, c, sw, dash, op)
    if src:
        tag((sx+ex)/2, (sy+ey)/2 - 22)
def mark(x, y, ok):
    circ(x, y, 14, OK if ok else RED, "#ffffff", 2.5)
    if ok:
        o.append(f'<path d="M{x-6},{y} L{x-2},{y+5} L{x+7},{y-6}" fill="none" stroke="#fff" stroke-width="3.5" stroke-linecap="round" stroke-linejoin="round"/>')
    else:
        o.append(f'<path d="M{x-5},{y-5} L{x+5},{y+5} M{x+5},{y-5} L{x-5},{y+5}" stroke="#fff" stroke-width="3.5" stroke-linecap="round"/>')

TY, CY = 55, 285

# ---- Stage 0: panel and mu mapping (as in the original figure) ----
t(215, TY + 8, "Reference panel", 28, "bold")
grid = [[BLUE, BLUE, LGREEN, GREY], [GREY, LBLUE, ORANGE, GREEN], [GREEN, LGREEN, DGREY, ORANGE]]
for i in range(3):
    for j in range(4):
        rect(40 + j*56, 200 + i*56, 46, 46, grid[i][j])
gn = {"a": (420, 205, BLUE), "b": (400, 290, GREEN), "c": (470, 330, GREY), "d": (395, 385, DGREY), "e": (500, 250, GREY)}
for a, b in [("a","b"), ("a","c"), ("b","c"), ("b","d"), ("a","e"), ("e","c")]:
    line(gn[a][0], gn[a][1], gn[b][0], gn[b][1], EDGE, 2.5)
for x, y, c in gn.values():
    circ(x, y, 17, c)
for x, y, c in [(300, 195, BLUE), (300, 285, GREEN), (300, 375, ORANGE)]:
    rect(x-20, y-20, 40, 40, c)
curve(322, 190, 360, 175, 400, 200); curve(322, 282, 355, 270, 380, 287); curve(322, 372, 350, 330, 386, 305)
t(355, 160, "μ", 30, "bold")
block(530, 640, CY)

# ---- Stage 1: the whole graph ----
t(820, TY - 18, "Layer 1", 22); t(820, TY + 12, "Resource readiness", 28, "bold")
N = {"d1": (700, 340, "d"), "g1": (800, 235, "g"), "x1": (915, 340, "x"),
     "d2": (705, 175, "d"), "g2": (900, 160, "g"), "x2": (960, 240, "x"), "g3": (820, 420, "g")}
ring = {"g1", "g3"}
P = lambda k: (N[k][0], N[k][1])
for a, b in [("d1", "g1"), ("g1", "x1")]:        # the path Layer 2 examines
    line(*P(a), *P(b), HALO, 22)
E = [("d1","g1","plain",False), ("g1","x1","kd",False), ("d2","g1","plain",True), ("d2","g2","plain",True),
     ("g2","x2","plain",True), ("g1","x2","kd",False), ("d1","g3","plain",True), ("g3","x1","plain",False)]
for a, b, k, s in E:
    edge(P(a), P(b), k, src=s, ra=27 if a in ring else 18, rb=27 if b in ring else 18)
for k, (x, y, kind) in N.items():
    node(x, y, kind, ring=k in ring)
circ(985, 395, 18, "none", DARK, 2.5, "6,5")        # an entity the graph lacks
t(820, 500, "graph level", 22, c="#555555")
block(1020, 1110, CY)

# ---- Stage 2: one path ----
t(1290, TY - 18, "Layer 2", 22); t(1290, TY + 12, "Explanation-support readiness", 28, "bold")
A, B, C = (1170, 350), (1290, 215), (1410, 350)
line(*A, *B, HALO, 26); line(*B, *C, HALO, 26)
edge(A, B, "plain", 4.5, ra=28, rb=40, arrow=True)
edge(B, C, "kd", 4.5, ra=30, rb=28, arrow=True)
node(*A, "d", 28); node(*B, "g", 30, ring=True); node(*C, "x", 28)
# the four tests, each drawn with its own symbol
by = 445
xs = [1185, 1255, 1325, 1395]
# reachability: a small path
line(xs[0]-16, by+10, xs[0], by-8, DARK, 3); line(xs[0], by-8, xs[0]+16, by+10, DARK, 3)
circ(xs[0]-16, by+10, 5, ORANGE, DARK, 1.5); circ(xs[0], by-8, 5, GREEN, DARK, 1.5); circ(xs[0]+16, by+10, 5, BLUE, DARK, 1.5)
# specificity: ringed gene
circ(xs[1], by, 15, "none", DARK, 2.5); circ(xs[1], by, 8, GREEN, DARK, 1.5)
# provenance: source tag
tag(xs[2], by)
# independence: known-drug edge
line(xs[3]-16, by+10, xs[3]+16, by-10, RED, 4)
for x, ok in zip(xs, [True, True, False, False]):
    mark(x + 20, by - 22, ok)
t(1290, 500, "path level", 22, c="#555555")
block(1460, 1550, CY)

# ---- Stage 3: the corrupted edge, its effect, the failure ----
t(1745, TY - 18, "Layer 3", 22); t(1745, TY + 12, "Downstream diagnostic", 28, "bold")
o.insert(1, '<defs><linearGradient id="fx" x1="0" y1="0" x2="1" y2="0">'
            '<stop offset="0" stop-color="#8E1B12"/><stop offset="1" stop-color="#F6C9C3"/></linearGradient></defs>')
# small path whose gene-disease edge is corrupted (broken, jagged)
a, b, c = (1580, 370), (1635, 250), (1700, 370)
edge(a, b, "plain", 3, ra=13, rb=13)
gx, gy, cx_, cy_ = b[0] + 8, b[1] + 13, c[0] - 8, c[1] - 13
mx, my = (gx + cx_) / 2, (gy + cy_) / 2
line(gx, gy, mx - 6, my - 6, RED, 4)
line(mx + 6, my + 6, cx_, cy_, RED, 4)
o.append(f'<path d="M{mx-14},{my-2} L{mx-6},{my-12} L{mx},{my} L{mx+6},{my-9} L{mx+14},{my+3}" fill="none" stroke="{RED}" stroke-width="3" stroke-linejoin="round"/>')
node(*a, "d", 13); node(*b, "g", 13); node(*c, "x", 13)
# cause-and-effect wedge, opening to the right
o.append('<polygon points="1680,302 1835,175 1835,415 1680,318" fill="url(#fx)"/>')
# the failure at the mouth: the known treatment falls in the ranking
for r in range(5):
    y = 195 + r*50
    if r == 0:
        circ(1860, y, 16, "#ffffff", ORANGE, 3, "5,4")
    else:
        circ(1860, y, 16, ORANGE if r == 4 else "#ffffff", DARK if r == 4 else ORANGE, 3)
    line(1884, y, 1912, y, GREY, 8)
curve(1924, 192, 1955, 295, 1926, 392, DARK, 3)
t(1745, 500, "ranking", 22, c="#555555")

# ---- legend: one row of the shared symbols ----
ly = 565
items = []
x = 330
circ(x, ly - 8, 10, "none", DARK, 2.5, "5,4"); t(x + 20, ly, "missing entity", 21, a="start"); x += 220
circ(x, ly - 8, 9, GREEN, DARK, 2); circ(x, ly - 8, 15, "none", DARK, 2); t(x + 24, ly, "recorded target", 21, a="start"); x += 240
tag(x, ly - 8, 0.85); t(x + 18, ly, "edge names a source", 21, a="start"); x += 270
line(x - 14, ly - 2, x + 14, ly - 14, RED, 4); t(x + 24, ly, "known-drug evidence", 21, a="start"); x += 290
circ(x, ly - 8, 11, ORANGE, DARK, 2); t(x + 20, ly, "known treatment", 21, a="start")

svg = f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}">' + "".join(o) + "</svg>"
open("pulmobench_overview.svg", "w").write(svg)
