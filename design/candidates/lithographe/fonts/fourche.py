"""Draws "Fourche": monoline capitals whose stroke ends fork, from centre lines. R9.
Usage: fourche.py OUTDIR   (needs shapely, fonttools, brotli)"""
import sys, math
from shapely.geometry import LineString
from shapely.ops import unary_union
from shapely.geometry.polygon import orient
from fontTools.fontBuilder import FontBuilder
from fontTools.pens.ttGlyphPen import TTGlyphPen
H = 700
def arc(cx, cy, rx, ry, a, b, n=40):
    return [(cx + rx * math.cos(math.radians(a + (b - a) * i / n)), cy + ry * math.sin(math.radians(a + (b - a) * i / n))) for i in range(n + 1)]
def fork(p, q, s=1.0):
    """two curved arms at the end p of a stroke that comes from q"""
    d = math.atan2(p[1] - q[1], p[0] - q[0]); out = []
    L, W = 74 * s, 46 * s
    root = (p[0] - L * math.cos(d), p[1] - L * math.sin(d))
    for side in (1, -1):
        pts = []
        for i in range(13):
            t = i / 12
            along, across = L * t, side * W * t ** 2.1
            pts.append((root[0] + along * math.cos(d) - across * math.sin(d), root[1] + along * math.sin(d) + across * math.cos(d)))
        out.append(pts)
    return out
def S(*pts, f='11', s=1.0):
    """a stroke; f says which of its ends fork. A forked stroke stops where its arms part"""
    pts = list(pts); out = []
    def cut(p, q):
        d = math.dist(p, q); L = 74 * s * .98
        return (p[0] + (q[0] - p[0]) * L / d, p[1] + (q[1] - p[1]) * L / d)
    a, b = pts[0], pts[-1]
    if f[0] == '1': out += fork(a, pts[1], s)
    if f[1] == '1': out += fork(b, pts[-2], s)
    if f[0] == '1': pts[0] = cut(a, pts[1])
    if f[1] == '1': pts[-1] = cut(b, pts[-2])
    return out + [pts]
def tick(x, y, up, h=80):
    """the small upright that closes the arm of E, F, L, T"""
    return [[(x - 26, y), (x - 8, y + up * 8), (x, y + up * 30), (x + 6, y + up * h)]]
M = H / 2
G = {}
def g(name, w, *parts):
    G[name] = (w, [s for p in parts for s in p])
o = lambda cx=290, rx=230: [arc(cx, M, rx, M, 0, 360, 72)]
g('A', 560, S((280, H), (60, 0), f='01'), S((280, H), (500, 0), f='01'), [[(124, 210), (436, 210)]], [[(280, H), (262, H + 34)]])
g('B', 520, S((90, H), (90, 0)), [[(60, H), (270, H)] + arc(270, 535, 150, 165, 90, -90) + [(90, 370)], [(270, 370)] + arc(280, 185, 180, 185, 90, -90) + [(60, 0)]])
g('C', 560, [arc(300, M, 230, M, 52, 308, 60)], tick(446, 612, 1, 86), tick(446, 88, -1, 0) if False else [[(441, 74), (452, 130)]])
g('D', 570, S((90, H), (90, 0)), [[(60, H), (240, H)] + arc(240, M, 270, M, 90, -90, 50) + [(60, 0)]])
g('E', 500, S((90, H), (90, 0)), [[(90, H), (400, H)], [(90, 365), (300, 365)], [(90, 0), (415, 0)]], [[(400, H), (416, H - 40), (420, H - 96)], [(415, 0), (433, 40), (438, 100)], [(300, 320), (300, 410)]])
g('F', 470, S((90, H), (90, 0)), [[(90, H), (400, H)], [(90, 365), (300, 365)]], [[(400, H), (416, H - 40), (420, H - 96)], [(300, 320), (300, 410)]])
g('G', 590, [arc(300, M, 230, M, 52, 360, 70)[:-8]], [[(441, 626), (452, 560)]], S((500, 40), (500, 300), f='01', s=.8), [[(400, 300), (430, 300)]])
g('H', 580, S((90, H), (90, 0)), S((490, H), (490, 0)), [[(90, M + 10), (490, M + 10)]])
g('I', 180, S((90, H), (90, 0)))
g('J', 400, S((290, H), (290, 160), f='10'), [[(290, 160)] + arc(170, 150, 120, 150, 0, -150, 30)])
g('K', 540, S((90, H), (90, 0)), S((460, H), (100, 300), f='10'), S((230, 445), (480, 0), f='01'))
g('L', 460, S((90, H), (90, 0)), [[(90, 0), (395, 0)], [(395, 0), (414, 40), (420, 110)]])
g('M', 680, S((90, H), (90, 0), f='01'), S((590, H), (590, 0), f='01'), [[(56, H), (90, H), (340, 150), (590, H), (624, H)]])
g('N', 600, S((90, H), (90, 0), f='01'), S((510, H), (510, 0), f='10'), [[(56, H), (90, H), (510, 0)]])
g('O', 580, o())
g('P', 490, S((90, H), (90, 0)), [[(60, H), (270, H)] + arc(270, 520, 170, 180, 90, -90) + [(90, 340)]])
g('Q', 580, o(), [[(300, 130), (360, 60), (430, -50), (520, -90)]])
g('R', 540, S((90, H), (90, 0)), [[(60, H), (270, H)] + arc(270, 525, 160, 175, 90, -90) + [(90, 350)]], S((270, 350), (470, 0), f='01'))
g('S', 480, [arc(240, 525, 160, 175, 38, 270, 36) + arc(240, 177, 180, 173, 90, -142, 36)[1:]], [[(366, 634), (376, 560)], [(98, 72), (84, 150)]])
g('T', 520, S((260, H), (260, 0), f='01'), [[(70, H), (450, H)], [(70, H), (52, H - 40), (48, H - 104)], [(450, H), (468, H - 40), (472, H - 104)]])
g('U', 570, S((90, H), (90, 220), f='10'), S((480, H), (480, 220), f='10'), [[(90, 220)] + arc(285, 215, 195, 215, 180, 360, 40) + [(480, 220)]])
g('V', 560, S((60, H), (280, 0), f='10'), S((500, H), (280, 0), f='10'))
g('W', 800, S((60, H), (230, 0), f='10'), S((740, H), (570, 0), f='10'), [[(230, 0), (400, 560), (570, 0)]])
g('X', 540, S((70, H), (470, 0)), S((470, H), (70, 0)))
g('Y', 540, S((60, H), (270, 320), f='10'), S((480, H), (270, 320), f='10'), S((270, 320), (270, 0), f='01'))
g('Z', 500, [[(90, H - 100), (96, H - 30), (112, H), (420, H), (70, 0), (410, 0), (426, 30), (432, 104)]])
sh = 130
w, st = G['E']; G['Eacute'] = (w, st + [[(230, H + 60), (300, H + sh + 30)]])
g('zero', 500, [arc(250, M, 185, M, 0, 360, 70)])
g('one', 330, S((190, H), (190, 0), f='01'), [[(190, H), (150, 620), (90, 585)]])
g('two', 470, [arc(235, 530, 165, 170, 165, -28, 30) + [(70, 0), (400, 0)]], [[(400, 0), (414, 34), (418, 90)]])
g('three', 460, [arc(220, 535, 150, 165, 150, -90, 30), arc(220, 185, 175, 185, 90, -150, 34)])
g('four', 500, [[(330, H), (50, 190), (450, 190)]], S((330, H), (330, 0), f='01'))
g('five', 460, [[(390, H), (120, H), (100, 390)] + arc(220, 215, 180, 215, 125, -145, 36)])
g('six', 480, [arc(240, 210, 175, 210, 0, 360, 60), [(370, 690), (250, 640), (150, 500), (78, 330), (65, 210)]])
g('seven', 450, [[(60, H - 90), (74, H), (400, H), (170, 0)]])
g('eight', 480, [arc(240, 535, 145, 165, 0, 360, 60), arc(240, 185, 180, 185, 0, 360, 60)])
g('nine', 480, [arc(240, 490, 175, 210, 0, 360, 60), [(110, 10), (230, 60), (330, 200), (402, 370), (415, 490)]])
g('period', 190, [[(95, 0), (95, 22)]]); g('comma', 190, [[(95, 22), (95, 0), (66, -84)]])
g('hyphen', 330, [[(60, 300), (270, 300)]]); g('minus', 560, [[(80, 350), (480, 350)]]); g('equal', 560, [[(80, 430), (480, 430)], [(80, 270), (480, 270)]])
g('colon', 190, [[(95, 0), (95, 22)], [(95, 400), (95, 422)]]); g('space', 300)
g('plus', 560, [[(80, 350), (480, 350)], [(280, 150), (280, 550)]])
CM = {**{ord(c): c for c in 'ABCDEFGHIJKLMNOPQRSTUVWXYZ'}, **{ord(c): n for c, n in zip('0123456789', 'zero one two three four five six seven eight nine'.split())},
      0xC9: 'Eacute', 0xE9: 'Eacute', 0x2E: 'period', 0x2C: 'comma', 0x2D: 'hyphen', 0x2212: 'minus', 0x3D: 'equal', 0x3A: 'colon', 0x20: 'space', 0x2B: 'plus'}
for c in 'abcdefghijklmnopqrstuvwxyz': CM[ord(c)] = c.upper()
def build(weight, name, css, out):
    order = ['.notdef'] + list(G); glyphs, metrics = {}, {}
    for n in order:
        pen = TTGlyphPen(None); w, strokes = G.get(n, (500, []))
        if strokes:
            shape = unary_union([LineString(s).buffer(weight / 2, quad_segs=6) for s in strokes if len(s) > 1]).simplify(.6)
            for poly in getattr(shape, 'geoms', [shape]):
                poly = orient(poly, -1)
                for ring in [poly.exterior, *poly.interiors]:
                    c = [(round(x), round(y)) for x, y in ring.coords[:-1]]
                    pen.moveTo(c[0]); [pen.lineTo(p) for p in c[1:]]; pen.closePath()
        glyphs[n] = pen.glyph(); metrics[n] = (w, 0)
    fb = FontBuilder(1000, isTTF=True); fb.setupGlyphOrder(order); fb.setupCharacterMap(CM); fb.setupGlyf(glyphs)
    fb.setupHorizontalMetrics({n: (metrics[n][0], getattr(glyphs[n], 'xMin', 0) or 0) for n in order})
    fb.setupHorizontalHeader(ascent=920, descent=-200); fb.setupNameTable({'familyName': 'Fourche', 'styleName': name})
    fb.setupOS2(sTypoAscender=920, sTypoDescender=-200, usWinAscent=920, usWinDescent=200, sCapHeight=H, usWeightClass=css); fb.setupPost()
    fb.font.flavor = 'woff2'; fb.save(f'{out}/fourche-{css}.woff2')
build(17, 'Hairline', 100, sys.argv[1]); build(34, 'Light', 300, sys.argv[1]); build(56, 'Regular', 400, sys.argv[1])
