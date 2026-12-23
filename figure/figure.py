"""Draws figure/growth.svg (README) and figure/growth.tikz (paper) from figure/overview.txt and figure/zoom.txt.
Both data files are output of check/grid.cpp: proved lower and upper bounds for lambda = log sigma at single values of beta (see figure/data.sh).
Needs only the Python standard library.   python3 figure/figure.py"""
import html, math, os, re
here = os.path.dirname(os.path.abspath(__file__))
def read(name):
    out = []
    for line in open(os.path.join(here, name)):
        w = re.findall(r'-?\d+\.?\d*', line)
        if len(w) >= 5 and not line.startswith('beta'): out.append((float(w[0]), float(w[1]), float(w[2])))
    return sorted(out)
A = read('overview.txt'); Z = read('zoom.txt')
W, H = 920, 400
items = []                                                     # ('line', pts, width, dash, gray) ('text', x, y, size, anchor, svg, tex) ('rect', x0, y0, x1, y1, gray)
line = lambda pts, width=1.0, dash='', gray='1a1a1a': items.append(('line', pts, width, dash, gray))
text = lambda x, y, svg, tex=None, anchor='middle', size=13, turn=0: items.append(('text', x, y, size, anchor, svg, tex or svg, turn))
rect = lambda x0, y0, x1, y1, gray: items.append(('rect', x0, y0, x1, y1, gray))

# left panel: sigma against beta
x0, x1, y0, y1 = 62, 430, 345, 45
X = lambda b: x0+(x1-x0)*b/1.5
Y = lambda s: y0+(y1-y0)*(s-.85)/.5
for s in (.9, 1, 1.1, 1.2, 1.3):
    if s != 1: line([(x0, Y(s)), (x1, Y(s))], .6, '', 'd9d9d9')
    text(x0-8, Y(s)+4, f'{s:.1f}', anchor='end')
line([(x0, Y(1)), (x1, Y(1))], 1, '5 4', '555555')
for b in (0, .5, 1, 1.5): line([(X(b), y0), (X(b), y0+5)], 1); text(X(b), y0+20, f'{b:g}')
line([(x0, y1), (x0, y0), (x1, y0)], 1)
line([(X(0), Y(1))]+[(X(b), Y(math.exp((l+u)/2))) for b, l, u in A], 2.2)
xs = X(.702583); line([(xs, Y(1)), (xs, y0)], 1, '2 3', '555555')
items.append(('dot', xs, Y(1), 4.5))
text(xs+6, y0-8, '0.7025832…', r'$0.7025832\ldots$', 'start')
text(X(.95), Y(1)+18, 'σ < 1: decay', r'$\sigma<1$: decay', 'start'); text(X(.04), Y(1)-9, 'σ > 1: growth', r'$\sigma>1$: growth', 'start')
text(X(1.02), Y(1.1319884)+22, 'β = 1: 1.13198…', r'$\beta=1$: $1.13198\ldots$', 'start', 12)
items.append(('dot', X(1), Y(1.1319884), 3))
text((x0+x1)/2, 385, 'β', r'$\beta$', size=14)
text(x0-4, 22, 'growth factor σ per step', r'growth factor $\sigma$ per step', 'start', 14)

# right panel: log sigma near the threshold
u0, u1, v0, v1 = 535, 895, 345, 45; lo, hi = .7025765, .7025905
X = lambda b: u0+(u1-u0)*(b-lo)/(hi-lo)
Y = lambda m: v0+(v1-v0)*(m+3.2)/6.6
rect(X(.702582), v1, X(.702585), v0, 'dedede')
for m in (-3, -2, -1, 1, 2, 3): line([(u0, Y(m)), (u1, Y(m))], .6, '', 'd9d9d9')
for m in (-3, -2, -1, 0, 1, 2, 3): text(u0-8, Y(m)+4, f'{m}'.replace('-', '−'), f'${m}$', 'end')
line([(u0, Y(0)), (u1, Y(0))], 1, '5 4', '555555')
line([(u0, v1), (u0, v0), (u1, v0)], 1)
for b in (.70258, .702585, .70259): line([(X(b), v0), (X(b), v0+5)], 1); text(X(b), v0+20, f'{b:.6f}')
line([(X(.7025832), v1), (X(.7025832), v0)], 1.6)             # the remaining window has width 3e-8, less than this line
for b, l, u in Z:
    if not lo < b < hi: continue
    x = X(b); a, c = Y(l*1e6), Y(u*1e6)
    line([(x, a), (x, c)], 2.4); line([(x-4, a), (x+4, a)], 1.2); line([(x-4, c), (x+4, c)], 1.2)
text(X(.7025788), Y(-.6), 'decay proved', None, 'middle', 13); text(X(.7025882), Y(.4), 'growth proved', None, 'middle', 13)
text(X(.7025841), Y(-2.75), '1999', None, 'middle', 12)
text((u0+u1)/2, 385, 'β', r'$\beta$', size=14)
text(u0-4, 22, 'log σ in millionths, near the threshold', r'$\log\sigma$ in millionths, near the threshold', 'start', 14)

svg = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" font-family="Helvetica,Arial,sans-serif" fill="#1a1a1a">',
       '<title>Growth factor of the random recurrence against beta, and its logarithm near the threshold</title>', f'<rect width="{W}" height="{H}" fill="#fff"/>']
c = .0166                                                      # TikZ: centimetres per unit
tex = [r'\begin{tikzpicture}[line cap=round,line join=round]']
for k in ('555555', 'd9d9d9', 'dedede', '1a1a1a'): tex.append(r'\definecolor{g%s}{HTML}{%s}' % (k, k.upper()))
P = lambda x, y: f'({x*c:.3f},{-y*c:.3f})'
for it in items:
    if it[0] == 'line':
        _, pts, w, dash, gray = it
        svg.append(f'<polyline points="{" ".join(f"{x:.1f},{y:.1f}" for x, y in pts)}" fill="none" stroke="#{gray}" stroke-width="{w}" stroke-linejoin="round"'+(f' stroke-dasharray="{dash}"' if dash else '')+'/>')
        d = ',dash pattern=on %spt off %spt' % tuple(float(z)*.46 for z in dash.split()) if dash else ''
        tex.append(r'\draw[g%s,line width=%.2fpt%s] %s;' % (gray, w*.46, d, ' -- '.join(P(x, y) for x, y in pts)))
    elif it[0] == 'rect':
        _, a, b, e, f, gray = it
        svg.append(f'<rect x="{a:.1f}" y="{b:.1f}" width="{e-a:.1f}" height="{f-b:.1f}" fill="#{gray}"/>'); tex.append(r'\fill[g%s] %s rectangle %s;' % (gray, P(a, b), P(e, f)))
    elif it[0] == 'dot':
        _, x, y, r = it
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="#1a1a1a" stroke="#fff" stroke-width="1.5"/>'); tex.append(r'\fill[g1a1a1a] %s circle (%.2fpt);' % (P(x, y), r*.46))
    elif it[5]:
        _, x, y, size, anchor, s, t, turn = it
        svg.append(f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" text-anchor="{anchor}">{html.escape(s)}</text>')
        tex.append(r'\node[anchor=base%s,inner sep=0pt,font=\scriptsize] at %s {%s};' % ({'start': ' west', 'end': ' east', 'middle': ''}[anchor], P(x, y), t))
svg.append('</svg>'); tex.append(r'\end{tikzpicture}')
open(os.path.join(here, 'growth.svg'), 'w').write('\n'.join(svg)+'\n'); open(os.path.join(here, 'growth.tikz'), 'w').write('\n'.join(tex)+'\n')
