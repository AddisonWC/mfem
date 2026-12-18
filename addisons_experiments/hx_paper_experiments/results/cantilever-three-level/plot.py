import cairo
from pathlib import Path
m=Path('cantilever-coarse.mesh').read_text().splitlines()
v=m.index('vertices')
xy=[tuple(map(float,r.split())) for r in m[v+3:]]
e=m.index('elements')
canvas=cairo.PDFSurface('coarse.pdf',1086,366)
g=cairo.Context(canvas)
def loc(i):
    x,y=xy[i]
    return 3+360*x,363-360*y
tags={}
for s in m[e+2:e+2+int(m[e+1])]:
    k,_,a,b,c=map(int,s.split())
    g.move_to(*loc(a));g.line_to(*loc(b));g.line_to(*loc(c));g.close_path()
    g.set_source_rgb(*((.54,.7,.88) if k==1 else (1,.82,.62)))
    g.fill()
    for u,w in [(a,b),(a,c),(b,c)]:
        edge=tuple(sorted((u,w)))
        tags.setdefault(edge,[]).append(k)
for outer in [False,True]:
    g.set_source_rgb(.1,.19,.29)
    g.set_line_width(1.1 if outer else .27)
    for (a,b),adj in tags.items():
        if (len(adj)==1 or adj[0]!=adj[1])==outer:
            g.move_to(*loc(a));g.line_to(*loc(b))
    g.stroke()
canvas.finish()
