"""Coarsen the filled beam interior, keeping every exterior and interface edge."""
from pathlib import Path
import sys
import numpy as np
from scipy.spatial import Delaunay, cKDTree

lines=Path(sys.argv[1]).read_text().splitlines()
def section(name,skip=2):
    start=lines.index(name)
    return [row.split() for row in lines[start+skip:start+skip+int(lines[start+1])]]
xy=np.array(section("vertices",3),dtype=float)
cells=np.array(section("elements"),dtype=int)
bdry=np.array(section("boundary"),dtype=int)
def edges(t):
    return np.sort(t[:,[[0,1],[1,2],[2,0]]].reshape((-1,2)),axis=1)
def outline(t):
    e,n=np.unique(edges(t),axis=0,return_counts=True)
    return e[n==1]
exterior=outline(cells[:,2:])
interface=outline(cells[cells[:,0]==2,2:])
fixed=np.unique(np.vstack((exterior,interface)))
idx={v:i for i,v in enumerate(fixed)}
def inside(pts,bnd):
    inside=np.zeros(len(pts),dtype=bool)
    x,y=pts.T
    for (x1,y1),(x2,y2) in xy[bnd]:
        if y1!=y2:
            inside ^= ((y1>y)!=(y2>y)) & (x<x1+(y-y1)*(x2-x1)/(y2-y1))
    return inside
def area(v):
    p,q,r=v.transpose(1,0,2)
    x,y=(q-p).T; u,w=(r-p).T
    return 0.5*(x*w-y*u)
def angle(p,t):
    q=p[t]
    x=np.linalg.norm(q-np.roll(q,1,axis=1),axis=2)
    a,b,c=np.sort(x,axis=1).T
    return np.degrees(np.arccos((b*b+c*c-a*a)/(2*b*c)))
print("fixed",len(exterior),len(interface),"original min angle",angle(xy,cells[:,2:]).min())
h=float(sys.argv[3])
p=xy[fixed]
# Start with a triangular lattice. Leave room for short segments near interfaces.
grid=np.array([[(i+0.5*(j%2)+0.22)*h, (j+0.31)*h*np.sqrt(0.75)]
              for j in range(int(1.2/h)+1) for i in range(int(3/h)+1)])
ok=inside(grid,exterior)&(cKDTree(p).query(grid)[0] > 0.58*h)
p=np.vstack((p,grid[ok]))
for step in range(30):
    t=Delaunay(p).simplices
    t=t[inside(p[t].mean(axis=1),exterior)]
    attr=inside(p[t].mean(axis=1),interface).astype(int)+1
    # Required edges are short enough to be Delaunay. Verify, never snap.
    for o,ref in [(outline(t),exterior),(outline(t[attr==2]),interface)]:
        assert np.array_equal(fixed[o],ref)
    a=angle(p,t)
    bad=t[a<24]
    if len(bad)==0: break
    t0,t1,t2=p[bad].transpose(1,0,2)
    D=np.stack((t1-t0,t2-t0),axis=1)
    centers=t0+np.linalg.solve(2*D,(D**2).sum(axis=2)[...,None])[:,:,0]
    # Keep well separated circumcenters, and avoid splitting protected edges.
    ok=inside(centers,exterior)&(cKDTree(p).query(centers)[0]>0.012)
    keep=np.ones(len(centers),dtype=bool)
    for i,j in sorted(cKDTree(centers).query_pairs(0.017)):
        if keep[i]: keep[j]=False
    if not (ok&keep).any():break
    p=np.vstack((p,centers[ok&keep]))
assert len(np.unique(t))==len(p) and np.min(area(p[t]))>0
for k in [1,2]:
    ref=area(xy[cells[cells[:,0]==k,2:]]).sum()
    now=area(p[t[attr==k]]).sum()
    print(k,sum(attr==k),ref,now)
    assert abs(ref-now)<1e-12
print('triangles',len(t),'min angle',min(a),'p1',np.quantile(a,.01))
with open(sys.argv[2],'w') as f:
    print('MFEM mesh v1.0\n\ndimension\n2\n\nelements',len(t),sep='\n',file=f)
    for k,vertices in zip(attr,t):
        print(k,2,*vertices,file=f)
    print('\nboundary',len(bdry),sep='\n',file=f)
    for k,kind,u,v in bdry:
        print(k,kind,idx[u],idx[v],file=f)
    print('\nvertices',len(p),2,sep='\n',file=f)
    for x,y in p:
        print(x,y,file=f)
