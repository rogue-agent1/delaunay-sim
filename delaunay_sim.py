#!/usr/bin/env python3
"""Simplified Delaunay triangulation via Bowyer-Watson."""
import sys, math

def circumcircle(p1, p2, p3):
    ax,ay = p1; bx,by = p2; cx,cy = p3
    d = 2*(ax*(by-cy)+bx*(cy-ay)+cx*(ay-by))
    if abs(d) < 1e-10: return None, None, float('inf')
    ux = ((ax*ax+ay*ay)*(by-cy)+(bx*bx+by*by)*(cy-ay)+(cx*cx+cy*cy)*(ay-by))/d
    uy = ((ax*ax+ay*ay)*(cx-bx)+(bx*bx+by*by)*(ax-cx)+(cx*cx+cy*cy)*(bx-ax))/d
    r = math.sqrt((ax-ux)**2+(ay-uy)**2)
    return ux, uy, r

def triangulate(points):
    if len(points) < 3: return []
    pts = list(points)
    minx = min(p[0] for p in pts)-1
    miny = min(p[1] for p in pts)-1
    maxx = max(p[0] for p in pts)+1
    maxy = max(p[1] for p in pts)+1
    dx, dy = maxx-minx, maxy-miny
    st = [(minx-dx*10, miny-dy*10), (minx+dx*20, miny-dy*10), (minx+dx/2, maxy+dy*20)]
    triangles = [(*st,)]
    for p in pts:
        bad = []
        for t in triangles:
            cx,cy,r = circumcircle(*t)
            if cx is not None and math.sqrt((p[0]-cx)**2+(p[1]-cy)**2) < r:
                bad.append(t)
        edges = []
        for t in bad:
            for i in range(3):
                e = (t[i], t[(i+1)%3])
                shared = False
                for t2 in bad:
                    if t2 is t: continue
                    if e[0] in t2 and e[1] in t2:
                        shared = True; break
                if not shared:
                    edges.append(e)
        for t in bad:
            triangles.remove(t)
        for e in edges:
            triangles.append((e[0], e[1], p))
    return [(a,b,c) for a,b,c in triangles if a not in st and b not in st and c not in st]

def test():
    pts = [(0,0),(1,0),(0.5,1),(0,1),(1,1)]
    tris = triangulate(pts)
    assert len(tris) >= 2
    for a,b,c in tris:
        assert a in pts and b in pts and c in pts
    assert triangulate([(0,0),(1,1)]) == []
    cx,cy,r = circumcircle((0,0),(1,0),(0.5,0.866))
    assert abs(cx-0.5) < 0.01
    print("  delaunay_sim: ALL TESTS PASSED")

if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "test":
        test()
    else:
        pts = [(0,0),(4,0),(2,3),(0,3),(4,3)]
        print(f"Triangles: {triangulate(pts)}")
