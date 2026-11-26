"""Independent checks for a cone certificate; small, simple, exact graph calculations."""
from collections import Counter, defaultdict
from itertools import combinations, product
from fractions import Fraction
import json
from pathlib import Path

d = Path(__file__).resolve().parent
cert = json.loads((d/'certificate.json').read_text())

def encode(xs):
    xs = list(xs)
    labels = {a:str(i) for i,a in enumerate(dict.fromkeys(xs))}
    return ''.join(labels[x] for x in xs)

def partition_strings():
    return sorted({encode(t) for t in product(range(4), repeat=4)})

def permute(p, l, r):
    return encode(p[i] for i in (l, 1-l, 2+r, 3-r))

def orbit(p):
    return tuple(sorted({permute(p,l,r) for l,r in product(range(2),repeat=2)}))

pairs = [(p, mark) for p in partition_strings() for mark in sorted(set(p))]

rays = sorted({orbit(p) for p in partition_strings()}) + [('0102','0121'),('0101',)]
assert len(rays)==11
assert pairs==[(p,c) for p in partition_strings() for c in sorted(set(p))]

def merged(p, c, b, operation):
    old = (0,1,2,3)
    slots = old if operation == 'join' else (0,1,4,5)
    keep = old if operation == 'join' else (4,5,2,3)
    groups = [set([x]) for x in range(6)]
    for part, ls in [(p,old),(b,slots)]:
        for cls in set(part):
            touch = {ls[i] for i in range(4) if part[i]==cls}
            hits = [g for g in groups if g & touch]
            groups = [g for g in groups if g not in hits] + [set.union(*hits)]
    group = {x:i for i,g in enumerate(groups) for x in g}
    mark = group[p.index(c)]
    codes = [group[k] for k in keep]
    if mark not in codes: return None
    part = encode(codes)
    return pairs.index((part,part[codes.index(mark)]))

operators = []
for op in ('join','shift'):
    for ray in rays:
        counts=Counter()
        for i,(p,c) in enumerate(pairs):
            for b in ray:
                j=merged(p,c,b,op)
                if j is not None: counts[i,j]+=1
        operators.append(counts)
swaps=Counter()
for i,(p,c) in enumerate(pairs):
    order=(2,3,0,1)
    new=encode(p[j] for j in order)
    swaps[i,pairs.index((new,new[order.index(p.index(c))]))]+=1
operators.append(swaps)

def matvec(M,v):
    out=[0]*37
    for (i,j),m in M.items(): out[j]+=m*v[i]
    return out

def combo(terms):
    out=[Fraction(0)]*37
    for i,num,den in terms:
        assert 0<=i<32 and num>0 and den>0
        for j,v in enumerate(cert['rays'][i]):out[j]+=Fraction(num,den)*v
    return out
assert len(cert['rays'])==len(cert['images'])==32 and len(operators)==23
initial=[int(p=='0123' and c=='0')-int(p=='0123' and c=='1') for p,c in pairs]
assert combo(cert['initial'])==initial
for i,r in enumerate(cert['rays']):
    assert len(r)==37 and len(cert['images'][i])==23
    for j,M in enumerate(operators): assert matvec(M,r)==combo(cert['images'][i][j])
    for k in (0,2): assert sum(v for (p,c),v in zip(pairs,r) if p[k]==c)>=0
print('independently reconstructed 23 operators, 736 rational cone identities, init, 64 exit inequalities')

# Four triangles give 6 distinct vertices. All graph subsets carry integer weights.
tris=[(0,1,2),(1,2,3),(0,2,4),(2,3,5)]
tree=defaultdict(set)
edges=set()
for i,tri in enumerate(tris):
    t=('t',i)
    for edge in combinations(tri,2):
        edges.add(edge); tree[t].add(edge);tree[edge].add(t)
weights={e:(1,1) for e in edges}  # closed/open integer weights per horizontal copy
weights[1,2]=(2,1); weights[2,3]=(1,2)
posts={0,1,3}

def path_between(start,end):
    queue=[(start,[start])]
    for x,path in queue:
        if x==end:return path
        queue += [(y,path+[y]) for y in tree[x] if y not in path]

def masks(edge_set, verts):
    vs=sorted(verts)
    horiz=[(2*u+s,2*v+s,*weights[u,v]) for u,v in edge_set for s in range(2)]
    groups={2*v+s:2*v+s for v in vs for s in range(2)}
    for v in posts & set(vs):groups[2*v+1]=2*v
    def visit(k,g,w):
        if k==len(horiz):
            yield g,w;return
        u,v,fail,ok=horiz[k]
        yield from visit(k+1,g,w*fail)
        new=g if g[u]==g[v] else {t:(g[v] if x==g[u] else x) for t,x in g.items()}
        yield from visit(k+1,new,w*ok)
    return visit(0,groups,1)

def side_law(edge,path,u,v):
    # The hanging components of an incidence edge-node, excluding both adjacent spine triangles.
    queue=[edge];seen=set(path)-{edge};seen.add(edge);selected=[]
    for node in queue:
        if node in edges:selected.append(node)
        for nxt in tree[node]:
            if nxt not in seen:
                seen.add(nxt);queue.append(nxt)
    vs={w for e in selected for w in e}
    law=Counter()
    for group,weight in masks(selected,vs):
        law[encode(group[t] for t in (2*u,2*u+1,2*v,2*v+1))]+=weight
    return law,selected

def apply_law(vector, law, offset):
    # Nonnegative integer coordinates in the orbit-indicator basis from independent exact law.
    coords=[min(law[key] for key in ray) for ray in rays[:9]]
    coords += [law['0102']-law['0112'], law['0101']-law['0110']]
    assert all(c>=0 for c in coords)
    assert all(sum(c for ray,c in zip(rays,coords) if key in ray)==law[key] for key in partition_strings())
    out=[0]*37
    for i,c in enumerate(coords):
        if c:
            image=matvec(operators[offset+i],vector)
            for j,t in enumerate(image):out[j]+=c*t
    return out

def cone_path(x,y):
    first=min(e for e in edges if x in e)
    last=max(e for e in edges if y in e)
    path=path_between(first,last)
    order=(x,next(i for i in first if i!=x))
    vector=initial[:]
    seen=[]
    for i in range(0,len(path),2):
        edge=path[i]
        law,covered=side_law(edge,path,*order)
        seen+=covered
        vector=apply_law(vector,law,0)
        if i+2>=len(path):break
        next_edge=path[i+2]
        keep=next(iter(set(edge)&set(next_edge)))
        forgotten=next(iter(set(edge)-{keep}))
        fresh=next(iter(set(next_edge)-{keep}))
        if order[0]!=forgotten:
            vector=matvec(operators[-1],vector)
        branch=tuple(sorted((forgotten,fresh)))
        law,covered=side_law(branch,path,forgotten,fresh);seen+=covered
        vector=apply_law(vector,law,11); order=(fresh,keep)
    assert sorted(seen)==sorted(edges)
    pos=2*order.index(y)
    return sum(t for (p,c),t in zip(pairs,vector) if p[pos]==c)

# Ungrouped independent global brute force, counts entering both source layers for each lower target.
truth=Counter()
for group,weight in masks(sorted(edges),range(6)):
    for x,y in combinations(range(6),2):
        truth[x,y]+=weight*((group[2*x]==group[2*y])-(group[2*x+1]==group[2*y]))
for x,y in combinations(range(6),2):
    gotten=cone_path(x,y)
    assert gotten==truth[x,y],(x,y,gotten,truth[x,y])
print('all 15 pairs agree with independent 2^18-state enumeration, posts',sorted(posts))
print('nontrivial pairs',[(k,v) for k,v in truth.items() if v], 'common mass',2**14*3**4)

def plain_glue(P,Q,series):
    slots1=(0,1,2,3);slots2=(2,3,4,5) if series else slots1
    keep=(0,1,4,5) if series else slots1
    # Transitive closure via explicit undirected adjacency and connected components.
    adj=[set() for _ in range(6)]
    for part,slots in ((P,slots1),(Q,slots2)):
        for a,b in combinations(range(4),2):
            if part[a]==part[b]:
                u,v=slots[a],slots[b];adj[u].add(v);adj[v].add(u)
    components={}
    for v in range(6):
        if v in components:continue
        pending=[v];components[v]=v
        for k in pending:
            for x in adj[k]:
                if x not in components:components[x]=v;pending.append(x)
    return encode(components[v] for v in keep)
for series,ray1,ray2 in product((False,True),rays,rays):
    law=Counter(plain_glue(p,q,series) for p in ray1 for q in ray2)
    apply_law(initial,law,0)  # checks all 15 entries against explicit 11 nonnegative coefficients
print('242 independent four-port series/parallel closure checks passed')
