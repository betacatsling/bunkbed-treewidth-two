"""Exact verifier for the two-separator bunkbed inequality. Standard Python 3 only.

Run with python3 verify.py. The JSON file supplies only candidate conic identities.
All partitions, generators, graph operations and endpoint tests are reconstructed.
"""
from collections import Counter
from fractions import Fraction
from itertools import product
import json
from pathlib import Path

def require(ok, message):
    if not ok:
        raise ValueError(message)

def canonical(values):
    labels = {}
    return tuple(labels.setdefault(x, len(labels)) for x in values)

def partitions(n):
    if not n:
        yield ()
    else:
        for p in partitions(n - 1):
            for k in range(max(p, default=-1) + 2):
                yield p + (k,)

def flip(p, left, right):
    return canonical([p[left], p[1-left], p[2+right], p[3-right]])

def orbit(p, independent):
    flips = product(range(2), repeat=2) if independent else ((0,0), (1,1))
    return tuple(sorted({flip(p, i, j) for i,j in flips}))

PARTS = tuple(partitions(4))
GENERATORS = sorted({orbit(p, True) for p in PARTS})
GENERATORS += [orbit((0,1,0,2),False), orbit((0,1,0,1),False)]
STATES = [(p, k) for p in PARTS for k in range(max(p)+1)]
STATE_INDEX = {s:i for i,s in enumerate(STATES)}
OLD = (0,1,2,3)

def joined_partition(p, q, new_ports):
    """Connected components on six port labels after both identifications."""
    groups = list(range(6))
    for partition, ports in ((p, OLD),(q,new_ports)):
        for a,b in product(range(4), repeat=2):
            if a < b and partition[a] == partition[b]:
                src, dst = groups[ports[b]], groups[ports[a]]
                groups = [dst if x == src else x for x in groups]
    return groups

def compose(p, q, series):
    attach = (2,3,4,5) if series else OLD
    keep = (0,1,4,5) if series else OLD
    groups = joined_partition(p, q, attach)
    return canonical(groups[j] for j in keep)

def advantage(w):
    return (w[(0,1,0,2)] - w[(0,1,2,0)], w[(0,1,0,1)] - w[(0,1,1,0)])

def terminal_cone_check():
    require((len(PARTS), len(GENERATORS)) == (15,11), 'four-port count')
    for series, a, b in product((False,True), GENERATORS, GENERATORS):
        w = Counter(compose(p,q,series) for p,q in product(a,b))
        require(all(w[p] == w[flip(p,1,1)] for p in PARTS), 'layer flip')
        require(min(advantage(w)) >= 0, 'two-terminal cone closure')

def pointed_output(state, partition, kind):
    """Push one marked old component through an orientation change or one gadget."""
    p, marked = state
    if kind == 'swap':
        order = (2,3,0,1)
        new = canonical(p[j] for j in order)
        k = next(i for i,j in enumerate(order) if p[j] == marked)
        return (new, new[k])
    if kind == 'join':
        attach, keep = OLD, OLD
    else:
        attach, keep = (0,1,4,5), (4,5,2,3)
    groups = joined_partition(p, partition, attach)
    label = groups[p.index(marked)]
    survivors = [groups[j] for j in keep]
    if label not in survivors:
        return None
    new = canonical(survivors)
    return new, new[survivors.index(label)]

def transfer_operators():
    for kind in ('join','move','swap'):
        generators = [([],)] if kind == 'swap' else GENERATORS
        for generator in generators:
            transitions = []
            for index, state in enumerate(STATES):
                for p in generator:
                    new = pointed_output(state,p,kind)
                    if new is not None:
                        transitions.append((index, STATE_INDEX[new]))
            yield transitions

def check_certificate():
    data = json.loads(Path(__file__).with_name('certificate.json').read_text())
    rays = data['rays']
    operators = list(transfer_operators())
    require((len(rays),len(operators),len(STATES)) == (32,23,37), 'dimension')
    require(all(len(r)==37 and all(type(x)==int for x in r) for r in rays), 'rays')
    require(len(data['images']) == len(rays), 'ray image count')
    def reconstruction(coefficients):
        values = [Fraction(0)] * len(STATES)
        for i,a,b in coefficients:
            require(all(type(v)==int for v in (i,a,b)) and 0<=i<len(rays)
                    and a>=0 and b>0, 'coefficient')
            for j,v in enumerate(rays[i]):
                values[j] += Fraction(a*v,b)
        return values
    singleton = (0,1,2,3)
    initial = [int(k==0)-int(k==1) if p==singleton else 0 for p,k in STATES]
    require(initial == reconstruction(data['initial']), 'initial vector')
    for i,r in enumerate(rays):
        require(len(data['images'][i]) == len(operators), 'operator count')
        for op,coeff in zip(operators,data['images'][i]):
            result = [0]*len(STATES)
            for a,b in op:
                result[b] += r[a]
            require(result == reconstruction(coeff), 'transfer identity')
        for port in (0,2):
            score = sum(x for x,(p,k) in zip(r,STATES) if p[port]==k)
            require(score >= 0, 'final connectivity difference')
    print('Verified 242 two-terminal closures, 736 exact transfer identities,')
    print('one initial vector and 64 nonnegative endpoint tests.')

if __name__ == '__main__':
    terminal_cone_check()
    check_certificate()
