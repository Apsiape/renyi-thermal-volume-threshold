"""Finite checks only. Python standard library, no third-party dependencies."""
from decimal import Decimal as D, getcontext
from math import factorial
from collections import defaultdict

getcontext().prec = 70


def growth(s):
    # Generate the tree by drawing all dyadic connections, level by level.
    n = s * s
    parent = [-1] * n
    h = 1
    while h < s:
        for i in range(0, s, 2*h):
            for j in range(0, s, 2*h):
                p = i*s+j
                for child, step in ((p+h, 1), (p+h*s, s), (p+h*s+h, s)):
                    assert parent[child] == -1
                    parent[child] = child-step
        h *= 2
    desc = [1] * n
    for v in reversed(range(1, n)):
        assert 0 <= parent[v] < v
        desc[parent[v]] += desc[v]
    prod = 1
    for t in desc:
        prod *= t
    assert prod <= 64**n and factorial(n) % prod == 0
    hooks = factorial(n)//prod
    # Forward recursion on occupied subsets. The second count includes
    # multiplicities of facilitating neighbours on the whole square.
    adj = [sum(1 << j for j in range(n)
               if abs(i//s-j//s)+abs(i%s-j%s)==1) for i in range(n)]
    tree = [0] * (1 << n)
    allways = [0] * (1 << n)
    tree[1] = allways[1] = 1
    for bits in range(1, 1 << n, 2):
        for v in range(1, n):
            if not bits >> v & 1:
                new = bits | 1 << v
                if bits >> parent[v] & 1:
                    tree[new] += tree[bits]
                allways[new] += allways[bits] * (bits & adj[v]).bit_count()
    assert tree[-1] == hooks <= allways[-1]
    print("growth", s, "tree", hooks, "all", allways[-1])


def walks(L, s):
    # Positions and accumulated root masks. Count all lengths up to 20.
    cur = {(L-1, 0): 1}
    total = histogram = 0
    for t in range(21):
        nxt = defaultdict(int)
        for (x, mask), number in cur.items():
            if x == L-1:
                hits = mask.bit_count()
                assert t >= 2*(hits*s-1)
                total += number
                histogram += number*(1+t)*(1+hits)**3
            for y in [x-1, x+1]:
                if 0 <= y < L:
                    edge = min(x,y)
                    flag = (1 << (edge//s)) if edge%s == 0 else 0
                    nxt[y, mask|flag] += number
        cur = nxt
    print("walks", L, s, "count", total, "checksum", histogram)


def identity(n):
    return [[D(int(x == y)) for y in range(n)] for x in range(n)]


def mul(a, b):
    cols = list(zip(*b))
    return [[sum(x*y for x,y in zip(row,col)) for col in cols] for row in a]


def heat(h):
    # Matrix Taylor series about zero on -H/2048 followed by squaring.
    n = len(h)
    a = [[-D(x)/2048 for x in row] for row in h]
    assert max(sum(map(abs,row)) for row in a) < D('0.25')
    y = term = identity(n)
    for j in range(1, 42):
        term = [[x/j for x in row] for row in mul(term, a)]
        y = [[x+x1 for x,x1 in zip(t,u)] for t,u in zip(y,term)]
    for j in range(11):
        y = mul(y,y)
    return [y[i][i] for i in range(n)]


def summarize(label, probs):
    z = sum(probs)
    a = (probs[1]+probs[3])/z
    b = (probs[2]+probs[3])/z
    c = probs[3]/z
    assert abs(a-b) < D('1e-45') and z > 0 and 0 < c < a < 1
    print(label, "Z A B AB ratio", *("%.8e" % x for x in (z,a,b,c,c/(a*b))))


def weak(den):
    # Two sites per half, energy = 96*K on one edge. Test nonvacuum.
    h = [[D(0)]*16 for _ in range(16)]
    for i in range(16):
        h[i][i] = D(96*i.bit_count())
        h[i][i^5] -= D(1)/den
        for j in range(4):
            if i >> j & 1:
                h[i][i ^ (1 << (j^1))] += 12
    p = [D(0)]*4
    for i, w in enumerate(heat(h)):
        p[int(i%4 != 0)+2*int(i//4 != 0)] += w
    summarize("weak 1/"+str(den),p)


def ladder():
    # Three positions per lane, a diagonal 48P patch on each of two edges
    # per side, all 2^6 token configurations. No label or blank penalties.
    def moves(state):
        a,b,u,v = state
        for x in range(2):
            if (a>>x)&3 == (b>>x)&3 and (a>>x)&3 in (1,2):
                yield (a^(3<<x), b^(3<<x), u^(1<<x), v^(1<<x))
    p = [D(0)] * 4
    unused = {(a,b,u,v) for a in range(8) for b in range(8)
              for u in range(4) for v in range(4)}
    hist = defaultdict(int)
    while unused:
        block = [min(unused)]
        for v in block:
            for w in moves(v):
                if w not in block:
                    block.append(w)
        unused.difference_update(block)
        hist[len(block)] += 1
        h = [[D(0)]*len(block) for _ in block]
        for i, state in enumerate(block):
            a,b,u,v = state
            h[i][i] = D(48*(u.bit_count()+v.bit_count()))
            for w in moves(state):
                h[i][block.index(w)] -= 1
        diags = heat(h) if len(h)>1 else [(-h[0][0]).exp()]
        for (a,b,u,v), w in zip(block,diags):
            p[int(a==4 and u==3)+2*int(b==4 and v==3)] += w
    print("ladder block sizes", " ".join(f"{k}x{hist[k]}" for k in sorted(hist)))
    summarize("ladder",p)


for s in (2,4):
    growth(s)
for L,s in ((6,2),(8,4),(9,3)):
    walks(L,s)
for den in (8,64,512):
    weak(den)
ladder()
