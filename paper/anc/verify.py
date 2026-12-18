"""Growth moments, closed walks, thermal probabilities and divergences."""
from decimal import Decimal as D, getcontext
from itertools import product
from math import factorial, prod
getcontext().prec = 60


def patch(s):
    # Each non-origin vertex roots a dyadic square of maximal side h.
    # Inspect whether that square lies to the right, below, or both.
    n = s*s
    descendants = [0]*n
    for j in range(n):
        while True:
            descendants[j] += 1
            if j == 0:
                break
            y, x = divmod(j, s)
            h = (x | y) & -(x | y)
            j -= s if y & h else 1
    count = factorial(n) // prod(descendants)
    # Directly apply 8K (incl. diagonal and annihilation moves) to the root.
    nbr = [[j for j in range(n) if abs(i%s-j%s)+abs(i//s-j//s)==1]
           for i in range(n)]
    state = {1:1}
    for _ in range(n-1):
        result = {}
        for bits, w in state.items():
            result[bits] = result.get(bits,0)+8*bits.bit_count()*w
            for i in range(n):
                if bits & (1<<i):
                    for j in nbr[i]:
                        b = bits ^ (1<<j)
                        result[b] = result.get(b,0)+w
        state = result
    sqnorm = sum(a*a for a in state.values())
    print('patch', s, 'tree',count, 'all',state[(1<<n)-1], 'norm2(8K power)',sqnorm)
    if s>=4:
        assert sqnorm >= (8*n)**(2*(n-1)) / D(2)**(22*n)


def returns(L,s):
    # Generating function for rooted closed walks with maximum depth <= d
    # by first-return decomposition, variable marks PAIRS of steps.
    prior = [0]*11
    total = score = 0
    for d in range(L):
        now = [1]
        for k in range(1,11):
            now.append(sum(prior[i]*now[k-1-i] for i in range(k)))
        hits = sum(d>=L-1-x for x in range(0,L,s))
        for k,(x,y) in enumerate(zip(now,prior)):
            if x>y:
                assert k>=hits*s-1
            total += x-y
            score += (x-y)*(2*k+1)*(1+hits)**3
        prior = now
    print('walks',L,s,total,score)


def diagonal(shift,den,power,action,flags):
    # Diagonal parity gauge in the weak system makes all off-diagonal H <= 0.
    # Use exact integers for (den*(shift-H))^j, then a single evaluation of
    # the truncated exponential. No diagonalization or scaling and squaring.
    weights = [0]*4
    edges = [list(action(i)) for i in range(len(flags))]
    assert all(a>=0 for row in edges for _,a in row)
    for i,flag in enumerate(flags):
        if len(edges[i])==1 and edges[i][0][0]==i:
            continue
        row = {i:1}
        sm = 1
        for k in range(1,power+1):
            new = {}
            for r,val in row.items():
                for j,coef in edges[r]:
                    new[j] = new.get(j,0)+val*coef
            row = new
            sm = sm*k*den+row.get(i,0)
        weights[flag] += sm
    scale = D(-shift).exp()/(den**power*factorial(power))
    weights = [x*scale for x in weights]
    for i,f in enumerate(flags):
        if len(edges[i])==1 and edges[i][0][0]==i:
            weights[f] += (D(edges[i][0][1])/den-shift).exp()
    z = sum(weights)
    a,b,c = (weights[1]+weights[3])/z, (weights[2]+weights[3])/z, weights[3]/z
    assert abs(a-b)<D('1e-48')
    print('Z A B AB ratio',*(format(v,'.12E') for v in (z,a,b,c,c/a/b)))


def weak(den):
    def act(i):
        yield i, den*96*(4-i.bit_count())
        # On each half join state 11 to 01 and 10.
        for shift in (0,2):
            x = i>>shift & 3
            for j in ({0:(),1:(3,),2:(3,),3:(1,2)}[x]):
                yield i^((x^j)<<shift),12*den
        yield i^10,1
    print('weak',den)
    diagonal(384,den,1150,act,[int(i%4>0)+2*int(i>=4) for i in range(16)])


def ladder():
    # Five bits per side. Low to high: data1 data2 west center east.
    def act(i):
        yield i,48*(4-(i&99).bit_count())
        for q in (0,1):
            left = (i>>(2+q))&33
            right = (i>>(3+q))&33
            if {left,right}=={0,33}:
                yield i ^ (13*33 << q), 1
    print('ladder')
    diagonal(192,1,700,act,[int(i%32==19)+2*int(i//32==19) for i in range(1024)])


def mm(x,y):
    cols = list(zip(*y))
    return [[sum(a*b for a,b in zip(row,col) if a and b) for col in cols] for row in x]


def heat(h,full=False):
    # [1/1] Pade limit with step 2^-63, solved by Gauss-Jordan.
    n = len(h)
    mat = [[D(int(i==j)) + D(h[i][j])/(2**64) for j in range(n)]
           + [D(int(i==j)) - D(h[i][j])/(2**64) for j in range(n)] for i in range(n)]
    for i in range(n):
        piv = mat[i][i]
        mat[i] = [x/piv for x in mat[i]]
        for j in range(n):
            if i!=j and mat[j][i]:
                mat[j] = [x-mat[j][i]*y for x,y in zip(mat[j],mat[i])]
    out = [row[n:] for row in mat]
    for _ in range(63):
        out = mm(out,out)
    return out if full else [r[i] for i,r in enumerate(out)]


def plaquette():
    # Exact rules, s=1 analogue with one edge and NO east-root requirement.
    # Enumerate active label types and token parity; bound no-hop cold tails.
    g = 65536
    charge = D(-100).exp()
    a = b = joint = correction = D(0)
    for la,fa,lb,fb in product((0,1),repeat=4):
        # row bits in order west,east from least significant to most
        diag = [D(0)]*16
        for sign in (1,-1):
            h = [[0]*16 for i in range(16)]
            for i in range(16):
                h[i][i] = g*i.bit_count()
                for u,v,link in ((1,2,la),(2,1,la),(4,8,lb),(8,4,lb)):
                    if link and i&u:
                        h[i][i^v] += g//8
                h[i][i^fa^(4*fb)] += sign
            diag = [x+y/2 for x,y in zip(diag,heat(h))]
        correction += 256*(2*sum(diag)-2)
        if (la,fa)==(0,1):
            a += 16*sum(diag[1::4])
            if (lb,fb)==(0,1):
                joint += diag[5]
        if (lb,fb)==(0,1):
            b += 16*sum(diag[4:8])
    assert abs(a-b)<D('1e-44')
    z = (1+64*charge)**4+correction*charge**4
    # Other, nonmoving sectors contribute <=129**4 exp(-g/2) absolute.
    a,b,joint = [p*charge**4/z for p in (a,b,joint)]
    print('plaquette Z-1, hop correction/e^-400, A B AB ratio',
          *(format(v,'.12E') for v in (z-1,correction,a,b,joint,joint/a/b)))


if __name__ == '__main__':
    for n in (2,4):
        patch(n)
    for args in ((6,2),(8,4),(9,3)):
        returns(*args)
    for d in (8,64,512):
        weak(d)
    ladder()
    plaquette()


def orders(den):
    # Tiny one-qubit halves. This time check the divergences themselves.
    h = [[D(64*i.bit_count()) if i==j else (-D(1)/den if i+j==3 else D(0))
          for j in range(4)] for i in range(4)]
    # Use the same rational approximation as above, this time as a matrix.
    a = heat(h,full=True)
    z = sum(row[i] for i,row in enumerate(a))
    rho = [[v/z for v in row] for row in a]
    p = [rho[i][i] for i in range(4)]
    q = [(p[i//2*2]+p[i//2*2+1])*(p[i%2]+p[i%2+2]) for i in range(4)]
    m2 = sum(2*rho[i][j]**2/(q[i]+q[j]) for i in range(4) for j in range(4)).ln()
    for al in map(D,('1.5','2','3')):
        x = (al-1)/(2*al)
        s = sum(p[i]**al * q[i]**(1-al) for i in range(4)).ln()/(al-1)
        total = 0
        for i,j in ((0,3),(1,2)):
            u,v,w = p[i]/q[i]**(2*x),p[j]/q[j]**(2*x),rho[i][j]/(q[i]*q[j])**x
            gap = ((u-v)**2+4*w*w).sqrt()
            total += ((u+v+gap)/2)**al + (max(D(0),u+v-gap)/2)**al
        tilde = total.ln()/(al-1)
        assert s<=tilde+D('1e-40')
        if al==2:
            assert s<=m2<=tilde
        print('pair',den,al,'basis, sandwiched, measured(2)',*(format(t,'.10g') for t in (s,tilde,m2)))


if __name__=='__main__':
    for d in (8,512):
        orders(d)
