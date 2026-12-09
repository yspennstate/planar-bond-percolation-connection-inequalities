"""Exact arithmetic cross-checks for the high-density argument and distance-order witness."""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, isqrt


def explicit_ratio(q, n):
    # Rational lower enclosure of sqrt(1-4q), to 30 digits.
    scale = 10**30
    z = 1 - 4*q
    root_lower = F(isqrt(scale**2*z.numerator//z.denominator), scale)
    ratio = 4/(1+root_lower)**2
    r = q*ratio
    return 4*q*q*ratio**4 / (z*(1-r*r)**2) * (ratio**2/(1-q))**n


def strip_expansion(n, dim=2):
    # The interior of a wired, three-row rectangle is one row of n+1 sites.
    # Condition on its n horizontal edges. Each resulting run has two bonds
    # per site to the boundary, plus one per endpoint of the entire row it holds.
    sides=2*(dim-1)
    length=sides*(n+1)+2
    degree = length+1
    f = [0]*(degree+1)
    joint = [0]*(degree+1)
    same = [0]*(degree+1)
    def accumulate(poly, shut, opened):
        for i in range(min(opened, degree-shut)+1):
            poly[shut+i] += (-1)**i*comb(opened, i)
    for status in product((0, 1), repeat=n):
        cuts = [i for i,opened in enumerate(status) if not opened]
        k = len(cuts)
        left = cuts[0]+1 if cuts else n+1
        right = n-cuts[-1] if cuts else n+1
        accumulate(f, k+sides*left+1+(k==0), n-k)
        both = sides*(left+right)+2 if cuts else length
        accumulate(joint, k+both, n-k)
        if not cuts:
            accumulate(same, both, n)
    cov = [joint[k]-sum(f[j]*f[k-j] for j in range(k+1)) for k in range(degree+1)]
    residual = [v+w for v,w in zip(cov, same)]
    assert residual == [0]*length+[2,-n], (n, residual)


def check_greedy():
    q = F(1, 20)
    counts = {'straight': F(0), 'up': F(0), 'down': F(0)}
    for mask in product((0, 1), repeat=5):
        weight = q**sum(mask)*(1-q)**(5-sum(mask))
        straight, vup, hup, vdown, hdown = mask
        options = [name for name, ok in [('up', vup*hup), ('down', vdown*hdown)] if ok]
        if straight:
            counts['straight'] += weight
        elif options:
            for direction in options:
                counts[direction] += weight/len(options)
    assert counts['straight']==q
    assert counts['up']==counts['down']==(1-q)*(q*q-q**4/2)
    assert sum(counts.values())==q+(1-q)*(2*q*q-q**4)
    for a,b,rung in product((0,1),repeat=3):
        if (1-a)+(1-b)+(1-rung)<=1:
            assert (a or b*rung) and (b or a*rung)


def radial_witness():
    p = F(1,10)
    lower = 20*p**6-190*p**8
    upper = sum(comb(k,(k+5)//2)**2*p**k for k in [5,7,9,11])
    upper += F(4,3)*(3*p)**13/(1-(3*p)**2)
    assert upper < F(17,10**6) < F(18,10**6) < lower
    paths=[]
    for east in combinations(range(6),3):
        x=y=0
        edges=set()
        for i in range(6):
            end=(x+(i in east), y+(i not in east))
            edges.add(((x,y),end))
            x,y=end
        paths.append(edges)
    assert len(paths)==20 and min(len(a | b) for a,b in combinations(paths,2))==8
    walks={(0,0):1}
    for k in range(1,12):
        following={}
        for (x,y),v in walks.items():
            for point in [(x+1,y),(x-1,y),(x,y+1),(x,y-1)]:
                following[point]=following.get(point,0)+v
        walks=following
        if k in (5,7,9,11):
            assert walks[5,0]==comb(k,(k+5)//2)**2
    print('radial lower',lower,'upper',upper)


if __name__=='__main__':
    for q,n in [(F(1,20),14),(F(1,50),60),(F(1,100),150),(F(1,1000),2480)]:
        ratio = explicit_ratio(q,n)
        assert ratio < 1
        print('q',q,'n',n,'ratio at most',round(float(ratio)+0.000001,6))
    # Uniform constants for the long-distance proof. For 0<=x<1,
    # exp(x)<=1/(1-x), while exp(25)<3^25.
    q = F(1,10**8)
    a = F(1,10**6)
    assert 2**35*(q+a+q*q)**2/(1-38*(a+q*q)) < F(36,1000)
    assert 256*q*q*3**25 < 1
    assert 32**2*96**2*16 < 2**28
    for dim in (2,3,4):
        for n in range(1,13):
            strip_expansion(n,dim)
    check_greedy()
    radial_witness()
    print('thin-strip expansions d=2..4 and n=1..12, greedy side probabilities and ladder propagation passed')
