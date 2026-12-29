"""Check the 340 finite inequalities for the 3/25 variance bound offline.

Adapted from scottnarmstrong/FPP-3d, research/gaussian-bounds/check.py
at 40e556045d7657eb22010506d5fc80dfac443ea7. The coefficient table is
from the same revision. See README.md for provenance and the new inputs.
"""
import argparse
import hashlib
from concurrent.futures import ProcessPoolExecutor
from bisect import bisect_right
from fractions import Fraction as F
from pathlib import Path
from math import isqrt

G = 10**14   # denominator of stored prices and coefficients
Q = 10**5    # denominator of the prefix lengths
P = 24       # number of comparison slopes
R = 10**16   # denominator used in rounding costs
B = F(3, 4)
ELL = F(19, 2)
R_POWER = 2 / (2 + B)
KNOTS = [F(1), F(5,6), F(2,3), F(1,2), F(0)]


def check(test, note):
    if not test:
        raise ValueError(note)



def floor_power(z, p):
    """floor(R z**p) by integer root, with the result checked by powers."""
    a, b = p.numerator, p.denominator
    check(z >= 0 and a > 0 and b > 0, 'bad base or exponent')
    n = R**b * z.numerator**a // z.denominator**a
    if n == 0:
        return 0
    x = 1 << ((n.bit_length() + b - 1) // b)
    while True:
        y = ((b - 1) * x + n // x**(b - 1)) // b
        if y >= x:
            break
        x = y
    check(x**b <= n < (x + 1)**b, 'integer root')
    return x


ETA = F(97,100)
PART = F(2,5)
SHARES = [ETA*PART, ETA*(1-PART), 1-ETA]


def lower_prefix(masses, norms):
    """Cover masses at the first levels with squared norm at most one."""
    out = [0]
    for end in range(1,len(masses)+1):
        cap = 10**17
        total = 0
        order = sorted(range(end),key=lambda j:F(norms[j],masses[j]))
        available = sum(masses[j]**2//norms[j] for j in order)
        for j in order:
            m, n = masses[j], norms[j]
            if cap*m*m <= available*n*n:
                total += isqrt(cap*available)
                break
            cap -= n
            check(cap >= 0,'negative norm budget')
            total += m
            available -= m*m//n
        out.append(total)
    return out



def class_prefix(masses,norms,cut):
    """The interval endpoints are supplied in hundredths."""
    T = 10**17
    lower = lower_prefix(masses,norms)
    if cut is None:
        return lower
    for point,left in [(cut[0],True),(cut[1],False)]:
        if not point:
            continue
        saturated=mass=free=miss=0
        for end in range(len(lower)):
            if end:
                m,n=masses[end-1],norms[end-1]
                if 100*m>=point*n:
                    saturated+=n
                    mass+=m
                else:
                    free+=m*m//n
                    miss+=1
            lhs=(T-saturated)*point**2
            if (left and lhs>=100**2*(free+miss)) or (not left and lhs<=100**2*free):
                value=mass+(lhs+100**2*free)//(200*point)
                lower[end]=max(lower[end],value)
    return lower


def nonnegative(a,b,c,lo,hi):
    """a+b*x+c/x on [lo,hi], using pairs of integers for endpoints.
    hi=None stands for infinity. Assumes c>=0.
    """
    if lo[0]*lo[0]*b >= lo[1]*lo[1]*c and b >= 0:
        u,v = lo
        if not u:
            return a >= 0
        return a*u*v+b*u*u+c*v*v >= 0
    if hi is None:
        if b <= 0:
            return b == 0 and a >= 0
    elif hi[0]*hi[0]*b <= hi[1]*hi[1]*c:
        u,v = hi
        return a*u*v+b*u*u+c*v*v >= 0
    return a >= 0 or a*a <= 4*b*c


def joint_test(entries,allocation,xi,u,i,profile=None,last=None,via=None,cut=None,gates=None):
    """Verify the joint input inequalities, including the unbounded interval."""
    T = 10**17
    def first(x):
        return x.numerator,x.denominator
    def terms(pos,count):
        weights = [w for w,_ in entries[pos:pos+count][::-1]]
        m = [(T*w*c)//G for w,c in zip(weights,allocation[2*pos:2*pos+count][::-1])]
        n = allocation[2*pos+count:2*pos+2*count][::-1]
        check(min(m)>0 and min(n)>0,'joint masses')
        return weights,m,n
    w1,m1,r1 = terms(0,28)
    if last and via is None:
        w2,m2,r2 = [F(1)],[T*last[0]//G],[last[1]]
        check(min(m2)>0 and min(r2)>0,'terminal masses')
    else:
        w2,m2,r2 = terms(28,24)
    U = class_prefix(m1,r1,cut)
    # Twice the intercept and twice the slope, scaled by T.
    pieces=[]
    def include(left,right,a,b):
        x,y = first(2*a)
        v,w = first(2*b)
        pieces.append((first(left),None if right is None else first(right),x*w,v*y,y*w))
    z=F(0)
    if profile is not None:
        lengths,lines=profile
        end=sum(lengths)
        first_holds=all(a+b*end>=lines[0][1]*end for a,b in lines)
        for k,h in enumerate(lengths):
            slope = (U[k+1]-U[k])/h
            for a,b in (lines[:1] if first_holds else lines):
                include(z,z+h,U[k]-slope*z+T*a,slope+T*b)
            z+=h
        for a,b in lines:
            check(a>=0 and b>=0, 'initial profile')
            include(z,None,U[-1]+T*a,T*b)
    else:
        grid = [1]*4+[xi+(1-xi)*F(j,P)**2 for j in range(P,0,-1)]
        for k,(wt,d) in enumerate(zip(w1,grid)):
            h = 2*wt/(d*d-xi*xi)
            slope = (U[k+1]-U[k])/h
            include(z,z+h,U[k]-slope*z,slope+T*xi*xi/2)
            z+=h
        check(z <= 1/xi, 'last signal')
        for s in KNOTS:
            d=2*xi*s/(1+u+(1-u)*s*s)
            include(z,None,U[-1]+T*(xi-d),T*d*d/2)
    if via is None:
        cover(pieces,w2,m2,r2,T,i,1)
        return
    # The intermediate envelope ordinates have denominator T.
    check(len(via)==23 and 0<via[0] and via[-1]<T and
          all(a<b for a,b in zip(via,via[1:])), 'intermediate ordinates')
    V=[0]+via+[T]
    checks=None
    if gates is not None:
        # Store segment endpoints and the six lines once for this class.
        knots=[0]
        for x in lengths:
            knots.append(knots[-1]+(G*x)//1)
        affine=[]
        for a,b in lines:
            x,y=first(2*T*a)
            v,w=first(2*T*b)
            affine.append((x*w,v*y,y*w))
        checks={}
        for j in range(1,25):
            test=[]
            base=Q*U[0]
            for k,(x,y) in enumerate(zip(knots,knots[1:])):
                m,t=divmod(gates[k][j],Q)
                value=Q*U[m]+(t*(U[m+1]-U[m]) if t else 0)
                delta=value-base
                h=y-x
                # Twice the interpolated lower bound, with denominator Q*h.
                d=2*(base*h-delta*x)
                e=2*delta*G
                for a,b,c in (affine[:1] if first_holds else affine):
                    test.append(((x,G),(y,G),a*Q*h+c*d,b*Q*h+c*e,c*Q*h))
                base+=delta
            for a,b,c in affine:
                test.append(((knots[-1],G),None,a*Q+c*2*base,b*Q,c*Q))
            checks[j]=test
    cover(pieces,[F(b-a,T) for a,b in zip(V,V[1:])],m2,r2,T,i,1,checks)
    # Construct the affine pieces of the intermediate envelope.
    pieces=[]
    z=F(0)
    for k,(wt,y) in enumerate(entries[28:52][::-1]):
        h=2*wt/y
        slope=(V[k+1]-V[k])/h
        include(z,z+h,V[k]-slope*z,slope)
        z+=h
    include(z,None,F(T),F(0))
    if last:
        w3,m3,r3=[F(1)],[T*last[0]//G],[last[1]]
        check(min(m3)>0 and min(r3)>0,'terminal masses')
    else:
        w3,m3,r3=terms(52,24)
    cover(pieces,w3,m3,r3,T,i,2)


def cover(pieces,w2,m2,r2,T,i,label,checks=None):
    def later(x,y):
        return y is not None and (x is None or x[0]*y[1]>y[0]*x[1])
    for end in range(1,len(w2)+1):
        need = -((-T*sum(w2[:end]))//1)
        order = sorted(range(end),key=lambda j:F(m2[j],r2[j]))
        # On a segment, twice the covered mass is 2*H-Rs*x+J/x
        # up to rounding J down.
        H = sum(m2[:end])
        Rs = sum(r2[:end])
        J = 0
        L = (0,1)
        for j in order+[None]:
            Rgt = None if j is None else (m2[j],r2[j])
            for x,y,a,b,c in (pieces if checks is None else checks[end]):
                left = x if later(x,L) else L
                right = Rgt if later(y,Rgt) else y
                if later(left,right):
                    continue
                check(nonnegative(a+2*c*(H-need),b-c*Rs,c*J,left,right),
                      ('joint level',i,label,end,j,x,y))
            if j is not None:
                H -= m2[j]
                Rs -= r2[j]
                J += m2[j]**2//r2[j]
                L = Rgt


def lower_convex(g,y):
    """Floor the lower convex envelope of the linear grid interpolation."""
    h=[]
    for j in range(len(g)):
        while len(h)>=2:
            l,r=h[-2],h[-1]
            if (y[r]-y[l])*(g[j]-g[r]) < (y[j]-y[r])*(g[r]-g[l]):
                break
            h.pop()
        h.append(j)
    for l,r in zip(h,h[1:]):
        p,q=y[r]-y[l],g[r]-g[l]
        for j in range(l+1,r):
            y[j]=y[l]+p*(g[j]-g[l])//q
    return y


def continuation(anchors,shares,net,coeff,pd,tag,chi,scale,bonus,shifts,extra=()):
    """Sufficient dual test for adaptive second and third comparisons.

    Prices d and supports v are divided by the row price lambda.
    The beta grid and stored support values use a common denominator R.
    """
    check(len(net)==len(coeff)==24*(len(shares)-1) and min(net)>0 and min(coeff)>0,'late list')
    check(len(pd)==(47 if len(shares)==3 else 29), 'first list')
    check(len(extra)==(8 if len(shares)==2 else 5), 'plan count')
    start = anchors[0][0]
    end = anchors[-1][0]
    size=F(1)
    if extra and len(shares)==2:
        totals=[first+factor*shares[1] for factor,first,offset in extra]
        size=max(totals)
    check(0<=start<end and all(start<=p<=end*size for p,d in pd),'pair domain')
    hull=[]
    for p,d in anchors:
        if hull:
            check(p>hull[-1][0] and d>hull[-1][1],'support order')
        while len(hull)>=2:
            x,y=hull[-2]
            u,v=hull[-1]
            if (v-y)*(p-u)<(d-v)*(u-x):
                break
            hull.pop()
        hull.append((p,d))
    crossings=[(d-y)/(p-x) for (x,y),(p,d) in zip(hull,hull[1:])]
    check(0<min(crossings) and max(crossings)<7,('slope range',tag))
    cuts=set((R*s)//1 for s in crossings)
    cuts.update(R*j//32 for j in range(225))
    cuts.add(R//128)
    cuts.add(10*R)
    g=sorted(cuts)
    ref=[]
    j=0
    for b in g:
        while j<len(crossings) and R*crossings[j]<=b:
            j+=1
        p,d=hull[j]
        ref.append((b*p-R*d)//1)
    # Lower tangent to beta**2 at (k+1/2)/32, or zero.
    psi=[]
    for b in g:
        k=min(447,2*(32*b//R)+1)
        psi.append(max(0,128*k*b-k*k*R))
    # psi=4096*R*tangent. The final tangent continues from seven.
    def bounds(shares,net,coeff,saved,start):
        v=[0]*len(g)
        for t in range(len(shares)-1,-1,-1):
            v=[x+int(shares[t]*y//1) for x,y in zip(v,ref)]
            if t==0:
                break
            base=v
            slope=end*sum(shares[t:])
            rise=[(slope*(r-l))//1 for l,r in zip(g,g[1:])]
            # For a two-comparison row only a suffix of the recurrence has
            # changed. Reuse the calculation just before that suffix.
            if start:
                v=saved[start]
            for j in range((t-1)*24+start,t*24):
                saved[j]=v
                c=coeff[j]/4096
                a,b=c.numerator,c.denominator
                z=net[j]*R
                h=-((-z)//1)
                v=lower_convex(g,[min(y,x+(a*w)//b-h)
                                  for x,y,w in zip(v,base,psi)])
                # In exact arithmetic clip all slopes exceeding the right ray.
                # Flooring each increment and the hull ordinates gives a lower bound.
                for k,delta in enumerate(rise):
                    if v[k+1]>v[k]+delta:
                        v[k+1]=v[k]+delta
        return v

    if chi>1:
        alt=[F(0)]+[chi*x for x in shares[1:]]
        penalties=[chi*c for c in coeff[:24]]+[chi*chi*c for c in coeff[24:]]
        shift=(R*bonus)//1
    saved,saved_alt={},{}
    caches=[{} for _ in extra]
    for j,(p,d) in enumerate(pd):
        if j==0 or shifts is not None:
            start=0
            if j:
                check(len(shares)==2 and len(shifts)==28,'deferred list')
                start=min(k for k,price in shifts[j-1])
                for k,price in shifts[j-1]:
                    net[k]+=price
            if len(shares)==2 and extra:
                v=None
            else:
                v=bounds(shares,net,coeff,saved,start)
            if chi>1:
                prices=net[:24]+[scale[k]*a for k,a in enumerate(net[24:])]
                w=bounds(alt,prices,penalties,saved_alt,start)
                w=[x+shift for x in w]
            else:
                w=v
        if extra and len(shares)==3 and j==0:
            opts=[v,w]
            for factor,weights,mults in extra:
                prices=net[:24]+[m*x for m,x in zip(mults,net[24:])]
                test=bounds(weights,prices,[factor*c for c in coeff[:24]]+coeff[24:],{},0)
                opts.append(test)
        if extra and len(shares)==2:
            opts=[]
            for cache,(factor,first,offset) in zip(caches,extra):
                weights=[first,factor*shares[1]]
                test=bounds(weights,net,[factor*c for c in coeff],cache,start)
                opts.append([y+(R*offset)//1 for y in test])
        m=-((-R*p)//1)
        n=(R*d-end*size)//1
        if extra:
            prev=None
            for l,b in enumerate(g):
                cur=[n*R-b*m+R*o[l] for o in opts]
                check(max(cur)>=0,('plan grid',tag,j,l))
                if prev is not None and not any(a>=0 and b>=0 for a,b in zip(prev,cur)):
                    # Nonnegative portions of affine functions must cover [0,1].
                    left=max(F(a,a-b) for a,b in zip(prev,cur) if a>=0)
                    right=min(F(-a,b-a) for a,b in zip(prev,cur) if b>=0)
                    check(left>=right,('plan crossing',tag,j,l))
                prev=cur
            if len(shares)==2:
                check(any(u*end>=p and q>=0 for u,q in zip(totals,prev)),('right ray',tag,j))
            else:
                check(prev[0]>=0,('right ray',tag,j))
            continue


def recover_test(entries,allocation,classes,lines,via,saving,i):
    # All pieces in increasing level order. For the second list check the
    # included prefixes against each affine upper expression for M.
    T=10**17
    V=[0]+via+[T]
    weights=[w for w,y in entries[28:52]]
    check(len(weights)==24 and len(via)==23, ("recovery dimensions",i))
    for mode in [allocation[56:104]]+list(classes or []):
        masses=[w*c/G for w,c in zip(weights,mode[:24])][::-1]
        norms=[F(r,T) for r in mode[24:]][::-1]
        check(len(masses)==len(norms)==24 and min(norms)>0, ("recovery class",i))
        for x in [F(0)]+[l/r for l,r in zip(masses,norms)]:
            total=min(a+b*x for a,b in lines)+1-saving
            check(total>=0,('zero',i))
            for k,(l,r) in enumerate(zip(masses,norms),1):
                total+=max(F(0),l-r*x)
                check(total>=F(V[k],T),('recovery',i,k,x))

def verify_partition(task):
    directory = Path(__file__).parent
    data = [list(map(int, row.split())) for row in (
        directory / 'coefficients.txt').read_text(encoding='ascii').splitlines()]
    prices = [F(row[0], G) for row in data]
    records=[list(map(int,t.split())) for t in (directory/'certificate.txt').read_text().splitlines()]
    check(len(records)==340 and all(len(row)==417 for row in records),'data widths')
    sources=[v.pop(0) for v in records]
    new_units=[row[0] for row in records]
    check(len(new_units) == 340, 'new weight count')
    costs = [F(v,G) for v in new_units]
    price_units=[row[0] for row in data]
    cost_units=new_units

    def price_hi(z):
        k=bisect_right(price_units,z)-1
        check(k>=0,'upper interpolation below grid')
        if k+1==len(data):
            return cost_units[k]
        return cost_units[k]-(cost_units[k]-cost_units[k+1])*(z-price_units[k])//(price_units[k+1]-price_units[k])
    check(len(data) == 340, 'table length')
    check(prices[0] > 1 and min(costs) > 0, 'sign')
    check(all(a < b for a,b in zip(prices, prices[1:])), 'price order')
    check(all(a>=b for a,b in zip(costs,costs[1:])), 'cost order')
    check(B / (ELL + 3) == F(3, 50), 'exponent')
    worst = F(0)

    def upper(z, r=ELL/2):
        return F(floor_power(z,r)+1,R)

    def ceil_pow(z):
        return floor_power(z,R_POWER)+1

    def ceiling(z):
        return F(-((-R*z)//1),R)

    single=[list(map(int,line.split())) for line in (directory/'single.txt').read_text().splitlines()]
    check(len(single)==41 and all(len(a)==52 and min(a)>0 for a in single),'single rows')
    double=[list(map(int,line.split())) for line in (directory/'double.txt').read_text().splitlines()]
    check(len(double)==80 and all(len(t)>=115 and len(t)%2==1 and min(t)>=0 for t in double),'two comparisons')
    triple=[list(map(int,line.split())) for line in (directory/'triple.txt').read_text().splitlines()]
    check(len(triple)==128 and all(len(t)==76 and min(t)>0 for t in triple),'three comparisons')
    addplans=[list(map(int,line.split())) for line in (directory/'plans.txt').read_text().splitlines()]
    check(len(addplans)==128 and all(len(t)==121 and min(t)>0 for t in addplans),'five extra plans')
    tangent_rows=[list(map(int,line.split())) for line in (directory/'tangents.txt').read_text().splitlines()]
    check(len(tangent_rows)==340,'line count')
    savings=[F(int(token),10**6) for token in (directory/'recover.txt').read_text().split()]
    check(len(savings)==340 and all(0<=g<1 for g in savings),'recovered masses')
    step,mod=task
    checked=[]
    for i,src in enumerate(sources):
        if i%mod!=step:
            continue
        checked.append(i)
        saving=savings[src]
        loss_factor=1-saving
        check(0<=src<=i and (i==src or data[src][2] in (3,5)),('valid source',i,src))
        row=data[src].copy()
        if 1<=i<=41:
            check(i==src and row[2]==1,'single source')
            spec=single[i-1]
            row[3]=spec[0]
            row[13:37]=spec[1:25]
            row[41:68]=spec[25:]
        dilation=prices[i]/prices[src]
        joint = row.pop()
        eps5 = F(row.pop(),G) if joint >= 2 else F(1)
        allowed = (0,4) if i<42 else (7,) if i<122 else (3,4) if i<250 else (0,)
        check(joint in allowed and (i>0 or joint==0), "joint flag")
        lam, rho, m = prices[i], costs[i], row[2]
        check(m == (1 if i < 42 else 6 if i < 122 else 5 if i < 250 else 3), ('type', i))
        swing=m==5
        bounce=m==6
        bonus=F(0)
        dynamic=m>=4
        chi=F(1)
        scale=F(1)
        ratio=F(1)
        if dynamic:
            m=2 if bounce else 3
        shares=SHARES

        def value(z,costs=costs):
            k = bisect_right(prices, z) - 1
            check(k >= 0, ('interpolation below grid', i, z))
            if k+1 == len(data):
                return costs[k]
            t = (z - prices[k]) / (prices[k+1] - prices[k])
            check(0 <= t < 1, 'interpolation')
            return (1-t)*costs[k] + t*costs[k+1]

        n1 = P + len(KNOTS)-1
        n = n1 + (m-1)*P
        stop = 13+2*n-m if m <= 2 else 13+n+80+156
        if dynamic:
            stop=13+28+m+n+2*(swing or bounce)
        profile = last = None

        gates=None
        deferred = joint == 7
        if deferred:
            check(bounce, ('prefix matrix',i))
            entries0=row[-28*24:]
            row=row[:-28*24]
            check(len(entries0)==28*24, ('matrix length',i))
            gates=tuple([0]+entries0[24*j:24*j+24] for j in range(28))
            check(all(v==sorted(v) and v[-1]<=Q*(k+1)
                      for k,v in enumerate(gates)), ('second order',i))
            check(all(all(x<=y for x,y in zip(u,v)) for u,v in
                      zip(gates,gates[1:])), ('first order',i))
            joint=4
        classes=None
        if joint==4:
            check(m==1 or swing or bounce,('prior',i))
            width=2 if m==1 else 48
            extra_count=5 if swing or bounce else 3
            extension=row[-extra_count*width:]
            row=row[:-extra_count*width]
            check(len(extension)==extra_count*width and min(extension)>0,('classes',i))
            classes=[extension[k*width:(k+1)*width] for k in range(extra_count)]
            joint=2 if m==1 else 3
        if m==3:
            ratios=[F(k,G) for k in row[-56:-28]]
            counts_first=[1]*3+[10,10]+[1]*23
            parts=6
            adjustments=[F(v,G) for v in records[i][370:]]
            check(min(adjustments)>0 and (swing or all(t==1 for t in adjustments)), "slope factors")
            widths=records[i][48:94]
            newratios=[F(k,G) for k in records[i][2:48]]
            tau_list=[F(k,G) for k in records[i][94:370]]
            check(min(widths)>0 and min(newratios)>0,"positive fractions")
            check(min(ratios)>0 and 0<min(tau_list)<=max(tau_list)<1,'channels')
            row=row[:-56]
        via=None
        if joint==3:
            check(swing or bounce,('triple transfer',i))
            via=row[-23:]
            row=row[:-23]
            if bounce:
                last=row[-2:]
                row=row[:-2]
        if joint >= 2:
            if m == 1:
                last=row[-2:]
                row=row[:-2]
            lengths=[F(x,G) for x in row[-32:-4]]
            slopes=[F(x,G) for x in row[-4:]]+[eps5,F(1)]
            check(len(lengths)==28 and min(lengths)>0, ('signal lengths',i))
            check(len(slopes)==6 and min(slopes)>0 and max(slopes)<=1, ('signal slopes',i))
            row=row[:-32]
        check(len(row) == stop+2*n, ('length', i))
        allocation = row[stop:]
        row = row[:stop]
        gam, theta, tau, xi, u, shift = [F(k,G) for k in row[3:9]]
        D2, D3, p0, b0 = [F(k,G) for k in row[9:13]]
        check((p0 == b0 == 0) or (i>0 and p0 > 0 and (b0 > 0 if m <= 2 and not bounce else b0 == 0)), ('offset',i))
        mult = [F(k,G) for k in row[13:13+n]]
        listed = [F(k,G) for k in row[13+n:]]
        extra=[]
        if dynamic:
            mult=mult[:28]+[F(1)]*(n-28)
            shares=[F(k,G) for k in row[41:41+m]]
            check(min(shares)>0 and sum(shares)==1, 'continuation shares')
            signal=[F(k,G) for k in row[41+m:41+m+n]]
            if swing:
                if 122<=src<177:
                    signal[52:]=[F(249,250)*z for z in signal[52:]]
                chi,scale=[F(k,G) for k in row[120:122]]
                ratio=chi*(1-shares[0])
                check(122<=i<250,'three-comparison target')
                row3=[F(t,G) for t in triple[i-122]]
                signal[28:]=[a*b for a,b in zip(signal[28:],row3[:48])]
                scale3=[scale*a/b for a,b in zip(row3[48:72],row3[24:48])]
                D2/=row3[72]
                D3/=row3[73]
                chi*=row3[74]
                eta3=shares[2]*row3[75]
                shares=[1-ratio/chi,ratio/chi-eta3,eta3]
                check(min(shares)>0 and sum(shares)==1,'new shares')
                jstar,*prices3=[F(t,G) for t in addplans[i-122]]
                check(jstar>=eta3,'last allocation')
                for planid,frac in enumerate((14,30,46,64,86)):
                    f=F(frac,100)
                    dstar=1+f*(chi-1)
                    mu=(1-f)*shares[0]
                    nu=dstar*shares[1]+(dstar-1)*jstar
                    check(ratio<=mu+nu+eta3<=1,('plan shares',i,planid))
                    extra.append((dstar,[mu,nu,eta3],prices3[planid*24:(planid+1)*24]))
                more3=extra
                check(chi>1 and scale>0 and shift<ratio<=1,('plans',i))
            if bounce:
                chi,late=[F(k,G) for k in row[95:97]]
                check(42<=i<122 and src==i and deferred,'two-comparison source')
                spec=[F(t,G) for t in double[i-42]]
                signal=[a*b for a,b in zip(signal,spec[:52])]
                speed=spec[52:80]
                excess=spec[80:85]
                ur,eta2=spec[85:87]
                check(min(spec[:80])>0 and ur>0 and eta2>0,'positive parameters')
                shares=[F(0),eta2]
                plans=[tuple(spec[k:k+3]) for k in range(87,111,3)]
                check(all(f>0 and u>=0 and y>0 for f,u,y in plans),'terminal plans')
                extra=[(f,u,(gam-y)/lam) for f,u,y in plans]
                chi=F(1)
                intercepts=spec[111::2]
                edges=spec[112::2]
                check(intercepts[0]==0 and edges[0]>0 and edges[-1]==1 and
                      all(e<q for e,q in zip(edges,edges[1:])),'support lines')
            check(len(signal)==n and min(signal)>0, 'signal signs')
        # Use the new price, gamma and matching base. All later
        # path parameters and all later prices scale together.
        if m==3:
            gam*=dilation
            theta*=dilation
            D2*=dilation
            D3*=dilation
            if not dynamic:
                # The first 80 entries are shares. The rest are prices.
                listed=listed[:80]+[dilation*x for x in listed[80:]]
        check(min(mult)>0, ('multipliers',i))
        check(0 < xi < 1 and 0 < u < 1, ('parameters',i))
        check((m == 3 and theta >= prices[0] and 0 < tau < 1)
              or (m <= 2 and theta == 1 and tau == 0), i)
        D = (1-u*u)/(xi*xi)
        sigma = (1-u)/(1+u)
        r0 = xi/(1+u)
        early = wa = F(0)
        entries = []
        prev_d, prev_e = xi, u
        for j,(t,s) in enumerate(zip(KNOTS,KNOTS[1:])):
            check(0 <= s < t <= 1, 'order')
            d = 2*r0*s/(1+sigma*s*s)
            e = (1-sigma*s*s)/(1+sigma*s*s)
            check(0 <= d < prev_d and 0 < prev_e < e <= 1, ('lines',i,j))
            check(e*e == 1-D*d*d, ('slope',i,j))
            stop = (prev_d*e - d*prev_e)/(e-prev_e)-xi
            check(stop>early, ('breakpoint',i,j))
            w = (stop-early)/mult[n1-1-j]
            entries.append((w,(1-xi*xi)/(prev_e*prev_e)))
            wa += w
            early = stop
            prev_d, prev_e = d, e
        check(prev_d == 0 and prev_e == 1, 'last slope')
        grid = [xi+(1-xi)*F(j,P)**2 for j in range(P+1)]
        pairs = []
        for j in range(1,P+1):
            x = grid[j]
            y = x*x-xi*xi
            wt = y*(1/(grid[j-1]+x) - (1/(grid[j+1]+x) if j<P else 0))
            if j == P:
                wt -= wa
            check(y > 0 and wt > 0, ('knot',i,j))
            pairs.append((wt,y))
        wr = sum(w for w,_ in pairs)
        check(wr + wa == 1-xi, ('mass',i))
        # Read the intervals backwards, accumulating each possible suffix.
        entries = pairs + entries[::-1]
        check(len(entries)==n1, ('length',i))
        if joint>=2:
            # P(z) = sqrt(D/2) (Q(z)+a)/e on the piece.
            qsum=F(0)
            a=F(0)
            lines=[]
            for j in range(28):
                bnd=27-j
                wt,_=entries[bnd]
                e=slopes[min(j,5)]
                entries[bnd]=(wt,2*wt/(lengths[j]*e*e))
                if j<=5:
                    lines.append((a,(1-e*e)/(2*D)))
                qsum+=mult[bnd]*wt
                if j<5:
                    a=slopes[j+1]*(qsum+a)/e-qsum
            check(lines[0][0]==0 and lines[-1][1]==0,'profile endpoints')
            if swing:
                parameters=tangent_rows[src]
                check(len(parameters)>=4 and len(parameters)%2==0,'line pairs')
                A=[F(t,G) for t in parameters[::2]]
                E=[F(t,G) for t in parameters[1::2]]
                check(A[0]==0 and min(A)>=0 and E[0]>0 and E[-1]==1,'line endpoints')
                check(all(l<r for l,r in zip(E,E[1:])),'line slopes')
                corners=[F(0)]
                for j in range(1,len(E)):
                    corner=(A[j]*E[j-1]-A[j-1]*E[j])/(E[j]-E[j-1])
                    check(corner>corners[-1],('corner order',i,j))
                    corners.append(corner)
                lines=[(a,(1-e*e)/(2*D)) for a,e in zip(A,E)]
            if bounce:
                lines=[(a,(1-e*e)/(2*D)) for a,e in zip(intercepts,edges)]
            profile=lengths,lines
        if m==3:
            if profile:
                lengths,lines=profile
            else:
                xgrid = [1]*4+[xi+(1-xi)*F(j,P)**2 for j in range(P,0,-1)]
                lengths=[2*w/(x*x-xi*xi) for (w,_),x in zip(entries[::-1],xgrid)]
            z=x=oldz=F(0)
            old_loss=[None]*28
            zeta=[]
            tests=[]
            newscale=[]
            start_q=F(0)
            level_changes=[None]*28
            for j in range(28):
                bnd=27-j
                wt,y=entries[bnd]
                x+=lengths[j]
                oldend=x/ratios[j]
                check(oldend>oldz,'old length')
                old_loss[bnd]=D*mult[bnd]**2*y*lengths[j]/(4*(oldend-oldz))
                oldz=oldend
                low=sum(counts_first[:j])
                count=counts_first[j]
                high=low+count
                old=z
                end=x/newratios[high-1]
                check(end>z,'length')
                entries[bnd]=(wt,y*lengths[j]/(end-z))
                penalty=D*mult[bnd]**2*entries[bnd][1]/4
                unit=sum(widths[low:high])
                scales=[]
                info=[]
                refinements=[]
                for h in range(low,high):
                    # v is the relative speed on this subpiece.
                    # With an independently certified profile the final Q is free.
                    v=F(widths[h],G) if swing else F(count*widths[h],unit)
                    x0=x-lengths[j]*F(high-h,count)
                    x1=x0+lengths[j]/count
                    z1=x1/newratios[h]
                    check(z1>z,'positive subpiece')
                    paid=penalty*v*v*(end-old)/(count*(z1-z))
                    if swing:
                        dq=v*wt*mult[bnd]/count
                        end_q=start_q+dq
                        spans=[]
                        for left,right,e in zip(corners,corners[1:]+[end_q],E):
                            mass=min(right,end_q)-max(left,start_q)
                            if mass>0:
                                spans.append((mass/dq,e*e))
                        check(sum(m for m,e2 in spans)==1,'coverage')
                        energy=sum(m/e2 for m,e2 in spans)
                        paid*=energy*slopes[min(j,5)]**2
                        slices=[]
                        last_x=F(0)
                        for portion_q,e2 in spans:
                            speed=energy*e2
                            next_x=last_x+portion_q/speed
                            slices.append((last_x,next_x,speed))
                            last_x=next_x
                        check(last_x==1,'length sum')
                        start_q=end_q
                    else:
                        slices=[(F(0),F(1),F(1))]
                    prev=x0/z if z else newratios[h]
                    for k in range(parts):
                        t=F(k+1,parts)
                        point=(x0+t*(x1-x0))/(z+t*(z1-z))
                        factor=min(prev,point)
                        rate=tau_list[parts*h+k]
                        scales.append(upper(1-rate))
                        info.append((factor,v,penalty,paid,adjustments[h]))
                        refinements.append([(parts*(min(t,b0)-max(F(k,parts),a0)),speed)
                                            for a0,b0,speed in slices if b0>F(k,parts) and a0<t])
                        check(sum(m for m,_ in refinements[-1])==1,'sixth coverage')
                        tests.append(((G*theta*factor)//1,floor_power(rate,ELL/2)+1))
                        prev=point
                    z=z1
                check(z==end,'subpiece endpoint')
                level_changes[bnd]=refinements
                zeta.append(info)
                newscale.append(scales)
            # Repeated identical tests need be checked only once.
            tests=list(set(tests))
            zeta=zeta[::-1]
            newscale=newscale[::-1]

        def residual(p, d):
            check(p > 0 and d > 0, ('right pair',i))
            cost = p*value(d/p)
            if m == 3:

                goal=records[i][1]
                check(goal>0 and cost<=F(goal,G),('no loss',i))
                for factor in ([F(1),ratio] if swing else [F(1)]):
                    u=loss_factor+factor*p
                    cap=(factor*goal*G*R)//1
                    du=(factor*d*G)//1
                    total=-((-G*u)//1)
                    # Use a prescribed split first, then a discrete search.
                    guess=((1+shift*p)*G)//1
                    left=max(1,total-du*G//price_units[0])
                    for threshold,tp in tests:
                        th=(loss_factor*threshold)//1
                        right=min(total-1,th*G//price_units[0])
                        check(left<=right,('split interval',i))
                        def test(a):
                            b=total-a
                            return a*tp*price_hi(th*G//a)+b*R*price_hi(du*G//b)
                        if test(max(left,min(right,guess)))<=cap:
                            continue
                        lo,hi=left,right
                        while hi-lo>8:
                            k=(hi-lo)//3
                            q1,q2=lo+k,hi-k
                            a1,a2=test(q1),test(q2)
                            if min(a1,a2)<=cap:
                                break
                            if a1<a2:
                                hi=q2
                            else:
                                lo=q1
                        else:
                            if min(test(y) for y in range(lo,hi+1))<=cap:
                                continue
                            # We do not assume the interpolated weights are convex.
                            # Try both neighboring integers at every price breakpoint.
                            guesses={left,right}
                            for price in price_units:
                                x=th*G//price
                                y=total-du*G//price
                                guesses.update((x,x+1,y,y-1))
                            check(any(test(t)<=cap for t in guesses if left<=t<=right),('missed split',i,p,th))
                cost=F(goal,G)
            return ceiling(cost)

        if m >= 2:
            if m == 3:
                check(D2 > 0 and D3 > 0 and 0 < shift < 1 and p0 > 0, ('later entries', i))
            elif bounce:
                check(D2>0 and D3==0 and shift==0 and p0>0 and gam>=prices[0],('double entries',i))
            grid2 = [F(j,P)**2 for j in range(P+1)]
            pieces = []
            for j in range(1,P+1):
                x = grid2[j]
                w = x*x*(1/(x+grid2[j-1]) - (1/(x+grid2[j+1]) if j<P else 0))
                check(w > 0, ('later slope',i,j))
                pieces.append((w,x*x))
            check(sum(w for w,_ in pieces) == 1, ('later mass',i))
            entries.extend(pieces)
            if m == 3:
                entries.extend(pieces)
        else:
            check(D2 == D3 == shift == 0, ('one comparison',i))
        check(len(entries)==n, ('piece count',i))

        # Recovery requires the second list, now appended to entries.
        if saving:
            check(swing and joint==3 and via and profile and not deferred,'recovery design')
            recover_test(entries,allocation,classes,profile[1],via,saving,i)

        masses = [w*q for (w,_),q in zip(entries,mult)]
        if bounce:
            # P is measured in units of sqrt(D/2). Verify the entire path.
            knots=set((a-b)/(e-f) for a,e in zip(intercepts,edges)
                      for b,f in zip(intercepts,edges) if e>f)
            qcum=pcum=F(0)
            for j,factor in enumerate(speed):
                h=27-j
                masses[h]*=factor
                mult[h]*=factor
                q=masses[h]
                dp=q+(excess[j] if j<5 else F(0))
                w,_=entries[h]
                entries[h]=(w,2*w*(dp/q)**2/lengths[j])
                if j<5:
                    for x in [pcum,pcum+dp]+[x for x in knots if pcum<x<pcum+dp]:
                        check(qcum+(x-pcum)*q/dp<=max(e*x-a for a,e in zip(intercepts,edges)),
                              ('first path',i,j))
                qcum+=q
                pcum+=dp
            check(pcum-qcum>=intercepts[-1],('path tail',i))
        if m <= 2 and not bounce:
            U = 1+p0+sum(masses[:n1])
            p, d = p0, p0*b0
            actual = []
            right = residual(p,d) if p else F(0)
            for k,dp in enumerate(masses[:n1]):
                end = U*lam-gam if k+1 == n1 else (p+dp)*listed[k]
                beta = (end-d)/dp
                check(beta > 0, ('slope',i,k))
                actual.append(beta)
                p += dp
                d = end
                right = max(right,residual(p,d))
            check(1+p == U and gam+d == U*lam, ('budget',i))
        elif dynamic:
            U=1+p0
            S=U*lam-gam
            low=S-(F(1,12500) if bounce else F(1,10**6))*lam
            anchors=[(F(0),F(0))] if bounce else []
            right=F(0)
            K=p0*value(low/p0)
            cutoff=low*(F(69,50) if bounce else 1)
            for x,y in zip(prices,costs):
                if p0*x>=cutoff:
                    break
                if p0*x==low:
                    continue
                p=K/y
                d=p*x
                anchors.append((p,d/lam))
                right=max(right,residual(p,d))
            anchors.append((p0,low/lam))
            if bounce:
                anchors.sort()
            right=max(right,residual(p0,low))
            if bounce:
                U*=ur
                p0=U-1
                S=U*lam-gam
                check(p0>0,'initial abscissa')
            raw=[F(0)]*n
            p,d=p0,S/lam
            seq=[(p,d)]
            for j in range(28):
                h=27-j
                w,y=entries[h]
                raw[h]=signal[j]*lam/(theta*w)
                if m==3:
                    check(not deferred,'third-stage design')
                    raw[h]+=old_loss[h]-D*mult[h]**2*y/4
                    check(swing,'adaptive first-stage price')
                    check(raw[h]+D*mult[h]**2*y/4==signal[j]*lam/(theta*w)+old_loss[h],'cost identity')
                    gross=signal[j]+theta*w*old_loss[h]/lam
                    count=counts_first[j]
                    check(len(zeta[h])==count*parts,'subdivision')
                    for _,v,_,_,factor in zeta[h][::parts]:
                        p-=v*masses[h]/count
                        d-=v*factor*gross/count
                        seq.append((p,d))
                else:
                    p-=masses[h]
                    d-=(0 if deferred else signal[j])+theta*w*D*mult[h]**2*y/(4*lam)
                    seq.append((p,d))
            coeff=[]
            for j in range(28,n):
                w,y=entries[j]
                raw[j]=signal[j]*lam/w
                c=D2 if j<52 else D3
                coeff.append(lam*w/(c*y))
            shifts=None
            if gates is not None:
                # Signed increments maintain the actual nonnegative payments.
                amounts=[F(0)]
                for t in signal[:28]:
                    amounts.append(amounts[-1]+t)
                shifts=[]
                old=[F(0)]*24
                for vals in gates:
                    cumulative=[]
                    for q in vals:
                        idx,t=divmod(q,Q)
                        cumulative.append(amounts[idx]+(signal[idx]*F(t,Q) if t else 0))
                    new=[b-a for a,b in zip(cumulative,cumulative[1:])]
                    check(min(new)>=0, ('matrix payments',i))
                    update=[(23-k,b-a) for k,(a,b) in enumerate(zip(old,new)) if a!=b]
                    shifts.append(update or [(23,F(0))])
                    old=new
            continuation(anchors,shares,signal[28:],coeff,seq,i,chi,scale3 if swing else [],bonus,shifts,extra)
        else:
            # For these rows the stored p0 is the common terminal mass.
            U = 1+p0
            S = U*lam-gam
            f1 = listed[:28]+[F(0)]*48
            f2 = listed[28:80]+[F(0)]*24
            f3 = [1-a-b for a,b in zip(f1,f2)]
            check(min(f1+f2+f3) >= 0, ('allocation',i))
            actual = [F(0)]*n
            start = 80
            right = F(0)
            for t, (eta,weights,count) in enumerate(zip(SHARES,[f1,f2,f3],[28,52,76])):
                increments = []
                for k,price in enumerate(listed[start:start+count]):
                    check(price > 0, ('auxiliary price',i,t,k))
                    actual[k] += weights[k]*price
                    if weights[k]:
                        increments.append((price,weights[k]*masses[k]/eta))
                start += count
                p = p0-sum(dp for _,dp in increments)
                d = S-sum(beta*dp for beta,dp in increments)
                check(p>0 and d>0, ('offset',i,t))
                right = max(right,residual(p,d))
                for beta,dp in sorted(increments):
                    p += dp
                    d += beta*dp
                    right = max(right,residual(p,d))
                check(1+p == U and gam+d == U*lam, ('budget',i,t))
            check(start == len(listed), ('length',i))
        coefficients = [F(0)]*m
        if dynamic:
            actual=[]
        else:
            raw = []
        for k,((w,y),q,beta) in enumerate(zip(entries,mult,actual)):
            group = 0 if k < n1 else 1+(k-n1)//P
            Dj = [D,D2,D3][group]
            tj = theta if group == 0 else F(1)
            alpha = q*beta/tj - Dj*q*q*y/4
            check(0 < tj*alpha < q*beta, ('prices',i,k))
            if i == 0:
                check(p0 == 0 and gam == beta == lam and alpha > lam, 'starting price')
            raw.append(alpha)

        if joint:
            check(m>=2 or last,"joint length")

            if classes:
                cuts=[(0,2),(2,7),(7,17)]
                cuts+=([(17,31),(31,52),(52,None)] if swing or bounce else [(17,None)])
                joint_test(entries,allocation,xi,u,i,profile,last,via,cuts[0],gates)
                check(len(classes)+1==len(cuts), ('class count',i))
                for extra,cut in zip(classes,cuts[1:]):
                    a=allocation if m==1 else allocation[:56]+extra+allocation[104:]
                    end=extra if m==1 else last
                    joint_test(entries,a,xi,u,i,profile,end,via,cut,gates)
            else:
                joint_test(entries,allocation,xi,u,i,profile,last,via)
        start_index = 0
        for stage in range(m):
            count = n1 if stage == 0 else P
            pos = 2*start_index
            caps = [F(x,G) for x in allocation[pos:pos+count]]
            norm = allocation[pos+count:pos+2*count]
            check(min(caps) > 0 and min(norm)>0, ('level weights', i, stage))
            # Entries are in descending level order. The eligible set at
            # each corner runs from that corner through the last entry.
            # Use a lower bound on each cap's mass and an upper bound on
            # the requested mass. The common mass unit is 1/R.
            weight = [w for w,_ in entries[start_index:start_index+count]]
            capmass = [(R*w*c)//1 for w,c in zip(weight,caps)]
            demand = [-((-R*w)//1) for w in weight]
            check(min(capmass)>0, ('cap resolution',i))
            reserve = [(a*a)//d for a,d in zip(capmass,norm)]
            target = worst_norm = 0
            if joint and (stage<2 or via is not None):
                worst_norm = 10**17
            for start in ([] if joint and (stage<2 or via is not None) else range(count-1,-1,-1)):
                target += demand[start]
                need = target
                free = sum(reserve[start:])
                expense = 0
                order = sorted(range(start,count),
                               key=lambda j:F(norm[j],capmass[j]))
                for k in order:
                    if need <= 0:
                        break
                    if need*capmass[k] <= norm[k]*free:
                        expense += (need*need+free-1)//free
                        need = 0
                        break
                    expense += norm[k]
                    need -= capmass[k]
                    free -= reserve[k]
                check(need <= 0, ('level mass',i,start))
                worst_norm = max(worst_norm,expense)
            if stage==2 and swing:
                extra2=[0 for _ in more3]
            upper2 = 0
            alt2 = 0
            for k in range(count):
                z = raw[start_index+k]/caps[k]
                if i == 0:
                    check(z>lam, ('initial price',k))
                if m==3 and stage==0:
                    # The variable raw is the price on the straight piece.
                    multiplicity=len(newscale[k])
                    for scale0,(factor0,v,penalty,paid,adjustment),splits in zip(newscale[k],zeta[k],level_changes[k]):
                        alpha=v*adjustment*(raw[k]+penalty)-paid
                        check(alpha>0,'subpiece price')
                        den=multiplicity*norm[k]
                        for portion,speed in splits:
                            amount=scale0*value(speed*alpha/(factor0*caps[k]))
                            p=-((-R*weight[k]*caps[k]*amount)//1)
                            upper2+=-((-portion*p*p)//den)
                    continue
                else:
                    amount=value(z)
                p = -((-R*weight[k]*caps[k]*amount)//1)
                upper2 += (p*p+norm[k]-1)//norm[k]
                if stage==2 and swing:
                    q=-((-R*weight[k]*caps[k]*value(scale3[k]*z))//1)
                    alt2 += (q*q+norm[k]-1)//norm[k]
                    for ix3,(_,_,mults) in enumerate(more3):
                        q3=-((-R*weight[k]*caps[k]*value(mults[k]*z))//1)
                        extra2[ix3]+=(q3*q3+norm[k]-1)//norm[k]
            coefficients[stage] = F(isqrt(worst_norm*upper2)+1,R)

            if classes and stage==1:
                for extra in classes:
                    caps=[F(x,G) for x in extra[:24]]
                    norm=extra[24:]
                    upper2=0
                    for k,(w,c,nr) in enumerate(zip(weight,caps,norm)):
                        amount=value(raw[start_index+k]/c)
                        p=-((-R*w*c*amount)//1)
                        upper2+=(p*p+nr-1)//nr
                    coefficients[stage]=max(coefficients[stage],F(isqrt(worst_norm*upper2)+1,R))
            if stage==2 and swing:
                alternative=F(isqrt(worst_norm*alt2)+1,R)
                extra3=[F(isqrt(worst_norm*a)+1,R) for a in extra2]
            start_index += count
        check(start_index == n, ('number of levels', i))
        s = F(1)
        total = ceil_pow(s*coefficients[0])
        if m == 1:
            if last:
                modes=[last]+(classes if classes else [])
                val=0
                for m0,n0 in modes:
                    c=F(m0,G)
                    nr=F(n0,10**17)
                    val=max(val,floor_power((c*value(gam/c))**2/(D*nr), R_POWER/2)+1)
                total+=val
            else:
                total += floor_power(value(gam)**2/D, R_POWER/2) + 1
            total += ceil_pow(right)
        elif bounce:
            k1,k2=[u*right for u in shares]
            c,nr=(F(last[0],G),F(last[1],10**17)) if last else (F(1),F(1))
            mid=0
            for f,one,y in plans:
                mid=max(mid,floor_power((c*value(y/c))**2/(f*D2*nr),R_POWER/2)+1)
            inner=upper(F(mid+ceil_pow(k2),R),1/R_POWER)
            block=max(one*right+f*inner for f,one,y in plans)
            total += floor_power(coefficients[1]**2/D, R_POWER/2) + 1
            total += ceil_pow(block)
        else:
            _, A2, A3 = coefficients
            k1,k2,k3 = [u*right for u in shares]
            end = floor_power(value(gam)**2/D3, R_POWER/2) + 1
            tail = k2 + upper(F(end+ceil_pow(k3),R),1/R_POWER)
            mid = floor_power(A3**2/D2, R_POWER/2) + 1
            if swing:
                mid=max(mid,floor_power(alternative**2/(chi*D2),R_POWER/2)+1)
                check(ceil_pow(jstar*right)<=end-1+floor_power(k3,R_POWER),('tail share',i))
                for (f,_,_),a3 in zip(more3,extra3):
                    mid=max(mid,floor_power(a3**2/(f*D2),R_POWER/2)+1)
            inner=upper(F(mid+ceil_pow(tail),R),1/R_POWER)
            block=max(k1+inner,chi*inner)
            total += floor_power(A2**2/D, R_POWER/2) + 1
            total += ceil_pow(block)
        bound = floor_power(U*rho, R_POWER)
        check(total < bound, ('coefficient inequality',i,total,bound))
        worst = max(worst, F(total,bound))
    return checked, worst


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jobs', type=int, default=4, choices=range(1,33))
    jobs = parser.parse_args().jobs
    source = Path(__file__).with_name('coefficients.txt')
    check(hashlib.sha256(source.read_bytes()).hexdigest() ==
          '715cb216e87a9972fa0156bcb7c0cf56fa65755d122b164729d95535dcd00abc',
          'coefficient table differs from the cited FPP-3d version')
    print('Checking delta', B, 'ell', ELL, 'r', R_POWER, flush=True)
    if jobs == 1:
        results = [verify_partition((0, 1))]
    else:
        with ProcessPoolExecutor(jobs) as pool:
            results = list(pool.map(verify_partition, [(k, jobs) for k in range(jobs)]))
    check(sorted(j for rows, _ in results for j in rows) == list(range(340)),
          'incomplete row coverage')
    margin = ((1 - max(w for _, w in results)) * 10**9) // 1
    check(margin >= 3955, 'insufficient slack for the stated perturbation')
    print('340 strict tests passed. Minimum powered slack in parts per billion', margin)
    print('Variance power', 2*B/(ELL+3))


if __name__ == '__main__':
    main()
