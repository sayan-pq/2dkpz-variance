"""Reproduce the finite tests in the paper with Python 3.9 or later.

Pass --download or --local DIR for the two original FPP-3d inputs.
The modifications below address the pinned checker by line number.
Only files in a new temporary directory are executed as the checker.
"""
import argparse
import ast
import hashlib
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
from pathlib import Path
from urllib.request import urlopen

base = Path(__file__).resolve().parent
PIN="40e556045d7657eb22010506d5fc80dfac443ea7"
BASE="https://raw.githubusercontent.com/scottnarmstrong/FPP-3d/"+PIN+"/research/gaussian-bounds/"
HASHES={
 "check.py":"b5bfdef73f4b26a8e3fb845fdc6d199103edfc49fb945ccd05564273502c0066",
 "coefficients.txt":"715cb216e87a9972fa0156bcb7c0cf56fa65755d122b164729d95535dcd00abc"}

# Each edit replaces a half-open slice of the original list of lines,
# counting from zero. Empty slices insert code before the indicated line.
EDITS = [
    (15, 16, r'''ELL = F(19, 2)
'''),
    (25, 26, r'''
def floor_power(z,p):
    """Enclose z**p by dyadic intervals. Return only a proved floor."""
    z,p=F(z),F(p)
    check(z>=0 and p>0,'nonnegative argument and positive exponent required')
    if z==0 or z==1:
        return int(z)*R
    if p.denominator<100:
        return old_floor_power(z,p)
    # Process the fractional exponent by successive square roots.
    # All interval endpoints below are integers in units of 1/S.
    for bits in (112,224,448):
        S=1<<bits
        rem=p.numerator%p.denominator
        zl=z.numerator*S//z.denominator
        zh= -((-z.numerator*S)//z.denominator)
        xlo,xhi=zl,zh
        lo,hi=S,S
        def multiply(c,d,e,f):
            return c*e//S,(d*f+S-1)//S
        for _ in range(p.numerator//p.denominator):
            lo,hi=multiply(lo,hi,xlo,xhi)
        for _ in range(bits):
            if not rem: break
            digit,rem=divmod(2*rem,p.denominator)
            xlo=isqrt(xlo*S)
            xhi=isqrt(xhi*S)+1
            if digit:
                lo,hi=multiply(lo,hi,xlo,xhi)
        if rem:
            lo,hi=multiply(lo,hi,min(S,xlo),max(S,xhi))
        if R*lo//S==R*hi//S:
            return R*lo//S
    # Test a possible exact boundary by a direct integer identity.
    k=R*hi//S
    if k**p.denominator*z.denominator**p.numerator == R**p.denominator*z.numerator**p.numerator:
        return k
    raise ArithmeticError(('inconclusive enclosure',z,p))

def old_floor_power(z, p):
'''),
    (260, 261, r'''def continuation(anchors,shares,net,coeff,pd,tag,chi,scale,bonus,shifts,extra=()):
'''),
    (267, 268, r'''    check(len(pd)==(47 if len(shares)==3 else 29), 'first list')
'''),
    (270, 271, r'''    size=F(1)
    if extra and len(shares)==2:
        totals=[first+factor*shares[1] for factor,first,offset in extra]
        size=max(totals)
    check(0<=start<end and all(start<=p<=end*size for p,d in pd),'pair domain')
'''),
    (335, 335, r'''    caches=[{} for _ in extra]
'''),
    (343, 344, r'''            if len(shares)==2 and extra:
                v=None
            else:
                v=bounds(shares,net,coeff,saved,start)
'''),
    (345, 346, r'''                prices=net[:24]+[scale[k]*a for k,a in enumerate(net[24:])]
'''),
    (350, 350, r'''        if extra and len(shares)==3 and j==0:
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
'''),
    (351, 352, r'''        n=(R*d-end*size)//1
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
'''),
    (367, 367, r'''
def recover_test(entries,allocation,classes,lines,via,saving,i):
    # All pieces in increasing level order. For the second list check the
    # included prefixes against each affine upper expression for M.
    T=10**17
    V=[0]+via+[T]
    weights=[w for w,y in entries[28:52]]
    for mode in [allocation[56:104]]+list(classes or []):
        masses=[w*c/G for w,c in zip(weights,mode[:24])][::-1]
        norms=[F(r,T) for r in mode[24:]][::-1]
        for x in [F(0)]+[l/r for l,r in zip(masses,norms)]:
            total=min(a+b*x for a,b in lines)+1-saving
            check(total>=0,('zero',i))
            for k,(l,r) in enumerate(zip(masses,norms),1):
                total+=max(F(0),l-r*x)
                check(total>=F(V[k],T),('recovery',i,k,x))

'''),
    (372, 373, r'''    oldcosts = [F(row[1], G) for row in data]
    records=[list(map(int,t.split())) for t in (directory/'certificate.txt').read_text().splitlines()]
    check(len(records)==340 and all(len(row)==417 for row in records),'data widths')
    sources=[v.pop(0) for v in records]
    new_units=[row[0] for row in records]
    check(len(new_units) == 340, 'new weight count')
    costs = [F(v,G) for v in new_units]
'''),
    (374, 375, r'''    cost_units=new_units
'''),
    (386, 387, r'''    check(B / (ELL + 3) == F(3, 50), 'exponent')
'''),
    (399, 400, r'''    single=[list(map(int,line.split())) for line in (directory/'single.txt').read_text().splitlines()]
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
    import sys
    step,mod=map(int,sys.argv[1:])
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
'''),
    (417, 418, r'''        def value(z,costs=costs):
'''),
    (458, 459, r'''            counts_first=[1]*3+[10,10]+[1]*23
            parts=6
            adjustments=[F(v,G) for v in records[i][370:]]
            check(min(adjustments)>0 and (swing or all(t==1 for t in adjustments)), "slope factors")
            widths=records[i][48:94]
            newratios=[F(k,G) for k in records[i][2:48]]
            tau_list=[F(k,G) for k in records[i][94:370]]
            check(min(widths)>0 and min(newratios)>0,"positive fractions")
'''),
    (486, 486, r'''        extra=[]
'''),
    (492, 492, r'''                if 122<=src<177:
                    signal[52:]=[F(249,250)*z for z in signal[52:]]
'''),
    (494, 494, r'''                check(122<=i<250,'three-comparison target')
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
'''),
    (497, 500, r'''                check(42<=i<122 and src==i and deferred,'two-comparison source')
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
'''),
    (501, 501, r'''        # Use the new price, gamma and matching base. All later
        # path parameters and all later prices scale together.
        if m==3:
            gam*=dilation
            theta*=dilation
            D2*=dilation
            D3*=dilation
            if not dynamic:
                # The first 80 entries are shares. The rest are prices.
                listed=listed[:80]+[dilation*x for x in listed[80:]]
'''),
    (556, 556, r'''            if swing:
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
'''),
    (564, 565, r'''            z=x=oldz=F(0)
            old_loss=[None]*28
'''),
    (568, 568, r'''            start_q=F(0)
            level_changes=[None]*28
'''),
    (572, 574, r'''                oldend=x/ratios[j]
                check(oldend>oldz,'old length')
                old_loss[bnd]=D*mult[bnd]**2*y*lengths[j]/(4*(oldend-oldz))
                oldz=oldend
                low=sum(counts_first[:j])
                count=counts_first[j]
                high=low+count
                old=z
                end=x/newratios[high-1]
                check(end>z,'length')
'''),
    (575, 579, r'''                penalty=D*mult[bnd]**2*entries[bnd][1]/4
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
'''),
    (582, 582, r'''        if saving:
            check(swing and joint==3 and via and profile and not deferred,'recovery design')
            recover_test(entries,allocation,classes,profile[1],via,saving,i)
'''),
    (586, 599, r'''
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
'''),
    (624, 624, r'''        if bounce:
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
'''),
    (656, 658, r'''            low=S-(F(1,12500) if bounce else F(1,10**6))*lam
            K=p0*value(S/(p0*dilation),oldcosts)
'''),
    (660, 660, r'''            K=p0*value(low/p0)
            cutoff=low*(F(69,50) if bounce else 1)
'''),
    (661, 662, r'''                if p0*x>=cutoff:
'''),
    (663, 663, r'''                if p0*x==low:
                    continue
'''),
    (668, 668, r'''            if bounce:
                anchors.sort()
'''),
    (669, 669, r'''            if bounce:
                U*=ur
                p0=U-1
                S=U*lam-gam
                check(p0>0,'initial abscissa')
'''),
    (676, 679, r'''                if m==3:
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
'''),
    (703, 704, r'''            continuation(anchors,shares,signal[28:],coeff,seq,i,chi,scale3 if swing else [],bonus,shifts,extra)
'''),
    (800, 800, r'''            if stage==2 and swing:
                extra2=[0 for _ in more3]
'''),
    (807, 808, r'''                    # The variable raw is the price on the straight piece.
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
'''),
    (813, 814, r'''                    q=-((-R*weight[k]*caps[k]*value(scale3[k]*z))//1)
'''),
    (815, 815, r'''                    for ix3,(_,_,mults) in enumerate(more3):
                        q3=-((-R*weight[k]*caps[k]*value(mults[k]*z))//1)
                        extra2[ix3]+=(q3*q3+norm[k]-1)//norm[k]
'''),
    (829, 829, r'''                extra3=[F(isqrt(worst_norm*a)+1,R) for a in extra2]
'''),
    (848, 850, r'''            mid=0
            for f,one,y in plans:
                mid=max(mid,floor_power((c*value(y/c))**2/(f*D2*nr),R_POWER/2)+1)
'''),
    (851, 852, r'''            block=max(one*right+f*inner for f,one,y in plans)
'''),
    (867, 867, r'''                check(ceil_pow(jstar*right)<=end-1+floor_power(k3,R_POWER),('tail share',i))
                for (f,_,_),a3 in zip(more3,extra3):
                    mid=max(mid,floor_power(a3**2/(f*D2),R_POWER/2)+1)
'''),
    (872, 873, r'''        check(total < bound, ('coefficient inequality',i,total,bound))
'''),
    (874, 878, r'''    print(checked)
    print(((1-worst)*10**9)//1)
'''),
  ]

def generate(original):
    lines = original.splitlines(keepends=True)
    for start, stop, replacement in reversed(EDITS):
        lines[start:stop] = replacement.splitlines(keepends=True)
    code = "".join(lines)
    if hashlib.sha256(code.encode()).hexdigest() != "97be947320d860755c01c2943a6e5e00eb37240af5e67304fb08299f9ac58e08":
        raise ValueError("Unexpected generated checker")
    return code


def read_files(src):
    data={}
    for f,digest in HASHES.items():
        if src is not None:
            data[f]=(src/f).read_bytes()
        else:
            with urlopen(BASE+f,timeout=90) as stream:
                data[f]=stream.read()
        if hashlib.sha256(data[f]).hexdigest()!=digest:
            raise ValueError("SHA-256 mismatch on "+f)
    return data
def runcheck():
    delta,ell=F(3,4),F(19,2)
    parser=argparse.ArgumentParser(description=__doc__)
    src=parser.add_mutually_exclusive_group(required=True)
    src.add_argument('--local',type=Path)
    src.add_argument('--download',action='store_true')
    parser.add_argument('--jobs',type=int,default=4)
    args=parser.parse_args()
    jobs=args.jobs
    if not 1<=jobs<=32:raise ValueError('Choose 1 to 32 jobs')
    inputs=read_files(args.local)
    code=generate(inputs['check.py'].decode())
    print('SHA-256 digests verified. delta',delta,'ell',ell,flush=True)
    with tempfile.TemporaryDirectory() as tmp:
        Path(tmp,'check.py').write_text(code)
        Path(tmp,'coefficients.txt').write_bytes(inputs['coefficients.txt'])
        Path(tmp,'tangents.txt').write_bytes((base/'tangents.txt').read_bytes())
        Path(tmp,'single.txt').write_bytes((base/'single.txt').read_bytes())
        Path(tmp,'double.txt').write_bytes((base/'double.txt').read_bytes())
        Path(tmp,'triple.txt').write_bytes((base/'triple.txt').read_bytes())
        Path(tmp,'plans.txt').write_bytes((base/'plans.txt').read_bytes())
        Path(tmp,'recover.txt').write_bytes((base/'recover.txt').read_bytes())
        Path(tmp,'certificate.txt').write_bytes((base/'certificate.txt').read_bytes())
        def worker(k):
            lines=subprocess.check_output([sys.executable,'-I',str(Path(tmp,'check.py')),str(k),str(jobs)],text=True).splitlines()
            return ast.literal_eval(lines[0]),int(lines[1])
        with ThreadPoolExecutor(jobs) as pool:results=list(pool.map(worker,range(jobs)))
        if sorted(j for checked,_ in results for j in checked)!=list(range(340)):raise ValueError('Incomplete row coverage')
        print('340 strict tests passed. Minimum powered slack in parts per billion',min(v for _,v in results))
    print('Variance power',2*delta/(ell+3))
if __name__=='__main__':
    runcheck()
