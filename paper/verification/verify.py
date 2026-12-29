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
    (15, 16, r'''ELL = F(48047, 5000)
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
    check(len(records)==340 and all(len(row)==371 for row in records),'data widths')
    sources=[v.pop(0) for v in records]
    new_units=[row[0] for row in records]
    check(len(new_units) == 340, 'new weight count')
    costs = [F(v,G) for v in new_units]
'''),
    (374, 375, r'''    cost_units=new_units
'''),
    (386, 387, r'''    check(B / (ELL + 3) == F(3750, 63047), 'exponent')
'''),
    (399, 400, r'''    savings=[F(int(token),10**6) for token in (directory/'recover.txt').read_text().split()]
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
        dilation=prices[i]/prices[src]
'''),
    (417, 418, r'''        def value(z,costs=costs):
'''),
    (458, 459, r'''            counts_first=[1]*3+[10,10]+[1]*23
            parts=6
            widths=records[i][48:94]
            newratios=[F(k,G) for k in records[i][2:48]]
            tau_list=[F(k,G) for k in records[i][94:]]
            check(min(widths)>0 and min(newratios)>0,"positive fractions")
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
    (564, 565, r'''            z=x=oldz=F(0)
            old_loss=[None]*28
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
                for h in range(low,high):
                    # v is the relative speed on this subpiece.
                    v=F(count*widths[h],unit)
                    x0=x-lengths[j]*F(high-h,count)
                    x1=x0+lengths[j]/count
                    z1=x1/newratios[h]
                    check(z1>z,'positive subpiece')
                    paid=penalty*v*v*(end-old)/(count*(z1-z))
                    prev=x0/z if z else newratios[h]
                    for k in range(parts):
                        t=F(k+1,parts)
                        point=(x0+t*(x1-x0))/(z+t*(z1-z))
                        factor=min(prev,point)
                        rate=tau_list[parts*h+k]
                        scales.append(upper(1-rate))
                        info.append((factor,v,penalty,paid))
                        tests.append(((G*theta*factor)//1,floor_power(rate,ELL/2)+1))
                        prev=point
                    z=z1
                check(z==end,'subpiece endpoint')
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
    (657, 658, r'''            K=p0*value(S/(p0*dilation),oldcosts)
'''),
    (660, 661, r'''            for original,y in zip(prices,oldcosts):
                x=original*dilation
'''),
    (677, 678, r'''                if m==3:
                    check(not deferred,'third-stage design')
                    raw[h]+=old_loss[h]-D*mult[h]**2*y/4
                    check(raw[h]>0,'new first-stage price')
                    check(raw[h]+D*mult[h]**2*y/4==signal[j]*lam/(theta*w)+old_loss[h],'cost identity')
                    d-=signal[j]+theta*w*old_loss[h]/lam
                else:
                    d-=(0 if deferred else signal[j])+theta*w*D*mult[h]**2*y/(4*lam)
'''),
    (807, 808, r'''                    # The variable raw is the price on the straight piece.
                    multiplicity=len(newscale[k])
                    for scale0,(factor0,v,penalty,paid) in zip(newscale[k],zeta[k]):
                        alpha=v*(raw[k]+penalty)-paid
                        check(alpha>0,'subpiece price')
                        amount=scale0*value(alpha/(factor0*caps[k]))
                        p=-((-R*weight[k]*caps[k]*amount)//1)
                        den=multiplicity*norm[k]
                        upper2+=(p*p+den-1)//den
                    continue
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
    if hashlib.sha256(code.encode()).hexdigest() != "71c5bbc592e205a0561ede008b3c6311572f6d02bd18de7a81152e12f71a9d0a":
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
    delta,ell=F(3,4),F(48047,5000)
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
