#!/usr/bin/env python3
"""Offline arithmetic checks for PC-90217. Python 3.12 and SymPy.
Run with --grid for all 64 rigorous finite-depth enclosures.
The continuum proof is in PROOF.md. This file does not assume FFT accuracy.
"""
from fractions import Fraction as Q
from decimal import Decimal, Inexact, Rounded, localcontext
from math import isqrt
from itertools import product
import sys

def check(ok, msg):
    if not ok:
        raise ArithmeticError(msg)

def symbolic():
    import sympy as s
    x,y,z,u,v,A,B,C,D,b,c,d,t,p = s.symbols('x y z u v A B C D b c d t p')
    def zero(expr):
        check(s.cancel(expr) == 0, str(expr))
    # Identity on each child sum, where b,c stand for the zero indicators.
    zero((x+(u-1)*b)*(y+(v-1)*c)
         -(x*y+(u-1)*b*y+(v-1)*c*x+(u-1)*(v-1)*b*c))
    # Extract v^1 from the cleared PGF identity (A,B and C,D are coefficients).
    expr=(A+v*B)**2+(u-1)*(C+v*D)**2+(v-1)*A**2+(u-1)*(v-1)*C**2
    zero(expr.expand().coeff(v,1)-(2*A*B+2*(u-1)*C*D+A**2+(u-1)*C**2))
    g,Z,Y,R,F,G,M,L=s.symbols('g Z Y R F G M L')
    H=g+v*v*D
    zero((H**2+(1-v*v)*z*z)/2-(g*g+z*z)/2-v*v*(g*D+(v*v*D**2-z*z)/2))
    # Verify the differential substitutions for the string and the Laplace transform.
    derivs={Z:A*Z+(Z**2-p**2)/2,Y:-A*Y,R:-Z*R/2,A:B}
    def dt(f):
        return sum(f.diff(k)*w for k,w in derivs.items())
    f=2*Y*Z*R/p**2
    zero(dt(f)/Y+R)
    zero(dt(dt(f)/Y)/Y-p*p*f/(4*Y**2))
    U=Z-p+A
    zero(dt(U)-(p*U+U**2/2+B-A**2/2))
    # Commutative convolution algebra and the two first-moment ODEs.
    zero((F**2-G**2)/2-(F+G)*(F-G)/2)
    zero(-L+(b/t*M+1*L)-b/t*M)
    zero(-L+(L*M+M*L)/2-(M-1)*L)
    # Poisson kernel on the unit circle, x=e^(i theta), y=rho.
    zero(1+x*y/(1-x*y)+(y/x)/(1-y/x)-(1-y*y)/((1-x*y)*(1-y/x)))
    print("Symbolic PGF, axes, string, moment equations and Fourier kernel verified.")

def finite_algebra():
    # Independent pairs with an asymmetric rational joint law.
    weights={(i,j):Q(1+i*i+2*j,1) for i,j in product(range(4),range(3))}
    tot=sum(weights.values())
    weights={k:v/tot for k,v in weights.items()}
    def G(u,v):
        return sum(w*u**i*v**j for (i,j),w in weights.items())
    for u,v in product([Q(1,3),Q(1),Q(2),Q(5,4)], repeat=2):
        H=sum(a*b*u**max(i+k-1,0)*v**max(j+l-1,0)
              for (i,j),a in weights.items() for (k,l),b in weights.items())
        check(u*v*H==G(u,v)**2+(u-1)*G(0,v)**2+(v-1)*G(u,0)**2
              +(u-1)*(v-1)*G(0,0)**2, 'joint recursion')
    # Critical law on {0,1,2,3}, p0=4p2+16p3.
    mu=[Q(24,50),Q(23,50),Q(2,50),Q(1,50)]
    check(sum(mu)==1 and sum((k-1)*2**k*p for k,p in enumerate(mu))==0,'critical')
    # L_j(k,k+d)/2^(d/2) by brute-force conditional covariances.
    def tree(leaves):
        while len(leaves)>1:
            leaves=[max(0,i+j-1) for i,j in zip(leaves[::2],leaves[1::2])]
        return leaves[0]
    def prob(leaves):
        a=Q(1)
        for x in leaves:
            a*=mu[x]
        return a
    def brute(n,d):
        # All leaf positions have equal contributions by tree symmetry.
        nleaf=2**n
        cap=2*nleaf+1
        out=[Q(0)]*cap
        for others in product(range(4),repeat=nleaf-1):
            energies=[tree((x,)+others) for x in range(4)]
            tail=[sum((p for e,p in zip(energies,mu) if e>k),Q()) for k in range(cap+d)]
            for k in range(cap):
                out[k]+=2**k*nleaf*prob(others)*tail[k+d]*(1-tail[k])
        return out
    row=mu
    for n in range(2):
        g=sum(2**k*p for k,p in enumerate(row))
        for d in range(4):
            old=brute(n,d)
            new=brute(n+1,d)
            for k,value in enumerate(new):
                expected=sum(2**i*p*old[k+1-i] for i,p in enumerate(row) if 0<=k+1-i<len(old))
                check(value==expected,'threshold transport')
            M=lambda a: sum((i+1)*x for i,x in enumerate(a))
            check(M(new)==g*M(old),'first moment')
        nxt=[Q(0)]*(2*len(row)-2)
        for i,p in enumerate(row):
            for j,q in enumerate(row):
                nxt[max(i+j-1,0)]+=p*q
        row=nxt
    print("Rational joint law and threshold covariance transport through depth 2 verified.")

# Fixed-point unit. Each PMF array stores entrywise lower bounds in units 1/S.
# Missing mass bounds the error of ANY event, without independence assumptions.
S=1<<232
def up(x,y):
    return -(-x//y)
def leaf(n,twob):
    # floor(S/k^b) with b in {1/2,1,3/2,2}; upper endpoint is one unit higher.
    a=[0]+[isqrt(S*S//(k**twob)) for k in range(1,n+4)]
    t=[(S,S)]
    for k in range(1,n+2):
        diff=a[k]-2*a[k+1]+a[k+2]
        t.append(((diff-2)//2**(k-1),up(diff+2,2**(k-1))))
    t.append((0,0))
    row=[max(0,t[i][0]-t[i+1][1]) for i in range(n+2)]
    return row,(2*S-a[2]-1,2*S-a[2])

def marginal(n,twob):
    row,(gl,gh)=leaf(n,twob)
    pl=ph=S
    for m in range(n,0,-1):
        zl,zh=row[0],row[0]+S-sum(row)
        check(0<=zl<=zh<=S,'marginal enclosure')
        pl,ph=pl*gl//S,up(ph*gh,S)
        gl,gh=(gl*gl+zl*zl)//(2*S),up(gh*gh+zh*zh,2*S)
        r=[0]*(m+1)
        for i,a in enumerate(row):
            for j,b in enumerate(row):
                r[min(m,max(0,i+j-1))]+=a*b
        row=[v//S for v in r]
    check(0<row[1]<=S-row[0]<S and S<=pl<=ph,'product and q')
    return (pl,ph),(row[1],S-row[0])

def exp_minus(x):
    # Exact alternating Taylor bounds at x/128, then seven outward squares.
    check(0<=x<=100,'exponential range')
    term=total=Q(1)
    for k in range(1,69):
        term*=-x/(128*k)
        total+=term
    a=(total-term)*S
    b=total*S
    lo,hi=a.numerator//a.denominator,up(b.numerator,b.denominator)
    for _ in range(7):
        lo,hi=lo*lo//S,up(hi*hi,S)
    check(0<=lo<=hi<=S,'exponential bounds')
    return lo,hi

def square_pmf(A):
    # Kronecker substitution. A has support [0,m+1]^2. Map (i,j) to
    # exponent i*(2*m+3)+j. No wrap, and every coefficient <= S^2.
    # Decimal is used ONLY as exact large-integer multiplication. Trap rounding.
    m=len(A)-2
    stride=2*m+3
    width=len(str(S*S))
    mass=sum(map(sum,A))
    check(0<=mass<=S and min(map(min,A))>=0,'subprobability')
    pad='0'*(width*(stride-len(A)))
    digits=pad.join(''.join(str(x).zfill(width) for x in row[::-1]) for row in A[::-1])
    with localcontext() as ctx:
        ctx.prec=width*stride*stride+10
        ctx.Emax=ctx.prec+10
        ctx.traps[Inexact]=ctx.traps[Rounded]=True
        num=Decimal(digits)
        out=str(num*num).zfill(width*stride*stride)
    check(len(out)==width*stride*stride,'packing')
    idx=[min(m,max(0,i-1)) for i in reversed(range(stride))]
    B=[[0]*(m+1) for _ in range(m+1)]
    offset=0
    for i in idx:
        r=B[i]
        for j in idx:
            r[j]+=int(out[offset:offset+width])
            offset+=width
    check(sum(map(sum,B))==mass**2,'convolution mass')
    return [[x//S for x in row] for row in B]


def crosscheck_packing():
    # Compare the independently coded capped product with a four-index loop.
    for m in (1,2,4):
        d=m+2
        weights=[[1+i+3*j+i*i*j for j in range(d)] for i in range(d)]
        den=sum(map(sum,weights))
        A=[[x*S//den for x in row] for row in weights]
        expected=[[0]*(m+1) for _ in range(m+1)]
        for i,j,k,l in product(range(d),repeat=4):
            r=min(m,max(i+k-1,0))
            c=min(m,max(j+l-1,0))
            expected[r][c]+=A[i][j]*A[k][l]
        check(square_pmf(A)==[[v//S for v in row] for row in expected], 'packing orientation')
    # Verify the two pinned rational survival and scale values independently.
    for b,n,q,P in [(2,2,Q(155,1728),Q(97,48)),
                    (4,3,Q(273401699455306724497,1925877696823296000000),
                     Q(287137594835,69657034752))]:
        (pl,ph),(ql,qh)=marginal(n,b)
        check(pl<=S*P<=ph and ql<=S*q<=qh,'pinned marginal')
    print("Capped integer convolution and pinned marginal certificates verified.")

def bounds(n,twob,s,P,q):
    row,_=leaf(n,twob)
    zl=exp_minus(s*S/P[0])[0]
    zh=exp_minus(s*S/P[1])[1]
    check(zl<=zh,'keep bounds')
    A=[[(zl*S*p*(i==j)+(S-zh)*p*r)//(S*S) for j,r in enumerate(row)]
       for i,p in enumerate(row)]
    for _ in range(n):
        A=square_pmf(A)
    jl=A[1][1]
    jh=jl+S-sum(map(sum,A))
    ql,qh=q
    check(0<jl<=jh<=S and ql>0 and qh<S,'joint')
    check(jl*S>qh**2,'positive covariance')
    lo=Q(jl*S-qh**2,qh*(S-ql))
    hi=Q(jh*S-ql**2,ql*(S-qh))
    check(0<lo<=hi<1 and hi-lo<Q(1,10**18),'correlation interval')
    return lo,hi

def finite_intervals(grid):
    print("b n s    certified C interval [k/10^16,(k+1)/10^16] as k, or explicit endpoints")
    count=0
    for twob in (1,2,3,4):
        for n in ((35,40,45,50) if grid else (50,)):
            P,q=marginal(n,twob)
            previous=Q(1)
            for s in ((Q(1,10),Q(1),Q(10),Q(100)) if grid else (Q(1),)):
                lo,hi=bounds(n,twob,s,P,q)
                check(hi<previous,'monotonicity')
                previous=lo
                k=(lo*10**16).__floor__()
                l=(hi*10**16).__ceil__()
                if n==50 and s==1:
                    expected=[5535202134995550,6638311713091409,
                              7464566816619292,8065011343278048][twob-1]
                    check((k,l)==(expected,expected+1),'manuscript table')
                print(Q(twob,2),n,s, k if l==k+1 else (k,l),flush=True)
                count+=1
    print(count,"outward enclosures verified with unrounded widths below 10^-18.")

def diagonal_windows():
    """Outward enclosures of finite windows in the threshold proof.

    Use W_j(k) = w_j(k), H_j^d(k) = 2^(d/2) L_j(k,k+d)/P_j.
    These are NOT capped laws. Entry k only needs entries through k+1
    at the previous step. All stored integers are in units 1/T.
    """
    depth, length = 192, 256
    ds = (0,1,2,7,16,33)
    T = 1 << 384
    block = len(str(16*T*T))

    def packed(v):
        check(min(v) >= 0 and sum(v) <= 4*T, 'convolution radix')
        return Decimal(''.join(str(y).zfill(block) for y in reversed(v)))

    def shifted(x, y, size, den, div):
        # Order 1 through size-1 of the exact product. Each coefficient
        # is bounded by the product of the two masses, at most 16 T^2.
        with localcontext() as ctx:
            ctx.prec = ctx.Emax = 2*size*block+10
            ctx.traps[Inexact] = ctx.traps[Rounded] = True
            digits = str(x*y).zfill((2*size-1)*block)
        check(len(digits) == (2*size-1)*block, 'polynomial length')
        return [div(int(digits[-(i+1)*block:-i*block]),den)
                for i in range(1,size)]

    count = 0
    for b2 in range(1,5):
        a = [0]+[isqrt(T*T//(k**b2)) for k in range(1,length+max(ds)+4)]
        d = [0]+[a[k]-2*a[k+1]+a[k+2] for k in range(1,len(a)-2)]
        # d_k has error at most 2 units. Each directed endpoint uses
        # the opposite bound for every subtraction and denominator.
        sides = []
        for sign,div in [(-1,int.__floordiv__),(1,up)]:
            g = 2*T-a[2]+min(sign,0)
            w = [T-d[1]+2*sign]+[2*d[k]-d[k+1]+6*sign for k in range(1,length)]
            H = [[div((d[k+r+1]+2*sign)*((T<<k)-d[k+1]+2*sign),T<<k)
                  for k in range(length)] for r in ds]
            sides.append((g,w,H,div))
        jumps = []
        for j in range(depth+1):
            gl,wl,Hl,_ = sides[0]
            gu,wu,Hu,_ = sides[1]
            check(T <= gl <= gu <= 2*T and len(wl)==length-j and
                  all(0 <= x <= y for x,y in zip(wl,wu)), 'weight intervals')
            # A finite-horizon form of (14). For a start exceeding n-m
            # divide the trivial survival bound by the initial position.
            m = j//2
            survival = max([up(T,j-m+1)]+jumps[m:j])
            for r,low,high in zip(ds,Hl,Hu):
                check(all(0 <= x <= y for x,y in zip(low,high)), 'diagonal intervals')
                # Positive upper sums for the window only. The full
                # rescaled moment is at most a_{r+1} by telescoping.
                cap = min(T,a[r+1]+1)
                moment = sum((k+1)*v for k,v in enumerate(high))
                check(moment <= cap, 'diagonal majorant')
                check(T*sum(high) <= survival*cap, 'killed-walk mass bound')
                check(sum((k+1)*v for k,v in enumerate(high[:8]))*T
                      <= 8*survival*cap, 'low positions')
                check(sum(high)-sum(low) < T//10**20, 'window precision')
                count += 1
            if j == depth:
                break
            jumps.append(T-(T*wl[0])//gu)
            next_sides = []
            for (g,w,H,div),den in zip(sides,(gu,gl)):
                p = packed(w)
                hnew = [shifted(p,packed(row),len(w),den,div) for row in H]
                wnew = shifted(p,p,len(w),2*T,div)
                wnew[0] = div(w[0]*(w[0]+w[1]),T)
                next_sides.append((div(g*g+w[0]*w[0],2*T),wnew,hnew,div))
            sides = next_sides
    print(count, "outward window tests passed, heights 0..192, widths 256..64,",
          "differences 0,1,2,7,16,33. No limit tested.")


def coefficient_samples():
    """Floating spot checks only. The inequalities are proved in Section 7."""
    from cmath import exp
    from math import pi, sqrt
    A = 1+sqrt(2)
    count = 0
    for angle in [0,pi/7,pi/4,pi/2,1.97,pi]:
        alpha = sqrt(2)*exp(1j*angle)
        def amplitude(k):
            return alpha*sqrt(k+1)-sqrt(k)
        for k,r in product([*range(128),512,4096,65536],range(97)):
            value = amplitude(k).conjugate()*amplitude(k+r)
            check(abs(value) <= A*A*sqrt(1+r)*(k+1)*(1+1e-12), 'absolute coefficient')
            check(abs(value-abs(alpha-1)**2*(k+1)) <= 2*A*A*(1+r), 'centered coefficient')
            count += 1
    print(count, "floating coefficient samples passed (diagnostic only).")


if __name__=='__main__':
    check(sys.argv[1:] in ([],['--grid']),'expected optional --grid')
    symbolic()
    finite_algebra()
    crosscheck_packing()
    coefficient_samples()
    diagonal_windows()
    finite_intervals('--grid' in sys.argv)
    print("ALL VERIFICATION CHECKS PASSED")
