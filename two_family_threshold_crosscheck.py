#!/usr/bin/env python3
"""Exact threshold covariance, Gaussian-integer variance, and two-family depth-50 enclosure cross-checks for PC-90217.

Run with `python3 -B two_family_threshold_crosscheck.py` (assertions enabled). Tests
3,512 exact sibling/threshold covariance steps and outward-rounded depth-50 enclosures
across shifted-power and parity-perturbed critical heavy-tailed families for b in {1/2, 1, 3/2, 2}.
"""
import os
for name in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
    os.environ[name]='1'
from fractions import Fraction as Q
from math import isqrt, lcm, sqrt, pi, cos, fsum
from functools import lru_cache
import cmath
import numpy as np
import sympy as sy
assert __debug__, 'run without -O'

# a(1)=1, d=second difference, t(k)=2^(1-k)*d(k).
# A shifted power. B parity perturbation plus 3/4 of the critical {0,3} law.
# Dyadic power approximation defines the actual distribution, at ALL indices.
@lru_cache(None)
def a(F,b2,k):
    assert k>=1
    if k==1: return Q(1)
    D=1<<(40+2*k)
    if F=='A': return Q(isqrt(D**2 * (2**b2)//(k+1)**b2),D)
    assert F=='B'
    base=Q(isqrt(D**2//k**b2),D) + Q((-1)**k,4096*k**6)
    return (base+3*Q({2:10,3:4}.get(k,0),17))/4

@lru_cache(None)
def d(F,b2,k):
    return a(F,b2,k)-2*a(F,b2,k+1)+a(F,b2,k+2)
def tail(F,b2,k):
    return d(F,b2,k)/(1<<(k-1)) if k>0 else Q(1)
def start(F,b2,cap):
    T=[tail(F,b2,k) for k in range(cap+1)]+[Q(0)]
    p=[x-y for x,y in zip(T,T[1:])]
    assert min(p)>0 and sum(p)==1
    return p,2-a(F,b2,2)
def ints(seq):
    D=lcm(*(p.denominator for p in seq))
    return [int(p*D) for p in seq],D
def dest(i,j,cap):
    return min(cap,max(0,i+j-1))
def marginal(w):
    cap=len(w)-2
    v=[0]*(cap+1)
    for i,wi in enumerate(w):
        for j,wj in enumerate(w):
            v[dest(i,j,cap)]+=wi*wj
    assert sum(v)==sum(w)**2
    return v

# Direct distinguished-leaf two-replica experiment, sharing the entire sibling
# in each merge. The tested quantity is L_j(k,k+d) / 2^(d/2).
def threshold(F,b2,n,extra):
    p,_=start(F,b2,n+extra)
    w,D=ints(p)
    pair={(i,j):x*y for i,x in enumerate(w) for j,y in enumerate(w)}
    prev=None
    count=0
    for h in range(n+1):
        cap=n+extra-h
        assert sum(pair.values())==D*D
        assert all(sum(pair[i,j] for j in range(cap+1))==D*w[i] for i in range(cap+1))
        cur={}
        for l in range(cap):
            for k in range(l+1):
                cross=sum(v for (i,j),v in pair.items() if i<=k and j>l)
                cur[k,l]=Q(cross<<(k+h),D*D)
                if prev is None:
                    rhs=(1<<k)*tail(F,b2,l+1)*(1-tail(F,b2,k+1))
                else:
                    rhs=sum((pw[i]<<i)*prev[k+1-i,l+1-i] for i in range(k+2))/pD
                    assert pw[0]*prev[k+1,l+1]>0 and pw[k+1]*prev[0,l-k]>0
                assert cur[k,l]==rhs
                count+=1
        if h==n: return count,cur[0,0]
        prev,pw,pD=cur,w,D
        nxt={(x,y):0 for x in range(cap) for y in range(cap)}
        for (i,j),v in pair.items():
            for y,weight in enumerate(w):
                xy=(dest(i,y,cap-1),dest(j,y,cap-1))
                nxt[xy]+=v*weight*D
        pair,w,D=nxt,marginal(w),D**2

# Exact bivariate law with coefficients in Z[z], common denominator D^2.
# Multiplication here uses explicit four spatial indices and two degree indices.
def polynomial(F,b2,n):
    p,g=start(F,b2,n+1)
    w,D=ints(p)
    P=Q(1)
    pair={(i,j):[x*y,(x*D if i==j else 0)-x*y]
          for i,x in enumerate(w) for j,y in enumerate(w)}
    for h in range(n):
        cap=n-h
        P,g=P*g,(g*g+Q(w[0],D)**2)/2
        nxt={(i,j):[0]*((2<<h)+1) for i in range(cap+1) for j in range(cap+1)}
        items=list(pair.items())
        for pos,((i,j),A) in enumerate(items):
            for pos2 in range(pos+1):
                (k,l),B=items[pos2]
                v=nxt[dest(i,k,cap),dest(j,l,cap)]
                for u,x in enumerate(A):
                    xx=x if pos==pos2 else 2*x
                    for t,y in enumerate(B):
                        v[u+t]+=xx*y
        pair,w,D=nxt,marginal(w),D**2
        for (i,j),v in pair.items():
            assert v[0]==w[i]*w[j] and sum(v)==(D*w[i] if i==j else 0)
            assert v==pair[j,i]
        for i,x in enumerate(w):
            assert [sum(col) for col in zip(*(pair[i,j] for j in range(cap+1)))]==[D*x]+[0]*(2<<h)
    coeff=pair[1,1]
    coeff[0]-=w[1]**2
    scale=w[0]*w[1]
    assert coeff[0]==0 and min(coeff)>=0 and sum(coeff)==scale>0
    count,redraw=threshold(F,b2,n,4)
    assert Q(sum(i*v for i,v in enumerate(coeff)),D*D)==redraw
    return coeff,scale,P,count

# Bound exp(-x) via Bernoulli at step 2^(-144) and fixed-point squaring.
def expbounds(x):
    M=1<<144
    assert 0<x<M
    S=1<<320
    lo=int(S*(1-x/M))
    hi=-((-S)//(1+x/M))
    for _ in range(144):
        lo=lo*lo//S
        hi=-((-hi*hi)//S)
    assert 0<lo<=hi<S
    return lo,hi,S
def poly_bounds(coeff,scale,x):
    lo,hi,S=expbounds(x)
    def value(v):
        return Q(sum(c*v**i*S**(len(coeff)-1-i) for i,c in enumerate(coeff)),scale*S**(len(coeff)-1))
    lower, upper = value(lo), value(hi)
    # Normalized survival spectrum. Test (18) and the two sides of
    # (23) against the WHOLE enclosure at this particular finite x.
    m1 = Q(sum(i*v for i,v in enumerate(coeff)),scale)
    m2 = Q(sum(i*i*v for i,v in enumerate(coeff)),scale)
    assert 0 <= lower <= upper <= 1
    assert 0 <= x*m1-1+lower and x*m1-1+upper <= x*x*m2/2
    return lower,upper

# Exact finite truncation of sum_r Var(sum_{k>=r} alpha^k 1_{X>k})
# and all its Fourier coefficients with Gaussian integer spot checks. Capped leaf, threshold support [0,c).
def exact_kappa(F,b2,c=18):
    p,_=start(F,b2,c)
    w,D=ints(p)
    t=[sum(w[k+1:]) for k in range(c)]
    md=[sum((k+1)*(1<<k)*t[k+j]*(D-t[k]) for k in range(c-j)) for j in range(c)]
    # alpha^j carries both phase and 2^(j/2) from the diagonal.
    # Compute the same coefficients via half the iid squared difference.
    v=[0]*c
    for x in range(c):
        for y in range(x+1,c+1):
            for r in range(y):
                z=max(x,r)
                for j in range(y-z):
                    v[j]+=w[x]*w[y]*((1<<(y-j))-(1<<z))
    assert v==md
    for alpha in (1+1j,-1+1j):
        powers=[(int((alpha**k).real),int((alpha**k).imag)) for k in range(c)]
        ans=0
        for r in range(c):
            R=I=0
            sx=syy=ss=0
            for x in range(r+1,c+1):
                R+=powers[x-1][0]
                I+=powers[x-1][1]
                sx+=w[x]*R
                syy+=w[x]*I
                ss+=w[x]*(R*R+I*I)
            ans+=D*ss-sx*sx-syy*syy
        assert ans==md[0]+2*sum(md[j]*powers[j][0] for j in range(1,c))>0

def infinite_gaussian(F,b2,c=144):
    """Two rigorous infinite-law intervals for kappa at pi/4 and 3pi/4.
    Use exact algebra in Z[i] with cleared denominators. See Section 10 of PROOF.md for the tail estimates.
    """
    assert c%2==0
    aa,D=ints([a(F,b2,k) for k in range(1,2*c+3)])
    dd=[0]+[x-2*y+z for x,y,z in zip(aa,aa[1:],aa[2:])]
    E=D<<c
    T=[E]+[dd[k]<<(c-k+1) for k in range(1,c+1)]
    w=[T[k]-T[k+1] for k in range(c)]
    g=Q(2*D-aa[1],D)
    A=[E*aa[j]-sum(k*dd[k+j]*T[k] for k in range(1,c+1)) for j in range(c)]
    r=Q(1,1<<(c//2))
    results=[]
    for z in [1,-1]:
        # alpha=z+i. The prefactor is 1 or 5.
        pref=(z-1)**2+1
        re,im=[1],[0]
        for _ in range(c-1):
            x,y=re[-1],im[-1]
            re.append(z*x-y)
            im.append(x+z*y)
        spec=pref*(Q(A[0],D*E)+2*sum(Q(re[j]*A[j],(D*E)<<j) for j in range(1,c)))
        # k>c terms have t_k <= 2^-c; total omitted d >= c is geometric.
        err_spec=pref*(8*r*r+8*r)
        # Mean of |alpha^X-alpha^r|^2 summed over r<X via criticality.
        gr=Q(sum(x*y for x,y in zip(w,re)),E)
        gi=Q(sum(x*y for x,y in zip(w,im)),E)
        raw=2*g-1-2*((g-gr)*(z-1)+gi)/pref
        # Squared means using only atoms X<c.
        accum=R=I=M=0
        for k in range(c-1,-1,-1):
            accum+=(R-M*re[k])**2+(I-M*im[k])**2
            R+=re[k]*w[k]
            I+=im[k]*w[k]
            M+=w[k]
        var=raw-Q(accum,E**2)
        err_var=(36+32*c)*r
        lo,hi=max(spec-err_spec,var-err_var),min(spec+err_spec,var+err_var)
        assert 0<lo<=hi and hi-lo<Q(1,10**18)
        results.append((lo,hi))
    return results

def symbols():
    # Check the transformed right solution directly as functions of t.
    t,p=sy.symbols('t p',positive=True)
    Y,Z,R,A=[sy.Function(x)(t) for x in 'YZRA']
    rules={Y.diff(t):-A*Y,Z.diff(t):A*Z+(Z**2-p**2)/2,R.diff(t):-Z*R/2}
    def dx(h): return sy.factor(h.diff(t).subs(rules)/Y)
    f=2*Y*Z*R/p**2
    assert dx(f)==-R and sy.simplify(dx(dx(f))-p**2*f/(4*Y**2))==0
    # Limit of diagonal coefficient with inverse height r=1/(k+1).
    r,u,v,j=sy.symbols('r u v j',positive=True)
    expr=(u-sy.sqrt(1-r))*(v*sy.sqrt(1+j*r)-sy.sqrt(1+(j-1)*r))
    assert sy.simplify(sy.limit(expr,r,0,dir='+')-(u-1)*(v-1))==0
    x,y=sy.symbols('x y',positive=True)
    kernel=lambda z:(sy.exp(-z*x)-1+z*x)/z**2
    assert sy.simplify(sy.limit((kernel(p)-kernel(y))/x**3,x,0)-(y-p)/6)==0
    print('Symbolic right solution, diagonal limit and endpoint cubic factor passed.')

# Independent deeper check. Integer sublaws, exact row-pair products in base
# 2^288, preserving zeros and projecting the cap at both ends of each merge.
U=1<<140
def ceil(x): return -(-x//1)
def deep(F,b2,n):
    if F=='control':
        H=1<<220
        bounds=[(Q(0),Q(0))]
        for k in range(1,n+4):
            l=Q(isqrt(H**2//k**b2),H)
            bounds.append((l,l+Q(1,H)))
        ts=[(Q(1),Q(1))]
        for k in range(1,n+2):
            l,r,s=bounds[k:k+3]
            ts.append(tuple((l[j]-2*r[1-j]+s[j])/(1<<(k-1)) for j in [0,1]))
        ts.append((Q(0),Q(0)))
        p=[x[0]-y[1] for x,y in zip(ts,ts[1:])]
        g,G=2-bounds[2][1],2-bounds[2][0]
    else:
        p,g=start(F,b2,n+1)
        G=g
    leaf=[int(x*U) for x in p]
    assert min(p)>=0 and sum(leaf)<=U
    T=1<<232
    w=[int(x*T) for x in p]
    gl,gu=int(T*g),int(ceil(T*G))
    pl=pu=T
    for _ in range(n):
        pl,pu=pl*gl//T,-(-pu*gu//T)
        zz=T-sum(w[1:])
        gl,gu=(gl*gl+w[0]**2)//(2*T),-(-(gu*gu+zz*zz)//(2*T))
        w=[x//T for x in marginal(w)]
    q,Qhi=w[1],T-w[0]
    assert 0<q<=Qhi<T and 0<pl<=pu
    def join(A):
        m=len(A)-2
        pack=[int.from_bytes(b''.join(x.to_bytes(36,'little') for x in row),'little') for row in A]
        out=[0]*(m+1)
        for i,row in enumerate(pack):
            for j in range(i+1):
                out[dest(i,j,m)]+=(row*pack[j])<<(i!=j)
        result=[]
        for x in out:
            raw=x.to_bytes(36*(2*m+3),'little')
            sums=[int.from_bytes(raw[j:j+36],'little') for j in range(0,len(raw),36)]
            result.append([sums[0]+sums[1]]+sums[2:m+1]+[sum(sums[m+1:])])
        assert sum(map(sum,result))==sum(map(sum,A))**2
        return [[v//U for v in row] for row in result]
    for s in noises:
        zl,_,S=expbounds(s*T/pl)
        _,zu,_=expbounds(s*T/pu)
        pair=[[(p*r*(S-zu)+(zl*p*U if i==j else 0))//(S*U)
               for j,r in enumerate(leaf)] for i,p in enumerate(leaf)]
        assert 0<=zl<=zu<=S and sum(map(sum,pair))<=U
        for _ in range(n):
            pair=join(pair)
        J=pair[1][1]
        Jh=U-sum(pair[0])-pair[1][0]
        lower,upper=Q(J*T*T-Qhi**2*U,U*Qhi*(T-q)),Q(Jh*T*T-q**2*U,U*q*(T-Qhi))
        assert 0<lower<=upper<1 and upper-lower<Q(1,10**16), (s,float(lower),float(upper),float(upper-lower))
        yield lower,upper

def show(intervals):
    last=1
    results=[]
    for lo,hi in intervals:
        assert 0<lo<=hi<last and hi-lo<Q(1,10**14)
        last=lo
        scale=10**16
        results.append(f'{int(lo*scale):_}..{int(ceil(hi*scale)):_}')
    assert len(results)==len(noises)
    return ' '.join(results)

# Two computations of infinite kappa. Leading terms of heavy sums evaluated
# by telescoping, leaving exponentially small corrections. Floating diagnostics.
def entrance(F,b2):
    D=104
    K=210
    a1=lambda k:float(a(F,b2,k))
    g=2-a1(2)
    x=np.arange(K)
    pw=np.exp2(x.astype(float))
    t=np.array([float(tail(F,b2,k)) for k in range(K+1)])
    p=t[:-1]-t[1:]
    m=[]
    for j in range(D):
        diag=np.array([float(d(F,b2,k+j)) for k in range(1,K+1)])
        m.append(2**(-j/2)*(a1(j+1)-np.sum((x+1)*diag*t[1:])))
    assert min(m)>0
    ang=[0,pi/4,pi/2,1.97,pi]
    ans=[]
    for theta in ang:
        alpha=sqrt(2)*cmath.exp(1j*theta)
        k0=abs(alpha-1)**2*(m[0]+2*fsum(m[j]*cos(j*theta) for j in range(1,D)))
        y=alpha**x
        G=np.sum(y*p)
        raw=2*g-1-2*((g-G.conjugate())/(alpha-1)).real
        correction=fsum(abs(np.sum(p[r+1:]*(y[r+1:]-y[r])))**2 for r in range(K))
        k1=raw-correction
        assert abs(k0-k1)<2e-12 and k0>0
        ans.append(k1)
    return ang,np.array(ans),np.array(m)

def diagnostic(F,b2):
    # Reconstruct a long but finite window of normalized diagonal threshold
    # covariances. Complete the missing first moment at its limiting coefficient.
    # This is only a floating diagnostic; also log the uncompleted mass.
    theta,kap,m=entrance(F,b2)
    L=1024
    nd=56
    idx=np.arange(L)
    offs=np.arange(nd)
    ds=np.array([float(d(F,b2,k)) for k in range(1,L+nd+2)])
    tailvec=ds[:L]*np.exp2(-idx.astype(float))
    w=np.r_[1-tailvec[0],2*ds[:L-1]-ds[1:L]]
    g=2-float(a(F,b2,2))
    H=ds[offs[:,None]+idx]*(1-tailvec)*np.exp2(-offs[:,None]/2)
    coeff=[]
    for th in theta:
        alpha=sqrt(2)*cmath.exp(1j*th)
        i=np.arange(L+nd)
        A=alpha*np.sqrt(i+1)-np.sqrt(i)
        B=(np.exp(1j*th*offs)[:,None]*A[:L].conj()*A[offs[:,None]+idx]).real
        asym=abs(alpha-1)**2*np.cos(offs*th)
        B-=asym[:,None]*(idx+1)
        B[1:]*=2
        coeff.append(B)
    gaps=[]
    for n in range(129):
        if n in (0,8,32,128):
            width=L-n
            mass=(H[:,:width]*(idx[:width]+1)).sum(axis=1)
            assert np.max(mass-m[:nd])<2e-10
            delta=np.array([(a[:,:width]*H[:,:width]).sum() for a in coeff])
            gaps.append(float(max(abs(delta))))
            if n==128:
                rem=float(m[0]-mass[0])
        if n==128: break
        # Shrinking exact dependency region, zero padding for linear convolution.
        f=np.fft.rfft(w,n=2*L)
        HH=np.fft.irfft(np.fft.rfft(H,n=2*L)*f,n=2*L)[:,1:L+1]/g
        ww=np.fft.irfft(f*f,n=2*L)[1:L+1]/2
        g=(g*g+w[0]**2)/2
        # Direct P(0) recursion is vulnerable to roundoff growth (factor 2).
        # Reconstruct using the positive weights instead.
        ww[0]=1-np.sum(ww[1:]*np.exp2(-idx[1:].astype(float)))
        H,w=HH,ww
    assert gaps[-1]<gaps[0]
    print('kappa',F,b2/2,' '.join('%.9g'%v for v in kap),
          'corrected max abs gaps (0/8/32/128)',*(f'{v:.4g}' for v in gaps),
          'diagonal M outside window %.5g'%rem,flush=True)

noises=[Q(1,10),Q(1),Q(10),Q(100)]
if __name__=='__main__':
    symbols()
    print('All C intervals in units of 1e-16 for s=.1,1,10,100. Endpoints rounded outward. Underscores group digits.')
    total=0
    for F in 'AB':
        for b2 in (1,2,3,4):
            exact_kappa(F,b2)
            print('Infinite kappa',F,b2/2,'pi/4,3pi/4 outward units 1e-16',
                  *(f'{int(x*10**16)}..{int(ceil(y*10**16))}' for x,y in infinite_gaussian(F,b2)))
            for n in (3,5,6):
                co,scale,P,count=polynomial(F,b2,n)
                total+=count
                print('Exact polynomial',F,b2/2,n,'E[K]/P %.7g'%float(Q(sum(i*x for i,x in enumerate(co)),scale)/P),
                      show(poly_bounds(co,scale,s/P) for s in noises),flush=True)
            diagnostic(F,b2)
    print('Finite spectral inequalities passed for 24 polynomials at four noise values each.')
    print('Exact threshold checks',total,'including initial arrays. 8 exact finite kappa coefficient tests.')
    for F in ('A','B','control'):
        for b2 in (1,2,3,4):
            n=50
            print('Enclosure',F,b2/2,n,show(deep(F,b2,n)),flush=True)
    print('INDEPENDENT CHECKS PASSED')
