"""Check the explicit coefficient in tasep-multiplicity.tex. Python 3.10+.
No external packages.  Example: python check_tasep.py --max-n 9 --direct-n 7 --max-m 15
Use --max-m to cap the number of moves for direct polynomial checks only.
Permutations are lists of 1-based values. Arrays of heights have a dummy zero.
"""
import argparse
from collections import Counter
from functools import cache
from itertools import product, combinations_with_replacement

def inverse(w):
    a = [0]*len(w)
    for j,x in enumerate(w,1):
        a[x-1]=j
    return a

def compose(p,q):
    return [p[i-1] for i in q]

def decode(code,size):
    avail=list(range(1,size+1))
    return [avail.pop(c) for c in code]+avail

def length(w):
    return sum(y<x for j,x in enumerate(w) for y in w[j+1:])

def move(w,i,j):
    w.insert(j-1,w.pop(i-1))

def trim(w):
    w=list(w)
    while w and w[-1]==len(w):
        w.pop()
    return tuple(w)

def witness(n,H):
    m=len(H)-1
    a=H[1]
    assert m>a
    h=H[a+1]
    lam=[0]+[sum(i+H[i]<=j for i in range(1,j)) for j in range(1,m+1)]
    e=max(j for j in range(1,m+1) if H[j]==h)
    t=lam[e]
    k=H[t]+t
    assert 1<=t<=a<h and a<k<=e and H[t]<h
    L=h+t
    size=n+m+1
    V=list(range(h,h-a,-1))+list(range(1,h-a+1))+list(range(h+2,L+2))+[h+1]+list(range(L+2,size+1))
    r=V.copy()
    for j in range(a+1,k+1):
        move(r,h+lam[j],j)
    assert r[k:]==sorted(r[k:])
    for j in range(k+1,m+1):
        move(r,H[j]+lam[j],j)
    C=decode([n-j+lam[j] for j in range(1,m+1)],size)
    # pi = C^{-1} = rho^{-1} sigma, so sigma = rho C^{-1}.
    sigma=compose(r,inverse(C))
    assert length(C)==length(sigma)+length(r)
    tau=V[:h]+[h+1]+list(range(h+2,size+1))
    for j in range(t):
        tau[j]+=1
    tau[h]-=t
    for j in range(a,0,-1):
        assert all(tau[j-1]>v for v in tau[j:H[j]])
        move(tau,j,H[j])
    assert length(sigma)+length(tau)==sum(n-x for x in H[1:])
    return t,trim(sigma),trim(tau),trim(r),lam

def swap(w,i,j):
    v=list(w)
    v[i],v[j]=v[j],v[i]
    return tuple(v)

@cache
def schubert(w):
    """Direct monomial expansion by the last-descent transition."""
    if not w:
        return {():1}
    r=max(i for i in range(len(w)-1) if w[i]>w[i+1])
    s=max(i for i in range(r+1,len(w)) if w[i]<w[r])
    v=swap(w,r,s)
    ans=Counter()
    for p,c in schubert(trim(v)).items():
        q=list(p)+(r+1-len(p))*[0]
        q[r]+=1
        ans[tuple(q)]+=c
    for i in range(r):
        if v[i]<v[r] and all(not v[i]<x<v[r] for x in v[i+1:r]):
            ans.update(schubert(trim(swap(v,i,r))))
    return dict(ans)

def dd(P,i):
    Q=Counter()
    for p,c in P.items():
        x,y=p[i:i+2]
        for j in range(min(x,y),max(x,y)):
            Q[p[:i]+(j,x+y-1-j)+p[i+2:]]+=c if x>y else -c
    return {k:v for k,v in Q.items() if v}

def direct(n,H,result):
    """After the double Schubert splitting, evaluate Defant (7) directly.
    Multiply the Vandermonde factors and extract one variable at a time.
    This does not use the repeated-variable or Pieri argument."""
    t,sigma,tau,r,lam=result
    m=len(H)-1
    P={p+(0,)*(m+n-len(p)):c for p,c in schubert(r).items()}
    for j in range(m,0,-1):
        for i in range(lam[j],j-1):
            Q=Counter()
            for p,c in P.items():
                for l,s in ((j-1,1),(i,-1)):
                    q=list(p)
                    q[l]+=1
                    Q[tuple(q)]+=s*c
            P={p:c for p,c in Q.items() if c}
        Q=Counter()
        for p,c in P.items():
            d=p[j-1]-H[j]+1
            if d<0:
                continue
            for indices in combinations_with_replacement(range(H[j]),d):
                q=list(p[:j-1]+p[j:])
                for l in indices:
                    q[j-1+l]+=1
                Q[tuple(q)]+=c
        P={p:c for p,c in Q.items() if c}
    v=tau
    while v:
        i=next(i for i in range(len(v)-1) if v[i]>v[i+1])
        P=dd(P,i)
        v=trim(swap(v,i,i+1))
    assert P=={(0,)*n:t+1},(n,H,result,P)

def check(n,full,cap):
    counts=Counter()
    done=0
    for mult in product(*(range(h) for h in range(2,n))):
        H=[0]+[h for h,x in enumerate(mult,2) for _ in range(x)]
        w=list(range(1,n+1))
        for h in H[1:]:
            move(w,n,n-h+1)
        inv=inverse(w)
        desc=sum(x>y for x,y in zip(inv,inv[1:]))
        if len(H)==1 or len(H)-1<=H[1]:
            assert desc<=1
            continue
        assert desc>=2
        result=witness(n,H)
        counts[result[0]+1]+=1
        if full and len(H)-1<=cap:
            direct(n,H,result)
            done+=1
            schubert.cache_clear()
        if w==[1,3,5,2,4]:
            print('13524:',result[:4])
            if full:
                # Defant's other pair, computed independently from its x-index.
                C=decode([4,3,3,2],6)
                r=tuple(compose([1,3,4,5,2,6],C))
                assert length(r)+3==length(C)
                direct(n,H,(1,(1,3,4,5,2),(1,3,5,4,2),r,result[-1]))
    print('n =',n,'witness counts by multiplicity',dict(sorted(counts.items())),'direct checks',done,flush=True)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--max-n',type=int,default=9)
    parser.add_argument('--direct-n',type=int,default=7)
    parser.add_argument('--max-m',type=int,default=15)
    args=parser.parse_args()
    for n in range(3,args.max_n+1):
        check(n,n<=args.direct_n,args.max_m)
