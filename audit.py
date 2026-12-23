"""Independent checks by signed transfers, polynomial balance and small direct counts."""
from collections import Counter,defaultdict
from itertools import permutations,combinations_with_replacement,product
from functools import cache
import positive as P
from check_tasep import schubert, witness

def add(x,y):
    return tuple(a+b for a,b in zip(x,y))

def expand(w,n):
    return {a+(0,)*(n-len(a)):c for a,c in schubert(w).items()}

def decompose(poly):
    R=Counter(poly)
    ans={}
    while R:
        a=max(R,key=lambda c:c[::-1])
        coef=R[a]
        assert coef>0,(a,coef)
        w=P.decode(a)
        ans[w]=coef
        for b,c in expand(w,len(a)).items():
            R[b]-=c*coef
            if not R[b]:
                del R[b]
    return ans

@cache
def hpoly(d,h,n):
    return [tuple(q.count(i) for i in range(n))
        for q in combinations_with_replacement(range(h),d)]

def signed(r,H,n):
    # Evaluate the q-kernel from right to left. Neither shuffle nor trace.
    m=len(H)
    poly=Counter({(c,(0,)*n,0):k for c,k in expand(r,m).items()})
    for j in reversed(range(m)):
        l=sum(i+H[i]<=j for i in range(j))
        f=H[j]+l-1-j
        for i in range(j):
            tmp=Counter()
            for (a,b,d),k in poly.items():
                cap=a[j]-f
                if cap<0:
                    continue
                tmp[a,b,d]+=k
                for s in range(1,1+(cap if i<l else min(cap,1))):
                    c=list(a)
                    c[j]-=s
                    c[i]+=s
                    c=tuple(c)
                    if i<l:
                        tmp[c,b,d+s]+=k
                        tmp[c,b,d+s-1]-=k
                    else:
                        tmp[c,b,d]-=k
            poly={x:y for x,y in tmp.items() if y}
        tmp=Counter()
        for (a,b,d),k in poly.items():
            if a[j]>=f:
                for h in hpoly(a[j]-f,H[j],n):
                    tmp[a[:j],add(h,b),d]+=k
        poly={x:y for x,y in tmp.items() if y}
    groups=defaultdict(dict)
    for (a,b,d),k in poly.items():
        groups[d][b]=k
    return {(v,d):c for d,F in groups.items() for v,c in decompose(F).items()}

def interval(C):
    todo=[C]
    seen={C}
    while todo:
        r=todo.pop()
        yield r
        inv=P.inverse(r)
        for i in range(1,len(r)):
            if inv[i-1]>inv[i]:
                t=P.trim([i+1 if x==i else i if x==i+1 else x for x in r])
                if t not in seen:
                    todo.append(t)
                    seen.add(t)

def lin(F,i,j):
    G=Counter()
    for a,k in F.items():
        for l in (i,j):
            b=list(a)
            b[l]+=1
            G[tuple(b)]+=k
    return G

def eta(F,w):
    n=len(w)
    for r in range(1,n-1):
        i=w.index(r+1)
        line=w[i:]+w[:i]
        for h in line[1:line.index(r)]:
            if h>r+1:
                for p in range(r):
                    F=lin(F,p,n+n-h)
    return F

def balance(W,n):
    # No move data. Independent generator in cyclic orbits.
    residual={w:Counter() for w in W}
    for w,F in W.items():
        for i,x in enumerate(w):
            j=(i+1)%n
            if x<w[j]:
                G=lin(F,x-1,n+n-w[j])
                v=list(w)
                v[i],v[j]=v[j],v[i]
                k=v.index(1)
                dest=tuple(v[k:]+v[:k])
                residual[w].subtract(G)
                residual[dest].update(G)
    assert all(not any(F.values()) for F in residual.values())
    base=Counter({(0,)*(2*n):1})
    for i in range(1,n):
        for j in range(i+2,n+1):
            for _ in range(j-i-1):
                base=lin(base,i-1,2*n-j)
    assert W[tuple(range(1,n+1))]==base

def audit(n,lam=False):
    W={}
    pairs=terms=trials=rows=0
    example=None
    for s in permutations(range(2,n+1)):
        w=(1,)+s
        H=P.heights(w)
        C,p,colors,dep=P.data(n,H)
        F=Counter()
        result=defaultdict(Counter)
        for r in interval(C):
            sigma=P.mul(r,P.inverse(C))
            size=P.length(r)-sum(b-j-1 for j,b in enumerate(p))
            if size<0:
                continue
            rows+=1
            bound=P.max_degree(r,p,dep)
            ans=signed(r,H,n)
            for (tau,d),c in ans.items():
                assert 0<=d<=bound and P.length(tau)==size
                result[sigma,tau][d]+=c
                for a,x in expand(sigma,n).items():
                    for b,y in expand(tau,n).items():
                        F[a+b]+=x*y*c
            if lam:
                for code in P.weak(colors.count('u'),size):
                    tau=P.decode(code)
                    trials+=1
                    ref=Counter({d:c for (v,d),c in ans.items() if v==tau})
                    assert P.coefficient(w,sigma,tau)==ref,(w,sigma,tau,ref)
        W[w]=eta(F,w)
        pairs+=len(result)
        terms+=sum(len(x) for x in result.values())
        inv=P.inverse(w)
        count=sum(i>j for i,j in zip(inv,inv[1:]))
        assert (max(sum(x.values()) for x in result.values())>1)==(count>=2)
        if count>=2:
            t,sigma,tau,_,_=witness(n,[0]+list(H))
            assert sum(result[sigma,tau].values())==t+1
        if w==(1,3,5,2,4):
            key=((1,3,4,5,2),(1,3,5,4,2))
            assert result[key]==P.coefficient(w,*key)==Counter({0:1,1:1})
            print('13524',len(result),'pairs, example',result[key],flush=True)
    balance(W,n)
    print(n,len(W),'states',rows,'rows',pairs,'pairs',terms,'graded terms',trials,'placement checks',flush=True)

if __name__=='__main__':
    for n in range(3,6):
        audit(n,lam=n<=4)


def extra_checks():
    # Repeated returns at more than one height, with nontrivial shuffle.
    for w,sigma in [((1,3,2,5,4),(2,5,6,3,1,4)),
                    ((1,5,4,3,2),(2,7,5,3,1,4,6)),
                    ((1,4,3,5,2),(2,6,4,3,1,5)),
                    ((1,6,5,2,4,3),(2,5,9,6,3,1,4,7,8))]:
        H=P.heights(w)
        C,*_=P.data(len(w),H)
        ref=signed(P.mul(sigma,C),H,len(w))
        assert ref and {((),d):c for d,c in P.coefficient(w,sigma,()).items()}==ref
    for n in range(4,8):
        N=0
        for s in permutations(range(2,n+1)):
            w=(1,)+s
            H=P.heights(w)
            if not H or len(H)<=H[0]:
                continue
            t,sigma,tau,r,_=witness(n,[0]+list(H))
            ans=signed(r,H,n)
            assert {d:c for (v,d),c in ans.items() if v==tau}=={d:1 for d in range(t+1)}
            N+=1
            schubert.cache_clear()
        print(n,N,'graded witnesses',flush=True)

if __name__=='__main__':
    extra_checks()
