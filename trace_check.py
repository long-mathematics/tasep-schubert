"""Evaluate the trace on a Schubert basis by sparse polynomial arithmetic.
No structure constants or Vandermonde factors in this implementation.
"""
from audit import *
from check_tasep import dd

def trace(r,H,n):
    _,p,color,dep=P.data(n,H)
    m=len(color)
    u=[i for i,c in enumerate(color) if c=='u']
    v=[i for i,c in enumerate(color) if c=='v']
    ans=Counter()
    a=expand(r,m)
    for q in range(P.max_degree(r,p,dep)+1):
        row=Counter()
        for b in P.weak(len(v),q):
            beta=P.decode(b)
            g=Counter()
            for i,x in a.items():
                for j,y in expand(beta,m).items():
                    g[add(i,j)]+=x*y
            for j in reversed(range(len(H))):
                for i in range(j,p[j]-1):
                    g=dd(g,i)
            if not g:
                continue
            V=Counter()
            for k,c in g.items():
                if sum(k[i] for i in v)==q:
                    V[tuple(k[i] for i in u+v)+(0,)*q]+=c
            while beta and V:
                t=next(i for i in range(len(beta)-1) if beta[i]>beta[i+1])
                V=dd(V,len(u)+t)
                beta=P.trim(beta[:t]+(beta[t+1],beta[t])+beta[t+2:])
            for k,c in V.items():
                assert not any(k[len(u):])
                row[k[:len(u)]]+=c
        for tau,c in decompose({k:c for k,c in row.items() if c}).items():
            ans[tau,q]=c
    return ans

if __name__=='__main__':
    for n in range(3,6):
        total=0
        for mult in product(*(range(i) for i in range(2,n))):
            H=tuple(i for i,c in enumerate(mult,2) for _ in range(c))
            C,p,_,_=P.data(n,H)
            for r in interval(C):
                if P.length(r)<sum(b-j-1 for j,b in enumerate(p)):
                    continue
                actual=trace(r,H,n)
                expected=signed(r,H,n)
                assert actual==expected,(n,H,r,actual,expected)
                total+=1
        print(n,total,'graded trace comparisons',flush=True)
