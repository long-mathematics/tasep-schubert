"""Positive two-alphabet TASEP rule. Permutations are 1-based tuples, with
trailing fixed points optional. () denotes the identity. Python 3.10+.
"""
from itertools import product
from functools import cache
from collections import Counter, defaultdict

def trim(w):
    n=len(w)
    while n and w[n-1]==n:
        n-=1
    return tuple(w[:n])

def pad(w,n):
    assert n>=len(w)
    return tuple(w)+tuple(range(len(w)+1,n+1))

def inverse(w):
    return tuple(w.index(i)+1 for i in range(1,len(w)+1))

def mul(x,y):
    n=max(len(x),len(y))
    return trim(tuple(pad(x,n)[i-1] for i in pad(y,n)))

@cache
def diagram(w):
    return tuple((i,j) for i,x in enumerate(w) for j in range(i+1,len(w)) if x>w[j])

def length(w):
    return len(diagram(w))

def decode(code):
    a=list(range(1,len(code)+max(code,default=0)+1))
    return trim([a.pop(i) for i in code]+a)

def weak(k,total):
    if not k:
        if not total:
            yield ()
    elif k==1:
        yield (total,)
    else:
        for j in range(total+1):
            for c in weak(k-1,total-j):
                yield (j,)+c

def heights(w):
    w=tuple(w)
    n=len(w)
    if n<3 or sorted(w)!=list(range(1,n+1)):
        raise ValueError("Use a permutation of 1,...,n with n >= 3")
    i=w.index(1)
    w=w[i:]+w[:i]
    H=[]
    for r in range(1,n-1):
        k=w.index(r+1)-r
        H.extend([n-r]*k)
        w=w[:r]+w[r+k:]+w[r:r+k]
    return tuple(reversed(H))

def data(n,H):
    # Zero-based j. lambda counts expired predecessors.
    lam=tuple(sum(i+H[i]<=j for i in range(j)) for j in range(len(H)))
    p=tuple(b+l for b,l in zip(H,lam))
    C=decode([n-1-j+l for j,l in enumerate(lam)])
    colors=[]
    depth=[]
    for b,l in zip(H,lam):
        colors.extend('u' for _ in range(b-colors.count('u')))
        colors.extend('v' for _ in range(l-colors.count('v')))
        depth.append(0 if not l else 1+depth[l-1])
    return C,p,''.join(colors),tuple(depth)

def split(w,sigma):
    H=heights(w)
    C,p,color,dep=data(len(w),H)
    r=mul(sigma,C)
    if length(sigma)+length(r)!=length(C):
        return None
    return r,p,color,dep

def shift(g,p,reverse=False):
    """Act on the index by divided differences, or uniquely undo them."""
    a=list(pad(g,max(len(g),max(p,default=0))))
    for j in (range(len(p)) if reverse else reversed(range(len(p)))):
        b=p[j]-1
        if reverse:
            if any(x>a[b] for x in a[j:b]):
                return None
            a.insert(j,a.pop(b))
        else:
            if any(x>a[j] for x in a[j+1:b+1]):
                return None
            a.insert(b,a.pop(j))
    return trim(a)

@cache
def odd_words(u,v,w):
    """Lam Theorem 1.3. Lexicographic independent rows over F_2.
    Explicit placements, intended for small data. Returns the actual words.
    Coordinates in the implementation start at zero.
    """
    D=diagram(w)
    boxes=[(c,i,j) for c,g in enumerate((u,v)) for i,j in diagram(g)]
    if len(boxes)!=len(D):
        return ()
    masks=[sum(1<<k for k,(a,b) in enumerate(D) if a<=i and j<=b)
           for _,i,j in boxes]
    rows=defaultdict(set)
    assignment=[None]*len(D)
    def rec(todo,free):
        if not todo:
            src=tuple(a for c,i,a in sorted((c,i,assignment[k][0])
                      for k,(c,i,j) in enumerate(boxes)))
            dst=tuple(b for c,j,b in sorted((c,j,assignment[k][1])
                      for k,(c,i,j) in enumerate(boxes)))
            rows[src].symmetric_difference_update([dst])
            return
        k=min(todo,key=lambda s:(free&masks[s]).bit_count())
        left=todo-{k}
        bits=masks[k]&free
        while bits:
            bit=bits&-bits
            bits-=bit
            assignment[k]=D[bit.bit_length()-1]
            rec(left,free^bit)
    rec(set(range(len(boxes))),(1<<len(D))-1)
    basis={}
    words=[]
    for src in sorted(rows):
        row=rows[src]
        while row:
            pivot=min(row)
            if pivot not in basis:
                basis[pivot]=row
                words.append(src)
                break
            row.symmetric_difference_update(basis[pivot])
    return tuple(words)

def shuffle_triple(g,color,tau,beta):
    """Bergeron-Sottile D' with one extra u, then two padding blocks."""
    s=length(g)+1
    seq=color+'u'+'u'*s+'v'*s
    n=seq.count('u')
    m=len(seq)-n
    first=iter(range(1,n+1))
    second=iter(range(n+1,n+m+1))
    pi=trim(tuple(next(first if k=='u' else second) for k in seq))
    if len(tau)>n or len(beta)>m:
        return None
    block=pad(tau,n)+tuple(x+n for x in pad(beta,m))
    return pi,g,mul(block,pi)

def max_degree(r,p,dep):
    # A Schubert monomial has at most code(r)'s mass in each suffix.
    return sum(dep[i] for i,j in diagram(r))-sum(d*(b-j-1) for j,(d,b) in enumerate(zip(dep,p)))

def objects(w,sigma,tau):
    """Yield (degree, beta, gamma, first odd word, second odd word).
    The number of records is the required coefficient. No signed arithmetic.
    """
    out=split(w,tuple(sigma))
    if out is None:
        return
    r,p,color,dep=out
    tau=trim(tau)
    if length(r)-sum(b-j-1 for j,b in enumerate(p))!=length(tau):
        return
    if any(i>=color.count('u') for i,j in diagram(tau)):
        return
    for q in range(max_degree(r,p,dep)+1):
        for B in weak(color.count('v'),q):
            beta=decode(B)
            for G in weak(len(color),length(tau)+q):
                g=decode(G)
                nu=shift(g,p,True)
                if nu is None or any(i>=len(p) for i,j in diagram(nu)):
                    continue
                words=odd_words(r,beta,nu)
                if not words:
                    continue
                triple=shuffle_triple(g,color,tau,beta)
                if triple:
                    for x,y in product(words,odd_words(*triple)):
                        yield q,beta,g,x,y

def coefficient(w,sigma,tau):
    return Counter(record[0] for record in objects(w,sigma,tau))

if __name__=='__main__':
    for record in objects((1,3,5,2,4),(1,3,4,5,2),(1,3,5,4,2)):
        print(record)

