"""Compare Lam's implementation to the ordinary product for every graded S4 triple."""
from itertools import permutations, product
from collections import Counter
from positive import trim, length, odd_words
from audit import expand, add, decompose

def test_triples():
    perms=[trim(s) for s in permutations(range(1,5))]
    count=0
    for u,v in product(perms,repeat=2):
        d=length(u)+length(v)
        if d>6:
            continue
        M=Counter()
        for a,c in expand(u,3).items():
            for b,e in expand(v,3).items():
                M[add(a,b)]+=c*e
        ref=decompose(M)
        for w in perms:
            if length(w)==d:
                assert len(odd_words(u,v,w))==ref.get(w,0),(u,v,w)
                count+=1
    print(count,'length-compatible triples in S4')

if __name__=='__main__':
    test_triples()
