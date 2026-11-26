"""Compressed grid templates and exact interpolation certificate for A146197."""
from itertools import combinations
from collections import Counter
from math import comb

def histogram():
    freq=Counter()
    for r in range(1,7):
        for c in range(r,7):
            if r*c<6 or r+c>9:
                continue
            # Each slot: (neighbor index or -1, bit for the gap crossed).
            nb=[]
            for k in range(r*c):
                i,j=divmod(k,c)
                nb.append([(k-c if i else -1,1<<i),(k+c if i<r-1 else -1,1<<(i+1)),
                           (k-1 if j else -1,1<<(r+1+j)),(k+1 if j<c-1 else -1,1<<(r+2+j))])
            gaps=[(g,(g%2**(r+1)).bit_count(),(g>>(r+1)).bit_count()) for g in range(2**(r+c+2))]
            for tup in combinations(range(r*c),6):
                s=set(tup)
                if len({k//c for k in s})!=r or len({k%c for k in s})!=c:
                    continue
                edges=[sum(b for j,b in nb[i] if j in s) for i in s]
                if not all(edges):
                    continue
                # Only a zero that has no compressed zero neighbor needs a gap.
                isolated=[sum(b for j,b in nbr) for i,nbr in enumerate(nb)
                          if i not in s and all(j<0 or j in s for j,b in nbr)]
                for g,gr,gc in gaps:
                    if all(mask & ~g for mask in edges) and all(mask & g for mask in isolated):
                        freq[r,c,gr,gc]+=1
                        if r!=c:freq[c,r,gc,gr]+=1
    return freq

def placements(n,r,g):
    if g==0:return int(n==r)
    return comb(n-r-1,g-1) if n>=r+g else 0

def predicted(n):
    return 4*n**6-12*n**5+42*n**4-178*n**3-886*n**2+3958*n-1842

if __name__=='__main__':
    f=histogram()
    def actual(n):return sum(w*placements(n,r,gr)*placements(n,c,gc) for (r,c,gr,gc),w in f.items())
    a=[actual(n) for n in range(2,17)]
    print("Counts for n=2..16:",a)
    print("Histogram bins:",len(f),"valid masks (including transpose):",sum(f.values()))
    assert a[:3]==[0,18,1070]
    for n in range(5,17):assert 3*actual(n)==predicted(n),n
    for n in (3,4):
        adj=[[j for j in range(n*n) if abs(j//n-i//n)+abs(j%n-i%n)==1] for i in range(n*n)]
        direct=0
        for w in combinations(range(n*n),6):
            s=set(w)
            direct+=all(any((i in s)==(j in s) for j in row) for i,row in enumerate(adj))
        assert direct==actual(n)
    print('Independent uncompressed combinations for n=3,4 also agree.')
