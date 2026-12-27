"""Exact checks for the finite schedule, collision formula, and sparse occupancies.
Works with plain Python 3.11+. No symbolic package is required.
"""
from pathlib import Path
from itertools import permutations, product, combinations
from fractions import Fraction as F
from collections import Counter
import csv
from math import prod, comb, factorial

out=Path(__file__).resolve().parent/'tables'
out.mkdir(exist_ok=True)
def write(name, header, rows):
    with open(out/(name+'.csv'),'w',newline='',encoding='utf-8') as fp:
        csv.writer(fp).writerows([header.split(),*rows])

def test_clocks():
    cases=labels=edges=0
    data=[]
    for m in range(1,7):
        a=b=c=0
        for p in product([F(0),F(1,7),F(1,2)],repeat=m):
            D=prod(1-2*v for v in p)
            if D==1: continue
            masses=[prod(v if S>>j&1 else 1-v for j,v in enumerate(p)) for S in range(2**m)]
            marg=[F(0)]*len(masses)
            total=F(0)
            for S in range(1,2**m):
                j=S.bit_length()
                sign=(-1)**S.bit_count()
                f=2*(prod(1-2*r for r in p[j:])-sign*D)/((1-D**2)*prod(1-r for r in p[j:]))
                prob=masses[S]*f
                assert prob>=0
                T=S^(1<<(j-1))
                assert T<S and T.bit_count()==S.bit_count()-1
                marg[S]+=prob
                marg[T]+=prob
                total+=prob
                c+=1
            assert total==1
            for S,num in enumerate(marg):
                assert num==2*masses[S]/(1+(-1)**S.bit_count()*D)
                b+=1
            a+=1
        data.append((m,a,b,c));cases+=a;labels+=b;edges+=c
    print('Rational schedules',cases,'marginals checked',labels,'edges checked',edges)
    write('finite_clocks','slots schedules parity_marginals pairs',data)

def permutation_group(deg,even=False):
    G=list(permutations(range(deg)))
    if even:
        G=[x for x in G if sum(x[i]>x[j] for i,j in combinations(range(deg),2))%2==0]
    lookup={g:i for i,g in enumerate(G)}
    mul=[[lookup[tuple(x[v] for v in y)] for y in G] for x in G]
    return (mul,[r.index(0) for r in mul])

def pairs(k):
    # A long list of signed generator labels is enough to specify the opposite
    # parity coupling. Its short options delete the final instance of each label.
    if k==2:
        return [[1,2,-1,-2,2,1,-1,2], [-2,1,1,-2,-1,2,1,1,2,2,-1]]
    if k==3:
        return [[-2,3,2,1,-2,1,2,-1,-3,1,3], [3,1,-3,2,-2,-1,3,2,-1,-3,1,-2]]
    return [[2,-1,3,-4,-1,4,2,-2,1,-4,-3,1,-2,3,-3]]

def possibilities(s,k):
    last={abs(v):i for i,v in enumerate(s)}
    return [tuple(x for j,x in enumerate(s) if (j!=last[abs(x)] or
          (sum(abs(y)==abs(x) for y in s)%2==((b>>(abs(x)-1))&1)))) for b in range(1<<k)]

def test_collision():
    data=[]
    for name,k in [('S3',3),('S3',4),('S4',3),('A5',2)]:
        M,inv=permutation_group(int(name[-1]),name[0]=='A')
        n=len(M)
        for job,lst in enumerate(pairs(k)):
            W=possibilities(lst,k)
            for a,b in combinations(W,2):
                j=0
                while j<min(len(a),len(b)) and a[j]==b[j]: j+=1
                c=Counter(abs(v) for v in a[j:]+b[j:])
                assert min(c.values())==1
            count=Counter()
            # Exact complex version of the orthogonality identity. Represent
            # Gaussian integers by separate real and imaginary integer parts.
            re=[2*b-3 for b in range(1<<k)]
            im=[len(w)**2-10 for w in W]
            lhs=0
            for Z in product(range(n),repeat=k):
                ans=[]
                for word in W:
                    y=0
                    for letter in word:
                        v=Z[abs(letter)-1]
                        y=M[y][v if letter>0 else inv[v]]
                    ans.append(y)
                for a,b in combinations(range(1<<k),2):
                    if ans[a]==ans[b]: count[a,b]+=1
                for c in (re,im):
                    buckets=[0]*n
                    for x,v in zip(ans,c): buckets[x]+=v
                    lhs+=n*sum(y*y for y in buckets)-sum(c)**2
            rhs=n**k*(n-1)*sum(y*y for y in re+im)
            assert lhs==rhs
            assert len(count)==comb(1<<k,2) and set(count.values())=={n**(k-1)}
            data.append([name,k,job,n**k,len(count),n**(k-1),lhs,rhs])
    print("Noncommuting group tests, exact tuple and bit-pair evaluations", sum(r[3]*r[4] for r in data))
    write("collisions","group labels schedule tuples pairs solutions_per_pair lhs rhs",data)

def test_occupancy():
    # Occupancy of all unordered two-subsets in E when the list is fixed.
    # A brute-force count over every possible generator list.
    data=[]
    for n,k in [(8,4),(8,5),(16,4)]:
        counts=Counter()
        for z in product(range(n),repeat=k):
            bins=[0]*n
            for i,j in combinations(range(k),2): bins[z[i]^z[j]]+=1
            counts.update(bins)
        N=n**(k+1)
        m=comb(k,2)
        assert sum(counts.values())==N
        for j in [1,2]:
            moment=F(sum(prod(x-i for i in range(j))*c for x,c in counts.items()),N)
            assert moment==F(prod(m-i for i in range(j)),n**j)
        for x,c in sorted(counts.items()):
            data.append([n,k,x,c,N])
    print("Binary occupancy, lists",sum(n**k for n,k in [(8,4),(8,5),(16,4)]))
    write('binary_occupancy','order labels load count denominator',data)

def test_families():
    # A direct audit of the geometric condition in the removable-family proof.
    def removable(fam):
        cur=list(fam)
        while cur:
            chosen=None
            for b in cur:
                others=0
                for a in cur:
                    if a!=b: others|=a
                if b&~others:
                    chosen=b;break
            if chosen is None:return False
            cur.remove(chosen)
        return True
    data=[]
    for k,l,s in [(7,2,4),(7,3,4),(6,3,5),(8,2,5)]:
        sets=[sum(1<<i for i in S) for S in combinations(range(k),l)]
        bad=maximal=0
        for fam in combinations(sets,s):
            if removable(fam):continue
            bad+=1
            for j in range(s-1,0,-1):
                found=0
                for sub in combinations(fam,j):
                    if not removable(sub):continue
                    found+=1
                    u=0
                    for a in sub:u|=a
                    assert all((a&~u)==0 for a in fam)
                    assert any((a&b).bit_count()*2*s>=l for a,b in combinations(sub,2))
                maximal+=found
                if found:break
        data.append([k,l,s,comb(len(sets),s),bad,maximal])
    print('Subset families checked',sum(r[3] for r in data),'nonremovable',sum(r[4] for r in data))
    write("families","labels subset_size tuple_size families nonremovable largest_removable_choices",data)
if __name__=="__main__":
    test_clocks();test_collision();test_occupancy();test_families()
    print("Exact checks passed.")

