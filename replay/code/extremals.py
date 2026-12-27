"""Finite exact checks for the ternary walk and minimum-cut implications."""
from itertools import product, combinations
from math import comb
from fractions import Fraction as Q
from exact import write,permutation_group

def ternary():
    # Integer-count transitions on C3, independent of the character calculation.
    rows=[]
    for k in range(1,8):
        tsteps=[1,2,4,8,16]
        sums={m:0 for m in tsteps}
        for z in product(range(3),repeat=k):
            counts=[1,0,0]
            moves=list(z)+[(-x)%3 for x in z]
            for m in range(1,max(tsteps)+1):
                counts=[sum(counts[(x-r)%3] for r in moves) for x in range(3)]
                if m in sums:
                    assert sum(counts)==(2*k)**m
                    sums[m]+=3*sum(c*c for c in counts)-(2*k)**(2*m)
        for m in tsteps:
            lhs=Q(sums[m],3**k*(2*k)**(2*m))
            rhs=2*sum(Q(comb(k,j)*2**j,3**k)*Q(2*k-3*j,2*k)**(2*m) for j in range(k+1))
            assert lhs==rhs
            rows.append([k,m,3**k,lhs,rhs])
    write('ternary_exact','k steps lists chi2_direct chi2_binomial',rows)
    print("C3 rational second moments",len(rows),"unique lists across k",sum(3**k for k in range(1,8)))

def conductance():
    # S3 has one nonconstant real character and a 2D standard representation.
    # After symmetrizing, a 3-cycle contributes -I/2. The three transpositions
    # are reflections with pairwise trace inner product -1. Their weighted
    # sum has eigenvalues +/-sqrt(a^2+b^2+c^2-ab-bc-ac).
    mul,inv=permutation_group(3)
    trans=[i for i in range(1,6) if inv[i]==i]
    kernel=frozenset(range(6))-frozenset(trans)
    sets=[frozenset(s) for j in [1,2,3] for s in combinations(range(6),j)]
    assert len(sets)==41 and kernel in sets
    def directed_cut(A,i):
        return sum(mul[x][v] not in A for x in A for v in [i,inv[i]])
    cuts={A:[directed_cut(A,i) for i in range(6)] for A in sets}
    rows=[]
    for k in [3,4,5]:
        top=strict=connected=tied=0
        for z in product(range(6),repeat=k):
            a,b,c=(z.count(t) for t in trans)
            j=a+b+c
            numid=z.count(0)
            cycles=k-j-numid
            disc=a*a+b*b+c*c-a*b-b*c-a*c
            gap=2*(k-2*j)-(2*numid-cycles)
            # Compare the sign eigenvalue with the maximum standard eigenvalue.
            eligible=gap>=0 and gap*gap>=4*disc
            costs={A:Q(sum(cs[i] for i in z),2*k*len(A)) for A,cs in cuts.items()}
            assert costs[kernel]==Q(j,k)
            if eligible:
                top+=1
                if gap*gap>4*disc:strict+=1
                if j:connected+=1
                if gap*gap==4*disc:tied+=1
                assert min(costs.values())==costs[kernel]
        assert top==strict+tied and top>0 and connected>0
        rows.append([k,6**k,len(sets),top,strict,tied,connected])
    print("S3 list and cut pairs",sum(row[1]*row[2] for row in rows),
          "lists with a maximizing sign",sum(row[3] for row in rows))
    write("cuts","k lists cuts_per_list sign_maximizes strict tied connected_sign_maximizes",rows)

if __name__=="__main__":
    ternary()
    conductance()
    print("Exact extremal checks passed.")
