"""An all-orders finite check using rationals only. See Section 3 of the paper.
The proof bounds expectations uniformly over the group, without sampling a group.
"""
from fractions import Fraction as Q
from math import factorial,isqrt
from exact import write

def log_interval(v):
    assert Q(0)<v<=1
    t=(1-v)/(1+v)
    b=170
    r=-2*sum(t**(2*i+1)/(2*i+1) for i in range(b))
    eps=2*t**(2*b+1)/((2*b+1)*(1-t*t))
    return r-eps,r

def entropy_interval(k,j):
    q=Q(j,k)
    lo,hi=log_interval(q)
    ml,mh=log_interval(1-q)
    return -j*hi-(k-j)*mh, -j*lo-(k-j)*ml

def exp_minus(v):
    assert Q(0)<v<Q(1)
    hi=sum((-v)**i/factorial(i) for i in range(25))
    return hi-v**25/factorial(25),hi

def count_mean(k,m):
    # exp(-2m/(k-2)) <= (1-2/k)^m <= exp(-2m/k)
    u=exp_minus(Q(2*m,k))[1]
    l=exp_minus(Q(2*m,k-2))[0]
    return k*(1-u)/2,k*(1-l)/2
def lower_integer(x):
    return x.numerator//x.denominator

def certificate():
    k=10_000_000_000
    d=k//2
    b_lo,b_hi=log_interval(Q(1,2))
    nlo,nhi=-d*b_hi,-d*b_lo
    rows=[]
    for m,j,stage in [(1_242_000_000,1_100_278_000,"before"),(1_243_300_000,1_100_279_000,"after")]:
        lo,hi=entropy_interval(k,j)
        a,b=count_mean(k,m)
        assert j*2<k
        assert hi-lo<Q(1,1000) and b-a<1
        if stage=="before":
            assert b<j
            t=lower_integer((j-b)**2/(2*m))
            s=lower_integer(nlo-hi)
            assert t>=107 and s>=1347
            # e > 27/10 from the defining series
            bound=Q(10,27)**t+Q(10,27)**s
            assert bound<Q(1,10**45)
        else:
            assert a>j
            t=lower_integer((a-j)**2/(2*m))
            s=lower_integer(lo-nhi)
            assert t>=98 and s>=743
            bound=Q(10,27)**t+4*(isqrt(m)+1)*Q(10,27)**(s//2)
            assert bound<Q(1,10**41)
        rows.append([k,d,m,j,stage,lower_integer(a),lower_integer(b)+1,t,s])
        print(stage,"mean between",lower_integer(a),"and",lower_integer(b)+1,"concentration exponent >=",t,"entropy margin >=",s)
    write("certificate","k d steps split phase lower_mean upper_mean min_concentration_exp min_entropy_margin",rows)
    assert Q(rows[1][2],rows[0][2])<Q(100105,100000)
    print("Rational inequalities passed.")
if __name__=="__main__":certificate()

