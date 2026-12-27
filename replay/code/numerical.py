"""Numerical cross-checks for the Wilson manuscript. Deterministic and offline."""
import math,sys
import numpy as np
import scipy
from scipy.linalg import expm
from scipy.special import gammaln
from scipy.integrate import quad
from scipy.stats import binom,norm
from scipy.optimize import brentq
from itertools import product
from exact import permutation_group,write
from math import log,sqrt,sinh,cosh,exp

def matrices(M,inv,k,alpha):
    n=len(M)
    mats=[np.eye(n)[np.array([M[j][i] for j in range(n)])] for i in range(n)]
    pos=np.array([alpha*mats[i]+(1-alpha)*mats[inv[i]] for i in range(n)])
    choices=np.array(list(product(range(n),repeat=k)))
    return pos[choices].mean(axis=1)
def group(name):
    if name=='S3':return permutation_group(3)
    if name=='A4':return permutation_group(4,True)
    n=4 if name=='E4' else int(name[1:])
    M=[[i^j if n==4 else (i+j)%n for j in range(n)] for i in range(n)]
    return M,[r.index(0) for r in M]

def distances():
    rows=[]
    for name,k in [('S3',3),('A4',2),('E4',3),('C5',3)]:
        M,inv=group(name);n=len(M)
        for alpha in (1.,.5,.75):
            P=matrices(M,inv,k,alpha)
            for m in (1,3,7):
                PC=expm(m*(P-np.eye(n)))
                PD=np.linalg.matrix_power(P,m)
                def obs(B):
                    law=B[:,0,:]
                    assert abs(law.sum(axis=1)-1).max()<2.e-13
                    return (abs(law-1/n).sum(axis=1).mean()*.5,
                        (n*((law-1/n)**2).sum(axis=1)).mean())
                tc,xc=obs(PC);td,xd=obs(PD)
                cap=(n-1)*((1+exp(-4*m/k))/2)**k
                assert xc<cap+1.e-11 and xd<2*cap+1.e-11
                if name=='E4':assert abs(xc-cap)<1.e-12
                else: assert xc<cap-1.e-8
                q=(1-exp(-2*m/k))/2
                info=np.array([-j*log(q)-(k-j)*log(1-q) for j in range(k+1)])
                mass=binom.pmf(np.arange(k+1),k,q);delta=log(n)-info
                beta=mass[delta>=0].sum()
                entropy=(-beta*log(beta)-(1-beta)*log(1-beta)) if 0<beta<1 else 0
                S=mass@np.maximum(delta,0)
                V=PC[:,0,:].clip(min=1.e-305)
                D=np.sum(V*np.log(V*n),axis=1)
                assert np.maximum(D-S,0).mean()<=entropy+mass@np.exp(-abs(delta))+1.e-10
                rows.append([name,k,alpha,m,len(P),tc,xc,cap,td,xd,2*cap,D.mean()])
    print("Direct generator cases",len(rows),"tuples at tested parameters",sum(x[4] for x in rows))
    write("semigroups","group k forward_prob m num_lists tv_cont chi_cont bound_cont tv_steps chi_steps bound_steps kl_cont",rows)

def clock():
    rows=[]
    for lam in (.03,.2,1.3,4.,9.):
        s=sinh(lam);c=cosh(lam)
        prob=0.;worst=0.
        for j in range(0,70):
            f=lambda x:(sinh(x) if j%2==0 else cosh(x))/(s*c)
            g=lambda x:(sinh(x) if j%2==1 else cosh(x))/(s*c)
            val=(1/c if j%2==0 else 1/s)
            for u in np.linspace(0,lam,14):
                worst=max(worst,abs((f(u)+quad(g,u,lam,epsabs=1e-14)[0])/val-1))
            if j:
                prob+=quad(lambda x:f(x)*x**(j-1)/math.factorial(j-1),0,lam,epsabs=1e-15)[0]
        assert abs(prob-1)<1.e-12 and worst<2.e-13
        rows.append([lam,prob,worst])
    print("Clock integration, maximum relative marginal error",max(r[2] for r in rows))
    write("poisson_clock","lambda total_through_69 maximum_relative_marginal_error",rows)

def projection(M,inv):
    # Generate the subgroup of squares from the group law.
    n=len(M)
    sq={M[i][i] for i in range(n)}
    H={0}
    while True:
        updated=H|{M[x][z] for x in H for z in sq}
        if updated==H: break
        H=updated
    B=n//len(H)
    Pi=np.array([[float(M[inv[x]][y] in H)/len(H) for y in range(n)] for x in range(n)])
    assert np.allclose(Pi,Pi.T) and np.allclose(Pi@Pi,Pi)
    assert abs(np.trace(Pi)-B)<1.e-12 and B.bit_count()==1
    return Pi,B

def off_axis():
    rows=[]
    for name,k in [('S3',2),('A4',2),('E4',3),('C3',3),('C5',2),('C6',2)]:
        M,inv=group(name);n=len(M)
        Pi,B=projection(M,inv)
        for p in (1.,.5,.75):
            P=matrices(M,inv,k,p)
            assert np.allclose(P@Pi,Pi@P)
            for lam in (.25,1.,2.,4.):
                m=k*lam
                base=(1+2*exp(-3*lam))/3
                bump=(1-(1+3*lam)*exp(-3*lam))/9
                for theta in [0.,.2,.7,1.1,np.pi/2,2.52,np.pi]:
                    F=expm(m*(np.exp(1j*theta)*P-np.eye(n)))@(np.eye(n)-Pi)
                    lhs=(abs(F)**2).sum(axis=(1,2)).mean()
                    rhs=(n-B)*(base+bump)**k
                    assert lhs<=rhs+2.e-10
                    if theta==0 and name=="C3":
                        assert abs(lhs-(n-1)*base**k)<1.e-12
                    # Check the Hermitian trace which also controls eigenvalue tails.
                    Y=(np.exp(1j*theta)*P+np.exp(-1j*theta)*P.swapaxes(-1,-2))*.5
                    trace=np.trace(expm(2*m*(Y-np.eye(n)))@(np.eye(n)-Pi),
                                   axis1=1,axis2=2).mean()
                    assert abs(trace.imag)<2.e-12 and lhs<=trace.real+2.e-10 and trace.real<=rhs+2.e-10
                    rows.append([name,p,lam,theta,B,lhs,trace.real,rhs])
    print("Projected complex norm and Hermitian trace checks",len(rows))
    write("complex_trace","group forward_prob alpha theta_radians binary_order mean_hs_squared mean_hermitian_trace finite_bound",rows)

def inversion():
    # Integrate the projected matrix exponential at a radius that may
    # differ from the observed step count. Compare all entries of the matrix.
    rows=[]
    for name,labels in [('S3',(1,2,4)),('A4',(1,2,8)),('C6',(1,4,0))]:
        M,inv=group(name);n=len(M);k=len(labels)
        Pi,B=projection(M,inv)
        for alpha in [1.,.5,.7]:
            P=np.zeros((n,n))
            for x in range(n):
                for z in labels:
                    for v,a in [(z,alpha),(inv[z],1-alpha)]:
                        P[x,M[x][v]]+=a/k
            for m in [3,9,16]:
                A=2*np.pi*np.arange(128)/128
                s=m+1.25
                pm=exp(-s+m*log(s)-gammaln(m+1))
                S=expm(s*(np.exp(1j*A)[:,None,None]*P-np.eye(n)))@(np.eye(n)-Pi)
                integral=np.einsum("i,ijk->jk",np.exp(-1j*m*A),S)/len(A)/pm
                D=np.linalg.matrix_power(P,m)
                direct=D@(np.eye(n)-Pi)
                err=abs(integral-direct).max()
                assert err<1.e-11
                residual=np.sum(direct**2)
                full=n*np.sum((D[0]-1/n)**2)
                projected=n*np.sum((D[0]@Pi-1/n)**2)
                assert abs(full-projected-residual)<1.e-11
                rows.append([name,''.join(map(str,labels)),alpha,m,s,err,full,projected,residual])
    print("Length inversion, maximum reconstruction error",max(row[5] for row in rows))
    write("inversion","group labels forward_prob m radius error chi2_all chi2_binary residual",rows)

def ternary_saddle():
    rows=[]
    for lam in (.1,.25,.5,1.,2.,4.):
        a=brentq(lambda z:z*(-math.expm1(-3*z))/(1+2*exp(-3*z))-lam,0.,lam+2.)
        u=lam/a
        x=2*exp(-3*a)/(1+2*exp(-3*a))
        log_rate=log((1+2*exp(-3*a))/3)+2*(a-lam+lam*log(u))
        dual=-x*log(x/(2/3))-(1-x)*log((1-x)*3)+2*lam*log(1-1.5*x)
        assert abs(dual-log_rate)<2.e-11
        for k in [100,1000,10000,100000]:
            j=np.arange(k+1)
            t=np.abs(1-1.5*j/k)
            ok=t>0
            num=binom.logpmf(j[ok],k,2/3)+2*int(k*lam)*np.log(t[ok])
            peak=np.max(num)
            finite=(peak+log(np.exp(num-peak).sum()))/k
            assert finite<=log_rate+2.e-10 and abs(finite-log_rate)<3*log(k+1)/k
            rows.append([k,lam,a,x,log_rate,dual,finite])
    print("Ternary saddle and exact-binomial comparisons",len(rows))
    write("ternary_rate","k lambda optimal_alpha tilted_fraction log_rate dual_log_rate binomial_log_rate",rows)


def normal_envelope():
    rows=[]
    for k in (64,256,1024,4096):
        for m in (k//2,k,int(k*log(k)/4)):
            v=np.zeros(k+1);v[0]=1.
            u=np.arange(k+1)/k
            for _ in range(m):
                v=np.r_[0.,v[:-1]*(1-u[:-1])]+np.r_[v[1:]*u[1:],0.]
            r=1-2/k
            mu=k*(1-r**m)/2
            S=(1-r**(2*m))/(1-r*r)-m*r**(2*m-2)
            var=v@((np.arange(k+1)-mu)**2)
            exact=k*(1-r**(2*m))/4+k*(k-1)/4*((1-4/k)**m-r**(2*m))
            assert abs(var-exact)<2.e-6 and var<=S+1.e-6
            assert abs(v@np.arange(k+1)-mu)<1.e-8
            lam=m/k;V=k*((1-exp(-4*lam))/4-lam*exp(-4*lam))
            dist=abs(v.cumsum()-norm.cdf((np.arange(k+1)-mu)/sqrt(V))).max()
            rows.append([k,m,mu,var,S,V,dist])
    print("Parity-count recursion checks",len(rows))
    write("parity_clt","k m mean variance predictable_upper asymptotic_variance cdf_difference",rows)

def entropy():
    rows=[]
    for k in [10**3,10**4,10**5,10**6,10**7]:
        q0=brentq(lambda p:-p*log(p)-(1-p)*log(1-p)-log(2)/2,.01,.499)
        t0=-k*math.log1p(-2*q0)/2;w=sqrt(k*q0*(1-q0))/(1-2*q0)
        sigma=sqrt(k*q0*(1-q0))*log((1-q0)/q0)
        z=brentq(lambda v:sigma*norm.pdf(v)/v**2-1,.001,8.)
        for x in [-1,0,1]:
            t=t0+w*(z+x/z)
            q=(1-exp(-2*t/k))/2
            A=log((1-q)/q)
            cutoff=(k*log(2)/2+k*math.log1p(-q))/A
            low=max(0,int(k*q-18*sqrt(k*q*(1-q))))
            arr=np.arange(low,max(0,int(cutoff))+1)
            S=np.maximum(A*(cutoff-arr),0)@binom.pmf(arr,k,q)
            assert S>=0
            rows.append([k,x,t0,t,z,S,exp(-x)])
    print("Binary entropy quantities evaluated at",len(rows),"parameter choices")
    write("kl_window","k x tv_centre time z truncated_expected_positive_part limit",rows)
def rare():
    from scipy.special import logsumexp
    from scipy.special import lambertw
    rows=[]
    for ell in (6,20,100,1000,10000):
        for gamma in (.2,1.,3.):
            kappa=ell*gamma
            grid=np.arange(0,int(math.ceil(kappa)))
            kernel=np.log(kappa-grid)-gammaln(grid+1.)
            def logF(t):
                return ell+logsumexp(kernel+grid*log(t)-t)
            t0=brentq(logF,kappa,4*(kappa+ell))
            w0=1/(1-kappa/t0)
            rate=brentq(lambda y:y-gamma-gamma*log(y/gamma)-1,gamma,5*(gamma+1))
            lambert=-gamma*lambertw(-exp(-1-1/gamma),-1).real
            assert abs(lambert-rate)<2.e-11 and abs(logF(t0))<1.e-9
            vals=[exp(logF(t0+x*w0)) for x in (-1,0,1)]
            if ell==10000:
                assert abs(t0/ell-rate)<.01 and max(abs(vals[i]-exp(1-i)) for i in range(3))<.003
            rows.append([ell,gamma,kappa,t0,w0,t0/ell,rate,*vals])
    write("rare_profile","ell gamma kappa center width scaled_center lambert_limit F_minus F_center F_plus",rows)
    print("Poisson shortfall profiles and Lambert root checks",len(rows))
    exact=[]
    for ell in (4.,5.,6.,6.5):
        L=exp(ell)
        k=round(exp(L))
        L=log(k)
        for gamma in (.2,1.,3.):
            d=round(gamma*ell*L/log(2))
            logN=d*log(2)
            kap=logN/L
            def deficit(t):
                q=-math.expm1(-2*t/k)/2
                log0=k*math.log1p(-q)
                A=math.log1p(-q)-log(q)
                logp=log0
                total=0.
                for j in range(math.ceil(3*kap+100)):
                    term=logN+log0-j*A
                    if term<=0:break
                    total+=exp(logp)*term
                    logp+=log(k-j)-log(j+1)-A
                assert term<=0
                return total
            def shortfall(t):
                return L*sum((kap-j)*exp(-t+j*log(t)-gammaln(j+1)) for j in range(math.ceil(kap)))
            b=4*(kap+ell)
            B=brentq(lambda y:deficit(y)-1,1e-4,b)
            P=brentq(lambda y:shortfall(y)-1,1e-4,b)
            assert abs(deficit(B)-1)<1.e-9 and abs(shortfall(P)-1)<1.e-9
            exact.append([ell,gamma,L,d,kap,B,P,deficit(P)])
    write("rare_binomial","ell gamma log_k d kappa binomial_center poisson_center binomial_at_poisson",exact)
    print("Full binomial deficit against Poisson deficit",len(exact))


if __name__=="__main__":
    print('Python',sys.version.split()[0],'NumPy',np.__version__,'SciPy',scipy.__version__)
    clock();distances();off_axis();inversion();ternary_saddle();normal_envelope();entropy();rare()
    print("Numerical checks passed.")

