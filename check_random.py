"""Random valid (Hermitian, weakly positive, strongly decoherent, normalized), non-PSD D on
Omega = {0,1}x{0,1} (and {0,1,2}x{0,1}); run the Lemma-12 construction and compare the
closed-form value with a direct evaluation of D^{(x)k}(E,E)."""
import itertools, math, numpy as np
from scipy.linalg import null_space
rng = np.random.default_rng(3)
def run(sizes, trials):
    hist = list(itertools.product(*[range(s) for s in sizes])); nh = len(hist)
    # Hermitian basis
    H = []
    for i in range(nh):
        E = np.zeros((nh,nh),complex); E[i,i]=1; H.append(E)
        for j in range(i+1,nh):
            E=np.zeros((nh,nh),complex); E[i,j]=E[j,i]=1; H.append(E)
            E=np.zeros((nh,nh),complex); E[i,j]=1j; E[j,i]=-1j; H.append(E)
    rows=[]
    for x,s in enumerate(sizes):
        for a in range(s):
            for b in range(s):
                if a!=b:
                    Ea=np.array([w[x]==a for w in hist],float); Eb=np.array([w[x]==b for w in hist],float)
                    rows.append([Ea@B@Eb for B in H])
    rows=np.array(rows); A=np.vstack([rows.real, rows.imag])
    NS=null_space(A)
    subsets=[np.array([(m>>i)&1 for i in range(nh)],float) for m in range(1,1<<nh)]
    done=0; tries=0; maxdev=0; ks=[]
    while done<trials and tries<200000:
        tries+=1
        c=NS@rng.normal(size=NS.shape[1]); D=sum(ci*B for ci,B in zip(c,H))
        tot=(np.ones(nh)@D@np.ones(nh)).real
        if tot<=1e-6: continue
        D/=tot
        if min((v@D@v).real for v in subsets)< -1e-12: continue
        if np.linalg.eigvalsh(D).min()> -1e-6: continue
        off=[(i,j) for i in range(nh) for j in range(nh) if i!=j and abs(D[i,j])>1e-9 and abs(np.angle(D[i,j]))>1e-6]
        x,y=off[0]; z=D[x,y]; r,th=abs(z),np.angle(z); a,b=D[x,x].real,D[y,y].real
        neg=None
        for size in range(2,nh+1):
            for S in itertools.combinations(range(nh),size):
                if np.linalg.det(D[np.ix_(S,S)]).real< -1e-10: neg=S;break
            if neg: break
        N=D[np.ix_(neg,neg)]; n=len(neg)
        P=list(itertools.permutations(range(n)))
        sg=lambda p: round(np.linalg.det(np.eye(n)[list(p)]))
        ev=[p for p in P if sg(p)>0]; od=[p for p in P if sg(p)<0]
        see=sum(np.prod([N[p[i],q[i]] for i in range(n)]) for p in ev for q in ev)
        seo=sum(np.prod([N[p[i],q[i]] for i in range(n)]) for p in ev for q in od)
        assert abs(see.imag)<1e-10 and abs(seo.imag)<1e-10
        assert abs(math.factorial(n)*np.linalg.det(N).real-(2*see.real-2*seo.real))<1e-9
        see,seo=see.real,seo.real
        p=next(p for p in range(1,400) if np.cos(p*th)< -1e-9)
        f=lambda q:(a**p+b**p)*see**q+2*r**p*np.cos(p*th)*seo**q
        q=next(q for q in range(1,400) if f(q)<0)
        k=p+n*q; ks.append(k)
        if nh**k<=4**10:
            # direct check
            ind=np.zeros((nh,)*k)
            for first,pl in ((x,ev),(y,od)):
                for combo in itertools.product(pl,repeat=q):
                    idx=[first]*p
                    for pi in combo: idx+=[neg[pi[i]] for i in range(n)]
                    ind[tuple(idx)]=1
            T=ind.astype(complex)
            for ax in range(k): T=np.moveaxis(np.tensordot(D,T,axes=([1],[ax])),0,ax)
            val=np.vdot(ind,T)
            maxdev=max(maxdev,abs(val-f(q))/abs(f(q))); assert val.real<0
        done+=1
    print(f"Omega sizes {sizes}: {done} valid non-PSD D found ({tries} draws); k range {min(ks)}..{max(ks)}; "
          f"directly checked those with |Omega|^k<=4^10; max rel. deviation formula vs direct {maxdev:.1e}")
run((2,2),40)
run((3,2),15)
