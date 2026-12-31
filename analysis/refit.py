"""Independent slice-based NUTS, Hoffman & Gelman algorithm 6. Diagonal change of variables."""
import numpy as np,pandas as pd,math,time
from numba import njit,prange,set_num_threads
set_num_threads(4)
A='QENHDRKTSAGMCLVIWYFP'
@njit
def lp(q,y,w):
    g=np.zeros(41)
    if abs(q[40])>300: return -np.inf,g
    s=np.exp(q[40]*.04)
    f=-s-399*q[40]*.04
    for i in range(40):
        a=q[i]*.1-.1
        f-=a*a/18
        g[i]=-a/90
    ss=0.
    for i in range(20):
        for j in range(20):
            b=(q[i]+q[j+20])*.1
            delta=y[i,j]-min(5.,max(-1.,b))
            v=w[i,j]*delta/(s*s)
            ss+=v*delta
            if -1.<b<5.:
                g[i]+=.1*v
                g[j+20]+=.1*v
    g[40]=.04*(ss-s-399)
    return f-ss/2,g
@njit
def stop(a,b,r,t):
    d=b-a
    return (d@r>=0 and d@t>=0)
@njit
def build(q,p,g,u,eps,depth,h,y,w):
    if depth==0:
        t=p+.5*eps*g
        b=q+eps*t
        f,j=lp(b,y,w)
        r=t+.5*eps*j
        e=f-.5*(r@r)
        return b,r,j,b,r,j,b,int(u<=e),u<e+1000,np.exp(min(0.,e-h)),1,int(e<h-1000)
    a,r,i,b,t,j,c,n,ok,al,m,div=build(q,p,g,u,eps,depth-1,h,y,w)
    if ok:
        if eps<0:
            a,r,i,_,_,_,z,n2,ok,al2,m2,d2=build(a,r,i,u,eps,depth-1,h,y,w)
        else:
            _,_,_,b,t,j,z,n2,ok,al2,m2,d2=build(b,t,j,u,eps,depth-1,h,y,w)
        if np.random.rand()<n2/max(1,n+n2): c=z
        n+=n2
        al+=al2
        m+=m2
        div+=d2
        ok=ok and stop(a,b,r,t)
    return a,r,i,b,t,j,c,n,ok,al,m,div
@njit
def chain(y,w,seed,warm,draw):
    np.random.seed(seed)
    q=np.zeros(41)
    q[:20]=5*y.mean()
    q[20:40]=5*y.mean()
    out=np.empty((draw,41))
    eps=.15
    avg=0.
    adapt=0.
    divs=0
    for it in range(1,warm+draw+1):
        f,g=lp(q,y,w)
        p=np.random.randn(41)
        h=f-.5*(p@p)
        u=h-np.random.exponential()
        a=b=q
        r=t=p
        i=j=g
        n=1
        al=0.
        m=0
        for level in range(9):
            if np.random.rand()<.5:
                a,r,i,_,_,_,z,n2,ok,al2,m2,d2=build(a,r,i,u,-eps,level,h,y,w)
            else:
                _,_,_,b,t,j,z,n2,ok,al2,m2,d2=build(b,t,j,u,eps,level,h,y,w)
            if ok and np.random.rand()<n2/n:q=z
            n+=n2
            al+=al2
            m+=m2
            if it>warm:divs+=d2
            if not ok or not stop(a,b,r,t):break
        # exact conditional draw of nonidentified row/column shift
        shift=30/np.sqrt(40)*np.random.randn()-(q[:20].mean()-q[20:40].mean())/2
        q[:20]+=shift
        q[20:40]-=shift
        if it<=warm:
            adapt+=(.82-al/m-adapt)/(it+10)
            leps=np.log(1.5)-np.sqrt(it)*adapt/.05
            avg+=(leps-avg)*it**(-.75)
            eps=np.exp(avg if it==warm else leps)
        else:out[it-warm-1]=q*.1
    return out,divs
@njit(parallel=True)
def bootstrap(y,n,seed):
    r=np.zeros((n,41))
    for l in prange(n):
        np.random.seed(seed+l)
        w=np.zeros(400)
        for j in range(400):w[np.random.randint(400)]+=1
        o,d=chain(y,w.reshape(20,20),seed+2000+l,100,50)
        for j in range(40):r[l,j]=np.median(o[:,j])
        r[l,40]=d
    return r
def mat(m):return np.clip(m[:,:20,None]+m[:,None,20:40],-1,5)
if __name__=='__main__':
    start=time.time()
    x=pd.read_pickle('fig.pkl')
    data=[]
    for ix,(name,targets) in enumerate([('2KCM.pdb_hnet0',[('YE',1.6,.2),('KW',1.4,.2)]),('1QKX.pdb_dmutv5_10Y:52Y',[('YY',1.,.2),('HK',2.5,.4)])]):
        f=x[x.dboule_mut_name==name]
        def grid(k):return f.pivot(index='aa1',columns='aa2',values=k).values.copy(order='C')
        y=grid('dG')
        assert np.isfinite(y).all() and y.shape==(20,20)
        out=[chain(y,np.ones_like(y),100+ix*10+i,400,1000) for i in range(4)]
        hats=mat(np.array([np.median(v,axis=0) for v,d in out]))
        mu=mat(np.median(np.vstack([v for v,d in out]),axis=0)[None])[0]
        print(name,'rmse',np.mean((mu-grid('recon_dG'))**2)**.5,'div',sum(d for v,d in out),time.time()-start,flush=True)
        r=bootstrap(y,1000,10000+ix*5000)
        np.savez_compressed('fit'+str(ix)+'.npz',boot=r,chains=np.stack([v for v,d in out]),expected=mu)
        for aa,p,psd in targets:
            i,j=map(A.index,aa)
            vals=y[i,j]-mat(r)[:,i,j]
            data.append(dict(pair=name,aa=aa,paper=p,paper_sd=psd,table=grid('thermo_dynamics')[i,j],refit=y[i,j]-mu[i,j],chain_sd=hats[:,i,j].std(ddof=1),boot50_mean=vals[:50].mean(),boot50_sd=vals[:50].std(ddof=1),boot1000_mean=vals.mean(),boot1000_sd=vals.std(ddof=1),boot_divergences=r[:,40].sum(),matrix_rmse=np.mean((mu-grid('recon_dG'))**2)**.5))
        print(data[-2:],time.time()-start,flush=True)
        pd.DataFrame(data).to_csv('replication.csv',index=False)
