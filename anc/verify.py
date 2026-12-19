"""Standalone CPU calculation for the triangle paper. Requires plane.py, roots.py and three packages."""
import sys
from plane import *
import numpy as np
from scipy.ndimage import label
if not __debug__: raise RuntimeError("Enable assertions")
D=1<<24
@cache
def table(P,s):
    out=[]
    for i in range(P):
        x=arb(2*i)/P
        y=D*(x.sin_pi() if s else x.cos_pi())
        a=round(float(y))
        assert abs(a)<=D and abs(a-y)<1
        out.append(a)
    return np.array(out,dtype=np.int64)
def corner(X):
    return [X[:-1,:-1],X[1:,:-1],X[:-1,1:],X[1:,1:]]
def sample(F,s,P,m):
    x,y=np.ogrid[:m+1,:m+1]
    out=np.zeros((3,m+1,m+1),np.int64)
    E=[0]*3
    R=0
    for (u,v),a in F.items():
        assert m*(abs(u)+abs(v))<2**60
        val=table(P,s)[(x*u+y*v)%P]
        for i,b in enumerate((a,a*u*u,a*v*v)):
            E[i]+=abs(b)
            assert E[i]*(D+1)<2**62
            out[i]+=b*val
        R+=abs(a)*(u*u+v*v)**2
    return out,tuple(E),R
def prepare(f,m,diff=None):
    den,modes=f;P=m*den
    data=[]
    for s,F in modes:
        if diff is not None:
            F={w:v*w[diff]*(1 if s else -1) for w,v in F.items()}
            s=1-s
        data.append(sample(F,s,P,m))
    def signs(L,H):
        T=lcm(*(Q(a).denominator for a in L+H))
        lo=np.zeros_like(data[0][0]);hi=lo.copy();R=0
        for l,h,(v,e,r) in zip(L,H,data,strict=True):
            a,b=int(Q(l)*T),int(Q(h)*T)
            assert abs(a)<=T and abs(b)<=T and l<=h
            assert max(e)*(D+1)*T*len(data)<2**57
            err=np.array(e)[:,None,None]*max(abs(a),abs(b))
            lo+=np.minimum(a*v,b*v)-err
            hi+=np.maximum(a*v,b*v)+err
            R+=r*max(abs(a),abs(b))
        tail=(25*D*R+P**4-1)//P**4
        def definite(u):
            # Upper bound on the maximum of u. The child samples are those of -u''.
            b=np.maximum.reduce(corner(u[0]))
            for i in (1,2):
                q=np.maximum(0,np.maximum.reduce(corner(u[i])))
                b+=(5*q+P*P-1)//(P*P)
            return b< -tail
        return definite(-lo),definite(hi)
    return signs
def cells(p,c,R,f,m):
    s=prepare(f,m)
    x,y=np.ogrid[:m,:m]; tri=x>=y
    wt=tri.astype(np.int64)+(x>y)
    mask=7 if p=='EQ' else 0 if p=='ED' else 3*(p[0]=='N')+4*(p[1]=='N') if len(p)==2 else sum(1<<i for i,u in enumerate(p) if u=='N')
    flags=np.full((m,m),mask,dtype=np.int32)
    flags&=(y==0).astype(int)+2*(x==m-1)+4*(x==y)
    pair=(6,6,6) if p=='EQ' else (4,8,8) if len(p)==3 else (6,12,4)
    cost=[Q(high(R))*g/(m*m) for g in (1,2,2,pair[0],2,pair[1],pair[2])]
    cost.append(Q(high(R*(1+1/(2*ball(c)))*dict(EQ=6,NN=12,NNN=8).get(p,1)))/(m*m))
    grad=[]
    def hidden(B):
        ids,k=label(B&tri)
        v=np.bincount(ids.ravel(),weights=wt.ravel()).astype(np.int64)
        h=np.zeros(k+1,np.int32)
        np.bitwise_or.at(h,ids,flags)
        return sum(int(cost[int(a)]*int(b)) for a,b in zip(h[1:],v[1:]))
    def check(L,H,n):
        P,N=s(L,H)
        keep=[];counts=[]
        for I in (P,N):
            ids,k=label(I&tri)
            v=np.bincount(ids.ravel(),weights=wt.ravel()).astype(np.int64)
            v[0]=0
            keep.append(v[ids]);counts.append(v)
        best=10**9
        for cut in (0,3,int(1/cost[7]/6)):
            ok=(keep[0]>cut)|(keep[1]>cut)
            a=sum(int((z>cut).sum()) for z in counts)
            if a>=best:continue
            best=min(best,a+hidden(~ok))
            if best<n:return best
            if not grad:grad.extend(prepare(f,m,i) for i in (0,1))
            ds=[u(L,H) for u in grad]
            settled=[]
            for sign in (0,1):
                b=ok
                for _ in range(12):
                    q=b.copy()
                    for i in (0,1):
                        left=(slice(None,-1),slice(None)) if i==0 else (slice(None),slice(None,-1))
                        right=(slice(1,None),slice(None)) if i==0 else (slice(None),slice(1,None))
                        q[left]|=ds[i][sign][left]&b[right]
                        q[right]|=ds[i][1-sign][right]&b[left]
                    b=q&tri
                settled.append(b)
            best=min(best,a+hidden(~(settled[0]&settled[1])))
            if best<n:return best
        return best
    return check
def proof(p,c,n,R,f):
    d=len(f[1]);assert d in (1,2)
    boxes=[([1],[1])] if d==1 else [z for a in (-1,0) for z in (([1,a],[1,a+1]),([a,1],[a+1,1]))]
    check=cells(p,c,R,f,48)
    out=[]
    for L,H in boxes:
        b=check(L,H,n)
        assert b<n,(p,c,n,L,H,b)
        out.append([48,L,H,b])
    return out
def supplementary():
    assert [glue(i) for i in range(2,7)]==[4,7,10,14,19]
    data=[]
    for a in range(8):
        for b in range(a):
            if a*a+a*b+b*b==49:
                w=(2*a+b,b-a,-a-2*b)
                v=orbit('A2',w)
                data.append([sum(x[0]**k for x in v) for k in (1,3,5,7,9)])
    x,y=data
    assert all(x[k]*y[1]==y[k]*x[1] for k in range(4)) and x[4]*y[1]!=y[4]*x[1]
    print('ND49 wall moments',data)

def main():
    supplementary()
    wall()
    C=4*pi*arb(3).sqrt()/(9*j0*j0)
    for h in (1,2):assert pi/(3*arb(3).sqrt()*h)*61**2>C*4096/h+130
    assert pi/8*61**2>pi*4096/(2*j0*j0)+130
    rows={}
    for p in patterns:
        for c,n,R,f,A in (right if len(p)==3 else triangular)(p):
            sharp={'EQ':[1,2,4],'ED':[1,2,4],'DD':[1,2],'DDD':[1,2],
                   'NND':[1,2,4],'DND':[1,2],'DNN':[1,2,3,6],'NNN':[1,2,3,4,6]}
            b=n;out=[]
            if n not in sharp.get(p,[1,2,3]):
                out=proof(p,c,n,R,f)
                b=max(v[-1] for v in out)
                assert b<n
            else:assert exact(p,c,n,A)==n
            assert 0<b<=n
            rows[p,str(c)]=(n,b,out)
        vals=[(c,n,b,len(o)) for (q,c),(n,b,o) in rows.items() if q==p]
        print(p,len(vals),[n for c,n,b,k in vals if n==b],sum(k>0 for c,n,b,k in vals),sum(k for c,n,b,k in vals),flush=True)
    if rows:
        assert len(rows)==172 and sum(n==b for n,b,o in rows.values())==36
        assert sum(len(o) for n,b,o in rows.values())==202
        print('172 levels, 36 equalities, 136 exclusions, 202 boxes')
        if '--list' in sys.argv:
            for key,value in rows.items():print(key,value)
if __name__=='__main__':main()
