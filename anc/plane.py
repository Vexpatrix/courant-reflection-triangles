from roots import *
j0=arb('2.4048255576957727686')
assert j0.bessel_j(0)>0 and (j0+arb('1e-19')).bessel_j(0)<0
patterns='EQ ED NN ND DN DD DDD DDN NND DND DNN NNN'.split()
def triangular(p):
    half=p[0]!='E'
    alt=p in ('ED','DD','DN')
    lo=int(alt)
    L=defaultdict(list)
    for a,b in product(range(lo,65),repeat=2):
        e=a*a+a*b+b*b
        if e>4096:continue
        if a<b or (a==b and half and p[1]=='D'):continue
        x=(2*a+b,b-a,-a-2*b)
        for s in ([int(p[1]=='D')] if half else range(1+int(a!=b))):L[e].append((x,s))
    n=1
    for e,A in sorted(L.items()):
        q=max(x[0] for x,s in A); r=max((x[0]-x[2])//3 for x,s in A)
        R=4*pi*arb(3).sqrt()*e/(9*j0**2*(1+half))
        B=dict(EQ=q+1,ED=0,NN=Q(q+r,2)+1,ND=Q(q,2)+Q(1,3),DN=Q(r-1,2),DD=0)[p]
        if n<3 or R+ball(B)>=n:
            modes=[]
            for x,s in A:
                F=char('A2',x,(3,0,-3)) if alt else Counter(orbit('A2',x))
                if s and p in ('ND','DD'):
                    G=Counter()
                    for (i,j,k),v in F.items():
                        if j:
                            for l in range(1-abs(j),abs(j),2):
                                G[2*i+j+l,-l]+=v*(1 if j<0 else -1)
                    modes.append((0,dict(G)))
                else:modes.append((s,{(y[0]*(1+half),y[1]):v for y,v in F.items()}))
            yield e,n,R,(3*(1+half),modes),A
        else:assert R+ball(B)<n
        n+=len(A)
def right(p):
    L=defaultdict(list)
    for a,b in multisets(range({'DD':2,'DN':1,'NN':0}[p[:2]],129,2),2):
        if p[2]=='D' and a==b:continue
        e=Q(a*a+b*b,4)
        if e<=4096:L[e].append((b,a))
    n=1
    for e,A in sorted(L.items()):
        r=Q(max(x[0] for x in A),2);s=Q(max(map(sum,A)),2)
        arcs=dict(DDD=0,DDN=s-1,NNN=2*r+s+3,NND=2*r,DND=r-Q(1,2),DNN=r+s+Q(1,2))[p]
        R=pi*ball(e)/(2*j0**2)
        if n<3 or R+ball(arcs)/2>=n:
            modes=[]
            for x in A:
                if p[2]=='D':
                    t,rho={'DD':('C2',(4,2)),'NN':('D2',(2,0)),'DN':('B2',(3,1))}[p[:2]]
                    F=char(t,x,rho)
                    if t=='D2':F=F+char(t,(x[0],-x[1]),rho)
                else:
                    F=Counter()
                    for u in permutations(x):
                        for y in product(*[[-k,k] if p[0]=='N' else range(2-k,k,4) if p[1]=='D' else range(1-k,k,2) for k in u]):F[y]+=1
                modes.append((0,F))
            yield e,n,R,(4,modes),A
        else:assert R+ball(arcs)/2<n
        n+=len(A)
def glue(k):
    cells=[]
    for i in range(k):
        for j in range(i+1):
            cells.append({(i,j),(i+1,j),(i+1,j+1)})
            if i!=j:cells.append({(i,j),(i,j+1),(i+1,j+1)})
    assert len(cells)==k*k
    vals=[]
    for z in range(6):
        count=0
        for sign in (1,-1):
            comp=[{i} for i in range(k*k)]
            for i,j in combinations(range(k*k),2):
                edge=cells[i]&cells[j]
                if len(edge)!=2:continue
                if any(((4*sum(v)-z+(6 if sign<0 else 0))%12) in (0,1,2,10,11) for v in edge):
                    c=comp[i]|comp[j]
                    for h in c:comp[h]=c
            count+=sum(i==min(q) for i,q in enumerate(comp))
        vals.append(count)
    return max(vals)
def exact(p,e,n,A):
    if n<3:return n
    if p in ('EQ','ED','NN','DN') and e==(3 if p in ('EQ','NN') else 12):return n
    if p=='ND' and e==7:return 3
    if len(p)==3:
        for b,a in A:
            if a==b:
                l=b//2+(p[:2]!='DD')
                if len(A)==1 or l*(l+1)//2==n:return l*(l+1)//2
            if a==0 and len(A)==1:
                k=b//2
                if p=='NND':return ((k+1)**2)//4
                if p=='NNN':return (k//2+1)**2 if k%2==0 else (k//2+1)*(k//2+2)
def wall():
    # look for two points separated by a strict opposite-sign segment across the half.
    e,n,R,(den,[(s,F)]),A=next(row for row in triangular('ND') if row[0]==7)
    assert s==0  # The median sine has been removed. The quotient uses cosines.
    def val(x,y):
        return sum(k*(ball((u*x+v*y)*2/den).cos_pi()) for (u,v),k in F.items())
    a,b=Q(5,8),Q(7,16)
    bound=2*pi/den*sum(abs(ball(u*(1-a)+v*b))*abs(w) for (u,v),w in F.items())
    assert all(val(a+(1-a)*Q(k,100),b*Q(k,100))>bound/200 for k in range(101))
    D=[]
    for x,y in ((Q(3,5),Q(11,20)),(Q(19,20),Q(3,10))):
        assert val(x,y)<0
        D.append((1-a)*y-b*(x-a))
    assert D[0]*D[1]<0
    print('ND at energy 7: separation verified')
