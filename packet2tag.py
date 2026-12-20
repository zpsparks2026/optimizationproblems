from fractions import Fraction as F
from math import comb,isqrt
from functools import lru_cache
from collections import defaultdict
import json, os, sys
U=1<<60; Q=1<<100; S=10**18
W=207; CAP=12; tilt=F(26181,25000); gamma=F(200712994189,2**38)
if gamma.denominator != 2**38: raise ArithmeticError("score exponent denominator must be 2**38")
x,y,p,u,v,r=map(lambda n:F(n,10**8),(5226272,4970677,51047286,16779382,33515325,116058277))
zeta=F(1,3327); d=(1-zeta)/(1+r); e=d*r; H=d*u+zeta*v
R=(e*(1-p)+H*(1-(1-2*y)*p))/((1-2*x)*p)
p1=H*(1-2*y)*(1-p)/R; p2=p1*(1-2*x)*(1-p)
q=[a/(1+H+R) for a in (R*x+H*y+e,R*(1-2*x),R*x+H*y,d+H*(1-2*y),zeta)]
if sum(q)!=1 or min(q)<=0: raise ArithmeticError('stationary law')
def fl(x): return x.numerator//x.denominator
def log_interval(x):
    a=(x-1)/(x+1)
    if abs(a)>F(1,3): raise ArithmeticError('log range')
    val=2*sum((a**i)/i for i in range(1,80,2)); err=2*abs(a)**81/(81*(1-a*a))
    return fl(S*(val-err)), -fl(-S*(val+err))
@lru_cache(None)
def prefix(m): return log_interval(F(m,4096))
def log_lower(a,b):
    if min(a,b)<=0: raise ArithmeticError('log positive')
    k=a.bit_length()-b.bit_length()
    if k>=0: b<<=k
    else: a<<=-k
    if a<b: a*=2; k-=1
    m=4096*a//b
    if not 4096<=m<8192: raise ArithmeticError('log normalization')
    v=S*(4096*a-m*b)//(4096*a+m*b); v2=v*v//S; v3=v2*v//S; v5=v3*v2//S
    return prefix(m)[0]+k*prefix(8192)[int(k<0)]+2*(v+v3//3+v5//5)
@lru_cache(None)
def row_next(row):
    vals=(row&15,(row>>4)&15,(row>>8)&15)
    return tuple(sum(v<<(4*i) for i,v in enumerate(sorted(a+(j!=keep) for j,a in enumerate(vals)))) for keep in range(4))
def packed(a,b,c):
    if a>b:a,b=b,a
    if b>c:b,c=c,b
    if a>b:a,b=b,a
    return a|(b<<12)|(c<<24)
def discount_moments():
    tag2=p2/(p1+p2); a=9*(tag2.denominator-tag2.numerator); b=tag2.numerator; denom=27*tag2.denominator
    dist={0:1}; mm=[[0] for _ in range(6)]
    for n in range(1,CAP+1):
        new=defaultdict(int)
        for state,count in dist.items():
            rows=(state&4095,(state>>12)&4095,state>>24); ca,cb=count*a,count*b
            for keep in range(3):
                ra=rows[keep]; rb=row_next(rows[(keep+1)%3]); rc=row_next(rows[(keep+2)%3]); new[packed(ra,rb[3],rc[3])]+=ca
                for v1 in rb[:3]:
                    for v2 in rc[:3]: new[packed(ra,v1,v2)]+=cb
        dist=new; bins=[0]*(n+1)
        for state,count in dist.items(): bins[min(state&15,(state>>12)&15,(state>>24)&15)]+=count
        if sum(bins)!=denom**n: raise ArithmeticError('tag mass')
        for k in range(1,7): mm[k-1].append(fl(U*sum(F(c,denom**n)*(1-tilt**(-9*j))**k for j,c in enumerate(bins))))
        print('tag',n,len(dist),flush=True)
    prob=p1+p2; out=[]
    for data in mm:
        g=[data[0]]
        for j in range(1,W+1):
            data=[((prob.denominator-prob.numerator)*data[i]+prob.numerator*data[min(i+1,CAP)])//prob.denominator for i in range(CAP+1)];g.append(data[0])
        out.append(g)
    return [[U]*(W+1)]+out
pairs=[(r,k-r) for k in range(7) for r in range(k,(k+1)//2-1,-1)];idx={p:i for i,p in enumerate(pairs)}
@lru_cache(None)
def power(a): return fl(Q*tilt**a)
def score(a,b):
    A,B=power(a),power(b); den=Q+A+B; lo=3*Q*Q//(den+2); hi=3*Q*Q//den+1;l=h=Q
    for j in range(38):
        l=isqrt(l*(lo if (gamma.numerator>>j)&1 else Q));h=isqrt(h*(hi if (gamma.numerator>>j)&1 else Q))+1
    w=l*U//Q
    if h*U>(w+2)*Q: raise ArithmeticError('score enclosure')
    vals={(0,0):w}
    for k in range(1,7):
        for r in range(k+1):
            s=k-r;vals[r,s]=(vals[r-1,s]*A if r else vals[0,s-1]*B)//(den+2)
    return tuple(vals[p] for p in pairs)
def tangent_grid():
    rows=[]
    for i in range(295):
        y=F(i,500);a=sum(F(1-m,m+4)*y**m for m in range(60));b=sum(F(m,m+4)*y**(m-1) for m in range(1,60));c=sum(F(m-1,m+4)*y**(m-2) for m in range(2,60));d=b-2*y*c
        if a<=0 or b<0: raise ArithmeticError('old tangent signs')
        rows.append((fl(S*a),fl(S*b),fl(S*d) if d>=0 else None,fl(S*c)))
    return rows
def best_tangent(M,rows):
    a4,a5,a6=M[4:7]
    if a4==0:return 0,0
    i=min(294,500*a5//a4);old=max(rows[j][0]*a4+rows[j][1]*a5 for j in {i,min(294,i+1)})
    if a5==0:return old,old
    j=min(294,500*a6//a5);cand=[S//4*a4+rows[k][2]*a5+rows[k][3]*a6 for k in {0,i,min(294,i+1),j,min(294,j+1)} if rows[k][2] is not None]
    return old,max([old]+cand)
def packet():
    if os.path.exists('discount_cache.json'):
        D=json.load(open('discount_cache.json'))
    else:
        D=discount_moments();json.dump(D,open('discount_cache.json','w'))
    rows=tangent_grid()
    @lru_cache(None)
    def binom(k,n):
        p=q[k]/sum(q[k:]); a,b=p.numerator,p.denominator
        return [Q*comb(n,j)*a**j*(b-a)**(n-j)//b**n for j in range(n+1)]
    @lru_cache(1000)
    def channel(b,c):
        arr=[]
        for r,s in pairs:
            v=[comb(b,j)*(D[r][j]*D[s][b-j]//U) for j in range(b+1)]
            for _ in range(c):v=[a+b for a,b in zip([0,0]+v,v+[0,0])]
            arr.append(v)
        return arr
    agenda=defaultdict(list); cut=Q//70000000000
    for b in range(25,126):
        for c in range(27):
            for f in range(7):
                if b+c+f+20<=W: agenda[b+2*c+4*f].append((b,c,f))
    mass=base=oldgain=newgain=nh=improved=0
    done=-1
    if os.path.exists('resume.json'):
        saved=json.load(open('resume.json'));done=saved[0];mass,base,oldgain,newgain,nh,improved=saved[1:]
    for l,items in sorted(agenda.items()):
        if l<=done:continue
        tasks=defaultdict(list); md=0
        for b,c,f in items:
            for d in range(20,min(115,W-b-c-f)+1):
                a=W-b-c-d-f
                if not 0<=a<=125:continue
                w=binom(0,W)[a]*binom(1,W-a)[b]//Q
                w=w*binom(2,W-a-b)[c]//Q
                w=w*binom(3,W-a-b-c)[d]//Q
                if w>=cut:
                    tasks[d].append((b,c,w));md=max(md,d)
        if not tasks:continue
        mu=-4*W+9*l; span=l+4*md
        grid=[score((mu+3*i)//2,(mu-3*i)//2) for i in range(span,-span-1,-2)]
        g=[list(x) for x in zip(*grid)]
        for d in range(1,md+1):
            g=[[a+b for a,b in zip(v,v[4:])] for v in g]
            for b,c,w in tasks[d]:
                ch=channel(b,c); span2=b+2*c
                start=(len(g[0])-1-span2)//2
                vals=[sum(a*b for a,b in zip(v[start:start+span2+1],cc)) for v,cc in zip(g,ch)]
                m0=vals[0]
                if m0<=0:continue
                norm=1<<(d+b+c); den=U*U*norm; Z=m0+2*U*norm
                M=[0]*7
                for k in range(1,7):
                    M[k]=sum(comb(k,s)*(1 if r==s else 2)*vals[idx[r,s]] for r,s in pairs if r+s==k)
                old,new=best_tangent(M,rows);first=S*M[1]+(S//2)*M[2]+(S//3)*M[3]
                old=(first+old)//Z;new=(first+new)//Z
                if M[1]<Z:
                    jens=log_lower(Z,Z-M[1]);old=max(old,jens);new=max(new,jens)
                old=old*gamma.numerator//gamma.denominator;new=new*gamma.numerator//gamma.denominator
                if new<old:raise ArithmeticError('nonmonotone extension')
                improved+=int(new>old);nh+=1;mass+=w;base+=w*log_lower(m0,den);oldgain+=w*old;newgain+=w*new
        json.dump([l,mass,base,oldgain,newgain,nh,improved],open('resume.tmp','w'));os.replace('resume.tmp','resume.json')
        if l%10==0:print('packet',l,nh,improved,flush=True)
    if not 0<mass<=Q:raise ArithmeticError('mass')
    base+=(Q-mass)*16*W*log_interval(1/tilt)[0]
    denom=W*Q*S
    ans={'histograms':nh,'improved_histograms':improved,'mass_num':str(mass),'mass_den':str(Q),'G5_num':str(base+oldgain),'G6_num':str(base+newgain),'G_den':str(denom),'delta_num':str(newgain-oldgain)}
    print(json.dumps(ans,indent=2));open('packet6_result.json','w').write(json.dumps(ans,indent=2)+'\n')
if __name__=='__main__':packet()
