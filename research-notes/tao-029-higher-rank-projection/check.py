from fractions import Fraction as F
from itertools import product, combinations
import json
R=F(27,14)

def cert(k,caps,qmin=None):
    assert len(caps)==18 and all(0<x<=1 for x in caps) and caps==sorted(caps,reverse=True)
    a=F(25,12*k*(5-k)); z0=F(18*k,5)
    c=F(3,k*(k+2)); d=F(2,3*k); n=c-d+F(1,21)
    assert n>0
    s=ss=F(0); nodes=0; counts=[0,0]; minima=[None,None]; maxdepth=0
    if qmin is not None:
        assert k==3 and 0<qmin<=1 and 2*c*qmin>d
        j=c*qmin*qmin-d*qmin+F(1,21)
        assert j>0 and F(5,12)*(1-qmin*qmin/3)+F(8,21)-j*j/n<F(7,10)
    for cap in caps:
        stack=[(s,s+cap,0)]
        def h(z): return F(6,7)+c*(ss+(z-s)**2)-d*z
        while stack:
            l,u,depth=stack.pop(); nodes+=1
            delta=max(l-z0,z0-u,F(0)); hu=max(h(l),h(u))
            b0=a*delta**2+min(hu,F(0))**2/n-R
            idx=-1; v=F(0)
            if b0>0: idx=0; v=b0
            elif qmin is not None and hu<0:
                B=-b0
                m=max(z*q/3+(18-z)*(1-q)/2 for z,q in product([l,u],[qmin,F(1)]))
                A=F(45,28)-F(5,12)*m-hu*j/n
                v=A*A-F(7,10)*B
                if B<=F(7,10) and A>0 and v>0: idx=1
            if idx>=0:
                counts[idx]+=1; minima[idx]=v if minima[idx] is None else min(minima[idx],v); maxdepth=max(maxdepth,depth)
            else:
                if depth>=20: raise ValueError(('unresolved',k,str(s),str(l),str(u)))
                mid=(l+u)/2; stack.extend([(l,mid,depth+1),(mid,u,depth+1)])
        s+=cap; ss+=cap*cap
    return dict(nodes=nodes,scalar_leaves=counts[0],coupled_leaves=counts[1],minima=[None if x is None else str(x) for x in minima],maxdepth=maxdepth)

def det3(a):
    return sum(a[0][j]*(a[1][(j+1)%3]*a[2][(j+2)%3]-a[1][(j+2)%3]*a[2][(j+1)%3]) for j in range(3))
def dot(a,b): return sum(x*y for x,y in zip(a,b))
def polar(rows):
    maximum=F(0); count=0; nonsingular=0
    for idx in combinations(range(len(rows)),3):
        a=[rows[i] for i in idx]; de=det3(a)
        if de==0: continue
        nonsingular+=1
        for signs in product([-F(1,2),F(1,2)],repeat=3):
            y=[det3([[signs[i] if j==col else a[i][j] for j in range(3)] for i in range(3)])/de for col in range(3)]
            assert [dot(row,y) for row in a]==list(signs)
            if all(abs(dot(row,y))<=F(1,2) for row in rows):
                count+=1; maximum=max(maximum,dot(y,y))
    assert nonsingular>0 and count>0
    return maximum,count,nonsingular

def main():
    caps={1:F(47,500),2:F(667,2000),3:F(139,250),4:F(19,25)}
    out={'rank_caps':{str(k):{'T':str(T),**cert(k,[T]*18)} for k,T in caps.items()}}
    T=F(64,125); Q=F(47,50)
    out['second_rank3']={'T':str(T),'split':str(Q),'small_top':cert(3,[Q]+[T]*17),'large_top':cert(3,[F(1)]+[T]*17,Q)}
    # Negative scalar control: a larger uniform cap is NOT certified by this proof.
    z=16*F(557,1000); h=F(6,7)+F(1,5)*16*F(557,1000)**2-F(2,9)*z
    negative=F(25,72)*(z-F(54,5))**2+min(h,F(0))**2/F(8,315)-R
    # The scalar minimizer may be at a different endpoint; require an actual negative control.
    vals=[]
    for j in range(19):
        z=j*F(557,1000); h=F(6,7)+F(1,5)*j*F(557,1000)**2-F(2,9)*z
        vals.append((F(25,72)*(z-F(54,5))**2+min(h,F(0))**2/F(8,315)-R,j))
    v,j=min(vals); assert v<0
    out['negative_scalar_control']={'T':'557/1000','filled':j,'margin':str(v)}
    raw=[(-364,52,31,369),(450,175,126,499),(1000,-1200,-9939,10061),(-4600,15600,3387,16613),(0,-7400,8631,11369)]
    rows=[[F(x,row[3]) for x in row[:3]] for row in raw]
    assert all(dot(row,row)==1 for row in rows)
    dots=[dot(x,y) for x,y in combinations(rows,2)]; assert max(dots)<=F(1,2)
    mx,n,ns=polar(rows); assert mx<caps[3]
    energy=2*sum(t**4-t*t/4 for t in dots)-F(5,2)
    out['rank3_example']={'vectors':raw,'max_dot':str(max(dots)),'polar_sq':str(mx),'active_vertices':n,'nonsingular_triples':ns,'energy_E_negative':energy<0}
    # Physical D5 lower bound replay and standard-coordinate projections.
    roots=[]
    for i,j in combinations(range(5),2):
        for a,b in product([-1,1],repeat=2):
            v=[0]*5;v[i]=a;v[j]=b;roots.append(v)
    assert len(roots)==40 and all(dot(v,v)==2 for v in roots) and all(dot(v,w)<=1 for v,w in combinations(roots,2))
    out['D5_known_lower_replay']={'points':len(roots),'pairs':780}
    print(json.dumps(out,indent=2,sort_keys=True))
if __name__=='__main__': main()
