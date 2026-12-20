import sympy as s
Kfield=s.QQ.algebraic_field(s.sqrt(5))
q=Kfield.convert
t=q((s.sqrt(5)-1)/2)
n=5
a={i:q(s.Rational(1,2)+s.Rational(i,4*n)) for i in range(1,n+1)}
c={i:1-a[i+1] for i in range(1,n)}
M=[q(1)]
for k in range(1,4):
    g=lambda j:t*a[n]**j+t**2*c[n-1]**j
    M.append(sum(q(s.binomial(k,j)*n**(k-j))*g(j)*M[j] for j in range(k))/(1-g(k)))
m,s2,s3=M[1:]
def solve(mat,vec):
    aug=[[q(x) for x in row]+[q(v)] for row,v in zip(mat,vec)]
    l=len(vec)
    for k in range(l):
        p=next(i for i in range(k,l) if aug[i][k]!=q(0))
        aug[k],aug[p]=aug[p],aug[k]
        d=aug[k][k];aug[k]=[x/d for x in aug[k]]
        for i in range(l):
            if i!=k:
                d=aug[i][k];aug[i]=[x-d*y for x,y in zip(aug[i],aug[k])]
    ans=[row[-1] for row in aug]
    assert all(sum(q(x)*y for x,y in zip(row,ans))==q(v) for row,v in zip(mat,vec))
    return ans
A,B=solve([[1-t**2*c[2],-t*c[3]],[-t**2*a[3],1-t*a[4]]],[3*c[4]*m,4*a[5]*m-c[4]*a[5]*s2])
P,Q,R,S,H,J=solve([
[1,0,-c[4],0,0,0],[0,1,0,-a[5],-a[4],0],[-t**2*c[2],-t*c[3],1,0,0,0],[-t**2*a[3],-t*a[4],0,1,0,0],[0,0,0,-c[4]*t,1,-c[3]*t**2],[0,0,0,-c[4],-c[3],1]],[n*A,n*B,3*c[4]*s2,4*a[5]*s2-c[4]*a[5]*s3,0,0])
C,D,E=solve([[1,-t**2*c[1],-t*c[2]],[-t*a[2],1,0],[0,-t**2*a[2],1-t*a[3]]],[2*c[3]*B,2*a[3]*A-c[2]*a[5]*P,3*a[4]*B-c[3]*a[5]*Q])
w1=t**4/sum(t**j for j in range(n))
wrap=w1*(-t*c[1]*C-c[2]*A)
f1=q(-1)/(1-t);f2=2*f1/(t-1);f3=(3*f2+(1+q(1)/t+q(1)/t**2)*wrap)/(t-1)
raw=f3+3*f2+f1+(q(2)/t+q(1)/t**2)*wrap
lo=s.Rational(2236067977499789,10**15);hi=lo+s.Rational(1,10**15)
assert lo**2<5<hi**2
def positive(v):
    p=s.expand(Kfield.to_sympy(v));b=p.coeff(s.sqrt(5));a=p-b*s.sqrt(5)
    return a+b*(lo if b>=0 else hi)>0
assert positive(-wrap)
assert positive(-raw-q(s.Rational(2029,500)**3))
assert positive(raw+q(s.Rational(4059,1000)**3))
baseline=3*f2/(t-1)+3*f2+f1
assert raw==baseline-3*wrap/(1-t)
assert positive(raw-baseline)
for name,v in [('m1',m),('m2',s2),('m3',s3),('A',A),('B',B),('P',P),('Q',Q),('R',R),('S',S),('H',H),('J',J),('C',C),('D',D),('E',E),('K',wrap),('tau_XD3',raw)]:
    expr=Kfield.to_sympy(v);print(name,expr,expr.evalf(15))
print('11 exact row identities; 4 rational sign bounds; 1 exact baseline relation')
