from fractions import Fraction as F
import json
k,A,B,M,K,r,L,q=F(8,25),F(41,50),F(9,50),F(11),F(35),F(909,1000),F(97,50),F(43,20)
assert A==F(1,2)+k and B==1-A
def terminal_psd(r):
    return r*r>=A and r*r>=B*B and (r*r-A)*(r*r-B*B)>=A*B**3
assert terminal_psd(r)
assert not terminal_psd(F(908,1000))
assert L*L*B>A*A
assert L-2*A*M*k*k==F(2897,31250)>0
margin=k/2-(L+A*M*(F(1,2)-k*k))/K
assert margin==F(4603,2187500)>F(1,5000)
assert M*(1-r)-1==F(1,1000)>M/F(15000)
assert k/2-(L+A*M*(F(1,2)-k*k))/34<0
assert M*(1-F(91,100))-1<0
rows=0
for n in range(3,501):
    den=50*n; h=16
    for i in range(2,n+1):
        a=25*n+16*i; b=den-a; c=b-h if i<n else 0
        frob=a*a+b*b+(a*c if i<n else 0)+((a-h)*b if i>2 else 0)
        assert frob<=den*(den-h)
        if 2<i<n: assert frob==den*(den-h)
        assert a*a+a*c<=a*den
        if i<n:
            an=a+h
            assert a*an*B.numerator<=A.numerator*A.numerator*c*n
            x=F(i,n)
            assert F(a*c,den*den)<=(F(1,2)-k*k*x*x)**2
            f=L*x+A*M*(F(1,2)-k*k*x*x)
            assert f<=L+A*M*(F(1,2)-k*k)
        rows+=1
assert M+M/(9*K)+A*M*M/(6*K)<12
assert F(1,3)-F(1,18)+F(1,81)<k
assert 16*7*F(3,8)**6+44*7*F(1,2)**34<F(1,2)
assert F(3,8)*F(8,7)<F(1,2) and F(1,4)*F(8,7)<F(1,2)
assert F(9,2)*K+(1+F(17,2)*M)/7+(1+4*M)*M/(49*K)<172
assert 172*F(800,69)**2<23122 and 172*F(900,69)**2<29263
assert sum(2*F(1,3)**(2*j+1)/(2*j+1) for j in range(3))>F(69,100)
z=(q-1)/(q+1); t=2*k
lo=sum(2*z**(2*j+1)/(2*j+1)+t**(2*j+1)/((2*j+1)*(2*j+2)) for j in range(10))
assert lo>F(1111,1000)
assert q*q+1<F(2372,1000)**2
upper=K*q*F(2372,1000)/F(1111,1000)**2
assert upper<145 and upper>144
assert q**4*A/B<4**4
for n in range(3,501):
    eta=F(1,5000*n); R=1+eta/2
    assert R*(1-eta)<1
    assert 1+10000*n*(R-1)==2
print(json.dumps({'rows':rows,'radius_grid':498,'terminal_psd_determinant':str((r*r-A)*(r*r-B*B)-A*B**3),'nonterminal_margin':str(margin),'rational_asymptotic_upper':str(upper),'negative_controls':4,'scope':'exact scalar checks; not native or kernel'},indent=2))
