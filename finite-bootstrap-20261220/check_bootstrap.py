from fractions import Fraction as F
z=F(5576081,2500000)
M=F(716596765850049900770748524633694975925284985314266564383913132517866167750575829,448225665566085632908982938764284107920865808310236671377408000000000000000000000000000)
d=F(1,10**6); a=F(10,19); c=1+d/36
assert M>d>0 and 1<2<z<3 and 9>2**3
assert 2/z>F(81,100) and F(15,36)<F(1,2) and 0<c*a<1
x=F(2); count=0
while x<z:
    y=c*(z-a*(z-x))
    assert y>x
    count+=1
    assert y==(c*a)**count*2+c*(1-a)*z*(1-(c*a)**count)/(1-c*a)
    x=min(z,y)
    assert count<100
assert count==23 and y>z and x==z
assert z-a*(z-2)<z
assert not 1/z>F(81,100)
assert not F(19,36)<F(1,2)
assert not M>F(2,10**6)
print(count, 'strict rational updates; four controls pass')
