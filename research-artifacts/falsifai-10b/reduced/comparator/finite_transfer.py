from fractions import Fraction as F
L=F(350239,250000)
d=F(271512702737487044614303,13536369708499687500000000000000000)
e=F(3707,5000)
n=10**11
M=10**12
eta=F(n,2*M*M)
B=(1+e)*(1-F(1,4*n))*(1-eta)-e
slack=B-L*(1/L-d)
assert slack==F(117046712532579643695036323,4947065640000000000000000000000000000)>0
assert F("1.400951")-L==F(-1,200000)
assert F("1.400960")-L==F(1,250000)
print("Conditional finite transfer slack:",slack)
