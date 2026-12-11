# Supplementary local exact arithmetic, NOT native verification.
# For each k, d = lcm(1,...,2k+3); bit_length d gives a strict upper log2 bound.
# log2(125)>6965/1000; log2(16206)<13985/1000; 1540<2^11, 40320000<2^26.
# Hence h+12+bit_length(d) <=6965*k/1000 and (26+bit_length(d)+13985*k/1000)*6 <=25*h suffice.
import json
K=26000
powers=[0]*(2*K+4)
composite=bytearray(len(powers))
for p in range(2,len(powers)):
    if composite[p]: continue
    composite[2*p::p]=b'\x01'*len(composite[2*p::p])
    a=p
    while a<len(powers):
        powers[a]=p
        a*=p
d=1
last=1
bands=[]
gaps=[]
covered=5120
all_intervals=[]
assert 125**1000>2**6965 and 16206**1000<2**13985
for k in range(1,K+1):
    for j in range(last+1,2*k+4):
        if powers[j]: d*=powers[j]
    last=2*k+3
    bits=d.bit_length()
    lo=(6*(26000+1000*bits+13985*k)+24999)//25000
    hi=(6965*k-12000-1000*bits)//1000
    if lo<=hi and hi>=5120: all_intervals.append((lo,hi,k,bits))
# merge arbitrary order, preserving any gaps
for lo,hi,k,bits in sorted(all_intervals):
    if hi<covered: continue
    if lo>covered: gaps.append((covered,lo-1)); covered=lo
    bands.append((covered,hi,k,bits)); covered=hi+1
    if covered>=100000: break
print(json.dumps(dict(scope="local conservative integer tiling only",target="25/6",start=5120,goal=100000,last=covered-1,gaps=gaps,used=len(bands),first=bands[:3],last_bands=bands[-3:])))
