import json
S=1<<20000

def ln(a,b):
    p,q=a-b,a+b
    low=S*p//q; high=(S*p+q-1)//q
    L=U=0
    for j in range(1,50000,2):
        if high<=2: return L,U+4
        L+=2*low//j; U+=(2*high+j-1)//j
        low=low*p*p//(q*q); high=(high*p*p+q*q-1)//(q*q)
    raise RuntimeError('tail')

l2=ln(2,1); l3=ln(3,1)
assert 145*l2[0]*10000>10047*100*S # 1.45 ln2 > 1.0047
# 6(30.35+16.885 k)<25h, k<=1000(h+17)/4065+1
slope=25*4065*1000-6*16885*1000
intercept=6*(30350*4065+16885*(17000+4065))
assert slope>0 and slope*100000>intercept
assert 2*((100000+17)*1000//4065)+3>=40000

def pow_lt(a,i,b,j):
    # exact shortcut by disjoint bit intervals; fallback integer powers
    if i*a.bit_length()<=j*(b.bit_length()-1): return True
    return a**i<b**j

A,B=l3[0],l2[1]; pm,pn,qm,qn=0,1,1,0
prev=None; last=2; bands=0; fallbacks=0
while B:
    k,A,B=A//B,B,A%B
    p,q=k*pn+pm,k*qn+qm
    pm,pn,qm,qn=pn,p,qn,q
    dl=p*l2[0]-q*l3[1]; du=p*l2[1]-q*l3[0]
    assert dl>0 or du<0
    sig=1 if dl>0 else -1; delta=dl if sig==1 else -du
    if prev:
        pp,qq,ss,dd=prev
        assert ss==-sig and abs(pp*q-p*qq)==1
        if qq>=2:
            assert qq==last and q>qq
            assert pow_lt(2*q,6,qq,25)
            # delta^6 * qq^25 > (2 ln2_upper)^6; bit length test first
            if 6*(dd.bit_length()-1)+25*(qq.bit_length()-1)<6*(2*l2[1]).bit_length():
                fallbacks+=1; assert dd**6*qq**25>(2*l2[1])**6
            bands+=1;last=q
            if last>=2**9000: break
    prev=p,q,sig,delta
assert last>=2**9000
print(json.dumps(dict(scope='local exact arithmetic only',denominator_bands=bands,last_bits=last.bit_length(),height=9000,exact_fallbacks=fallbacks,tail_slope=slope,tail_margin=slope*100000-intercept)))
