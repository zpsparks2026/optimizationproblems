from fractions import Fraction as F
G=[[F(1),-F(7,8),-F(1,4)],[-F(7,8),F(1),F(1,8)],[-F(1,4),F(1,8),F(1)]]
J=[[F(14,3),F(4),F(2,3)],[F(4),F(40,9),F(4,9)],[F(2,3),F(4,9),F(10,9)]]
h=F(9,20); e=F(1,11000); t=(-h,h,-h)
def mul(A,x):return [sum(a*b for a,b in zip(row,x)) for row in A]
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def off(w):return sum(abs(a*b) for i,a in enumerate(w) for j,b in enumerate(w) if i!=j)
assert all(mul(G,[J[i][j] for i in range(3)])==[int(i==j) for i in range(3)] for j in range(3))
det=sum(G[0][i]*(G[1][(i+1)%3]*G[2][(i+2)%3]-G[1][(i+2)%3]*G[2][(i+1)%3]) for i in range(3));assert det==F(27,128)
z=mul(J,t);assert z==[-F(3,5),0,-F(3,5)];q=dot(t,z);assert q==F(27,50)
L=max(sum(map(abs,r)) for r in J);assert L==F(28,3)
assert -z[0]-J[0][1]/20==F(2,5) and -z[2]-J[2][1]/20==F(26,45)
assert 2*e*L<1
err=F(9,4)*2*e*L*L/(1-2*e*L);gap=q-err-F(1,2);assert err==F(147,4118) and gap==F(443,102950)>0
assert q-(1-q)/2==F(31,100)<F(1,2)
wa=(-9,14,-31);target=(-F(3,8),F(1,2),-F(3,4));M=dot(wa,target)-e*sum(map(abs,wa));U=dot(wa,mul(G,wa))+e*off(wa);assert M>0 and 4*M*M-3*U==F(26900853541,30250000)>0
H=[[F(1),-F(7,8),-F(3,8),-F(1,4)],[-F(7,8),F(1),F(1,2),F(1,8)],[-F(3,8),F(1,2),F(1),-F(3,4)],[-F(1,4),F(1,8),-F(3,4),F(1)]]
w=(-120,98,-252,-274);m=dot(w,(-h,h,F(1,2),-h));u=dot(w,mul(H,w))+e*off(w);assert m>0 and m*m-u==F(3601,1375)>0
e2=F(1,9000);assert q-F(9,4)*2*e2*L*L/(1-2*e2*L)<=F(1,2)
print("Exact Case I arithmetic verified; projected gap =",gap)
