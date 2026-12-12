# Independent Fraction arithmetic replay of the primary margins (Python 3 standard library).
from fractions import Fraction as F
D=F(1,500);E=F(1,10000);S=F(1,4)+D;m=F(2,9)-D
checks={
'height_lower':m-F(1,5),
'eight_code_square':F(8)-(7*S+1)**2,
'outer_proj_norm':F(9,25)-F(5,14),
'outer_resid_floor':1-F(61,100)**2-F(79,100)**2,
'outer_dot_margin':D-9*E/F(9,14),
'circle_gap':F(1,4)*(1-F(13,50)**2)-(F(13,50)-F(1,25)),
'acute':F(1,5)-F(13,50)**2,
'generic_same_side':1-(10*D+F(1,5)),
'generic_sqrt':F(1,25)-20*D,
'diamond_center':F(317,1000)**2-F(1,8)/(F(5,4)-D),
'diamond_proj_sq':F(13,125)-(F(317,1000)+2*D)**2,
'diamond_collision':2*(1-2*F(13,125))**2-1-S,
'pair_min_eig':1-F(13,50)-F(1,2),
'pair_diff':16*(1-F(13,50))-8,
'ideal_diff':4*(1-F(13,50))-2*F(6,5)**2,
'pair_residual_floor':1-F(13,125)-F(9,10)**2,
'S_length':F(213,100)**2-(3+6*S),
'final_gap':F(2,3)-F(3,11)*F(213,100)-39*D,
}
for k,v in checks.items(): print(k,v,float(v));assert v>=0
assert checks['final_gap']>0
