// Exact BigInt rational arithmetic, Node.js; no dependencies.
function rationalChecks(){
 const F=(n,d=1)=>[BigInt(n),BigInt(d)], gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a,R=(n,d)=>{if(d<0n){n=-n;d=-d}const g=gcd(n,d);return[n/g,d/g]},add=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>R(a[0]*b[0],a[1]*b[1]),div=(a,b)=>R(a[0]*b[1],a[1]*b[0]),sq=a=>mul(a,a);
 const D=F(1,500),E=F(1,10000),S=add(F(1,4),D),m=sub(F(2,9),D);
 const checks={
 height_lower:sub(m,F(1,5)),
 eight_code_square:sub(F(8),sq(add(mul(F(7),S),F(1)))),
 outer_proj_norm:sub(F(9,25),F(5,14)),
 outer_resid_floor:sub(sub(F(1),sq(F(61,100))),sq(F(79,100))),
 outer_height_margin:sub(F(61,100),add(F(3,5),mul(F(2),E))),
 outer_radius_ratio:sub(F(159,100),F(121,100)),
 outer_dot_margin:sub(D,div(mul(F(9),E),F(9,14))),
 circle_gap:sub(mul(F(1,4),sub(F(1),sq(F(13,50)))),sub(F(13,50),F(1,25))),
 acute:sub(F(1,5),sq(F(13,50))),
 generic_same_side:sub(F(1),add(mul(F(10),D),F(1,5))),
 generic_sqrt:sub(F(1,25),mul(F(20),D)),
 diamond_center:sub(sq(F(317,1000)),div(F(1,8),sub(F(5,4),D))),
 diamond_proj_sq:sub(F(13,125),sq(add(F(317,1000),mul(F(2),D)))),
 diamond_collision:sub(sub(mul(F(2),sq(sub(F(1),mul(F(2),F(13,125))))),F(1)),S),
 pair_min_eig:sub(sub(F(1),F(13,50)),F(1,2)),
 pair_diff:sub(mul(F(16),sub(F(1),F(13,50))),F(8)),
 ideal_diff:sub(mul(F(4),sub(F(1),F(13,50))),mul(F(2),sq(F(6,5)))),
 pair_residual_floor:sub(sub(F(1),F(13,125)),sq(F(9,10))),
 S_length:sub(sq(F(213,100)),add(F(3),mul(F(6),S))),
 final_gap:sub(sub(F(2,3),mul(F(3,11),F(213,100))),mul(F(39),D))
 };
 for(const [k,v] of Object.entries(checks))if(k==='generic_sqrt'?v[0]!==0n:v[0]<=0n)throw Error(k);
 const rows=[[2,1,1],[10,8,3],[5,5,1],[7,8,1]],max=[0,0,1,3,5,7,9,11];let cutChecks=0;
 for(let k=0;k<8;k++){const B=k*(k-1)/2;for(const [c,a,b] of rows){if(c*max[k]>a*k+b*B)throw Error("cut");cutChecks++}}
 return {checks:Object.fromEntries(Object.entries(checks).map(([k,v])=>[k,v.join("/")])) ,cutChecks,rows,max};
}
console.log(JSON.stringify(rationalChecks(),null,2));
