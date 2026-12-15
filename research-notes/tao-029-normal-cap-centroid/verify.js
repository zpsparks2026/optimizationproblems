const D=60;let algebra=0,transfer=0,accepted=0,rejected=0,positive=0;
for(let A=0;A<=D;A++)for(let T=0;T<=A;T++){
 if(2*A*T<=D*D)continue;
 const dt=2*A*A-4*A*T+4*T*T-D*D;
 for(let B=T;B<=D;B++){
 const db=2*A*A-4*A*B+4*B*B-D*D;
 if(db-dt!==4*(B-T)*(B+T-A))throw Error("monotonic identity");
 if(B>T&&db<=dt)throw Error("strict monotonicity");
 transfer++;
 for(let n=1;n<=8;n++){
 const lhs=n*(2*A*B-D*D)**2, rhs=2*(D*D-A*A)*((n+1)*D*D-2*n*B*B);
 const expanded=n*db<=2*(D*D-A*A);
 if((lhs<=rhs)!==expanded)throw Error("centroid equivalence");
 if(expanded){accepted++;if(dt>0&&n*dt>2*(D*D-A*A))throw Error("weak transfer");if(B>T&&dt>0&&n*dt>=2*(D*D-A*A))throw Error("strict transfer");}
 else rejected++;
 algebra++;
 } if(dt>0)positive++;
 }
}
const cases=[[19,20,2,3,49,50],[9,10,3,5,199,200],[5,6,6,11,999,1000]];let certificates=0;
for(const [l,L,t,T,a,A] of cases){
 if(2*l*t*t>=(3*l-2*L)*T*T)throw Error("threshold transfer");
 if(2*a*t<=A*T)throw Error("positive left");
 if(4*a*a*T*T-4*a*t*A*T+4*t*t*A*A-3*A*A*T*T<=0)throw Error("pair cut");certificates++;
}
const vectors=[];for(let i=0;i<=4;i++)for(let j=0;j<=4;j++)for(let k=0;k<=4;k++)for(let l=0;l<=4;l++){
 const v=[i,j,k,l],s=v.reduce((a,b)=>a+b*b,0);if(s<=32)vectors.push({v,s});
}
let supportChecks=0,dominant=0,nondominant=0;
for(const {v:r,s} of vectors){if(s>=32)continue;const m=Math.max(...r);if(2*m*m>s)dominant++;else nondominant++;
 for(const {v:q} of vectors){const dot=r.reduce((a,b,i)=>a+b*q[i],0);
 if(2*m*m<=s){if(dot*dot>32*s)throw Error("unclipped support");}
 else if(dot>4*m&&(dot-4*m)**2>16*(s-m*m))throw Error("clipped support");
 supportChecks++;
 }}
// Boundary x=(-1/3,0,0,0,2sqrt(2)/3), y=(1/2,±1/2,0,0,1/sqrt(2)).
if(1+8!==9||1+1+2!==4||-1+4!==3||1-1+2!==2)throw Error("exact boundary dot or norm");
if(2*2!==4)throw Error("centroid ratio");
// Negative control: lower heights a=97/100,t=2/3 do not imply no other cap point.
if(4*97*97*9-4*97*2*100*3+4*4*100*100-3*100*100*9>=0)throw Error("negative cut control");
if(!accepted||!rejected||!dominant||!nondominant)throw Error("missing regression branches");
console.log(JSON.stringify({denominator:D,algebra,transfer,accepted,rejected,positive,certificates,supportGridDenominator:8,supportChecks,dominant,nondominant,boundaryControls:4,negativeControls:1}));
