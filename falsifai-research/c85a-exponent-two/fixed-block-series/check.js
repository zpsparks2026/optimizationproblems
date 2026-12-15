const result = (function check(){
 const p=1009,mod=x=>((x%p)+p)%p, pow=(a,e)=>{let y=1;while(e){if(e%2)y=mod(y*a);a=mod(a*a);e=Math.floor(e/2)}return y},inv=a=>{if(!mod(a))throw Error("zero");return pow(mod(a),p-2)},div=(a,b)=>mod(a*inv(b)); let om=2;while(pow(om,3)!==1||om===1)om++;
 const rec=(a,s,t4,tau,omit=false)=>{const A=[a,mod(a*om),mod(a*om*om)],N=4,zero=()=>Array.from({length:3},()=>Array(3).fill(0)),B=[zero(),zero(),zero(),zero(),zero()];for(let j=1;j<3;j++){B[1][j][0]=1;B[1][0][j]=div(s*(A[0]-A[j]),2);B[3][0][j]=div(t4*(A[0]-A[j]),2)}const G=[zero()],L=[A];for(let j=0;j<3;j++)G[0][j][j]=1;for(let m=1;m<=N;m++){let Y=zero();for(let r=1;r<=m;r++)for(let i=0;i<3;i++)for(let j=0;j<3;j++)for(let k=0;k<3;k++)Y[i][j]=mod(Y[i][j]+B[r][i][k]*G[m-r][k][j]);L[m]=Y.map((row,i)=>row[i]);G[m]=zero();for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(i!==j){let val=Y[i][j];if(m>=3&&!omit)val=mod(val-tau*(m-2)*G[m-2][i][j]);for(let r=1;r<m;r++)val=mod(val-G[m-r][i][j]*L[r][j]);G[m][i][j]=div(val,A[j]-A[i]);}}return {A,L}};
 let formula=0,jet=0,negative=0,discrepancy=0;
 const eq=(a,b)=>{if(mod(a-b)!==0)throw Error(`mismatch ${a} ${b}`)};
 for(let a=1;a<=24;a++)for(let s=-8;s<=8;s++)for(let n=4;n<=32;n++){
   const tau=inv(n),t4=mod(a+2*s+n),{A,L}=rec(a,s,t4,tau),no=rec(a,s,0,tau),wrong=rec(a,s,t4,tau,true); 
   eq(L[2][0],s);eq(L[4][0],t4-div(s*s+tau*s,2*a));formula+=2;
   for(let y=1;y<3;y++){const g=mod(A[y]-a),h=mod(A[y]-A[3-y]);eq(L[2][y],div(-s,2));eq(L[4][y],div(-t4,2)+div(-s*s+s*tau,2*g)+div(s*s,4*h));formula+=2;}
   for(let y=0;y<3;y++){eq(L[1][y],0);eq(L[3][y],0);eq(L[2][y],no.L[2][y]);eq(L[4][y]-no.L[4][y],y===0?t4:div(-t4,2));jet+=4;}
   if(s!==0){if(L[4][0]===wrong.L[4][0])throw Error("negative accepted");negative++}
 }
 for(let a=1;a<=24;a++)for(let n=4;n<=32;n++)for(let j=1;j<3;j++){
   let tau=inv(n), c=div(a,pow(om,j)),v=rec(a,-2,0,tau),w=rec(c,2,0,tau),h=mod(a-w.A[3-j]);
   eq(v.L[4][0]-w.L[4][j],div(-3+tau,h));
   v=rec(c,-2,0,tau);w=rec(a,2,0,tau);
   eq(v.L[4][j]-w.L[4][0],div(3+tau,h));discrepancy+=2;
 }
 let scalar=0;for(let n=4;n<=512;n++){if(!(12*(3*n-1)>=33*n))throw Error("lower bound");scalar++;}
 return {field:p,primitiveCubeRoot:om,formula,jet,negative,discrepancy,scalar,scope:"finite algebraic controls, not native execution or full operator transfer"};
})();
console.log(JSON.stringify(result,null,2));
