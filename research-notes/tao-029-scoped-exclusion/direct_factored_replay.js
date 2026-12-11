function direct(w,name){
 const N=BigInt(w.N),d=BigInt(w.den),W=BigInt(w.weights_den),I=[0,1,2,3],E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
 const abs=x=>x<0n?-x:x,gcd=(a,b)=>b?gcd(b,a%b):abs(a),rat=(a,b)=>{let g=gcd(a,b);return `${a/g}/${b/g}`};
 const assert=(x,m)=>{if(!x)throw Error(m)};
 function perms(A){if(!A.length)return [[]];return A.flatMap((a,i)=>perms(A.filter((_,j)=>j!==i)).map(p=>[a,...p]))}
 const ps=perms(I).map(p=>[p,BigInt((-1)**p.reduce((s,v,i)=>s+p.slice(i+1).filter(t=>t<v).length,0))]);
 function det4(G){return ps.reduce((s,[p,sign])=>s+sign*I.reduce((v,i)=>v*G[i][p[i]],1n),0n)}
 function det3(a,b,c){return d**3n+2n*a*b*c-d*(a*a+b*b+c*c)}
 const expr=name==="L48"?[
  ["lower",3,(s,t,u)=>-4n*d**3n-53n*s*d*d+403n*t*d-124n*s*s*d+1000n*u,"-64177534819024627276881/1677721600000000000000"],
  ["upper",1,(s,t,u)=>9n*d+10n*s,"-378782295752009583989/26214400000000000000"]
 ]:[
  ["lower",3,(s,t,u)=>3n*d**3n+50n*s*d*d+3n*t*d+100n*s*s*d+49n*s**3n,"-7534823781220598389317127/429496729600000000000000"],
  ["upper",2,(s,t,u)=>34n*d*d+100n*s*d+67n*s*s,"-166805377122866194134311/6710886400000000000000"]
 ];
 let totals=expr.map(()=>0n),anchors=expr.map(()=>0n),checks=0,weights=0n;
 for(const row of w.support){let weight=BigInt(row[6]);assert(weight>0n,"weights");weights+=weight;let G=I.map(i=>I.map(j=>i===j?d:0n));E.forEach(([i,j],k)=>G[i][j]=G[j][i]=BigInt(row[k]));let g4=det4(G);assert(g4>=0n,"g4");
 for(let j=0;j<4;j++){let A=I.filter(i=>i!==j),a=G[A[0]][A[1]],b=G[A[0]][A[2]],c=G[A[1]][A[2]],g3=det3(a,b,c),s=a+b+c,t=a*b+a*c+b*c,u=a*b*c,h=(d-2n*a)*(d-2n*b)*(d-2n*c);assert(g3>=0n&&h>=0n,"domain");
 expr.forEach(([side,D,p],i)=>{let z=h*p(s,t,u)**2n;let gap=side==="lower"?100n*(N-3n)*g4-1339n*d*g3:2101n*d*g3-100n*(N-3n)*g4;totals[i]+=weight*z*gap;anchors[i]+=weight*z*g3;checks++})
 }}
 assert(weights===W,"normalization");
 let results=expr.map(([side,D,p,expected],i)=>{let result=rat(totals[i],100n*d**BigInt(7+2*D)*W);assert(result===expected&&totals[i]<0n,"independent exact gap");return {side,degree:3+2*D,exact_gap:result,exact_conditional_gap:rat(totals[i],100n*d*anchors[i])}});
 return {checks,results};
}
function control(){
 const I=[0,1,2,3,4],D5=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(let a of [-1n,1n])for(let b of [-1n,1n])D5.push(I.map(k=>k===i?a:k===j?b:0n));
 const dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0n);
 const det=A=>!A.length?1n:A.length===1?A[0][0]:A[0].reduce((s,v,j)=>s+(j%2?-1n:1n)*v*det(A.slice(1).map(r=>r.filter((_,i)=>i!==j))),0n);
 const gram=A=>det(A.map(i=>A.map(j=>dot(D5[i],D5[j]))));
 let a=0,b=0,checks=0;
 outer:for(let i=0;i<40;i++)for(let j=i+1;j<40;j++)for(let k=j+1;k<40;k++){let S=[i,j,k],g3=gram(S),g4=0n;for(let l=0;l<40;l++)if(!S.includes(l))g4+=gram(S.concat(l));if(g4!==32n*g3)throw Error("D5 projection identity");if(g3){a++;if(100n*g4<1339n*2n*g3||100n*g4>2101n*2n*g3)throw Error("D5 localizer control")}else b++;checks++;if(checks===200)break outer}
 return {actual_D5_anchor_checks:checks,independent:a,dependent:b};
}
if(require.main===module){const fs=require('fs');console.log(JSON.stringify({L48:direct(JSON.parse(fs.readFileSync(process.argv[2],'utf8')),'L48'),L49:direct(JSON.parse(fs.readFileSync(process.argv[3],'utf8')),'L49'),D5:control()},null,2));}
module.exports={direct,control};
