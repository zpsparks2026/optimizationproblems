function verify(){
 const edges=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]], thr=[600,650,700,720,730], reps=[0,-601,-651,-701,-721,-731];
 function perm(a){if(a.length===0)return [[]];return a.flatMap((x,i)=>perm(a.filter((_,j)=>i!==j)).map(y=>[x,...y]));}
 const ps=perm([0,1,2,3]),ei=(i,j)=>edges.findIndex(e=>e[0]===Math.min(i,j)&&e[1]===Math.max(i,j)), ep=ps.map(p=>edges.map(([i,j])=>ei(p[i],p[j])));
 const canon=a=>ep.map(p=>p.map(i=>a[i]).join("")).sort()[0], cat=x=>thr.filter(t=>x< -t).length;
 const triples=[[0,1,3],[0,2,4],[1,2,5],[3,4,5]], valid=c=>triples.every(t=>!t.every(i=>c[i]>0));
 function det(A){if(A.length===0)return 1n;return A[0].reduce((s,a,i)=>s+(i%2?-1n:1n)*a*det(A.slice(1).map(r=>r.filter((_,j)=>j!==i))),0n);}
 const minor=(a,mask,shift)=>{let I=[0,1,2,3].filter(i=>mask&(1<<i));return det(I.map(i=>I.map(j=>BigInt(i===j?1000-shift:a[ei(i,j)]))));};
 let all=new Set(),classes=new Map(),labeled=0,counts=[0,0,0,0,0];
 for(let i=0;i<46656;i++){let n=i,c=[];for(let k=0;k<6;k++){c.push(n%6);n=Math.floor(n/6)}let key=canon(c);all.add(key);if(valid(c)){labeled++;classes.set(key,[...key].map(Number));}}
 let checks=0,shiftChecks=0,permutationChecks=0,minDet=null,got=new Set(),result=[];
 for(let [key,c] of [...classes.entries()].sort()){
  counts[c.filter(x=>x!==0).length]++;
  let s=null;
  for(let mask=0;mask<8;mask++){let t=[0,mask&1,(mask>>1)&1,(mask>>2)&1];if(edges.every(([i,j],k)=>!c[k]||t[i]!==t[j])){s=t;break;}}
  if(!s)throw Error("not bipartite");
  let a=edges.map(([i,j],k)=>c[k]?reps[c[k]]:s[i]===s[j]?500:-600);
  if(a.map(cat).join("")!==key)throw Error("category mismatch");
  for(let m=1;m<16;m++){if(minor(a,m,0)<0n)throw Error("bad Gram");checks++;if(minor(a,m,38)<0n)throw Error("bad shifted Gram");shiftChecks++;}
  let d=minor(a,15,0);if(minDet===null||d<minDet)minDet=d;
  for(let p of ep){let cc=p.map(i=>cat(a[i]));if(!valid(cc)||canon(cc)!==key)throw Error("permutation");got.add(cc.join(""));permutationChecks++;}
  result.push({category:c,gram_thousandths:a});
 }
 if(got.size!==labeled||labeled!==4281||classes.size!==266||all.size!==2451||counts.join(",")!=="1,5,30,110,120")throw Error("coverage");
 // General Schur complement box maxima, scaled by 32; k entries of 3/4 and 3-k of 1/2.
 let schur=[];for(let k=0;k<=3;k++){let a=k*9+(3-k)*4,b=k*3+(3-k)*2;let n=4*a-b*b;if(n>=32)throw Error("Schur");schur.push(n)}
 if(schur.join(",")!=="12,19,24,27")throw Error("Schur arithmetic");
 if(valid([1,1,0,1,0,0]))throw Error("triangle control");
 let boundaries=0;for(let i=0;i<thr.length;i++){if(cat(-thr[i]-1)!==i+1||cat(-thr[i])!==i||cat(-thr[i]+1)!==i)throw Error("boundary");boundaries+=3}
 return {all_labelled:46656,all_unlabelled:all.size,triangle_free_labelled:labeled,triangle_free_unlabelled:classes.size,by_edges:counts,principal_minor_checks:checks,shifted_minor_checks:shiftChecks,permutation_checks:permutationChecks,strict_boundary_checks:boundaries,min_det_integer_gram:minDet.toString(),schur_scaled_by_32:schur,witnesses:result};
}
console.log(JSON.stringify(verify(),null,2));
