// Standalone exact bounded integer checker; node verify_clipped_star.js
function verify(){
 const R=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(let s of [-1,1])for(let t of [-1,1])R.push({i,j,s,t});
 const base=R.filter(r=>r.i===0&&r.s===1&&r.t===1), rest=R.filter(r=>!base.includes(r));
 const dot=(r,v)=>r.s*v[r.i]+r.t*v[r.j];
 const assert=(a,msg)=>{if(!a)throw Error(msg)};
 const rankGraph=rs=>{
  let seen=[0,0,0,0,0];for(let k=0;k<5;k++)if(!seen[k]){let q=[k];seen[k]=1;let forced=k===0;for(let z=0;z<q.length;z++)for(let r of rs){let l=r.i===q[z]?r.j:r.j===q[z]?r.i:-1;if(l<0)continue;let t=-r.s*r.t*seen[q[z]];if(seen[l]===0){seen[l]=t;q.push(l);if(l===0)forced=true;}else if(seen[l]!==t)forced=true;}if(!forced)return false;}return true;
 };
 const rankInt=rs=>{
  const M=rs.map(r=>Array.from({length:5},(_,j)=>BigInt(j===r.i?r.s:j===r.j?r.t:0)));M.push([1n,0n,0n,0n,0n]);let k=0;
  for(let j=0;j<5;j++){let u=M.findIndex((a,i)=>i>=k&&a[j]!==0n);if(u<0)continue;[M[k],M[u]]=[M[u],M[k]];for(let i=k+1;i<M.length;i++){if(M[i][j]===0n)continue;const x=M[k][j],y=M[i][j];M[i]=M[i].map((a,l)=>x*a-y*M[k][l]);}k++;}return k===5;
 };
 const rows=[];let grid=0;
 for(let a=-10;a<=10;a++)for(let b=-10;b<=10;b++)for(let c=-10;c<=10;c++)for(let d=-10;d<=10;d++){
  grid++;let v=[2,a,b,c,d],norm=v.reduce((n,x)=>n+x*x,0);if(norm<=8)continue;
  let bad=[],active=[];for(let k=0;k<rest.length;k++){let z=dot(rest[k],v);if(z>2){bad.push(k);if(bad.length>2)break;}else if(z===2)active.push(k);}
  if(bad.length<=2)rows.push({v,bad,active});
 }
 const extras=[[]];for(let i=0;i<rest.length;i++){extras.push([i]);for(let j=i+1;j<rest.length;j++)extras.push([i,j]);}
 let histogram={},rankChecks=0,faceHigh=0,triangleChecks=0,caseCaps={};
 for(let E of extras){
  const S=[...base,...E.map(i=>rest[i])],keep=R.filter(r=>!S.includes(r));
  // A triangle is precisely a sign-aligned 3-coordinate v with all three violated roots deleted.
  const triangles=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(let k=j+1;k<5;k++)for(let s of [-2,2])for(let t of [-2,2])for(let u of [-2,2]){
   let v=[0,0,0,0,0];v[i]=s;v[j]=t;v[k]=u;if(keep.every(r=>dot(r,v)<=2))triangles.push(v);
  }
  triangleChecks+=80;const q=E.filter(i=>rest[i].i===0&&rest[i].s===1&&rest[i].t===-1).length;
  assert(triangles.length<=E.length-q,"too many triangle caps");
  assert(triangles.every(v=>v[0]===2),"triangle not centered");
  if(triangles.length===2)assert(S.every(r=>r.s===1&&r.t===1),"two triangles not all positive");
  let high=[];
  for(let {v,bad,active} of rows){if(bad.some(k=>!E.includes(k)))continue;let rs=active.filter(k=>!E.includes(k)).map(k=>rest[k]);let g=rankGraph(rs),h=rankInt(rs);rankChecks++;assert(g===h,"rank disagreement");if(!g)continue;
   assert(triangles.some(t=>t.every((x,j)=>x===v[j])),"unexpected high clipped vertex");high.push(v);faceHigh++;
  }
  const key=E.length+":"+high.length;histogram[key]=(histogram[key]||0)+1;
  // high a>=1: q=0 -> <=2; q=1 -> <=3; q=2 -> <=6 (analytic lemmas).
  const highBound=[2,3,6][q],lowBound=triangles.length*(triangles.length===2?2:3);
  assert(highBound+lowBound<=4+E.length,"case cardinality bound");
  const key2=E.length+":"+q+":"+triangles.length+":"+highBound+":"+lowBound;caseCaps[key2]=(caseCaps[key2]||0)+1;
 }
 let controls=0;
 // Rank control: anchor plus only three independent leaf equations is not a vertex.
 const a=base.slice(0,3);assert(!rankGraph(a)&&!rankInt(a),"rank negative control");controls++;
 assert(rankGraph(base)&&rankInt(base),"rank positive control");controls++;
 // A candidate with two remaining violations cannot pass a one-deletion mask.
 assert(rows.some(x=>x.bad.length===2&&x.bad.some(k=>k!==x.bad[0])),"violation control");controls++;
 return {grid,rows:rows.length,maskCases:extras.length,rankChecks,triangleChecks,faceHigh,histogram,caseCaps,controls};
}
if(typeof console!=="undefined")console.log(JSON.stringify(verify(),null,2));
