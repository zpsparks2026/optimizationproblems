'use strict';
// Standalone exact verifier. No optimizer, private data, or numerical tolerance.
function verify(c){
 const ck=(x,m)=>{if(!x)throw Error(m)},D=10000,C=[-10000,-9950,-9900,-9700,-9500,-9000,-8700,-8624,-5000,-4900,0,4000,5000];
 ck(c.denominator===D&&c.budget===4096&&JSON.stringify(c.thresholds)===JSON.stringify(C),'unexpected specification');
 const edges=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]],patterns=[];
 // Integer checks of the projection and cycle obstructions, in units of D.
 const a=8624n,b=8700n,d=10000n;
 ck(9n*a*a>6n*d*d&&(a+b)*(a+b)>3n*d*d&&6n*a>3n*d&&8n*a>6n*d,'invalid geometric constants');
 function valid(labels){
  let adj=Array.from({length:4},()=>[]),strong=Array(4).fill(0);
  for(let k=0;k<6;k++)if(labels[k]){let [i,j]=edges[k];adj[i].push(j);adj[j].push(i);if(labels[k]===2){strong[i]++;strong[j]++}}
  if(adj.some((v,i)=>v.length>2||(strong[i]&&v.length!==1)))return false;
  let seen=new Set();
  for(let i=0;i<4;i++)if(!seen.has(i)){
   let todo=[i],n=0,e=0;seen.add(i);
   while(todo.length){let u=todo.pop();n++;e+=adj[u].length;for(let v of adj[u])if(!seen.has(v)){seen.add(v);todo.push(v)}}
   if(e!==2*(n-1))return false; // every component is a path, including isolated vertices
  }return true;
 }
 for(let k=0;k<729;k++){let v=[],n=k;for(let i=0;i<6;i++){v.push(n%3);n=Math.floor(n/3)}if(valid(v))patterns.push(v)}
 ck(patterns.length===49,'incorrect pattern count');
 // For each coordinate, the lower endpoint represents its initial flag class.
 // Each cut c in [l,h) introduces precisely one additional flag class,
 // represented by c+1/2 in integer-grid units. The original domain is continuous.
 function categories(l,h){
  ck(Number.isSafeInteger(l)&&Number.isSafeInteger(h)&&-D<=l&&l<=h&&h<=D/2,'bad interval');
  let n=[0n,0n,0n],reps=[2*l,...C.filter(t=>l<=t&&t<h).map(t=>2*t+1)];
  for(let x of reps)n[x<=-17400?2:x<=-17248?1:0]++;
  return n;
 }
 function counts(box){
  let n=box.map(([l,h])=>categories(l,h)),raw=n.reduce((p,v)=>p*(v[0]+v[1]+v[2]),1n);
  let surviving=patterns.reduce((s,v)=>s+v.reduce((p,t,i)=>p*n[i][t],1n),0n);
  return {raw,surviving};
 }
 let root=Array.from({length:6},()=>[-D,D/2]),r=counts(root),nodes=0,leaves=0,maxLeaf=0n,sum=0n,depth=0,emptyLeaves=0;
 function walk(box,t,level){
  ck(t&&typeof t==='object','missing tree node');nodes++;depth=Math.max(depth,level);
  if(t.leaf===true){
   let n=counts(box).surviving;ck(n<=4096n&&String(n)===t.states,'bad leaf count');leaves++;sum+=n;if(n>maxLeaf)maxLeaf=n;if(n===0n)emptyLeaves++;return;
  }
  let i=t.axis,k=t.at;ck(Number.isSafeInteger(i)&&0<=i&&i<6&&Number.isSafeInteger(k)&&box[i][0]<k&&k<box[i][1]&&t.left&&t.right,'bad split');
  let L=box.map(x=>x.slice()),R=box.map(x=>x.slice());L[i][1]=k;R[i][0]=k;walk(L,t.left,level+1);walk(R,t.right,level+1);
 }
 walk(root,c.tree,0);ck(nodes===2*leaves-1,'not a complete binary tree');
 const result={rootRaw:String(r.raw),rootSurviving:String(r.surviving),nodes,leaves,depth,maxLeaf:String(maxLeaf),leafSum:String(sum),emptyLeaves};
 for(let [k,v] of Object.entries(result))ck(c[k]===v,'summary mismatch: '+k);
 return result;
}
module.exports={verify};
if(require.main===module)console.log(JSON.stringify(verify(JSON.parse(require('fs').readFileSync(process.argv[2],'utf8'))),null,2));
