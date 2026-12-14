// Integer verification of transport forest, signed quadratic products and norm certificates.
function run(){
 let cases=0,edges=0,diag=0,norm=0,neg=0,caterpillar=0,spineChecks=0,sharpness=0;
 function verify(a,x,es){
  let d=x.length,M=Math.max(...x.map(Math.abs)),D=Math.max(...a)-Math.min(...a);
  let par=Array.from({length:d},(_,i)=>i),find=i=>par[i]===i?i:(par[i]=find(par[i]));
  let q=Array(d).fill(0),s=Array(d).fill(0);
  for(let [p,n,f] of es){
   if(!(f>0&&x[p]>0&&x[n]<0&&a[p]!==a[n]))return false;
   if(find(p)===find(n))return false;par[find(p)]=find(n);
   let prod=f*(a[p]-a[n]),w=Math.abs(prod);
   if(prod%(a[p]-a[n])!==0||prod%(a[n]-a[p])!==0)return false;
   q[p]+=prod/(a[p]-a[n]);q[n]+=prod/(a[n]-a[p]);s[p]+=w;s[n]+=w;
  }
  return q.every((v,i)=>v===x[i])&&s.every(v=>v<=M*D);
 }
 function isCaterpillar(d,es){
  let adj=Array.from({length:d},()=>[]);
  for(let [p,n,f] of es){adj[p].push(n);adj[n].push(p)}
  return adj.every(ns=>ns.filter(i=>adj[i].length>1).length<=2)
 }
 function test(x){
  let d=x.length,a=Array.from({length:d},(_,i)=>(i%2?d-i:-i));
  let M=Math.max(...x.map(Math.abs)),D=Math.max(...a)-Math.min(...a);
  let pos=[],minus=[];for(let i=0;i<d;i++){if(x[i]>0)pos.push([i,x[i]]);if(x[i]<0)minus.push([i,-x[i]])}
  let i=0,j=0,es=[];while(i<pos.length&&j<minus.length){let f=Math.min(pos[i][1],minus[j][1]);es.push([pos[i][0],minus[j][0],f]);pos[i][1]-=f;minus[j][1]-=f;if(!pos[i][1])i++;if(!minus[j][1])j++}
  if(i!==pos.length||j!==minus.length||!verify(a,x,es))throw Error("transport");
  if(!isCaterpillar(d,es))throw Error("not caterpillar");
  caterpillar++;
  let adj=Array.from({length:d},()=>[]);
  for(let [p,n,f] of es){let w=f*Math.abs(a[p]-a[n]);adj[p].push([n,w]);adj[n].push([p,w])}
  let W=M*D;
  for(let v=0;v<d;v++){
   if(adj[v].length<=1)continue;
   let spine=adj[v].filter(([j,w])=>adj[j].length>1);
   let s=spine.reduce((sum,[j,w])=>sum+w,0),total=adj[v].reduce((sum,[j,w])=>sum+w,0);
   if(spine.length>2||s>W||total>W||4*W*s>(W+s)**2)throw Error("spine estimate");
   spineChecks++;
  }
  cases++;edges+=es.length;diag+=d;norm+=2*d;
  if(es.length){let bad=es.map(e=>e.slice());bad[0][2]++;if(verify(a,x,bad))throw Error("bad flow accepted");neg++}
 }
 for(let d=2;d<=7;d++){
  let x=Array(d).fill(0);
  function rec(i,s){if(i===d-1){if(Math.abs(s)<=2){x[i]=-s;test(x)}return;}for(let k=-2;k<=2;k++){x[i]=k;rec(i+1,s+k)}}
  rec(0,0)
 }
 // Exact valid marginals but cyclic support: must fail forest certificate.
 if(verify([0,1,2,3],[2,2,-2,-2],[[0,2,1],[0,3,1],[1,2,1],[1,3,1]]))throw Error("cycle accepted");neg++;
 if(isCaterpillar(7,[[0,1,1],[0,2,1],[0,3,1],[1,4,1],[2,5,1],[3,6,1]]))throw Error("noncaterpillar accepted");neg++;
 for(let L=1;L<=1000;L++){if(!(L*L<(L+1)*(L+1)&& (L+1)-L===1))throw Error("path quotient");sharpness++}
 return {cases,edges,diagonal_checks:diag,squared_row_column_checks:norm,caterpillar_cases:caterpillar,spine_scalar_checks:spineChecks,path_sharpness_checks:sharpness,negative_controls:neg,scope:"integer finite checks only; not native or kernel validation"};
}
console.log(JSON.stringify(run(),null,2));
