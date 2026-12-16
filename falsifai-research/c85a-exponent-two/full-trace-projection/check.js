function checker(){
 const p=1009, mod=x=>((x%p)+p)%p, inv=x=>{x=mod(x);if(!x)throw Error("zero");let y=1;for(let i=0;i<p-2;i++)y=mod(y*x);return y;};
 const assert=(x,msg)=>{if(!x)throw Error(msg);};
 const out={graph_cases:0,orthonormal_vectors:0,gram_entries:0,commutator_entries:0,trace_checks:0,marker_checks:0,rational_tail_checks:0,negative_controls:0};
 function add(M,k,x){let z=mod((M.get(k)||0)+x);if(z)M.set(k,z);else M.delete(k);}
 function same(A,B){return A.size===B.size&&[...A].every(([k,v])=>B.get(k)===v);}
 function outer(M,x,y,s=1){for(const [i,a] of x)for(const [j,b] of y)add(M,i+","+j,s*a*b);}
 function dot(x,y){let s=0;for(const [i,a] of x)s=mod(s+a*(y.get(i)||0));return s;}
 for(let n=3;n<=6;n++)for(let m=0;m<n;m++)for(const external of [false,true]){
   const horizon=m+n, states=[],words=[],children=[],parents=[],G=[];
   const a=[],s=[];for(let j=1;j<n;j++){let t=inv(2*4**j),z=inv(1+t*t);a[j]=mod(2*t*z);s[j]=mod((1-t*t)*z);assert(mod(a[j]*a[j]+s[j]*s[j])===1,"weights");}
   function node(j,w){let id=states.length;states.push(j);words.push(w);children.push([]);parents.push([]);return id;}
   function edge(i,j,w){children[i].push([j,w]);parents[j].push([i,w]);}
   const root=node(1,"");G.push([root]);
   for(let k=0;k<horizon;k++){let next=[];for(const id of G[k]){let j=states[id];if(j===n)continue;let r=node(1,String(j)+words[id]),z=node(j+1,words[id]);edge(id,r,a[j]);edge(id,z,s[j]);next.push(r,z);}G.push(next);}
   const original=states.length, marker=String(n-1)+"1".repeat(horizon)+"2";
   const marked=[...new Set(words)].map(w=>w+marker).sort();
   for(let i=1;i<marked.length;i++){assert(!marked[i].startsWith(marked[i-1]),"prefix marker");out.marker_checks++;}
   assert(new Set(states.map((j,i)=>j+":"+words[i])).size===original,"tree coordinates");
   if(external){let q=node(n-1,"outside"),z=node(n,"outside");edge(q,root,a[n-1]);edge(q,z,s[n-1]);}
   const unit=id=>new Map([[id,1]]);
   function act(v,adj=false){let w=new Map;for(const [i,x] of v)for(const [j,c] of (adj?parents[i]:children[i]))add(w,j,x*c);return w;}
   const basis=G.slice(0,m).flat().map(unit),ends=[];
   for(const f of G[m]){let x=unit(f),l=n-states[f]+1;for(let q=0;q<l;q++){basis.push(x);if(q<l-1)x=act(x);}ends.push([act(x),x]);}
   const used=new Set;for(const x of basis){assert(dot(x,x)===1,"unit");for(const id of x.keys()){assert(!used.has(id),"disjoint supports");used.add(id);}out.orthonormal_vectors++;}
   for(let i=0;i<basis.length;i++)for(let j=0;j<basis.length;j++){assert(dot(basis[i],basis[j])===(i===j?1:0),"Gram");out.gram_entries++;}
   assert(basis.length===n*2**m,"rank count");out.trace_checks++;
   const Q=new Map;for(const x of basis)outer(Q,x,x);
   const direct=new Map;for(const [key,x] of Q){let [i,j]=key.split(",").map(Number);for(const [r,c] of children[i])add(direct,r+","+j,c*x);for(const [r,c] of parents[j])add(direct,i+","+r,-c*x);}
   const boundary=new Map;for(const [x,y] of ends)outer(boundary,x,y);if(external)outer(boundary,unit(root),act(unit(root),true),-1);
   assert(same(direct,boundary),"full commutator");
   out.commutator_entries+=new Set([...direct.keys(),...boundary.keys()]).size;
   let bad=new Map(boundary);let pair=ends.find(([x])=>x.size);assert(!!pair,"nonzero boundary");outer(bad,pair[0],pair[1],-1);assert(!same(direct,bad),"dropped endpoint");out.negative_controls++;
   if(external){let b=new Map(boundary);outer(b,unit(root),act(unit(root),true));assert(!same(direct,b),"dropped incoming");out.negative_controls++;}
   out.graph_cases++;
 }
 for(let n=4;n<=64;n++){
   let num=1n,den=1n;
   for(let j=n-1;j>=1;j--){let t=2n*4n**BigInt(j),S=t*t-1n,T=t*t+1n;num*=S*S;den*=T*T;assert((den-num)*15n*16n**BigInt(j-1)<=den,"tail upper");out.rational_tail_checks++;}
   const m=n-1, e=8n**BigInt(m);
   // using sqrt(15)>15/4: 6*((4+3/e)*4/105+1/e)<15/16
   assert(6n*(4n*(4n*e+3n)+105n)*16n<15n*105n*e,"6n exclusion");
   out.rational_tail_checks++;
 }
 return out;
}
console.log(JSON.stringify(checker(),null,2));
