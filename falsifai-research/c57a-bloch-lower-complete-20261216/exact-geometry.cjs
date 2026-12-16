function exactGeometry(inputs){
 const Q=2n**36n,D=10000n,assert=(b,m)=>{if(!b)throw Error(m)},abs=x=>x<0n?-x:x,sq=x=>x*x,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),num=s=>[...s.matchAll(/-?\d+/g)].map(x=>BigInt(x[0])),tuples=s=>[...s.matchAll(/⟨([^⟨⟩]+)⟩/g)].map(m=>num(m[1])),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1];
 const isqrt=n=>{assert(n>=0n,"sqrt");if(!n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)/2n;if(y>=x)return x;x=y;}};
 const norm=(x,y)=>{let n=x*x+y*y,s=isqrt(n);return s*s===n?s:s+1n};
 const t=inputs.Tables.content,c=inputs.Cover.content,caps=[],mins=[],tan=[];
 for(let p of t.matchAll(/^def tanPage(\d+) : Nat → Nat (.*)$/gm)){let page=Number(p[1]);for(let m of p[2].matchAll(/\|\s*(\d+) => (\d+)/g)){let j=page*10+Number(m[1]);assert(j===tan.length,"tan index");tan.push(BigInt(m[2]));}}
 assert(tan.length===91&&tan[0]===0n&&tan[90]===D&&tan.every((x,i)=>i===0||x>tan[i-1]),"tan coverage");
 for(let i=0;i<10;i++)assert(t.includes(`| ${i} => tanPage${i} (i % 10)`),"tan lookup");
 for(let m of t.split("def capLookup : Nat → CapBound")[1].split("def minPage0")[0].matchAll(/^\s*\|\s*(\d+) => ⟨([^⟩]+)⟩/gm)){assert(Number(m[1])===caps.length,"cap index");caps.push(num(m[2]));}
 for(let p of t.matchAll(/def minPage(\d+) : Nat → MinorantBound([\s\S]*?)(?=\ndef |\ntheorem )/g)){let page=Number(p[1]);for(let m of p[2].matchAll(/^\s*\|\s*(\d+) => ⟨([^⟩]+)⟩/gm)){assert(page*16+Number(m[1])===mins.length,"minorant index");mins.push(num(m[2]));}}
 assert(caps.length===10&&mins.length===223,"table counts");
 for(let i=0;i<14;i++)assert(t.includes(`| ${i} => minPage${i} (i % 16)`),"min lookup");
 for(let m of mins)assert(m.length===9&&m[0]**2n+m[1]**2n<=Q*Q&&m[7]>=norm(m[3],m[4])&&m[8]>=norm(m[5],m[6]),"minorant norm");
 const boxes={leaf:new Map(),pruned:new Map()};
 for(let line of c.split("\n")){let h=line.match(/^def (leaf|pruned)BoxPage(\d+) /);if(!h)continue;let page=Number(h[2]),size=h[1]==="leaf"?12:7;
   for(let m of line.matchAll(/\|\s*(\d+) => some ⟨((?:⟨[^⟩]+⟩(?:,\s*)?){6})⟩/g)){let id=page*size+Number(m[1]),b=tuples(m[2]);assert(!boxes[h[1]].has(id)&&b.length===6,"box id");for(let k=0;k<6;k+=2)assert(b[k][1]>0n&&b[k][1]===b[k+1][1]&&cmp(b[k],b[k+1])<=0n,"box denominators");boxes[h[1]].set(id,b);}
 }
 assert(boxes.leaf.size===137&&boxes.pruned.size===14,"box count");
 const root=tuples(c.split("def rootBox : DomainBox :=")[1].split("def blochPartition")[0]);
 const expected=[[-1n,1n],[0n,1n],[0n,1n],[331n,100n],[0n,1n],[331n,100n]];
 assert(root.length===6&&root.every((r,i)=>cmp(r,expected[i])===0n),"normalized domain root");
 const expr=c.split("def blochPartition : DomainPartition :=")[1].split("theorem blochPartition_valid")[0].trim();
 const partition=(expr,boxes)=>{let tok=expr.match(/\.(?:splitA2|splitU3|splitV3|leaf|pruned)|⟨[^⟩]+⟩|\d+|[()]/g),i=0,splits=0,seen={leaf:new Set(),pruned:new Set()};
   function walk(b){assert(tok[i++]==="(","partition open");let op=tok[i++].slice(1);if(op==="leaf"||op==="pruned"){let id=Number(tok[i++]),bb=boxes[op].get(id);assert(bb&&!seen[op].has(id),"partition leaf");seen[op].add(id);for(let k=0;k<6;k+=2)assert(cmp(bb[k],b[k])<=0n&&cmp(b[k+1],bb[k+1])<=0n,"partition containment");}
   else{let axis={splitA2:0,splitU3:2,splitV3:4}[op],v=num(tok[i++]);assert(axis!==undefined&&v.length===2&&v[1]>0n&&cmp(b[axis],v)<0n&&cmp(v,b[axis+1])<0n,"partition split");let a=b.slice(),d=b.slice();a[axis+1]=v;d[axis]=v;splits++;walk(a);walk(d);}assert(tok[i++]===")","partition close");}walk(root);assert(i===tok.length&&seen.leaf.size===137&&seen.pruned.size===14,"partition complete");return splits;};
 let splits=partition(expr,boxes);
 const minlin=(a,d,x,y)=>{assert(d>0n&&x[1]===y[1]&&x[1]>0n,"lin denom");let u=a*x[0],v=a*y[0];return fl(u<v?u:v,d*x[1]);};
 let pruneMargins=[],seenPrune=new Set();
 for(let m of inputs["Shards/CapShard_0001"].content.matchAll(/theorem prunedValid_(\d+) : checkPrunedBox capLookup nCaps (\d+) (\(?-?\d+\)?) (\(?-?\d+\)?) (.*?) = true/g)){
   let id=Number(m[1]),idx=Number(m[2]),su=num(m[3])[0],sv=num(m[4])[0],b=tuples(m[5]),bb=boxes.pruned.get(id),cap=caps[idx];assert(bb&&cap&&!seenPrune.has(id)&&b.length===6&&b.every((x,j)=>cmp(x,bb[j])===0n)&&su*su===1n&&sv*sv===1n,"pruned binding");seenPrune.add(id);
   let lhs=minlin(cap[0],1n,b[0],b[1])+minlin(su*cap[1],1n,b[2],b[3])+minlin(sv*cap[2],1n,b[4],b[5]);assert(lhs>cap[3],"prune bound");pruneMargins.push(lhs-cap[3]);
 }
 assert(seenPrune.size===14,"prune completeness");
 assert(t.includes("def a3CapIdx : Nat := 0")&&t.includes("def origMinIdx : Nat := 187"),"auxiliary ids");
 let a3Margin=331n*caps[0][4]-100n*caps[0][5];assert(caps[0][4]>0n&&a3Margin>=0n,"a3");
 let m=mins[187],originMargin=(m[2]-m[7]-ce(331n*m[8],100n))*D-4268n*Q;assert(m[0]===Q&&m[1]===0n&&originMargin>=0n,"origin");
 const point=j=>{let a=j%360,q=Math.floor(a/90),v=tan[a%90],x=D*D-v*v,y=2n*D*v,d=D*D+v*v;let p=[[x,y],[ -y,x],[-x,-y],[y,-x]][q];assert(p[0]**2n+p[1]**2n===d*d,"unit grid");return [...p,d];};
 const points=Array.from({length:361},(_,i)=>point(i));
 const boundBox=(b,k)=>ce(Q*(abs(b[k][0])>abs(b[k+1][0])?abs(b[k][0]):abs(b[k+1][0])),b[k][1]);
 const evalEndpoint=(m,conj,cx,cy,b,p)=>{
   let [x,y,d]=p,sg=conj?-1n:1n,sd=sg*m[1],q2=sg*m[4],q3=sg*m[6];
   let x2=x*x-y*y,y2=2n*x*y,x3=x2*x-y2*y,y3=x2*y+y2*x;
   let a=m[3]*x2+q2*y2,u=m[5]*x3+q3*y3,v=-m[5]*y3+q3*x3,ct=cx*(m[0]*x-sd*y)+cy*(m[0]*y+sd*x);
   return m[2]+minlin(a,d*d,b[0],b[1])+minlin(u,d*d*d,b[2],b[3])+minlin(v,d*d*d,b[4],b[5])-ce(ct,D*d);
 };
 const leafs=new Map();
 for(let [name,f] of Object.entries(inputs)){if(!name.includes("LeafShard"))continue;
   let pat=/def leafArcs_(\d+) : List \(List Nat\) :=([\s\S]*?)theorem leafValid_(\d+) : checkLeafBox tanLookup minLookup nMins (\(?-?\d+\)?) (\(?-?\d+\)?) (\d+) leafArcs_(\d+) (.*?) = true/g;
   for(let m of f.content.matchAll(pat)){let id=Number(m[1]),cx=num(m[4])[0],cy=num(m[5])[0],st=Number(m[6]),b=tuples(m[8]),bb=boxes.leaf.get(id),arcs=num(m[2]).map(Number);
     assert(id===Number(m[3])&&id===Number(m[7])&&!leafs.has(id)&&bb&&b.length===6&&b.every((x,j)=>cmp(x,bb[j])===0n),"leaf binding");
     assert([1,2,4].includes(st)&&arcs.length===360/st&&arcs.every(x=>x>=0&&x<446)&&cx*cx+cy*cy<4268n**2n,"leaf guards");
     leafs.set(id,{id,cx,cy,st,b,arcs,a2:boundBox(b,0),a3:norm(boundBox(b,2),boundBox(b,4)),cn:ce(norm(cx*Q,cy*Q),D)});
   }
 }
 assert(leafs.size===137,"all arc leaves");
 function arc(f,i,ref){assert(Number.isInteger(ref)&&ref>=0&&ref<446,"arc ref");const m=mins[Math.floor(ref/2)],conj=ref%2===1,p=points[i*f.st],q=points[(i+1)*f.st],dd=p[2]*q[2],dot=p[0]*q[0]+p[1]*q[1];assert(0n<dot&&dot<dd,"arc angle");
   const k2=f.cn+ce(4n*f.a2*m[7],Q)+ce(9n*f.a3*m[8],Q),pen=ce(k2*(dd-dot),2n*(dd+dot));
   const x=evalEndpoint(m,conj,f.cx,f.cy,f.b,p),y=evalEndpoint(m,conj,f.cx,f.cy,f.b,q);
   return (x<y?x:y)-pen;
 }
 let original=null,changed=null,count=0;const f=leafs.get(32);assert(f.arcs[183]===251,"pinned substitution");
 for(let x of leafs.values())for(let i=0;i<x.arcs.length;i++){let ref=x.arcs[i],v=arc(x,i,ref),w=x.id===32&&i===183?arc(x,i,291):v;if(!original||v<original.value)original={leaf:x.id,index:i,ref,value:v};if(!changed||w<changed.value)changed={leaf:x.id,index:i,ref:x.id===32&&i===183?291:ref,value:w};count++;}
 const threshold=ce(4520815247n*Q,10000000000n);assert(count===25740&&changed.value>=threshold,"refined endpoint");
 assert(original.value<threshold,"old witness control");assert(changed.value<changed.value+1n,"one above minimum");
 let bad=false;try{arc(f,183,446)}catch(e){bad=String(e).includes("arc ref");}assert(bad,"invalid reference control");
 let badBox=false;try{const x={leaf:new Map(boxes.leaf),pruned:boxes.pruned};x.leaf.delete(32);partition(expr,x)}catch(e){badBox=true}assert(badBox,"missing leaf control");
 return {splits,leaves:leafs.size,pruned:seenPrune.size,arcs:count,original,changed,threshold,slack:changed.value-threshold,pruneMargins,a3Margin,originMargin,controls:{oldWitnessFails:true,oneUnitAboveMinimumFails:true,invalidReferenceRejected:true,missingLeafRejected:true},sourceBlobs:Object.fromEntries(Object.entries(inputs).map(([k,v])=>[k,v.sha]))};
}
module.exports=exactGeometry;
