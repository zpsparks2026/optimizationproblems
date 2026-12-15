function scan(){
 const roots=[],ix=new Map();for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(let a of [-1,1])for(let b of [-1,1]){ix.set([i,a,j,b].join(),roots.length);roots.push([i,a,j,b]);}
 const bit=(i,a,j,b)=>i<j?1n<<BigInt(ix.get([i,a,j,b].join())):1n<<BigInt(ix.get([j,b,i,a].join()));
 const pc=m=>{let n=0;while(m){m&=m-1n;n++}return n};
 const signvec=(v)=>v.map((x,i)=>x?[i,x]:null).filter(Boolean);
 const clique=(s)=>{let m=0n;for(let i=0;i<s.length;i++)for(let j=i+1;j<s.length;j++)m|=bit(...s[i],...s[j]);return m};
 const triangles=[],ks=[],stars=[];
 for(let m=0;m<243;m++){let q=m,v=[];for(let i=0;i<5;i++){v.push(q%3-1);q=Math.floor(q/3)}let s=signvec(v);
 if(s.length===3)triangles.push({v,s,m:clique(s)});
 if(s.length===4)ks.push(clique(s));
 if(s.length===5)for(let c=0;c<5;c++){let m=0n;for(let j=0;j<5;j++)if(j!==c)m|=bit(...s[c],...s[j]);stars.push(m)}}
 const forbidden=[...new Set([...ks,...stars])];
 const allowed=m=>!forbidden.some(x=>(x&m)===x);
 let vt=[],nt=0;function rank(rows){rows=rows.map(x=>x.slice());let k=0;for(let j=0;j<5;j++){let i=rows.findIndex((r,i)=>i>=k&&r[j]);if(i<0)continue;[rows[k],rows[i]]=[rows[i],rows[k]];for(let l=k+1;l<rows.length;l++)if(rows[l][j]){let a=rows[k][j],b=rows[l][j];rows[l]=rows[l].map((x,z)=>a*x-b*rows[k][z])}k++}return k}
 function tup(v,lo){if(v.length===5){nt++;if(v.reduce((s,x)=>s+x*x,0)<8)return;let mask=0n,rs=[];roots.forEach(([i,a,j,b],k)=>{let z=a*v[i]+b*v[j];if(z>2)mask|=1n<<BigInt(k);if(z===2){let row=[0,0,0,0,0];row[i]=a;row[j]=b;rs.push(row)}});if(pc(mask)<=9&&allowed(mask)&&rank(rs)===5)vt.push(v);return}for(let i=lo;i<=8;i++)tup([...v,i],i)}tup([],0);
 let level=new Set([0n]),levels=[];for(let i=1;i<=4;i++){let next=new Set();for(let m of level)for(let t of triangles){if((m&t.m)===t.m)continue;let u=m|t.m;if(pc(u)<=9&&allowed(u))next.add(u)}level=next;levels.push(level.size)}
 // A mask containing >=4 triangles contains a union of at most four strictly expanding triangles OR already has >=4 after fewer additions.
 // retain all eligible unions of 1..4 that actually contain 4 or more, including implied triangles.
 // level 4 excludes unions with fewer than four strict additions: recover these from levels <=3 independently.
 let seed=new Set(),cur=new Set([0n]);
 for(let i=1;i<=4;i++){let nxt=new Set();for(let m of cur)for(let t of triangles){if((m&t.m)===t.m)continue;let u=m|t.m;if(pc(u)<=9&&allowed(u))nxt.add(u)}for(let m of nxt)if(triangles.filter(t=>(m&t.m)===t.m).length>=4)seed.add(m);cur=nxt}
 const full=new Set();
 function expand(m,start,n){if(n===0){if(allowed(m))full.add(m);return}for(let i=start;i<40;i++){let b=1n<<BigInt(i);if(!(m&b))expand(m|b,i+1,n-1)}}
 for(let m of seed)expand(m,0,9-pc(m));
 let hist={},bad=[],max=0;const safe=(m,t)=>{for(let j=0;j<5;j++)if(!t.v[j]){let unsafe=0;for(let b of [-1,1])if(t.s.some(([i,a])=>(m&bit(i,a,j,b))!==0n))unsafe++;if(unsafe>1)return false}return true};
 const exceptional=new Set();for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(let a of [-1,1])for(let b of [-1,1]){let leaf=[0,1,2,3,4].filter(k=>k!==i&&k!==j);for(let h=0;h<3;h++){let m=bit(i,a,j,b);for(let k of leaf.filter((_,l)=>l!==h))for(let z of [-1,1])m|=bit(i,a,k,z)|bit(j,b,k,z);exceptional.add(m)}}
 let checkedExceptional=0;
 for(let m of full){let ts=triangles.filter(t=>(m&t.m)===t.m);let s=ts.filter(t=>safe(m,t)).length,b=3*ts.length-s;let key=ts.length+":"+s;hist[key]=(hist[key]||0)+1;max=Math.max(max,b);if(b>11){if(!exceptional.has(m)||b!==12||ts.length!==4)throw Error("unclassified exceptional mask");checkedExceptional++;}if(b>11)bad.push({m:m.toString(16),ts:ts.map(x=>x.v),safe:s,b})}
 if(checkedExceptional!==exceptional.size||exceptional.size!==120)throw Error("exceptional orbit mismatch");if(JSON.stringify(vt)!=="[[0,0,0,2,2],[0,0,2,2,2]]")throw Error("vertex type mismatch");return {nt,vt,levels,seed:seed.size,full:full.size,hist,rawMax:max,exceptional:checkedExceptional,correctedMax:Math.max(...Object.keys(hist).map(k=>{let [n,s]=k.split(":").map(Number);return s===0?8:3*n-s})),bad:bad.length}
}
console.log(JSON.stringify(scan(),null,2));
