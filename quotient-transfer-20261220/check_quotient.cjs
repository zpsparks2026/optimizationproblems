// Independent reconstruction of Lu v2 Table 1 and Lemmas 3.1, 4.1, 4.2.
// Source: https://arxiv.org/html/2611.30110v2 sections 3-4 (16 Dec 2026).
// Standard Node.js, no external data files. Fail closed on all predicates.
const assert = require('node:assert/strict');
const U=[7,14,19,25,28,37,41,42,50,52];
const rows=[];
function add(type,input,masks,scalars) {
  for(const mask of masks) for(const s of scalars) rows.push({type,input,mask,s,cont:(mask>>5)&1});
}
add('A',0,[0],[0]);
add('B',0,U,[-1,1]);
add('C',0,[0],[-1,1]);
add('D',1,Array.from({length:6},(_,i)=>63-(1<<i)),[-1,1]);
add('E',1,U.map(x=>63-x),[0]);
add('Z',1,[55,47,31],[0]);
assert.equal(rows.length,48);
const compatible=(a,b,c,bits)=>Array.from({length:bits},(_,i)=>((a.mask>>i)&1)+((b.mask>>i)&1)+((c.mask>>i)&1)).every(x=>x!==2);
const mod3=x=>(x%3+3)%3;
const kind=t=>t.map(x=>x.type).sort().join('');
const equalRows=t=>t.every(x=>x===t[0]);
const out={rows:rows.length,totalUnordered:0,zeroSumCompatible:0,nonzeroCompatible:{1:0,2:0},baseDeficit:{1:0,2:0},exceptionBBE:{1:0,2:0},constantZero:0,ordinaryProper:{},markedProper:{},ancestor:{},weights:[],hContradictionPairs:0,alternatingTransitions:0,tagAffineChecks:0};
for(let i=0;i<48;i++)for(let j=i;j<48;j++)for(let k=j;k<48;k++){
  const t=[rows[i],rows[j],rows[k]];out.totalUnordered++;
  if(!compatible(...t,6))continue;
  const e=mod3(t.reduce((s,x)=>s+x.s,0));
  const marked=t.reduce((s,x)=>s+x.input,0), K=kind(t);
  if(!e){
    out.zeroSumCompatible++;assert.notEqual(marked,2);
    if(equalRows(t))out.constantZero++;
    else if(marked===0){assert(['ABC','ACC','BCC'].includes(K));out.ordinaryProper[K]=(out.ordinaryProper[K]||0)+1;}
    else if(marked===3){assert(['DDZ','EEZ'].includes(K));const p=t.filter(x=>x.type!=='Z');assert.equal(p[0].mask,p[1].mask);out.markedProper[K]=(out.markedProper[K]||0)+1;}
  }else{
    out.nonzeroCompatible[e]++;
    const sign=e===1?1:-1;
    const ss=t.map(x=>sign*x.s);
    const deficit=ss.reduce((s,x)=>s+6*x-2,0);
    assert([0,-18].includes(deficit));
    const C=t.filter((x,i)=>x.type==='C'&&ss[i]===-1).length;
    const Z=t.filter(x=>x.type==='Z').length;
    const B=t.filter((x,i)=>x.type==='B'&&ss[i]===-1).length;
    if(deficit===-18){
      out.baseDeficit[e]++;
      assert(C+Z>0 || (K==='BBE' && B===2));
      if(C+Z===0)out.exceptionBBE[e]++;
    }
    // Maximal removal of all B charges is safe unless both are needed.
    assert(deficit+18*(C+Z)+(K==='BBE'&&deficit===-18?9*B:0)>=0);
  }
}
assert.equal(out.zeroSumCompatible,312);
assert.equal(out.nonzeroCompatible[1],300);assert.equal(out.nonzeroCompatible[2],300);
for(const d of rows.filter(x=>x.type==='B'&&x.cont===0)){
  for(const a of rows.filter(x=>x.cont===0))for(const b of rows.filter(x=>x.cont===1)){
    if(!compatible(d,a,b,5))continue;
    const key=[a.input+b.input,mod3(a.s+b.s)===0?1:0].join(',');
    out.ancestor[key]=(out.ancestor[key]||0)+1;
  }
}
assert.deepEqual(out.ancestor,{'1,0':156,'1,1':50,'2,1':20});
const weight=m=>Array.from({length:6},(_,i)=>(m>>i)&1).reduce((a,b)=>a+b,0);
out.weights=[...new Set(rows.map(x=>weight(x.mask)))].sort((a,b)=>a-b);
assert.deepEqual(out.weights,[0,3,5]);
for(const a of rows.filter(x=>x.cont===0))for(const b of rows.filter(x=>x.cont===1)){
  // If an H parent has all five leaves marked, the other two must agree there.
  assert.notEqual(a.mask&31,b.mask&31);out.hContradictionPairs++;
}
// Exact alternating-code product automaton; either no split yet, or exactly one state=1.
const types=['A','B','C'];
const next=(s,t)=>t==='B'?s:t==='A'&&s===0?1:t==='C'&&s===1?0:null;
const states=[[0,0,0,false]],seen=new Set(['0,0,0,false']);
for(let p=0;p<states.length;p++){
  const [s0,s1,s2,split]=states[p];
  for(const a of types)for(const b of types)for(const c of types){
    const t=[a,b,c],K=t.slice().sort().join('');
    if(!['AAA','BBB','CCC','ABC','ACC','BCC'].includes(K))continue;
    const ns=[next(s0,a),next(s1,b),next(s2,c)];if(ns.includes(null))continue;
    const neq=split||new Set(t).size!==1;
    if(neq)assert.equal(ns.reduce((x,y)=>x+y,0),1);
    else assert.equal(new Set(ns).size,1);
    out.alternatingTransitions++;
    const n=[...ns,neq],key=n.join(',');if(!seen.has(key)){seen.add(key);states.push(n);}
  }
}
out.alternatingStates=states;
// Enumerate the triangular affine coefficient map for all fixed signs, scalar values and delta.
for(const sp of [-1,1])for(const sg of [-1,1])for(let p=0;p<3;p++)for(let g=0;g<3;g++)for(const delta of [1,2]){
  const seen=new Set();
  for(let a=0;a<3;a++)for(let b=0;b<3;b++)for(let c=0;c<3;c++){
    const u=mod3(sp*(p-a*delta)),v=mod3(sg*(g-b*delta)),k=mod3(-sg*c);
    seen.add([u,v,k].join(','));
    for(let r=0;r<3;r++)for(let h=0;h<3;h++){
      assert.equal(mod3(sp*r+a*delta)===p,r===u);
      assert.equal(mod3(sg*h+c*r+b*delta)===g,h===mod3(v+k*r));
      out.tagAffineChecks++;
    }
  }
  assert.equal(seen.size,27);
}
console.log(JSON.stringify(out,null,2));
