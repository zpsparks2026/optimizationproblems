// Source-only audit. No third-party source arrays are bundled.
// Usage: node external_geometry.cjs /path/to/pinned/Alphabets7D.lean
const fs=require("node:fs"),crypto=require("node:crypto");
function parse(src) {
 const P={};
 for(const m of src.matchAll(/^def\s+(\w+)\s*:\s*List Nat\s*:=\s*\[([0-9,\s]+)\]$/gm))P[m[1]]=m[2].split(",").map(Number);
 for(const m of src.matchAll(/^def\s+(\w+)\s*:\s*Nat\s*:=\s*(\d+)$/gm))P[m[1]]=[Number(m[2])];
 const section=src.split("def rowU (r : Nat) : Nat :=")[1].split("def inU")[0];
 const rowU=Array(27).fill(0n);
 for(const m of section.matchAll(/^\s*\|\s*(\d+)\s*=>\s*(\d+)\s*$/gm))rowU[Number(m[1])]=BigInt(m[2]);
 return {P,rowU};
}
function audit(P,rowU) {
 const Q=3**7, D=Array.from({length:Q},(_,x)=>Array.from({length:7},(_,i)=>Math.floor(x/3**i)%3));
 const check=(ok,msg)=>{if(!ok)throw Error(msg)};
 const g=(...ns)=>ns.flatMap(n=>{check(n in P,n);return P[n]});
 const size=(A,n)=>check(A.length===n&&new Set(A).size===n&&A.every(x=>Number.isInteger(x)&&0<=x&&x<Q),"size/uniqueness/range");
 const third=(x,y)=>D[x].reduce((s,a,i)=>s+(6-a-D[y][i])%3*3**i,0);
 const masks=A=>{const m=Array(27).fill(0n);for(const x of A)m[Math.floor(x/81)]|=1n<<BigInt(x%81);return m};
 const group=p=>g(p+"_iso",p+"_ctr",p+"_p",p+"_n");
 const side=p=>[...g(p+"_iso",p+"_ctr"),...group(p+"1"),...group(p+"2")];
 const E=g("M_E"), Z=g("M_C"), Mp=side("Mp"), Mn=side("Mn"), M=[...E,...Z,...Mp,...Mn], U=g("U_iso","U_zero","U_pos","U_neg");
 const removed=new Set([...E,...Z,...g("Mp_ctr","Mp1_ctr","Mp2_ctr","Mn_ctr","Mn1_ctr","Mn2_ctr")]);
 const T=M.filter(x=>!removed.has(x));
 size(M,182);size(U,200);size(T,160);size(E,4);size(Z,12);size(Mp,83);size(Mn,83);
 check(masks(U).every((x,i)=>x===rowU[i]),"explicit U mask");
 const U2=new Set(Array.from({length:Q},(_,i)=>i));for(const x of T)for(const y of T)U2.delete(third(x,y));
 check(U2.size===200&&U.every(x=>U2.has(x)),"complement");
 let pairs=0;for(const x of M)for(const y of M){check(U2.has(third(x,y))===false,"pair exclusion");pairs++}
 const lines=A=>{const S=new Set(A),L=[];for(const x of A)for(const y of A)if(x<y){const z=third(x,y);if(y<z&&S.has(z))L.push([x,y,z])}return L};
 const cap=A=>check(lines(A).length===0,"cap");
 const iso=(I,A)=>{const L=lines(A),S=new Set(I);check(L.every(t=>t.every(v=>!S.has(v))),"isolation");return L.length};
 const color=(Z,P,N)=>{const m=new Map([...Z.map(x=>[x,0]),...P.map(x=>[x,1]),...N.map(x=>[x,2])]);check(m.size===Z.length+P.length+N.length,"partition");const L=lines([...m.keys()]);check(L.every(t=>t.reduce((s,x)=>s+m.get(x),0)%3===0),"zero-sum color");return L.length};
 cap(T);for(const [n,k] of [["U_iso",64],["U_zero",8],["U_pos",64],["U_neg",64]])size(g(n),k);
 for(const n of ["U_zero","U_pos","U_neg"])cap(g(n));
 check(iso(g("U_iso"),U)===80,"U lines");check(color(g("U_zero"),g("U_pos"),g("U_neg"))===80,"U active");
 check(color([...E,...Z],Mp,Mn)===336,"M lines");check(iso(E,[...E,...Z])===8,"E");
 const f=x=>(D[x][1]+D[x][6])%3, counts=[0,0,0];for(const x of Z)counts[f(x)]++;
 check(counts.every(x=>x===4)&&lines(Z).every(t=>new Set(t.map(f)).size===3),"C projection");
 const stars=[];
 for(const p of ["Mp","Mn"]){
  size(g(p+"_iso"),24);size(g(p+"_ctr"),1);size(group(p+"1"),29);size(group(p+"2"),29);
  check(iso(g(p+"_iso"),side(p))===35,"side iso");check(color(g(p+"_ctr"),group(p+"1"),group(p+"2"))===35,"side colors");
  for(const q of [p+"1",p+"2"]){
   for(const [k,n] of [["iso",6],["ctr",1],["p",11],["n",11]])size(g(q+"_"+k),n);
   check(iso(g(q+"_iso"),group(q))===11,"star iso");check(color(g(q+"_ctr"),g(q+"_p"),g(q+"_n"))===11,"star colors");cap(g(q+"_p"));cap(g(q+"_n"));
   stars.push(11);
  }
 }
 return {literal_declarations:Object.keys(P).length,T_size:T.length,U_size:U.length,M_size:M.length,ordered_pairs:pairs,U_lines:80,M_lines:336,star_lines:stars,C_projection:counts,canonical_masks:masks(T).map(x=>x.toString(16)).join(" ")};
}
function run(src) {
 const {P,rowU}=parse(src), out=audit(P,rowU);let rejected=0;
 for(const [name,idx,v] of [["U_iso",0,0],["Mp1_p",0,P.Mp1_n[0]],["M_C",0,0]]){
  const copy=Object.fromEntries(Object.entries(P).map(([k,a])=>[k,[...a]]));copy[name][idx]=v;
  try{audit(copy,rowU)}catch(e){rejected++}
 }
 const bad=[...rowU];bad[0]^=1n;try{audit(P,bad)}catch(e){rejected++}
 if(rejected!==4)throw Error("negative controls");
 out.controls_rejected=rejected;return out;
}
const raw=fs.readFileSync(process.argv[2]);
const sha=crypto.createHash("sha1").update("blob "+raw.length+"\0").update(raw).digest("hex");if(sha!=="a67641f6dec701df9e57609567cf2e560a47adc6")throw Error("wrong Git blob");
const result=run(raw.toString("utf8"));
const digest=crypto.createHash("sha256").update(result.canonical_masks).digest("hex");if(digest!=="01e78f0c9b4f24a941c41bc731f46293926611f8ecca2dbc423c0291bac93d44")throw Error("wrong canonical Table 4 digest");delete result.canonical_masks;result.canonical_table_sha256=digest;console.log(JSON.stringify(result,null,2));
