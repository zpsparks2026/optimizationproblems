// Zach Sparks, falsIF.ai; GPT-6.2 same-actor source-interface audit, 2026-12-21.
// node check_source_interface.js tables.json ; third-party input not redistributed.
const fs=require('fs'),crypto=require('crypto');
const data=fs.readFileSync(process.argv[2]);
if(crypto.createHash('sha256').update(data).digest('hex')!=='d16da24a2cca4162cc6371b3d47009007a584d21e3bf7f8b7e1f9d9999afee8f')throw Error('source SHA256 mismatch');
function audit(t){
 const assert=(x,msg)=>{if(!x)throw Error(msg)};
 const O=[...Object.keys(t.ordinary).map(Number),...t.ordinary_isolated], M=Object.keys(t.marked).map(Number), P=new Set(t.positive), os=new Set(O),ms=new Set(M);
 const D=Array.from({length:2187},(_,v)=>Array.from({length:7},()=>{let d=v%3;v=Math.floor(v/3);return d}));
 const ns=(x,y)=>{let n=0,p=1;for(let i=0;i<7;i++){n+=((6-D[x][i]-D[y][i])%3)*p;p*=3}return n};
 assert(os.size===200&&ms.size===183&&P.size===100&&[...P].every(x=>os.has(x)),"size/sign");
 const bad=new Set();for(const m of M)for(const o of O)bad.add(ns(m,o));
 const U=D.map((_,i)=>i).filter(x=>!bad.has(x)), us=new Set(U);
 const badSign=new Set();for(const x of O)for(const y of O)if(P.has(x)===P.has(y))badSign.add(ns(x,y));
 const V=U.filter(x=>!badSign.has(x)),vs=new Set(V);
 assert(U.length===229&&V.length===88&&V.filter(x=>ms.has(x)).length===56,"source sets");
 assert(M.every(x=>us.has(x))&&U.every(x=>!os.has(x)),"containment/disjointness");
 let pairs=0;for(const x of U)for(const y of U){pairs++;assert(!os.has(ns(x,y)),"U U O");}
 let oo=0,opposite=0,oline=0,signWitness;
 for(const x of O)for(const y of O){const z=ns(x,y);oo++;if(vs.has(z)){opposite++;assert(P.has(x)!==P.has(y),"O O V");}if(x<y&&y<z&&os.has(z)){oline++;assert(P.has(x)===P.has(y)&&P.has(y)===P.has(z),"ordinary line sign");signWitness??=[x,y,z];}}
 assert(oline===80,"ordinary line number");
 // All signed-row instances in Lu Table 1, ordinary inputs encoded once.
 const masks=[7,14,19,25,28,37,41,42,50,52], rows=[{k:"A",m:0,s:0,i:0}];
 for(const m of masks)for(const s of [1,2])rows.push({k:"B",m,s,i:0});
 for(const s of [1,2])rows.push({k:"C",m:0,s,i:0});
 for(let i=0;i<6;i++)for(const s of [1,2])rows.push({k:"D",m:63-(1<<i),s,i:1});
 for(const m of masks)rows.push({k:"E",m:63-m,s:0,i:1});
 for(const m of [55,47,31])rows.push({k:"Z",m,s:0,i:1});
 assert(rows.length===48,"rows");
 let trials=0,compatible=0,ordinary=0,marked=0,mixed=0,ordinaryNonconstant={},markedNonconstant={},auxCases=0,firstMix;
 const two=(a,b,c)=>((a&b&~c)|(a&c&~b)|(b&c&~a))&63;
 for(let a=0;a<48;a++)for(let b=a;b<48;b++)for(let c=b;c<48;c++){
  trials++;const rr=[rows[a],rows[b],rows[c]], [x,y,z]=rr;
  if((x.s+y.s+z.s)%3||two(x.m,y.m,z.m))continue;
  compatible++;const n=x.i+y.i+z.i,constant=a===c,kind=rr.map(r=>r.k).sort().join("");
  assert(n!==2,"two marked inputs");
  if(n===0){ordinary++;if(!constant){assert(["ABC","ACC","BCC"].includes(kind),"ordinary triple");ordinaryNonconstant[kind]=(ordinaryNonconstant[kind]||0)+1;}}
  else if(n===3){marked++;if(!constant){assert(["DDZ","EEZ"].includes(kind),"marked triple");assert(x.m===y.m,"non-Z masks");markedNonconstant[kind]=(markedNonconstant[kind]||0)+1; }
   // Allowed auxiliary values conditional on the actual leaf sign implications.
   const aux=rr.map(r=>r.k==="D"?[r.s]:r.k==="E"?[1,2]:[0]);
   for(const l of aux[0])for(const m of aux[1])for(const n of aux[2]){
    if(kind==="EEE"&&!(l===m&&m===n))continue;
    if(kind==="EEZ"&&(l+m)%3!==0)continue;
    auxCases++;
    assert((l+m+n)%3===0,"auxiliary zero sum");
    if(l===m&&m===n)assert(constant,"equal auxiliary labels force constant row within admissible triple");
   }
  }else{mixed++;firstMix??=[a,b,c];}
 }
 assert(compatible===312,"source compatible triple count");
 // Finite automaton proof: the three AC/B paths must not split and rejoin.
 const trans=[{A:1,B:0},{C:0,B:1}], allowed=new Set(["ABC","ACC","BCC"]);
 const seen=new Set(["000|0"]), queue=["000|0"];let transitions=0;
 while(queue.length){let [st,split]=queue.shift().split("|");const ss=[...st].map(Number);
  for(const a of Object.keys(trans[ss[0]]))for(const b of Object.keys(trans[ss[1]]))for(const c of Object.keys(trans[ss[2]])){
   const same=a===b&&b===c;if(!same&&!allowed.has([a,b,c].sort().join("")))continue;
   const next=[trans[ss[0]][a],trans[ss[1]][b],trans[ss[2]][c]].join("")+"|"+(split==="1"||!same?"1":"0");transitions++;
   if(!seen.has(next)){seen.add(next);queue.push(next)}
  }
 }
 assert(!seen.has("000|1"),"split paths rejoin");
 // Adversarial controls use actual point-derived witnesses, not synthetic scores.
 const [a,b,c]=signWitness;const flip=new Set(P);if(flip.has(a))flip.delete(a);else flip.add(a);
 assert(!(flip.has(a)===flip.has(b)&&flip.has(b)===flip.has(c)),"flipped sign control");
 const wrong=U.find(x=>badSign.has(x));assert(wrong!==undefined,"wrong T control missing");
 let badPair=null;for(const x of O){for(const y of O){if(P.has(x)===P.has(y)&&ns(x,y)===wrong){badPair=[x,y];break}}if(badPair)break}assert(badPair!==null,"wrong special sign witness");
 const outside=D.map((_,i)=>i).find(x=>!us.has(x)&&!os.has(x));let badMarked=null;
 for(const m of M){const z=ns(outside,m);if(os.has(z)){badMarked=[m,z];break}}
 assert(badMarked!==null,"outside U witness");
 return {source:{O:os.size,M:ms.size,U:U.length,V:V.length,V_intersect_M:V.filter(x=>ms.has(x)).length},checks:{ordered_U_pairs:pairs,ordered_O_pairs:oo,opposite_sign_pairs_summing_with_V:opposite,ordinary_proper_lines:oline,rows:rows.length,unordered_row_triples:trials,compatible_zero_sum_row_triples:compatible,ordinary,marked,mixed,ordinaryNonconstant,markedNonconstant,auxCases,automaton_states:[...seen].sort(),automaton_transitions:transitions,controls:3},limits:"All V checked; exact 74-point special subset and its internal colouring not present in table; imported source rate lemma. No independent ancestor proof or physical cap enumeration."};
}
console.log(JSON.stringify(audit(JSON.parse(data)),null,2));
