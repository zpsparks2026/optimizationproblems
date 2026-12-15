function controls(api,source){
const {table,space,node}=api,T=table(source);
let rng=2463534242;
function rand(){let t=rng=(rng+0x6D2B79F5)>>>0;t=Math.imul(t^(t>>>15),t|1);t^=t+Math.imul(t^(t>>>7),t|61);return (t^(t>>>14))>>>0}
const b=131,R=2*b+11,all=Array.from({length:b},(_,i)=>i);let mixed=0,three=0,acceptedNozero=0,acceptedOne=0,swapChecks=0,cycles=0,ranks=[];
for(let trial=0;trial<2;trial++){
 const cols=Array.from({length:b},()=>{let v=0n;for(let i=0;i<R;i++)v|=BigInt(rand()&1)<<BigInt(i);return v});
 const rank=space(cols.map(v=>v&((1n<<BigInt(2*b+4))-1n)),all).p.length;ranks.push(rank);
 if(rank!==b)throw Error("control matrix not full rank");
 const evaluate=node(cols,b,T);
 for(let i=0;i<60;i++){
  const w=Array.from({length:b},()=>1+(rand()&1));const z=evaluate(w);if(z!==0)continue;acceptedNozero++;
  for(let k=0;k<8;k++){
    const a=rand()%b;let d=rand()%b;if(d===a||w[a]!==w[d])continue;
    const u=w.slice(),v=w.slice();u[a]=0;v[d]=0;u[d]=3-w[d];v[a]=3-w[a];
    const U=evaluate(u),V=evaluate(v);
    if(U!==null)acceptedOne++;if(V!==null)acceptedOne++;
    if(U!==null&&V!==null){if((U+V)%3!==0)throw Error("mixed counterexample");mixed++;if(evaluate(u,1)!==3-U||evaluate(v,1)!==3-V)throw Error("swap");swapChecks+=2}
  }
 }
 for(let k=0;k<120;k++){
   const w=Array.from({length:b},()=>1+(rand()&1));let a=rand()%b,d=rand()%b,e=rand()%b;if(new Set([a,d,e]).size!==3)continue;
   const u=w.slice(),v=w.slice(),t=w.slice();u[a]=0;u[d]=1;u[e]=2;v[a]=2;v[d]=0;v[e]=1;t[a]=1;t[d]=2;t[e]=0;
   const q=[evaluate(u),evaluate(v),evaluate(t)];three++;if(q.every(x=>x!==null))throw Error("cycle counterexample");if(q.filter(x=>x!==null).length===2)cycles++;
 }
}
if(!acceptedNozero||!acceptedOne||!mixed||!cycles)throw Error("insufficient control coverage");
return {arity:b,rows:R,matrices:2,ranks,acceptedNozero,acceptedOne,mixed_admitted_pairs:mixed,swapChecks,three_onezero_cycles_checked:three,two_edges_admitted:cycles,claim:"implementation controls only, not proof"};
}
if(typeof module!=="undefined"&&require.main===module){const fs=require("fs");console.log(JSON.stringify(controls(require("./finite_node.cjs"),fs.readFileSync(process.argv[2],"utf8")),null,2))}
