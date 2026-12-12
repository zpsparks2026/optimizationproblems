"use strict";
function packageMain(){
  function requireThat(b,m){if(!b)throw Error(m)}
  const bit=p=>1n<<BigInt(p);
  function count(n){requireThat(Number.isSafeInteger(n)&&n>=0,"dimension");let q=1n;for(let j=0;j<n;j++)q*=bit(n)-bit(j);return q}
  class Prefix {
    constructor(n){this.n=n;this.p=[];this.v=[]}
    free(){let pset=new Set(this.p);return Array.from({length:this.n},(_,i)=>i).filter(i=>!pset.has(i))}
    split(x){requireThat(typeof x==="bigint"&&x>=0n&&x<bit(this.n),"column range");let a=0n,r=x;for(let i=0;i<this.p.length;i++)if(x&bit(this.p[i])){a|=bit(i);r^=this.v[i]}return [a,r]}
    digit(x){let [a,r]=this.split(x);requireThat(r!==0n,"dependent column");let t=0n;this.free().forEach((p,i)=>{if(r&bit(p))t|=bit(i)});return ((t-1n)<<BigInt(this.p.length))+a}
    select(d){const j=this.p.length;requireThat(typeof d==="bigint"&&d>=0n&&d<bit(this.n)-bit(j),"digit range");let a=d&(bit(j)-1n),t=(d>>BigInt(j))+1n,r=0n;this.free().forEach((p,i)=>{if(t&bit(i))r|=bit(p)});for(let i=0;i<j;i++)if(a&bit(i))r^=this.v[i];return r}
    append(x){const [,r]=this.split(x);requireThat(r!==0n,"dependent column");let p=0;while(!(r&bit(p)))p++;for(let i=0;i<this.p.length;i++)if(this.v[i]&bit(p))this.v[i]^=r;let k=0;while(k<this.p.length&&this.p[k]<p)k++;this.p.splice(k,0,p);this.v.splice(k,0,r)}
  }
  function unrank(n,i){const q=count(n);requireThat(typeof i==="bigint"&&i>=0n&&i<q,"flag index range");const p=new Prefix(n),a=[];for(let j=0;j<n;j++){let radix=bit(n)-bit(j),d=i%radix;i/=radix;let x=p.select(d);a.push(x);p.append(x)}requireThat(i===0n,"residue");return a}
  function rank(n,a){requireThat(a.length===n,"column count");const p=new Prefix(n);let i=0n,f=1n;for(let j=0;j<n;j++){i+=f*p.digit(a[j]);p.append(a[j]);f*=bit(n)-bit(j)}return i}
  function independent(n,a){let rows=Array(n).fill(0n);for(let v of a){if(v<=0n||v>=bit(n))return false;for(let i=n-1;i>=0;i--)if(v&bit(i)){if(rows[i])v^=rows[i];else{rows[i]=v;break}}if(!v)return false}return true}
  function tests(){const small=[];let total=0,large=[],controls=0;
    for(let n=0;n<=4;n++){let q=count(n),seen=new Set();for(let i=0n;i<q;i++){let a=unrank(n,i);requireThat(independent(n,a),"independence");requireThat(rank(n,a)===i,"small inverse");let k=a.join(",");requireThat(!seen.has(k),"collision");seen.add(k)}requireThat(BigInt(seen.size)===q,"count");small.push({n,flags:seen.size});total+=seen.size}
    let state=0x12345678n;function random32(){state=(1664525n*state+1013904223n)&0xffffffffn;return state}function arbitrary(bits){let z=0n;for(let k=0;k<bits;k+=32)z|=random32()<<BigInt(k);return z&(bit(bits)-1n)}
    for(let n of [144,182,183,252,641]){let q=count(n);let ids=[0n,q-1n,arbitrary(q.toString(2).length)%q];for(let i of ids){let a=unrank(n,i);requireThat(independent(n,a),"large independent");requireThat(rank(n,a)===i,"large inverse")}large.push({n,index_bits:q.toString(2).length,checks:ids.length})}
    for(let f of [()=>unrank(3,-1n),()=>unrank(3,count(3)),()=>rank(3,[1n,1n,4n]),()=>rank(3,[1n,2n,8n]),()=>rank(3,[0n,2n,4n]),()=>rank(3,[1n,2n]),()=>new Prefix(3).select(8n)]){let failed=false;try{f()}catch(e){failed=true}requireThat(failed,"control unexpectedly accepted");controls++}
    return {small,total_flags_including_empty:total,large,controls,scope:"finite regression of exact algebraic codec; not source rates or Lean/native execution"}
  }
  return {count,rank,unrank,tests}
}
const api=packageMain();
module.exports=api;
if(require.main===module) console.log(JSON.stringify(api.tests(),null,2));
