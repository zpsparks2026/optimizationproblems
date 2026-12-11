// GPT-6.2 / Zach Sparks, falsIF.ai. Adaptation of our public replay.mjs at 07e9dff93d7e5c815aebb05cc34bce0d4b4ca650.
// Based on Peng's certificate and Uyar's analytic far-tail method; no original source data bundled.
// This module accepts exact panel ceilings produced by the separate original-source hash gate.
import {readFileSync} from "node:fs";
function replay(input) {
  function require(v,m){if(!v)throw Error(m)}
  const abs=x=>x<0n?-x:x;
  function gcd(a,b){a=abs(a);b=abs(b);while(b){[a,b]=[b,a%b]}return a||1n}
  class Q{
    constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error("zero denominator");if(d<0n){n=-n;d=-d}const g=gcd(n,d);this.n=n/g;this.d=d/g}
    add(b){return new Q(this.n*b.d+b.n*this.d,this.d*b.d)}
    sub(b){return new Q(this.n*b.d-b.n*this.d,this.d*b.d)}
    mul(b){return new Q(this.n*b.n,this.d*b.d)}
    div(b){return new Q(this.n*b.d,this.d*b.n)}
    pow(k){return new Q(this.n**BigInt(k),this.d**BigInt(k))}
    abs(){return new Q(abs(this.n),this.d)}
    cmp(b){const v=this.n*b.d-b.n*this.d;return v<0n?-1:v>0n?1:0}
    up(s=10n**30n){const n=this.n*s;return new Q(n>=0n?(n+this.d-1n)/this.d:n/this.d,s)}
    str(){return `${this.n}/${this.d}`}
  }
  const q=(n,d=1)=>new Q(n,d),z=q(0),o=q(1),sum=xs=>xs.reduce((a,b)=>a.add(b),z),min=(a,b)=>a.cmp(b)<=0?a:b;
  const fact=[1n];for(let j=1;j<=64;j++)fact.push(fact[j-1]*BigInt(j));
  const comb=(n,k)=>fact[n]/fact[k]/fact[n-k];
  const rat=t=>{require(typeof t==="string"&&/^-?\d+(\/\d+)?$/.test(t),"rational string");const [n,d="1"]=t.split("/");return q(BigInt(n),BigInt(d))};
  require(Array.isArray(input.p)&&input.p.length===41&&Array.isArray(input.caps)&&input.caps.length===768,"input dimensions");
  const p=input.p.map(rat),caps=input.caps.map(t=>{require(typeof t==="string"&&/^\d+$/.test(t),"integer cap string");return BigInt(t)});
  require(caps.every(g=>g>0n),"positive panel caps");
  const head=rat(input.head);
  require(head.cmp(q(88263349,10n**8n))>0,"head floor");
  const mass0=sum(p.map(v=>v.abs()));
  require(mass0.cmp(q(999999999999n,10n**12n))===0&&p[0].cmp(z)>0&&p[1].cmp(z)<0&&p[0].add(p[1].mul(q(9))).cmp(z)>0,"polynomial premises");
  const series=(x,n)=>sum(Array.from({length:n},(_,j)=>x.pow(2*j+1).mul(q(j%2?-1:1,2*j+1))));
  const a=series(q(1,5),30), b=series(q(1,239),30);
  const piL=a.mul(q(16)).sub(b.add(q(1,239).pow(61).div(q(61))).mul(q(4))).mul(q(-1)).up().mul(q(-1));
  const piU=a.add(q(1,5).pow(61).div(q(61))).mul(q(16)).sub(b.mul(q(4))).up();
  require(piL.cmp(q(3))>0&&piU.cmp(q(3141592653589794n,10n**15n))<0,"pi bounds");
  const expU=r=>{let term=o,total=o;for(let j=1;j<=64;j++){term=term.mul(r).div(q(j));total=total.add(term)}return total.add(term.mul(r).div(q(65)).div(o.sub(r.div(q(66))))).up()};
  function sqrtU(a){require(a.cmp(z)>=0,"sqrt");const s=10n**32n,t=a.n*s*s/a.d;let hi=1n<<BigInt(Math.ceil(t.toString(2).length/2)+1);let lo=0n;while(hi-lo>1n){let m=(hi+lo)/2n;if(m*m<=t)lo=m;else hi=m}return q(lo+1n,s)}
  const chi=Array.from({length:24},()=>z);chi[0]=o;
  for(let j=0;j<12;j++)chi[12+j]=q((j%2?1n:-1n)*fact[23]*comb(11,j),fact[11]**2n*BigInt(12+j));
  const evalP=(c,t)=>c.reduceRight((a,b)=>a.mul(t).add(b),z);
  const sq=Array.from({length:47},(_,k)=>sum(chi.flatMap((v,j)=>k-j>=0&&k-j<24?[v.mul(chi[k-j])]:[])));
  const A=t=>sum(sq.map((v,j)=>v.mul(t.pow(j+1)).div(q(j+1))));
  require(A(z).cmp(z)===0&&evalP(chi,o).cmp(z)===0,"endpoint");
  const weights=caps.map((_,j)=>j<448?q(1,2048):q(5,32).mul(A(q(j-447,320)).sub(A(q(j-448,320)))));
  require(weights.every((v,j)=>v.cmp(z)>0&&v.cmp(q(1,2048))<=0&&(!j||v.cmp(weights[j-1])<=0)),"weight monotonicity");
  const energy=sum(caps.map((v,j)=>weights[j].mul(q(v*v))));
  const S=m=>sum(Array.from({length:100},(_,j)=>q(1,BigInt(405+2*j)**BigInt(2*m)))).add(q(1,BigInt(2*(2*m-1))*604n**BigInt(2*m-1)));
  const nearSq=energy.mul(S(4)),near=sqrtU(nearSq).up(10n**14n),K=q(1779706022902n,10n**12n),piUpper=q(3141592653589794n,10n**15n);
  require(nearSq.cmp(near.pow(2))<=0,"near outward");
  require(head.sub(near).cmp(piUpper.div(q(2).mul(K)))>0,"near alone exceeds total budget");
  let telescope=0;
  for(let j=0;j<48;j++){const coarse=j<28?q(1,128):q(5,32).mul(A(q(j-27,20)).sub(A(q(j-28,20))));require(sum(weights.slice(j*16,j*16+16)).cmp(coarse)===0,"weight telescope");telescope++;}

  const derivatives=[chi];while(derivatives.at(-1).length>1)derivatives.push(derivatives.at(-1).slice(1).map((v,j)=>v.mul(q(j+1))));
  const real0=p[0].add(p[1]).add(sum(p.slice(2).map(v=>v.abs())));
  const disks=[];
  for(let j=6;j<=60;j+=2){const r=q(j,500),E=expU(r),m=sum(p.map((v,k)=>v.abs().mul(E.pow(2*k+1)))).up(),R=real0.add(m).sub(mass0);if(R.cmp(o)>=0)continue;require(R.cmp(z)>=0,"primary real majorant");const primary=sqrtU(o.add(m.pow(2)).div(o.sub(R.pow(2))));disks.push([E,Array.from({length:13},(_,k)=>piU.mul(primary).mul(q(fact[4+k])).div(q(2).mul(r.pow(4+k)).mul(q(403).pow(k))).up())]);}
  let farEnergy=z,panels=0,choices=0;
  for(let i=112;i<512;i++){
    const x0=q(i,512),x1=q(i+1,512),a=q(7,32),w=q(5,32);
    let ws=[o,...Array.from({length:12},()=>z)];
    if(i<192){const t0=x0.sub(a).div(w),t1=x1.sub(a).div(w),mid=t0.add(t1).div(q(2)),half=t1.sub(t0).div(q(2));const jets=derivatives.map(c=>evalP(c,mid).abs());ws=[o.sub(evalP(chi,t1)).up()];for(let k=1;k<=12;k++)ws.push(sum(jets.slice(k).map((v,j)=>v.mul(half.pow(j)).div(q(fact[j])))).mul(q(2).div(piL.mul(w).mul(q(403))).pow(k)).up());}
    const L=x0.mul(piL).div(q(2)),H=x1.mul(piU).div(q(2)),cos=o.sub(L.pow(2).div(q(2))).add(L.pow(4).div(q(24)));
    let best=Array(13).fill(null);
    for(const [E,f] of disks){const R=cos.add(E).sub(o);if(R.cmp(o)>=0)continue;require(R.cmp(z)>=0,"auxiliary real majorant");const aux=min(o,H).mul(q(2)).add(E.pow(2)).sub(o).div(o.sub(R.pow(2))).pow(2).up();best=best.map((v,k)=>v===null?aux.mul(f[k]).up(10n**12n):min(v,aux.mul(f[k]).up(10n**12n)));choices++;}
    require(best.every(v=>v!==null),"uncovered panel");
    if(i<192){const cap=caps.slice(4*i,4*i+4).reduce((a,b)=>a>b?a:b,0n);require(cap>0n,"far transition coverage");best[0]=min(best[0],q(cap));}
    const M=sum(ws.map((v,j)=>q(comb(12,j)).mul(v).mul(best[12-j]))).up(10n**12n);
    farEnergy=farEnergy.add(M.pow(2));panels++;
  }
  // M bounds |v^(12)| / 403^12, so restore the scaling in the Fourier sum.
  const farSq=farEnergy.div(q(512)).mul(S(16)).mul(q(403).pow(24));
  const far=sqrtU(farSq).up(10n**14n);
  require(farSq.cmp(far.pow(2))<=0,"far outward");
  const gamma=head.sub(near).sub(far),slack=q(2).mul(K).mul(gamma).sub(piUpper);
  require(gamma.cmp(z)>0&&slack.cmp(z)>0,"frozen endpoint not supported");
  return {energy:energy.str(),near_out:near.str(),far_out:far.str(),far_sq:farSq.up(10n**40n).str(),gamma:gamma.str(),slack:slack.str(),disks:disks.length,far_panels:panels,admissible_disk_panel_pairs:choices,original_panel_weights:weights.length,telescope_groups:telescope,scope:"Arithmetic from supplied per-panel ceilings and head; only the separate original-source hash gate establishes input identity. No producer or native validation asserted."}
}
const path=process.argv[2];if(!path)throw Error("usage: node direct_replay.mjs GATE_INPUT.json");
console.log(JSON.stringify(replay(JSON.parse(readFileSync(path,"utf8"))),null,2));
