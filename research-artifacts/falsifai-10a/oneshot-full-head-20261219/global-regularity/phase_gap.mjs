function verifyProfile(o,rhoNum=9999992n,rhoDen=10000000n){
  const S=10n**12n;
  const fail=m=>{throw Error(m)};
  const parse=s=>{
    if(typeof s!=="string"||!/^[-+]?\d+(\/[1-9]\d*)?$/.test(s))fail("rational syntax");
    let [a,b="1"]=s.split("/"),n=BigInt(a),d=BigInt(b);
    if(S%d!==0n)fail("common denominator");
    return n*(S/d);
  };
  const abs=a=>a<0n?-a:a;
  if(o.dimension!==4||parse(o.collective_amplitude)!==0n)fail("physical profile");
  if(!o.Q||Object.keys(o.Q).length!==1||parse(o.Q["1"])!==-S)fail("Q profile");
  if(!o.P||Object.keys(o.P).length!==81)fail("P size");
  if(!Array.isArray(o.sine_coefficients)||o.sine_coefficients.length!==14||
     !Array.isArray(o.outer_profile)||o.outer_profile.length!==10)fail("smooth profile");
  parse(o.linear);parse(o.frequency_step);o.sine_coefficients.forEach(parse);
  o.outer_profile.forEach((x,j)=>{parse(x.amplitude);if(parse(x.frequency)!==BigInt(2*(j+1))*S)fail("outer frequency");});
  let sum=0n, mass=0n, map=new Map;
  for(let [k,v] of Object.entries(o.P)){
    if(!/^[1-9]\d*$/.test(k))fail("P degree");
    let i=BigInt(k);if(i>181n||i%2n!==1n)fail("P parity");
    let a=parse(v);map.set(i,a);sum+=a;mass+=abs(a);
  }
  if(mass>S)fail("P l1");
  const A=map.get(1n), B=-map.get(3n), C=map.get(11n);
  if(!(A>0n&&B>0n&&C>0n))fail("phase signs");
  if(rhoNum<=0n||rhoNum>=rhoDen)fail("rho domain");
  const gapNum=4n*A*B*C, gapDen=S*S*(25n*C+B);
  // |P|^2 <= (mass/S)^2-gapNum/gapDen.
  const lhs=(rhoNum*rhoNum*S*S-mass*mass*rhoDen*rhoDen)*gapDen
        +gapNum*rhoDen*rhoDen*S*S;
  if(lhs<=0n)fail("rho too tight");
  return {schema:"phase-gap-v1",scale:String(S),count:map.size,nonzero:[...map.values()].filter(v=>v!==0n).length,mass:String(mass),sum:String(sum),A:String(A),B:String(B),C:String(C),gapNum:String(gapNum),gapDen:String(gapDen),rhoNum:String(rhoNum),rhoDen:String(rhoDen),strictMarginNumerator:String(lhs),gapFloorE18:String(gapNum*10n**18n/gapDen)};
}
import {readFileSync} from "node:fs";
import {createHash} from "node:crypto";
const [path]=process.argv.slice(2);
if(!path)throw Error("usage: node phase_gap.mjs c10a_v2_physical.json");
const raw=readFileSync(path);const git=createHash("sha1").update("blob "+raw.length+"\0").update(raw).digest("hex");
if(git!=="047483ec8440c8ce7e9f420874a43bdddf065df3")throw Error("pinned physical blob mismatch");
console.log(JSON.stringify(verifyProfile(JSON.parse(raw)),null,2));
