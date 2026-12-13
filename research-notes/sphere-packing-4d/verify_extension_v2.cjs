// New-domain exact replay adapter, not a replay of the old 2.3 domain.
// Inputs: original pinned replay_bundle.cjs and F27b_a22_0.cert.json.
// This independently authored adapter redistributes no external coefficients.
function runOne(bundle,raw,key,maxBoxes=100000,eps="1/100000"){
  const need=(c,m)=>{if(!c)throw Error(m)};
  let code=bundle.split("const verifiers=makeVerifiers")[0];
  need(code.split("2.0161,2.3").length===3,"profile anchors");
  need(code.split("23000n").length===2,"radius anchor");
  code=code.replaceAll("2.0161,2.3","2.0161,2.3004").replace("23000n","23004n");
  const {SOURCE,makeVerifiers,rationalAdd,neg}=new Function(code+"\nreturn {SOURCE,makeVerifiers,rationalAdd,neg};")();
  const cert=JSON.parse(raw);
  need(cert.M===26&&cert.lo.join()==="2.0,2.0161"&&cert.hi.join()==="2.0161,2.3","original profile");
  need(cert.lam.every(x=>{let [a,b]=x.split("/").map(BigInt);return a>=0n&&a<=b}),"nonnegative lambda");
  cert.hi[1]="2.3004";
  const v=makeVerifiers(SOURCE.pairSrc,SOURCE.guardPatch,SOURCE.tripleSrc);
  need(/^\d+\/\d+$/.test(eps)&&BigInt(eps.split("/")[1])>0n,"nonnegative exact relaxation");
  let result;
  if(key.split(",").length===2){
    const orig=cert.constants.beta[key],relaxed=rationalAdd(orig,neg(eps));
    cert.constants.beta[key]=relaxed;
    result={kind:"pair",original:orig,relaxed,...v.pair(cert,key,maxBoxes)};
  }else{
    const orig=cert.constants.kappa[key],relaxed=rationalAdd(orig,eps);
    const claim={claims:[{kind:"triple",key:key.split(",").map(Number),point:["0","0","0"],lower:"0"}]};
    result={kind:"triple",original:orig,relaxed,...v.triple(cert,claim,key,neg(eps),maxBoxes)};
  }
  return {scope:[26,22,4,"2.3004"],eps,key,result};
}
if(typeof require!=="undefined"&&require.main===module){
  const fs=require("fs"),crypto=require("crypto");
  const [bundlePath,certPath,key,limit,eps]=process.argv.slice(2);
  const read=(p,sha)=>{let b=fs.readFileSync(p);let h=crypto.createHash("sha1").update("blob "+b.length+"\0").update(b).digest("hex");if(h!==sha)throw Error("pinned input mismatch: "+p);return b.toString("utf8")};
  const bundle=read(bundlePath,"c022c6829a35a586792737948198ed59fa2ff5f3"),raw=read(certPath,"354bd789dd0b9cbfa4027cc954e83487c17a35c1");
  console.log(JSON.stringify(runOne(bundle,raw,key,limit?Number(limit):100000,eps||"1/100000"),null,2));
}
