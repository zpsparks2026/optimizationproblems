// Source-pinned G25w_a22 base signs only, no uniform claims or angular panel input.
function runBase(bundle,raw,key,maxBoxes=150000){
  const code=bundle.split("const verifiers=makeVerifiers")[0];
  const {SOURCE,makeVerifiers,rationalAdd,neg}=new Function(code+"\nreturn {SOURCE,makeVerifiers,rationalAdd,neg};")();
  const cert=JSON.parse(raw);
  if(cert.M!==25||cert.lo.join()!=="2.0,2.0161"||cert.hi.join()!=="2.0161,2.2403")throw Error("original profile");
  const v=makeVerifiers(SOURCE.pairSrc,SOURCE.guardPatch,SOURCE.tripleSrc);
  let result,eps;
  if(key.split(",").length===2){
    eps="1/1000000000";const orig=cert.constants.beta[key],relaxed=rationalAdd(orig,neg(eps));
    cert.constants.beta[key]=relaxed;
    result={kind:"pair",original:orig,relaxed,...v.pair(cert,key,maxBoxes)};
  }else{
    eps="1/10000000000";const orig=cert.constants.kappa[key],relaxed=rationalAdd(orig,eps);
    const claim={claims:[{kind:"triple",key:key.split(",").map(Number),point:["0","0","0"],lower:"0"}]};
    result={kind:"triple",original:orig,relaxed,...v.triple(cert,claim,key,neg(eps),maxBoxes)};
  }
  return {scope:[25,22,3,"2.2403"],eps,key,result};
}
if(typeof require!=="undefined"&&require.main===module){
  const fs=require("fs"),crypto=require("crypto");
  const [bundlePath,certPath,key,limit]=process.argv.slice(2);
  const read=(p,sha)=>{let b=fs.readFileSync(p);let h=crypto.createHash("sha1").update("blob "+b.length+"\0").update(b).digest("hex");if(h!==sha)throw Error("pinned input mismatch: "+p);return b.toString("utf8")};
  const bundle=read(bundlePath,"c022c6829a35a586792737948198ed59fa2ff5f3"),raw=read(certPath,"56de3e1130f04313d3659f66a8e4ccbdaa4a33c9");
  console.log(JSON.stringify(runBase(bundle,raw,key,limit?Number(limit):150000),null,2));
}
