function controls(source,raw){
 let core=source.split("\nif(require.main===module)")[0];
 if(!core.includes("function setup(raw,bits=256)")||!core.includes("const d=JSON.parse(raw),K=d.K"))throw Error("unexpected source");
 core=core.replace("function setup(raw,bits=256)","function setup(raw,bits=256,mutate=null)").replace("const d=JSON.parse(raw),K=d.K","const d=JSON.parse(raw);if(mutate)mutate(d);const K=d.K");
 const setup=Function(core+"\nreturn setup;")();
 let result=[];
 function reject(name,run,expected){try{run();throw Error("CONTROL ACCEPTED")}catch(e){if(!String(e.message).includes(expected))throw e;result.push({name,rejected:true,diagnostic:String(e.message)})}}
 reject("changed literal byte",()=>setup(raw.replace('"K":10','"K":11')),"hash mismatch");
 reject("asymmetric P block",()=>setup(raw,256,d=>{d.P[0][0][1][0]+=1}),"asymmetric");
 reject("nonzero reserved border",()=>setup(raw,256,d=>{d.Z0[0][0]=1}),"Z0 reserved");
 reject("symmetry-preserving negative pivot",()=>setup(raw,256,d=>{d.P[0][0][0][0]=-d.scale;d.P[1][2][0][0]=-d.scale}).cube(3),"nonpositive pivot 0");
 return result
}
const fs=require("node:fs");console.log(JSON.stringify(controls(fs.readFileSync(process.argv[2],"utf8"),fs.readFileSync(process.argv[3],"utf8")),null,2));
