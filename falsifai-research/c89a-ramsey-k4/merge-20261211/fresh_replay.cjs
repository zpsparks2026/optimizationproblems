/* S087 reviewer-side fresh replay wrapper. No native receipt. Node >=18. */
function guard(base, sparse, B, S) {
 const need=(x,m)=>{if(!x)throw Error(m)}, int=x=>typeof x==="string"&&/^(0|-?[1-9][0-9]*)$/.test(x), eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
 const H=3840n**4n*1048576n**6n;
 for(const k of ["base_sha256","aut_sha256","H"])need(base[k]===B[k],"base provenance "+k);
 need(int(base.H)&&BigInt(base.H)===H,"denominator");
 let total=0n;
 for(const c of ["red","blue"]){
  const rows=base[c].per_orbit,expected=B[c].per_orbit;
  need(Array.isArray(rows)&&rows.length===128&&expected.length===128,"orbit length "+c);
  let sum=0n,mass=0,last=-1;
  for(let i=0;i<128;i++){
   const r=rows[i];need(Array.isArray(r)&&r.length===3&&Number.isSafeInteger(r[0])&&r[0]>last&&r[0]<3840&&Number.isSafeInteger(r[1])&&r[1]>0&&int(r[2])&&BigInt(r[2])>=0n,"row type "+c+" "+i);
   need(eq(r,expected[i]),"row identity "+c+" "+i);last=r[0];mass+=r[1];sum+=BigInt(r[1])*BigInt(r[2]);
  }
  need(mass===3840&&int(base[c].S)&&sum===BigInt(base[c].S)&&base[c].S===B[c].S,"orbit fold "+c);total+=sum;
 }
 for(const k of ["modes","capacityKeys","minSlack","tight","triangles","qKeys","qTerms","qControls","pathPairs","cubic","quartic","delta","numerator","denominator"])need(sparse[k]===S[k],"sparse identity "+k);
 need(Array.isArray(sparse.modeTotals)&&sparse.modeTotals.length===216&&S.modeTotals.length===216,"mode length");
 let t=0n,u=0n;
 for(let i=0;i<216;i++){const r=sparse.modeTotals[i], e=S.modeTotals[i];need(int(r.cubic)&&int(r.quartic)&&r.cubic===e.cubic&&r.quartic===e.quartic,"mode identity "+i);t+=BigInt(r.cubic);u+=BigInt(r.quartic);}
 need(t===BigInt(sparse.cubic)&&u===BigInt(sparse.quartic)&&t+u===BigInt(sparse.delta)&&total+t+u===BigInt(sparse.numerator)&&BigInt(sparse.denominator)===H,"final fold");
 return {orbitRows:256,modeRows:216,numerator:String(total+t+u),denominator:String(H)};
}

const fs=require('fs'),path=require('path'),os=require('os'),crypto=require('crypto'),cp=require('child_process');
function need(x,m){if(!x)throw Error(m);}
function pinned(p,sha){const b=fs.readFileSync(p); const h=crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex');need(h===sha,'Git blob mismatch '+p);return b;}
function main(){
 const [root0,base0,aut0,out0]=process.argv.slice(2);
 need(root0&&base0&&aut0&&out0&&process.argv.length===6,'usage: node fresh_replay.cjs PUBLIC_PACKAGE_ROOT BASE.json.gz AUTOMORPHISMS.json NEW_OUTPUT_DIRECTORY');
 const root=path.resolve(root0),base=path.resolve(base0),aut=path.resolve(aut0),out=path.resolve(out0);
 const read=(rel,sha)=>pinned(path.join(root,rel),sha);
 const B=JSON.parse(read('observed-results.json','586f2092bdfcd6a4ab8e0efb472a8ae678ea962a'));
 const S=JSON.parse(read('merge-20261211/observed-results.json','7a53b4f3f324b59ecf1fe85836590d228813d222'));
 read('recount.py','55ed1b524e5542120687b895d568e57702817f0a');
 read('merge-20261211/verify.cjs','42b3de8fc2aabbbf732d9880c8f60d284317d584');
 read('merge-20261211/merge_schedule.json','b406b46ce89b42f403aa140516420456f6dd2a75');
 // Copy pinned program and witness bytes to isolated output directory before executing.
 fs.mkdirSync(out,{recursive:false});
 const work=path.join(out,'inputs');fs.mkdirSync(work);fs.mkdirSync(path.join(work,'merge-20261211'));
 for(const [rel,sha] of [['recount.py','55ed1b524e5542120687b895d568e57702817f0a'],['merge-20261211/verify.cjs','42b3de8fc2aabbbf732d9880c8f60d284317d584'],['merge-20261211/merge_schedule.json','b406b46ce89b42f403aa140516420456f6dd2a75']])fs.writeFileSync(path.join(work,rel),read(rel,sha));
 const books=['f2ccb3fad23deb839ec0f3a39300686e254b2fbec0a4b17e33d05e8e492bfde6','9e886958ce5c6fc9be475533aae38649c19458479a61e5aecab280485955bceb','35955ecde9303b077af30f9218d9000d1f4b71310f56d872e61b8372d0d47213','9be39ec7e955d1cd6a7235d947ea1e7bb5a85c4b40bc3d6b00fb547e81fe14fe','868246556670185bef5138655be87b628fbf92aa4c203d1790c13aa358d209a2','2dda1dc8a349885a0ec5cd5c3ea29bc47dae5ecc54b1aa02671d4f6cbcc24272','e6122b3d67cd3767e31e9d672d22cc71dd053ae0c5f7ecc5aaecafd3f053b714','ec322e08687d529b6f50c161fee7ab3684bb686405a5b023ee89558daee79d31'];
 function copy256(src,dst,sha){const b=fs.readFileSync(src);need(crypto.createHash('sha256').update(b).digest('hex')===sha,'SHA256 mismatch '+src);fs.writeFileSync(dst,b);}
 for(let i=0;i<8;i++){const n='book_witness_'+i+'.json';copy256(path.join(root,n),path.join(work,n),books[i]);}
 const raw=path.join(work,'base.json.gz'),a=path.join(work,'automorphisms.json');
 copy256(base,raw,'c343f8e85b8d6619e93d3a7320f89339619c7d56b2226ee35b69f17aacf8ff4e');
 copy256(aut,a,'37826c5a19b345c332c3c7c570da2d58328b0b78f8bd0b426af63463ad1d4fa7');
 const env={...process.env,PYTHONOPTIMIZE:'0',OPENBLAS_NUM_THREADS:'2',MKL_NUM_THREADS:'2',OMP_NUM_THREADS:'2',BLIS_NUM_THREADS:'2'};
 delete env.PYTHONPATH;delete env.PYTHONHOME;
 function run(exe,args,log){const fd=fs.openSync(path.join(out,log),'wx');const err=fs.openSync(path.join(out,log+'.stderr'),'wx');let r;try{r=cp.spawnSync(exe,args,{cwd:work,env,stdio:['ignore',fd,err]});}finally{fs.closeSync(fd);fs.closeSync(err);}need(!r.error&&r.status===0&&r.signal===null,'subprocess failed '+log);}
 const bfile=path.join(out,'base_result.json');
 run('python3',['-I',path.join(work,'recount.py'),'run',raw,a,bfile],'base.log');
 run(process.execPath,[path.join(work,'merge-20261211/verify.cjs'),raw,work,path.join(work,'merge-20261211/merge_schedule.json'),bfile],'sparse_result.json');
 const result=guard(JSON.parse(fs.readFileSync(bfile)),JSON.parse(fs.readFileSync(path.join(out,'sparse_result.json'))),B,S);
 fs.writeFileSync(path.join(out,'PASS.json'),JSON.stringify({...result,scope:'fresh source-pinned conventional replay, not native certification or independent human review'},null,2)+'\n',{flag:'wx'});
 console.log(JSON.stringify(result));
}
if(require.main===module)main();module.exports={guard};
