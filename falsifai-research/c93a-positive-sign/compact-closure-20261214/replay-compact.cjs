/* 93a author-side compact replay driver. Zach Sparks / falsIF.ai, GPT-6.2.
   This is orchestration, not independent verification, native evidence, or a full theorem. */
'use strict';
const fs=require('node:fs'), path=require('node:path'), crypto=require('node:crypto'), cp=require('node:child_process');
const S=10n**50n, PIN={
  manifest:'3f2a39b7ffb6b7bc89854014d9effb77b88d9198',
  witness:'20619f5bca2f11c91b847f197a8cb15171502e87',
  momentSource:'91daca6c6caecb5833cb9e302fb6c31a88b2275e',
  moments:'7fb3c4ede6ef62f379698484270d9e2631ca1ff9',
  panels:'e5fd817ed06c0e169a2d1efba2b22d0a05c3b4ca',
  directError:'595d3d4029bc3c2adc0fc228e759bc9a9b7b4882',
  directGrid:'27a5b049b3633f4f211d2004e3767b14a7b7c74e'
};
function ok(b,msg){if(!b)throw Error(msg)}
function rat(s){const a=String(s).split('/');ok(a.length===2,'rational shape');const n=BigInt(a[0]),d=BigInt(a[1]);ok(d>0n,'rational denominator');return[n,d]}
function eq(a,b){const[x,y]=rat(a),[u,v]=rat(b);return x*v===u*y}
function plan(m){
  ok(m.scale===String(S)&&eq(m.lo,'2752003/5000000')&&eq(m.hi,'106/1'),'manifest scope');
  ok(m.groups.map(g=>g.name).join(',')==='low,osc-a,osc-b,direct-a,direct-b,direct-c','group order');
  const p=[];let cursor=m.lo;
  for(const g of m.groups){
    ok(g.scale===m.scale&&eq(g.lo,cursor),'group continuity');let n=0;
    for(const f of g.files){
      const name=f.path.split('/').pop();let a,b,script,params,lo,hi;
      let q;
      if(g.name==='low'&&(q=/^low-cells-(\d+)-(\d+)\.json$/.exec(name))){
        a=Number(q[1]);b=Number(q[2])+1;script='low/compact-replay-low.cjs';params=[a,b];
        lo=String(2752003n*29n+2247997n*BigInt(a))+'/145000000';hi=String(2752003n*29n+2247997n*BigInt(b))+'/145000000';
      }else if(g.name==='low'&&(q=/^cells-(\d+)-(\d+)\.json$/.exec(name))){
        a=Number(q[1]);b=Number(q[2])+1;script='low/compact-replay.cjs';params=[a,b];lo=(64+a)+'/64';hi=(64+b)+'/64';
      }else if(g.name.startsWith('osc-')&&(q=/^high-cells-(\d+)-(\d+)\.json$/.exec(name))){
        a=Number(q[1]);b=Number(q[2])+1;ok(b<=448||a>=448,'osc variant boundary');script=a<448?'osc/compact-high.cjs':'osc/compact-high-fast.cjs';params=[a,b];lo=(128+a)+'/64';hi=(128+b)+'/64';
      }else if(g.name.startsWith('direct-')&&(q=/^band-(\d+)-(\d+)-(\d+)-(\d+)\.json$/.exec(name))){
        const y=Number(q[1]),z=Number(q[2]),d=y>=80?1:y>=50?2:y>=30?4:8;a=Number(q[3]);b=Number(q[4])+1;
        ok(b<=2*d*(z-y),'band range');script='direct/band-compact.cjs';params=[y,z,d,a,b];lo=(2*d*y+a)+'/'+(2*d);hi=(2*d*y+b)+'/'+(2*d);
      }else throw Error('unrecognized receipt '+name);
      ok(a>=0&&b>a&&b-a===f.count&&eq(lo,f.lo)&&eq(hi,f.hi)&&eq(lo,cursor),'batch coverage '+name);
      ok(/^[0-9a-f]{40}$/.test(f.blob),'receipt pin');p.push({group:g.name,name,script,params,a,b,lo,hi,blob:f.blob});
      n+=b-a;cursor=hi;
    }
    ok(n===g.cells&&eq(cursor,g.hi),'group count/end '+g.name);
  }
  ok(p.length===42&&p.reduce((s,x)=>s+x.b-x.a,0)===m.cells&&m.cells===1353&&eq(cursor,m.hi),'total coverage');
  return p;
}
function auditBatch(q,j){
  ok(j.scale===String(S)&&j.start===q.a&&j.end===q.b&&j.results.length===q.b-q.a,'receipt scope '+q.name);
  let cursor=q.lo,leaves=0,min=null;
  const [ln,ld]=rat(q.lo),[hn,hd]=rat(q.hi),n=BigInt(q.b-q.a);
  for(let k=0;k<j.results.length;k++){
    const c=j.results[k],i=BigInt(k),den=ld*hd*n;
    const expectedLo=String(ln*hd*(n-i)+hn*ld*i)+'/'+String(den);
    const expectedHi=String(ln*hd*(n-i-1n)+hn*ld*(i+1n))+'/'+String(den);
    ok(c.i===q.a+k&&eq(cursor,c.lo)&&eq(c.lo,expectedLo)&&eq(c.hi,expectedHi),'cell coverage '+q.name);
    ok(c.coverage.pass===true&&Number.isSafeInteger(c.coverage.count)&&c.coverage.count>0,'cell acceptance '+q.name);
    const e=BigInt(c.error),l=BigInt(c.certifiedLower);
    ok(e>=0n&&l===BigInt(c.coverage.minlow)-e&&l>S/100000n,'cell margin '+q.name);
    min=min===null||l<min?l:min;leaves+=c.coverage.count;cursor=c.hi;
  }
  ok(eq(cursor,q.hi),'receipt endpoint '+q.name);return{leaves,min};
}
function blob(b){return crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')}
function pinned(f,h){const b=fs.readFileSync(f);ok(blob(b)===h,'Git blob mismatch '+f);return b}
function read(f,h){return JSON.parse(pinned(f,h))}
function run(args,target,pin=null){
  if(pin&&fs.existsSync(target)){pinned(target,pin);return 'reused pinned output'}
  const tmp=target+'.partial';const fd=fs.openSync(tmp,'w');
  let error=null;try{cp.execFileSync(process.execPath,args,{stdio:['ignore',fd,'inherit']})}catch(e){error=e}finally{fs.closeSync(fd)}
  if(error)throw error;
  if(pin)pinned(tmp,pin);JSON.parse(fs.readFileSync(tmp));fs.renameSync(tmp,target);
  return 'executed';
}
function main(argv){
  const m=read(path.join(__dirname,'coverage-manifest.json'),PIN.manifest),p=plan(m);
  if(argv.length===1&&argv[0]==='--plan'){console.log(JSON.stringify({scope:'plan only; no arithmetic executed',batches:p},null,2));return}
  ok(argv.length===3,'usage: node replay-compact.cjs WITNESS.json verify-moments.cjs OUTPUT_DIR (or --plan)');
  const [w,v,o]=argv.map(x=>path.resolve(x));pinned(w,PIN.witness);pinned(v,PIN.momentSource);
  fs.mkdirSync(o,{recursive:true});const out=x=>path.join(o,x),local=x=>path.join(__dirname,x);
  const moments=out('moments-result.json'),panels=out('panel-moments-tight.json'),grid=out('grid-1130.json'),err=out('RESULT.replay.json');
  console.error('moments:',run([v,w],moments,PIN.moments));
  console.error('polynomial remainder:',run([local('low/polynomial-error.cjs'),moments],out('polynomial-error.json')));
  if(!fs.existsSync(panels)){
    const g=out('grid960.json');console.error('960 grid:',run([local('osc/reconstruct-grid.cjs'),v,w,moments],g));
    console.error('panels:',run(['-e','console.log(JSON.stringify(require(process.argv[1])(require(process.argv[2]))))',local('osc/interpolate-tight.cjs'),g],panels,PIN.panels));
  }else pinned(panels,PIN.panels);
  console.error('direct remainder:',run([local('direct/direct-fourier-error.cjs'),w],err,PIN.directError));
  console.error('direct grid:',run([local('direct/grid-proof.cjs'),w,'0','1130'],grid,PIN.directGrid));
  let leaves=0,min=null;const groupStats={};
  for(const q of p){
    const args=q.group==='low'?[w,moments]:q.group.startsWith('osc-')?[w,panels]:[w,grid,err];
    const target=out(q.name);console.error(q.name+':',run([local(q.script),...args,...q.params.map(String)],target,q.blob));
    const a=auditBatch(q,read(target,q.blob));leaves+=a.leaves;min=min===null||a.min<min?a.min:min;
    const g=groupStats[q.group]??{leaves:0,min:null};g.leaves+=a.leaves;g.min=g.min===null||a.min<g.min?a.min:g.min;groupStats[q.group]=g;
  }
  for(const g of m.groups){const a=groupStats[g.name];ok(a.leaves===g.leaves&&a.min===BigInt(g.minLowerScaled),'group margin '+g.name)}
  ok(leaves===m.leaves&&min===BigInt(m.minimumLowerScaled),'global receipt totals');
  console.log(JSON.stringify({scope:'compact-domain arithmetic replay; not whole theorem, independent review or native receipt',cells:m.cells,leaves,minimumLowerScaled:String(min),batches:p.length},null,2));
}
module.exports={plan,auditBatch};
if(require.main===module)main(process.argv.slice(2));
