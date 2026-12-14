'use strict';
// Exact public positive-floor + band replay. Third-party data fetched by immutable git path.
const fs=require('node:fs'),path=require('node:path'),crypto=require('node:crypto');
const {execFileSync}=require('node:child_process');
const REV='c575eb63575aa1634cbf98afc3a47627136a9fce';
const ROOT='preprints/D4/verify/graph/work/completed/2026-11-24-optimization-audit/d4resume/proof/';
const P=ROOT+'source/work/active/g-aa0defb93b9f/d4/cc27-mid/schur/residual-5555/';
const specs=[
 ['preprints/D4/data/uniform-a22.json','8ca904ece7af956650e7c4a9e02443de0d9cda87'],
 ['preprints/D4/data/families/G25w_a22_0.cert.json','56de3e1130f04313d3659f66a8e4ccbdaa4a33c9'],
 [P+'all-edges-1/panels.json','eecb481377e7fc4ef82967287f4471087a9e3e0c'],
 [P+'refine-panels-1/extras.json','0e3ba5cec785805c1dff6e72ec0e448cddf6f044'],
 [P+'contact-1/extras.json','9ee727015503aca4c2b03e7329a391aae4a5a33d'],
 [ROOT+'contacts_replay/result.json','ae1fc99deeb4b29a320cc46775d0ef0e3a00ee31']
];
const need=(c,m)=>{if(!c)throw Error(m)},blob=b=>crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex');
const checked=(b,h)=>{need(blob(b)===h,'blob mismatch '+h);return b};
const [pkg,upstream,mode='verify']=process.argv.slice(2);need(pkg&&upstream&&['verify','preflight'].includes(mode),'usage: node verify_geometry_signs.cjs PUBLIC_PACKAGE UPSTREAM [verify|preflight]');
const git=(dir,...a)=>execFileSync('git',['-C',path.resolve(dir),...a],{maxBuffer:64*1024*1024});
need(git(upstream,'rev-parse','HEAD').toString().trim()===REV,'upstream rev');
need(git(pkg,'rev-parse','HEAD').toString().trim()==='c7200f14eeb8d680df424b5a56ffc81bc6f5b5e1','base package rev');
const [uniform,cert,panel,refine,contact,seam]=specs.map(([p,h])=>JSON.parse(checked(git(upstream,'show',REV+':'+p),h)));
const bundle=checked(fs.readFileSync(path.join(pkg,'replay_bundle.cjs')),'c022c6829a35a586792737948198ed59fa2ff5f3').toString();
const {SOURCE,makeVerifiers,rationalAdd}=new Function(bundle.split('const verifiers=makeVerifiers')[0]+'\nreturn {SOURCE,makeVerifiers,rationalAdd}')();
const q=s=>{let [a,b='1']=String(s).split('/');let x=[BigInt(a),BigInt(b)];need(x[1]>0n,'denominator');return x};
const cmp=(x,y)=>{let a=q(x),b=q(y),v=a[0]*b[1]-b[0]*a[1];return v<0n?-1:v>0n?1:0};
const pairKeys=['0,0','0,1','1,1'],tripleKeys=['0,0,0','0,0,1','0,1,1','1,1,1'];
const map=new Map();for(let c of uniform.claims){let k=c.key.join();need((c.kind==='pair'?pairKeys:c.kind==='triple'?tripleKeys:[]).includes(k)&&!map.has(k)&&cmp(c.lower,'0')>0,'uniform keys');map.set(k,c.lower)}
need(map.size===7,'uniform count');
const bands=[panel.panels,refine.rows,contact.rows,seam.slabs].flat().filter(x=>x.key.join()==='0,0'&&x.status==='PASS'&&cmp(x.extra,'0')>0).map(x=>({band:x.band||x.domain,extra:x.extra}));
need(bands.length===33,'band count');
const top='206465921/406465921';
for(let row of bands){let [l,h]=row.band;need(cmp(l,'-1')>=0&&cmp(l,h)<0&&cmp(l,top)<0,'band lower');if(cmp(h,top)>0)h=top;need(cmp(l,h)<0,'empty clipped band');row.physical=[l,h]}
const guard=new Function(SOURCE.guardPatch.split('if(require.main===module)')[0]+'\nreturn patch')();
let s=guard(SOURCE.pairSrc).split('if(typeof require!==')[0];
function rep(a,b){need(s.split(a).length===2,'patch anchor '+a);s=s.replace(a,b)}
rep('function verifyPair(cert,key,maxBoxes=450000){','function verifyPair(cert,key,maxBoxes=450000,band){');
rep('const top=tau(hi[s],hi[t]);','const top=tau(hi[s],hi[t]);const start=parse(band[0]),end=parse(band[1]);assert(cmp(start,neg(one))>=0&&cmp(start,end)<0&&cmp(end,top)<=0,"band physical root");');
rep('bern(angular(C,q(2*i-1),q(2*j-1)),neg(one),top)','bern(angular(C,q(2*i-1),q(2*j-1)),start,end)');
rep('box:[neg(one),top,lo[s],hi[s],lo[t],hi[t]]','box:[start,end,lo[s],hi[s],lo[t],hi[t]]');
rep('rootAngle:str(top)','rootAngle:str(end),rootLower:str(start)');
const bandVerifier=new Function(s+'\nreturn verifyPair')();
const v=makeVerifiers(SOURCE.pairSrc,SOURCE.guardPatch,SOURCE.tripleSrc);
const clone=()=>JSON.parse(JSON.stringify(cert)),check=z=>{let n=typeof z.visited==='number'?z.visited:z.nodes.visited;need(z.pass&&z.fullBinaryTree&&n===2*z.leaves-1&&z.failed===null&&(z.remaining===undefined||z.remaining===0),'incomplete tree');return n};
const counts={uniform:0,angular:0,uniformNodes:0,angularNodes:0};
let results=[];
if(mode==='verify'){
 for(let c of uniform.claims){let k=c.key.join(),z,x=clone();if(c.kind==='pair'){x.constants.beta[k]=rationalAdd(x.constants.beta[k],c.lower);z=v.pair(x,k,100000)}else z=v.triple(x,uniform,k,null,450000);counts.uniform++;counts.uniformNodes+=check(z);results.push({kind:c.kind,key:k,result:z})}
 for(let row of bands){let x=clone();x.constants.beta['0,0']=rationalAdd(rationalAdd(x.constants.beta['0,0'],map.get('0,0')),row.extra);let z=bandVerifier(x,'0,0',100000,row.physical);counts.angular++;counts.angularNodes+=check(z);need(cmp(z.rootLower,row.physical[0])===0&&cmp(z.rootAngle,row.physical[1])===0,'root mismatch');results.push({kind:'angular',band:row.band,result:z})}
 need(counts.uniform===7&&counts.angular===33,'sign count');
}
console.log(JSON.stringify({revision:REV,mode,counts,results,scope:mode==='preflight'?'Source/patch checks only. No sign execution.':'Seven uniform and 33 type00 angular exact continuous inequalities only. Ordinary000 and common proof remain separate; no native receipt.'},null,2));
