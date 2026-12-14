'use strict';
// Public source bridge, authored by falsIF.ai. No upstream witness files redistributed.
// The ordinary000 verifier is the pinned in-house exact chord implementation, not Li's C++.
const fs=require('node:fs'),path=require('node:path'),crypto=require('node:crypto');
const {execFileSync}=require('node:child_process');
const REV='c575eb63575aa1634cbf98afc3a47627136a9fce';
const ROOT='preprints/D4/verify/graph/work/completed/2026-11-24-optimization-audit/d4resume/proof/';
const PANEL=ROOT+'source/work/active/g-aa0defb93b9f/d4/cc27-mid/schur/residual-5555/';
const SPECS={
 uniform:['preprints/D4/data/uniform-a22.json','8ca904ece7af956650e7c4a9e02443de0d9cda87'],
 cert:['preprints/D4/data/families/G25w_a22_0.cert.json','56de3e1130f04313d3659f66a8e4ccbdaa4a33c9'],
 panels:[PANEL+'all-edges-1/panels.json','eecb481377e7fc4ef82967287f4471087a9e3e0c'],
 refine:[PANEL+'refine-panels-1/extras.json','0e3ba5cec785805c1dff6e72ec0e448cddf6f044'],
 contact:[PANEL+'contact-1/extras.json','9ee727015503aca4c2b03e7329a391aae4a5a33d'],
 seam:[ROOT+'contacts_replay/result.json','ae1fc99deeb4b29a320cc46775d0ef0e3a00ee31']
};
const need=(c,m)=>{if(!c)throw Error(m)};
const blob=b=>crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex');
function checked(b,h){need(blob(b)===h,'blob mismatch '+h);return b}
const [mode,upstream,dir]=process.argv.slice(2);
need(['project','verify'].includes(mode)&&upstream&&dir,'usage: node reconstruct_geometry.cjs project|verify UPSTREAM NEW_OUTPUT_DIRECTORY');
const git=(...args)=>execFileSync('git',['-C',path.resolve(upstream),...args],{maxBuffer:64*1024*1024});
need(git('rev-parse','HEAD').toString().trim()===REV,'upstream commit');
let raw={},src={};for(let [name,[p,h]] of Object.entries(SPECS)){raw[name]=checked(git('show',REV+':'+p),h);src[name]=JSON.parse(raw[name])}
let project=x=>({key:x.key,band:x.band||x.domain,extra:x.extra,status:x.status});
let input={claims:src.uniform.claims,panels:[src.panels.panels,src.refine.rows,src.contact.rows].map(a=>a.map(project))},seam={slabs:src.seam.slabs.map(project)};
need(input.claims.length===7&&input.panels.map(a=>a.length).join()==='27,23,26'&&seam.slabs.length===17,'projection counts');
const p=path.join(__dirname,'verify_correlated_chord.cjs');checked(fs.readFileSync(p),'13667a138cb2acdd3224dcb53dcb00dfb3bf6723');
const verifier=require(p);
let keys=['0,0','0,1','1,1'],counts=keys.map(k=>verifier.buildTiles(input,seam,k).length);
need(counts.join()==='33,30,30','tile counts');
const out=path.resolve(dir);need(!fs.existsSync(out),'output must not exist');fs.mkdirSync(out,{recursive:false});
fs.writeFileSync(path.join(out,'uniform.json'),raw.uniform);
let info={revision:REV,sourcePins:SPECS,claims:7,panels:[27,23,26],slabs:17,tileCounts:counts,scope:'Source projection only; not mathematical proof or native receipt.'};
if(mode==='verify'){
 const target={types:[0,0,0],gain:'72014820551303/1000000000000000000000',marked:false};
 const r=verifier.run(src.cert,input,seam,target,100000);
 let v=r.result;need(v.certified&&!v.failed&&!v.unresolved&&v.boxes===2*(v.pass+v.exclude+v.mpass+v.refined+v.chordClosed)-1,'incomplete ordinary000');
 need(r.tileCounts.join()==='33,33,33'&&v.boxes===23063,'ordinary regression');
 const s=JSON.stringify(r,null,2),formats=[Buffer.from(s),Buffer.from(s+'\n')],prior='34ed5afc9523403de1ccbcc01b18da3d11f948a3';
 const match=formats.find(b=>blob(b)===prior);need(match,'ordinary result byte identity');
 fs.writeFileSync(path.join(out,'ordinary-result.json'),match);
 info.ordinary=v;info.scope='Ordinary000 exact replay conditional on uniform and angular signs and typed kernel; not full proof or native receipt.';
}
fs.writeFileSync(path.join(out,'projection-result.json'),JSON.stringify(info,null,2)+'\n');
console.log(JSON.stringify(info,null,2));
