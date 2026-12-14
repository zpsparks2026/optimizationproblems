/* Public replay helper. Uses only locally supplied, pinned source and witness. */
const fs=require('fs'), crypto=require('crypto');
const sha1=b=>crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex');
const read=(p,s)=>{const b=fs.readFileSync(p);if(sha1(b)!==s)throw Error('pin '+p);return b};
const src=read(process.argv[2],'91daca6c6caecb5833cb9e302fb6c31a88b2275e').toString();
const witness=JSON.parse(read(process.argv[3],'20619f5bca2f11c91b847f197a8cb15171502e87'));
const expected=JSON.parse(read(process.argv[4],'7fb3c4ede6ef62f379698484270d9e2631ca1ff9'));
const boundary="\nconst fs=require('fs'),crypto=require('crypto');";
const cut=src.indexOf(boundary);if(cut<0)throw Error('wrapper boundary');
const needle='return{N,n,B,scale:String(S),weightSum:String(weightSum),H:String(H),quadratureIdentities';
const body=src.slice(0,cut);if(body.split(needle).length!==2)throw Error('grid extraction anchor');
const fn=new Function(body.replace(needle,'return{N,n,B,scale:String(S),weightSum:String(weightSum),H:String(H),grid:grid.map(z=>z.map(String)),quadratureIdentities')+'\nreturn momentProof;')();
const actual=fn(witness);const {grid,...result}=actual;
for(const k of Object.keys(expected))if(JSON.stringify(result[k])!==JSON.stringify(expected[k]))throw Error('prior moment result mismatch '+k);
if(grid.length!==961)throw Error('grid length');
console.log(JSON.stringify({N:actual.N,n:actual.n,B:actual.B,scale:actual.scale,H:actual.H,grid}));
