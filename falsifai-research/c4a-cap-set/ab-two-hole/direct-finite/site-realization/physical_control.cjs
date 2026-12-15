// Actual physical finite witness control, not a competitive bound.
function verifyPhysical(rows,source) {
  const req=(p,m)=>{if(!p)throw Error(m)};
  const bit=(r,k)=>(r>>k)&1;
  const slots=[2,3,5,6,7], bits=[2,3,4,5,6,7], off={2:0,3:7,4:14,5:15,6:22,7:29};
  const hole=(j,k)=>(j===14&&k===2)||(j===27&&k===5);
  const arr=n=>{let m=source.match(new RegExp("^def\\s+"+n+"\\s*:\\s*List Nat\\s*:=\\s*\\[([^\\]]*)\\]","m"));req(m,"array "+n);return m[1].split(",").map(s=>Number(s.trim()))};
  const ctr=n=>{let m=source.match(new RegExp("^def\\s+"+n+"\\s*:\\s*Nat\\s*:=\\s*([0-9]+)","m"));req(m,"center "+n);return Number(m[1])};
  const g29=n=>[...arr(n+"_iso"),ctr(n+"_ctr"),...arr(n+"_p"),...arr(n+"_n")];
  const side=n=>[...arr(n+"_iso"),ctr(n+"_ctr"),...g29(n+"1"),...g29(n+"2")];
  const M=[...arr("M_E"),...arr("M_C"),...side("Mp"),...side("Mn")];
  const U=[...arr("U_iso"),...arr("U_zero"),...arr("U_pos"),...arr("U_neg")];
  req(rows.length===27&&new Set(rows).size===27,"source rows");
  req(new Set(M).size===182&&M.length===182&&new Set(U).size===200&&U.length===200,"source cardinalities");
  req([...M,...U].every(x=>Number.isInteger(x)&&x>=0&&x<2187),"alphabet point range");
  const Mset=new Set(M), Uset=new Set(U), MP=M.slice(0,2), UP=U.slice(0,2);
  const digits=x=>{const d=[];for(let k=0;k<7;k++){d.push(x%3);x=Math.floor(x/3)}return d};
  const undigits=d=>d.reduce((s,x,k)=>s+x*3**k,0);
  const ports=(r,j)=>j<14?[bit(r,0),1-bit(r,1)]:[bit(r,1),1-bit(r,0)];
  const macro=(s,t,root)=>{
    let q=new Map([[root*2,[]]]);
    for(let j=0;j<28;j++){
      let nxt=new Map();
      for(let [key,path] of q)for(let r of rows){
        if(j===14&&bit(r,2)!==s||j===27&&1-bit(r,5)!==t)continue;
        const [a,b]=ports(r,j);
        if(a!==Math.floor(key/2))continue;
        const k=2*b+Number(Boolean(key%2)||r===236);
        if(!nxt.has(k))nxt.set(k,[...path,r]);
      }q=nxt;
    }
    const p=q.get(2*root+1);req(p?.length===28,"blocker walk");
    req(bit(p[14],2)===s&&1-bit(p[27],5)===t&&p.includes(236),"actual endpoint/admission");
    let current=root;for(let j=0;j<28;j++){let [a,b]=ports(p[j],j);req(current===a,"internal port");current=b}
    req(current===root,"closed walk");return p;
  };
  const samples=new Map();for(let s=0;s<2;s++)for(let t=0;t<2;t++)for(let root=0;root<2;root++)samples.set(`${s}${t}${root}`,macro(s,t,root));
  const rawCoord=(j,k,h)=>36*j+off[k]+h;
  const index=(b,j,k,h)=>{const u=rawCoord(j,k,h);return 994*b+u-7*Number(u>=511)-7*Number(u>=994)};
  const third=(x,y)=>{let z="";for(let i=0;i<x.length;i++)z+=String((6-(x.charCodeAt(i)-48)-(y.charCodeAt(i)-48))%3);return z};
  const make=(path,a,b,scalarMask)=>{
    const n=path.length,direct=[],packed=new Array(994*n);let ordinary=0,marked=0,unmarked=0;
    for(let m=0;m<n;m++)for(let j=0;j<28;j++)for(let k of bits){
      if(hole(j,k))continue;
      const mark=bit(path[m][j],k);
      let d;
      if(k===4){
        if(mark)d=[0];
        else{d=[ordinary<2?1+((scalarMask>>ordinary)&1):1];ordinary++;}
      }else{
        if(mark)marked++;else unmarked++;
        d=digits(mark?MP[a]:UP[b]);
        req((mark?Mset:Uset).has(undigits(d)),"actual seven-site alphabet");
      }
      for(let h=0;h<d.length;h++){let pos=index(m,j,k,h);req(packed[pos]===undefined,"coordinate collision");packed[pos]=d[h];direct.push(d[h])}
    }
    req(marked>0&&unmarked>0&&ordinary>=2,"nontrivial factors");
    req(direct.length===994*n&&packed.length===direct.length&&packed.every((x,i)=>x===direct[i]),"explicit/direct realization disagreement");
    return direct.join("");
  };
  let results=[];
  for(let n=1;n<=2;n++){
    const witness=new Set(),owners=new Map();let paths=0;
    for(let mid=0;mid<2**(n-1);mid++)for(let roots=0;roots<2**n;roots++){
      const s=[0];for(let i=0;i<n-1;i++)s.push((mid>>i)&1);s.push(0);
      const path=[];for(let i=0;i<n;i++)path.push(samples.get(`${s[i]}${s[i+1]}${(roots>>i)&1}`));
      paths++;
      for(let a=0;a<2;a++)for(let b=0;b<2;b++)for(let q=0;q<4;q++){
        const x=make(path,a,b,q);req(!witness.has(x),"duplicate physical point across/within path");witness.add(x);owners.set(x,paths);
      }
    }
    const w=[...witness];req(w.length===16*paths,"exact product cardinality");let pairs=0,cross=0;
    for(let i=0;i<w.length;i++)for(let j=i+1;j<w.length;j++){
      const z=third(w[i],w[j]);req(!witness.has(z),"nontrivial zero-sum triple");pairs++;if(owners.get(w[i])!==owners.get(w[j]))cross++;
    }
    const bad=third(w[0],w[1]);req(!witness.has(bad),"negative control setup");const mutated=new Set(w);mutated.add(bad);req(mutated.has(third(w[0],w[1])),"negative control missed");
    results.push({macros:n,dimension:994*n,paths,points:w.length,unordered_distinct_pairs:pairs,cross_path_pairs:cross,duplicates:0,nontrivial_lines:0,added_third_control_rejected:true});
  }
  return {source_alphabet_sizes:[M.length,U.length],sample_macro_count:samples.size,results};
}
if(typeof module!=="undefined"&&require.main===module){
  const fs=require("fs"), crypto=require("crypto");
  const rows=fs.readFileSync(process.argv[2],"utf8").trim().split(/\s+/).map(Number);
  const source=fs.readFileSync(process.argv[3]);
  const sha=(alg,x)=>crypto.createHash(alg).update(x).digest("hex");
  if(sha("sha256",rows.join(" ")+"\n")!=="57f87eb5d98fa7c7be81ec1a4d11b73954e7e90886eefb4b519448e344114f65")throw Error("row digest");
  if(sha("sha1",Buffer.concat([Buffer.from("blob "+source.length+"\0"),source]))!=="a67641f6dec701df9e57609567cf2e560a47adc6")throw Error("alphabet git blob digest");
  console.log(JSON.stringify(verifyPhysical(rows,source.toString("utf8")),null,2));
}
