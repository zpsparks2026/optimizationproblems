function audit(t) {
 const fail=(b,msg)=>{if(!b)throw Error(msg)};
 const bit=(i)=>1<<i, has=(v,i)=>(v>>>i)&1, low=v=>31-Math.clz32(v&-v);
 const basis=(cols)=>{
   let rows=[];
   for(let v of cols){for(let [p,u] of rows)if(has(v,p))v^=u;if(!v)continue;let p=low(v);rows=rows.map(([q,u])=>[q,has(u,p)?u^v:u]);rows.push([p,v]);rows.sort((a,b)=>a[0]-b[0]);}
   return rows;
 };
 const read=(cols,hole)=>{
   const old=basis(cols);let v=hole;
   for(const [p,u] of old)if(has(v,p))v^=u;
   fail(v!==0,"dependent hole");const d=low(v);let ell=bit(d);
   for(const [p,u] of old)if(has(u,d))ell^=bit(p);
   const P=old.map(x=>x[0]),s=P.length,start=s===4?0:P[s-5]+1;
   fail(d>=start&&d<start+9,"window");
   let sm=0;for(let p of P)if(p>=start&&p<start+9)sm|=bit(p-start);
   let matches=[];
   for(let H=0;H<t.stars.length;H++){let [upper,mask,arms]=t.stars[H];if(arms.includes(d-start)&& (upper?mask===(sm|bit(d-start)):mask===sm))matches.push(H);}
   fail(matches.length===1,"actual table lookup");const H=matches[0], [upper,,arms]=t.stars[H];
   let label=arms.map(i=>has(upper?ell:v,start+i)).join("");
   return {P,s,d,v,ell,H,label,start};
 };
 const sign=(z)=>{switch(z.H){case 18:return has(z.v,z.d+1)^has(z.ell,z.d-1);case 16:return has(z.v,z.s);case 1:return has(z.v,z.s+3);case 64:return has(z.ell,z.s-2);case 69:return has(z.ell,z.s-1);default:throw Error("unknown star")}};
 const equal=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
 let cases=[],total=0,active=0,controls=0;
 const patterns=[["R",-4,-3,18],["R",-3,-2,16],["R",-2,1,1],["L",-2,-1,18],["L",-1,0,64],["L",0,3,69]];
 // k=8 is the first physical rank (b>=8); k=9 is a second actual normalization. No sampling in the local coefficient space below.
 for(let k of [8,9])for(const [mode,da,db,H] of patterns){
   const a=k+da,b=k+db;let P=Array.from({length:mode==="R"?k-1:k-2},(_,i)=>i).concat(mode==="R"?[k+1]:[k+1,k+4]);
   let count=0,act=0;
   if(mode==="R"){
     const common=P.filter(p=>p!==a&&p!==b);
     // All 2^m possible canonical old-space coefficients at the two removed pivots.
     const slots=common.flatMap(p=>[a,b].filter(q=>q>p).map(q=>[p,q]));
     // All free coefficients of u_a/u_b at k-1 and k (the two skipped rows between old pivots).
     const tail=[a,b].flatMap(p=>[k-1,k].filter(q=>q>p&&!P.includes(q)&&!(p===k-2&&q===k-1)).map(q=>[p,q]));
     for(let m=0;m<(1<<slots.length);m++)for(let f=0;f<(1<<tail.length);f++){
       const U=new Map(P.map(p=>[p,bit(p)]));
       for(let i=0;i<tail.length;i++)if(has(f,i)){const[p,q]=tail[i];U.set(p,U.get(p)|bit(q));}
       let C=common.map(p=>{let x=U.get(p);for(let i=0;i<slots.length;i++)if(slots[i][0]===p&&has(m,i))x^=U.get(slots[i][1]);return x});
       let x=U.get(a),y=x^U.get(b); // add arbitrary common-column shifts: these do not affect either reader
       if(m&1)x^=C[0];if(m&2)y^=C[C.length-1];
       const r=read(C,x),s=read(C,y);
       fail(r.H===H&&s.H===H&&r.d===a&&s.d===a,"R source star");
       fail((r.v^s.v)===U.get(b)&&r.ell===s.ell,"R canonical difference");
       fail((sign(r)^sign(s))===1,"R sign");
       if(H===1){fail(r.label==="10"&&s.label==="10","R active label");act++;}
       count++;
     }
   } else {
     // Build actual common old A and canonical enlarged space B. All relevant free coefficients at skipped rows before b.
     const Q=P.concat([a,b]).sort((x,y)=>x-y);
     const free=[];
     for(const p of [a,b])for(let q=p+1;q<=k+5;q++)if(!Q.includes(q))free.push([p,q]);
     // All coefficients of common basis at the added pivots, where row ordering permits them; enforce Lu L zeros at k-2,k-1.
     const slots=P.flatMap(p=>[a,b].filter(q=>q>p&&!((p===k-3&&(q===k-2||q===k-1))||((p===k-4||p===k-5)&&q===k-1))).map(q=>[p,q]));
     // The relevant reader calculation is invariant under A-components. Enumerate every old-basis coefficient pattern, every canonical free bit and both c assignments.
     for(let m=0;m<(1<<slots.length);m++)for(let f=0;f<(1<<free.length);f++){
       let A=P.map(p=>{let x=bit(p);for(let i=0;i<slots.length;i++)if(slots[i][0]===p&&has(m,i))x|=bit(slots[i][1]);return x});
       // Additional forced-zero constraints at k-2,k-1 hold (no unlisted coefficients).
       let u=bit(a),v=bit(b);for(let i=0;i<free.length;i++)if(has(f,i)){const[p,q]=free[i];if(p===a)u|=bit(q);else v|=bit(q);}
       for(let c=0;c<2;c++){
         let x=u^(c?v:0),y=x^v;
         if(m&1)x^=A[0];if(m&2)y^=A[A.length-1];
         const r=read([...A,x],y),s=read([...A,y],x);
         fail(r.H===H&&s.H===H&&r.d===b&&s.d===b,"L source star");
         fail(r.v===s.v&&has(r.ell^s.ell,a)===1,"L canonical difference");
         fail((sign(r)^sign(s))===1,"L sign");
         if(H===64||H===69){fail(r.label==="01"&&s.label==="01","L active label");act++;}
         count++;
       }
     }
   }
   cases.push({mode,k,a_relative:da,b_relative:db,star:H,physical_pairs:count,active_pairs:act});total+=count;active+=act;
 }
 // Actual adversarial R example: deleting the extra zero changes the two-arm label despite opposite signs.
 const k=8,P=[0,1,2,3,4,5,6,9],C=P.filter(p=>p!==6&&p!==9).map(bit),x=bit(6)|bit(7),y=x^bit(9);
 const q=read(C,x),r=read(C,y);fail(q.H===1&&r.H===1&&q.label==="11"&&r.label==="11","control extra zero");controls++;
 // Without ell term on L star18, the residual-only sign is the same. Without v term in R star18, ell-only sign is same.
 const CR=[0,1,2,3,6,9].map(bit),RR=[read(CR,bit(4)),read(CR,bit(4)|bit(5))];
 fail(RR.every(z=>z.H===18)&&RR[0].ell===RR[1].ell&&sign(RR[0])!==sign(RR[1]),"control R single reader");controls++;
 const AL=[0,1,2,3,4,5,9,12].map(bit),LL=[read([...AL,bit(6)],bit(6)|bit(7)),read([...AL,bit(6)|bit(7)],bit(6))];
 fail(LL.every(z=>z.H===18)&&LL[0].v===LL[1].v&&sign(LL[0])!==sign(LL[1]),"control L single reader");controls++;
 return {source_stars:[1,16,18,64,69].map(i=>[i,t.stars[i]]),cases,total,active,controls,scope:"exhaustive specified canonical coefficient patterns in physical representatives at ranks 8 and 9, arbitrary-rank proof separately; not full cap enumeration"};
}
const fs=require('node:fs'),crypto=require('node:crypto');const raw=fs.readFileSync(process.argv[2]);if(crypto.createHash('sha256').update(raw).digest('hex')!=='d16da24a2cca4162cc6371b3d47009007a584d21e3bf7f8b7e1f9d9999afee8f')throw Error('source hash mismatch');console.log(JSON.stringify(audit(JSON.parse(raw)),null,2));
