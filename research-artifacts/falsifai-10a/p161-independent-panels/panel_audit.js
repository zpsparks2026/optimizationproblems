function audit(source,raw,result){
 const ck=(b,m)=>{if(!b)throw Error(m)},get=s=>new Function(s+"\nreturn panelVerify;")(),fn=get(source);
 const marker="// On unit circle the common z^p and auxiliary unit factor have modulus one.";
 const extra=`
 const aa=Dk[1],bb=Dk[2],cc=Dk[3],dd=Dk[4],aa2=mul(aa,aa),aa3=mul(aa2,aa),aa4=mul(aa3,aa);
 const explicit=new Map([
 ["0,1",[1n]],["0,2",[7n]],["0,3",[6n]],["0,4",[1n]],
 ["1,0",dd],["1,1",add(add(timesP(aa,4n),timesP(bb,6n)),timesP(cc,4n))],
 ["1,2",add(timesP(aa,12n),timesP(bb,6n))],["1,3",timesP(aa,4n)],
 ["2,0",add(timesP(mul(aa,cc),4n),timesP(mul(bb,bb),3n))],
 ["2,1",add(timesP(aa2,6n),timesP(mul(aa,bb),12n))],["2,2",timesP(aa2,6n)],
 ["3,0",timesP(mul(aa2,bb),6n)],["3,1",timesP(aa3,4n)],["4,0",aa4]]);
 ck(explicit.size===14&&[...explicit].every(([k,v])=>equal(jets.get(k),v)),"all14 closed form identity");
 `;
 ck(source.includes(marker),"audit injection anchor");
 const exact=get(source.replace(marker,extra+"\n "+marker))(raw,4,[]);
 ck(exact.jet_count===14,"jet count");
 const pick=[0,1,447,448,767],part=fn(raw,4,pick);
 ck(JSON.stringify(part.rows)===JSON.stringify(pick.map(i=>result.rows[i])),"readback replay");
 let failures=[],bad=(name,f)=>{try{f()}catch(e){failures.push([name,String(e)]);return}throw Error("accepted "+name)};
 bad("missing energy",()=>fn(raw.replace(/E [^,]+,/,"E "),4,[]));
 bad("P mutation",()=>fn(raw.replace("905584516072086912","905584516072086913"),4,[]));
 bad("nonmonotone energy",()=>fn(raw.replace("9471241,","999999999999999,"),4,[]));
 bad("invalid split",()=>fn(raw,3,[]));
 bad("half-angle mutation",()=>get(source.replace("halfSteps=11+Math.log2(split)","halfSteps=10+Math.log2(split)"))(raw,4,[]));
 const low=fn(raw.replace("OLD 189257,","OLD 1,"),4,[0]);ck(low.fail===1&&low.pass===0,"reduced cap negative");
 const R=result.rows,slack=R.map(x=>BigInt(x[2])-BigInt(x[1]));
 ck(R.length===768&&R.every((x,i)=>x[0]===i&&BigInt(x[1])>0n&&slack[i]>0n),"all strict");
 return {all14_closed_form:true,spot_panel_readback:part.rows,negative_controls:failures.concat([["reduced cap","comparison rejected"]]),min_slack:slack.reduce((x,y)=>x<y?x:y).toString(),max_slack:slack.reduce((x,y)=>x>y?x:y).toString(),old_sum_sq:R.reduce((s,x)=>s+BigInt(x[2])**2n,0n).toString(),new_sum_sq:R.reduce((s,x)=>s+BigInt(x[1])**2n,0n).toString()};
}
