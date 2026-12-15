export function verifyAggregate(n,f){
 const S=1n<<80n,ceil=x=>(x+2047n)/2048n;
 if(n.scale!==String(S)||f.scale!==String(S)||n.rows.length!==544||f.rows.length!==960||n.near_stop!==1088||f.start!==1088||f.stop!==2048||f.split!==1)throw Error("profile");
 let a=0n,b=0n;
 for(let i=0;i<n.rows.length;i++){let x=n.rows[i],v=BigInt(x.squared_upper_fixed);if(x.start!==2*i||x.stop!==2*i+2||x.ri<406||x.ri>494||v<0n)throw Error("near cover");a+=2n*v}
 for(let i=0;i<f.rows.length;i++){let x=f.rows[i],v=BigInt(x.mean_square_upper_fixed);if(x.panel!==1088+i||v<0n)throw Error("far cover");b+=v}
 const M=ceil(a)+ceil(b);if(String(ceil(a))!==n.near_mean_square_fixed||String(ceil(b))!==n.far_mean_square_fixed||String(ceil(b))!==f.new_selected_mean_square_fixed||String(M)!==n.combined_mean_square_fixed)throw Error("squared sum mismatch");
 if(M>=823827n**2n*S)throw Error("cap failure");
 return {M:String(M),scale:String(S),strict_cap:"823827",slack:String(823827n**2n*S-M)}
}
export function verifyJoint(m,d){
 const S=1n<<120n,B=1173223864337317833232030203593058008n,w=3475676288875n,P=4175892906503776358826876457663558432n,O=(10n**10n-8183n)*10n**24n+8183n*115776782209666459483199n,Q=10n**34n,H=10n**15n,D=10n**10n;
 m=BigInt(m);d=BigInt(d);if(m<0n||d<=0n)throw Error("mean square");
 function gate(t,e){let g=2n*t*(B*H*Q-S*e*O)-D*P*H*Q;return g>0n&&g*g*d>4n*t*t*S*w*m*H*H*O*O}
 let out=[];for(let t of [17796685580n,17796685552n,17796685465n]){if(!gate(t,0n))throw Error("frozen gate fails");let l=0n,u=1000000000n;while(u-l>1n){let x=(l+u)/2n;if(gate(t,x))l=x;else u=x;}if(!gate(t,l)||gate(t,l+1n))throw Error("boundary");out.push({target_numerator:String(t),target_denominator:String(D),additional_head_error_numerator:String(l),error_denominator:String(H),next_unit_rejected:true})}return out;
}
