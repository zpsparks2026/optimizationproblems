'use strict';
// Multidegree (2,...,2) determinant Bernstein coefficient, multiplied by 16 D^4.
function coeff(x,y,D){let d2=D*D;
let [a,b,c,d,e,f]=x,[A,B,C,E,F,G]=y;
return 16*d2*d2-16*d2*(A+B+C+E+F+G)+4*D*(a*b*d+a*c*e+b*c*f+d*e*f)+16*(A*G+B*F+C*E)-2*(a*d*f*c+a*e*f*b+b*d*e*c)}
function exactCoeff(x,y,D){let d2=D*D;
let [a,b,c,d,e,f]=x,[A,B,C,E,F,G]=y;
return 16n*d2*d2-16n*d2*(A+B+C+E+F+G)+4n*D*(a*b*d+a*c*e+b*c*f+d*e*f)+16n*(A*G+B*F+C*E)-2n*(a*d*f*c+a*e*f*b+b*d*e*c)}
function maxBound(box,D,exact=false){const X=box.map(([l,h])=>[2*l,l+h,2*h]),Y=box.map(([l,h])=>[l*l,l*h,h*h]);if(exact){for(let i=0;i<6;i++){X[i]=X[i].map(BigInt);Y[i]=Y[i].map(BigInt)}}
let x=[],y=[],best=null,visits=0,stop=false;
function walk(i){if(stop)return;if(i===6){let v=exact?exactCoeff(x,y,BigInt(D)):coeff(x,y,D);visits++;if(best===null||v>best)best=v;if(v>=0)stop=true;return}let n=box[i][0]===box[i][1]?1:3;for(let j=0;j<n;j++){x[i]=X[i][j];y[i]=Y[i][j];walk(i+1);if(stop)return}}
walk(0);return {negative:!stop,max:String(best),visits}}
module.exports={maxBound,exactCoeff};
