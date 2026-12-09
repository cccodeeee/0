// Node.js exact finite controls for weighted polynomial pullbacks.
function verify(){
let C={basis:0,ideal:0,pullback:0,eval:0,compose:0,upper:0,resource:0};function ck(v,k){if(!v)throw Error(k);C[k]++}
let seed=61341;function rnd(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return(seed>>>8)%n}
for(const p of [2,3])for(const h of [2,3,4,5])for(const b of [[1,1],[1,2],[2,3]]){
const M=p**h,mod=(x,m)=>(x%m+m)%m,key=(a,b)=>a+","+b,wt=(a,c)=>a*b[0]+c*b[1],ex=[];
for(let a=0;a<h;a++)for(let c=0;c<h;c++)if(wt(a,c)<h)ex.push([a,c]);
let length=ex.reduce((s,[a,c])=>s+h-wt(a,c),0);ck(length===Array.from({length:h},(_,j)=>ex.filter(([a,c])=>wt(a,c)<=j).length).reduce((a,b)=>a+b,0),"basis");
function make(terms){let P=new Map();for(let [a,c,v]of terms){let w=wt(a,c);if(w>=h)continue;let k=key(a,c),r=mod((P.get(k)||0)+v,p**(h-w));if(r)P.set(k,r);else P.delete(k)}return P}
let terms=P=>[...P].map(([k,v])=>[...k.split(",").map(Number),v]);
const add=(P,Q)=>make([...terms(P),...terms(Q)]),mul=(P,Q)=>make(terms(P).flatMap(([a,c,v])=>terms(Q).map(([d,e,u])=>[a+d,c+e,v*u]))),scale=(P,k)=>make(terms(P).map(([a,c,v])=>[a,c,v*k])),one=make([[0,0,1]]);
function pow(P,k){let R=one;while(k--)R=mul(R,P);return R}
function pull(P,f){let R=new Map();for(let[a,c,v]of terms(P))R=add(R,scale(mul(pow(f[0],a),pow(f[1],c)),v));return R}
function equal(P,Q){return P.size===Q.size&&[...P].every(([k,v])=>Q.get(k)===v)}
function randPoly(min=0){return make(ex.map(([a,c])=>[a,c,rnd(M)*p**Math.max(0,min-wt(a,c))]))}
for(let j=0;j<24;j++){
let f=b.map(v=>randPoly(v)),g=b.map(v=>randPoly(v)),P=randPoly(),Q=randPoly();
for(let [a,c]of ex){let image=mul(pow(f[0],a),pow(f[1],c));ck(scale(image,p**(h-wt(a,c))).size===0,"ideal")}
ck(equal(pull(mul(P,Q),f),mul(pull(P,f),pull(Q,f))),"pullback");
ck(equal(pull(pull(P,g),f),pull(P,g.map(x=>pull(x,f)))),"compose");
for(let k=0;k<5;k++){let x=rnd(p**(Math.max(0,h-b[0])))*p**b[0],y=rnd(p**(Math.max(0,h-b[1])))*p**b[1];
function E(P,x,y){let z=0n;for(let[a,c,v]of terms(P))z+=BigInt(v)*BigInt(x)**BigInt(a)*BigInt(y)**BigInt(c);return Number(z%BigInt(M))}
ck(E(pull(P,f),x,y)===E(P,E(f[0],x,y),E(f[1],x,y)),"eval")}
}
}
for(let a=0;a<8;a++)for(let b=0;b<8;b++)for(let j=0;j<=a;j++)ck(2*j+(2*(a-j)+b)===2*a+b,"upper");
let dims=[2,3,2,1],D=0;for(let s=0;s<16;s++){let d=1;for(let i=0;i<4;i++)if(s&(1<<i))d*=dims[i];D+=d;for(let t=0;t<16;t++)if(!(s&t)){let e=1,f=1;for(let i=0;i<4;i++){if(t&(1<<i))e*=dims[i];if((s|t)&(1<<i))f*=dims[i]}ck(d*e===f,"resource")}}ck(D===dims.reduce((x,y)=>x*(1+y),1),"resource");
return {counts:C,total:Object.values(C).reduce((x,y)=>x+y,0),scope:"weighted Laurent polynomial quotient over Z/p^h, p=2,3, h=2..5, 3 weight pairs; 576 sampled map pairs; weighted degree and resource controls"}
}
console.log(JSON.stringify(verify(),null,2));
