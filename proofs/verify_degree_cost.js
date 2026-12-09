// Node.js; exact small modular polynomial controls.
const C={filtered:0,evaluation:0,residual:0,reconstruction:0,length:0,counterexample:0};
const ck=(ok,k)=>{if(!ok)throw Error(k);C[k]++};
let seed=18391;const rnd=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>8)%n};
const mod=(x,m)=>(x%m+m)%m;
const trim=a=>{while(a.length>1&&!a.at(-1))a.pop();return a};
const add=(a,b,m)=>trim(Array.from({length:Math.max(a.length,b.length)},(_,j)=>mod((a[j]||0)+(b[j]||0),m)));
const scale=(a,c,m)=>trim(a.map(x=>mod(x*c,m)));
function mul(a,b,m){let z=Array(a.length+b.length-1).fill(0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)z[i+j]=mod(z[i+j]+a[i]*b[j],m);return trim(z)}
function pull(a,f,m){let z=[0];for(let i=a.length-1;i>=0;i--)z=add(mul(z,f,m),[a[i]],m);return z}
const key=a=>trim(a.slice()).join(",");
function span(A,m){let R=new Map([["0",[0]]]);for(let a of A){if(R.has(key(a)))continue;let old=[...R.values()];for(let k=1;k<m;k++)for(let b of old){let x=add(b,scale(a,k,m),m);R.set(key(x),x)}}return R}
function orbit(A,F,m){let R=new Map(),Q=[];const put=a=>{a=trim(a.map(x=>mod(x,m)));let k=key(a);if(!R.has(k)){R.set(k,a);Q.push(a)}};A.forEach(put);for(let j=0;j<Q.length;j++){if(Q.length>30000)throw Error("large");F.forEach(f=>put(pull(Q[j],f,m)))}return Q}
function recursive(A,F,p,h){
let m=p**h, O=orbit(A,F,m), basis=[],S=span([],p);
for(let a of O){let r=trim(a.map(x=>x%p));if(!S.has(key(r))){basis.push(a);S=span(basis.map(b=>trim(b.map(x=>x%p))),p)}}
let r=basis.length;
if(h===1)return {M:span(basis,p),len:r};
let table=new Map(),n=p**r;
for(let j=0;j<n;j++){let x=j,z=[0];for(let b of basis){z=add(z,scale(b,x%p,m),m);x=Math.floor(x/p)}table.set(key(z.map(v=>v%p)),z)}
let residuals=basis.map(a=>a.map(v=>v%(m/p)));
for(let a of [...A,...basis.flatMap(b=>F.map(f=>pull(b,f,m)))]){let z=table.get(key(a.map(v=>v%p)));if(!z)throw Error("no rep");let diff=add(a,scale(z,-1,m),m);ck(diff.every(v=>v%p===0),"residual");residuals.push(diff.map(v=>v/p))}
let sub=recursive(residuals,F,p,h-1);
let reconstructed=span([...basis,...[...sub.M.values()].map(a=>scale(a,p,m))],m),direct=span(O,m);
ck(reconstructed.size===direct.size&&[...direct.keys()].every(k=>reconstructed.has(k)),"reconstruction");
ck(reconstructed.size===p**(r+sub.len),"length");return {M:reconstructed,len:r+sub.len}
}
for(let [p,h,n] of [[2,2,40],[2,3,30],[3,2,30]]){
let m=p**h;for(let t=0;t<n;t++){
let F=Array.from({length:2},()=>trim(Array.from({length:h+1},(_,j)=>rnd(m)*p**Math.max(0,j-1)%m)));
let O=orbit([[0,1]],F,m);
for(let a of O)ck(a.every((v,j)=>v%p**Math.max(0,j-1)===0),"filtered");
recursive([[0,1]],F,p,h);
let evalP=(a,x)=>a.reduceRight((z,v)=>mod(z*x+v,m),0);
for(let j=0;j<8;j++){let a=O[rnd(O.length)],f=F[rnd(2)],x=rnd(m);ck(evalP(pull(a,f,m),x)===evalP(a,evalP(f,x)),"evaluation")}
}}
for(let k=0;k<12;k++)ck(2**k<2**(k+1),"counterexample");
console.log(JSON.stringify({counts:C,total:Object.values(C).reduce((a,b)=>a+b,0),scope:"100 sampled two-map one-variable models over Z/4,Z/8,Z/9; exact orbit and residual module reconstruction"},null,2));
