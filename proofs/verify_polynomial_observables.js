// Node.js: exact finite controls for polynomial invariant windows and explicit decoders.
const C={invariant:0,descent:0,orbit:0,stop:0,decoder:0,shear:0,relation:0};const ck=(v,k)=>{if(!v)throw Error(k);C[k]++};
let seed=725381;function rnd(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return(seed>>>9)%n}
function algebra(p,d,D){
const mod=x=>(x%p+p)%p,zero=Array(d).fill(0),key=a=>a.join(","),make=terms=>{let M=new Map();for(let[a,c]of terms){let k=key(a),v=mod((M.get(k)||0)+c);if(v)M.set(k,v);else M.delete(k)}return M},terms=P=>[...P].map(([k,c])=>[k.split(",").map(Number),c]),sum=(A,B)=>make([...terms(A),...terms(B)]),scale=(A,c)=>make(terms(A).map(([a,v])=>[a,c*v])),mul=(A,B)=>make(terms(A).flatMap(([a,c])=>terms(B).map(([b,e])=>[a.map((x,i)=>x+b[i]),c*e]))),one=make([[zero,1]]),vars=zero.map((_,i)=>make([[zero.map((_,j)=>+(i===j)),1]]));
function pow(A,k){let B=one;while(k--)B=mul(B,A);return B}
function pull(A,F){let R=new Map();for(let[a,c]of terms(A)){let B=one;for(let i=0;i<d;i++)B=mul(B,pow(F[i],a[i]));R=sum(R,scale(B,c))}return R}
function exps(n,b){if(n===0)return [[]];let L=[];for(let i=0;i<=b;i++)for(let x of exps(n-1,b-i))L.push([i,...x]);return L}
const ex=exps(d,D),dim=ex.length,idx=new Map(ex.map((a,i)=>[key(a),i])),encode=P=>{let r=0;for(let[k,c]of P){let j=idx.get(k);if(j===undefined)return -1;r+=c*p**j}return r},decode=n=>make(ex.map(a=>{let c=n%p;n=Math.floor(n/p);return[a,c]})),eq=(A,B)=>A.size===B.size&&[...A].every(([k,c])=>B.get(k)===c);
return{mod,zero,make,terms,sum,scale,mul,one,vars,pow,pull,ex,dim,encode,decode,eq}
}
for(let [p,d,D,cases]of [[2,2,2,180],[3,1,3,100],[2,1,4,80]]){
let a=algebra(p,d,D),N=p**a.dim,all=Array.from({length:N},(_,i)=>a.decode(i)),ex2=a.ex.filter(x=>x.reduce((s,y)=>s+y,0)<=2);
for(let n=0;n<cases;n++){
let F=Array.from({length:2},()=>Array.from({length:d},()=>a.make(ex2.map(x=>[x,rnd(p)]))));
let tab=all.map(P=>F.map(f=>a.encode(a.pull(P,f))));
let S=new Set(Array.from({length:N},(_,i)=>i)),steps=0;
while(true){let R=new Set([...S].filter(j=>tab[j].every(k=>S.has(k))));if(R.size===S.size)break;S=R;steps++}
let dim=0;while(p**dim<S.size)dim++;ck(p**dim===S.size&&steps<=a.dim-dim,"stop");
for(let j=0;j<N;j++){
let Q=[j],seen=new Set(Q),safe=true;for(let t=0;t<Q.length&&safe;t++)for(let k of tab[Q[t]]){if(k<0){safe=false;break}if(!seen.has(k)){seen.add(k);Q.push(k)}}
ck(S.has(j)===safe,"orbit");
ck(tab[j].every(k=>k===j)===F.every(f=>a.eq(a.pull(all[j],f),all[j])),"invariant");
if(S.has(j))ck(tab[j].every(k=>S.has(k)),"descent")
}
}
}
for(let p of [2,3,5,7,11]){
let a=algebra(p,2,4),[x,y]=a.vars,z=a.sum(y,a.scale(a.pow(x,2),-1)),F=[z,a.sum(x,a.pow(z,2))];
ck(a.eq(a.pull(z,F),x)&&a.eq(a.pull(x,F),z),"relation");ck(F.every((f,i)=>a.eq(a.pull(f,F),a.vars[i])),"relation");ck(a.eq(a.sum(z,a.pow(x,2)),y),"decoder");
let a2=algebra(p,2,4),[u,v]=a2.vars;let lift=[u,v,a2.pow(u,2)],rel=a2.sum(lift[2],a2.scale(a2.pow(lift[0],2),-1));ck(!rel.size,"relation");
}
for(let p of [5,7,11,13,17,19,23]){
let a=algebra(p,2,3),[x,y]=a.vars,inv6=1;while(6*inv6%p!==1)inv6++;
let h=a.scale(a.mul(a.mul(x,a.sum(x,a.scale(a.one,-1))),a.sum(a.scale(x,2),a.scale(a.one,-1))),inv6);
let F=[a.sum(x,a.one),a.sum(y,a.pow(x,2))],z=a.sum(y,a.scale(h,-1));
ck(a.eq(a.sum(a.pull(h,F),a.scale(h,-1)),a.pow(x,2)),"shear");ck(a.eq(a.pull(z,F),z),"shear");ck(a.eq(a.sum(z,h),y),"decoder")
}
console.log(JSON.stringify({counts:C,total:Object.values(C).reduce((a,b)=>a+b,0),scope:"360 sampled two-map systems, all polynomials in small formal degree windows; independently enumerate forward orbits; exact nonlinear involution and shear identities in finite fields"},null,2));
