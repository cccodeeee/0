// Node.js: exact finite controls for common augmentation and precision recovery.
function verify(){
const C={individual:0,common:0,targetOnly:0,monotone:0,three:0,precision:0,threshold:0,scaledCriterion:0};
const ck=(v,k)=>{if(!v)throw Error(k);C[k]++};
let seed=87123;const rnd=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return(seed>>>8)%n};
for(const [p,h,cases] of [[2,1,100],[3,1,100],[2,2,100],[2,3,80],[3,2,80]]){
const m=p**h,mod=x=>(x%m+m)%m,all=Array.from({length:m*m},(_,i)=>i),vec=i=>[i%m,Math.floor(i/m)],enc=(x,y)=>mod(x)+m*mod(y),add=(a,b)=>{let[x,y]=vec(a),[u,v]=vec(b);return enc(x+u,y+v)},scale=(a,k)=>{let[x,y]=vec(a);return enc(k*x,k*y)},sum=(A,B)=>new Set([...A].flatMap(a=>[...B].map(b=>add(a,b)))),span=G=>{let A=new Set([0]);for(let g of G){let old=[...A];for(let k=1;k<m;k++)for(let a of old)A.add(add(a,scale(g,k)))}return A},sub=(A,B)=>[...A].every(x=>B.has(x)),mu=(H,A)=>Math.round(Math.log(sum(A,H).size/sum(A,new Set([...H].map(x=>scale(x,p)))).size)/Math.log(p));
const lines=all.map(x=>span([x]));
for(let j=0;j<cases;j++){
let A=span([rnd(m*m),rnd(m*m)]),B=span([rnd(m*m),rnd(m*m)]),H=span([rnd(m*m),rnd(m*m)]),last=3;
for(let k=0;k<=h;k++){
let T=new Set([...H].map(x=>scale(x,p**k))),ma=mu(T,A),mb=mu(T,B),pred=Math.max(ma,mb);
const can=(M,L)=>sub(T,sum(M,L));
const min=M=>sub(T,M)?0:lines.some(L=>can(M,L))?1:2;
ck(ma===min(A)&&mb===min(B),"individual");
let actual=sub(T,A)&&sub(T,B)?0:lines.some(L=>can(A,L)&&can(B,L))?1:2;
ck(pred===actual,"common");
let targetMin=sub(T,A)&&sub(T,B)?0:[...T].some(t=>can(A,lines[t])&&can(B,lines[t]))?1:2;
ck(pred===targetMin,"targetOnly");ck(pred<=last,"monotone");last=pred;
}
}
if(p===2&&h===1){let A=[span([1]),span([2]),span([3])],T=span([1,2]);ck(A.every(M=>mu(T,M)===1),"three");ck(!lines.some(L=>A.every(M=>sub(T,sum(M,L)))),"three")}
}
for(const [p,N,cases] of [[2,4,80],[3,3,60]]){
let m=p**N,mod=(x,q)=>(x%q+q)%q;
const val=x=>{if(x===0)return Infinity;let s=0;while(x%p===0){s++;x/=p}return s};
for(let j=0;j<cases;j++){
let s=[rnd(N+1),rnd(N+1)].map(e=>e===N?Infinity:e),q=[rnd(m),rnd(m)],a=s.map(e=>Number.isFinite(e)?p**e:0);
for(let h=1;h<=N;h++){
let critical=q.map((v,i)=>({v:val(v),s:s[i]})).filter(z=>z.v<h);
let threshold=critical.reduce((t,z)=>Math.max(t,h+z.s-z.v),0);
let first=Infinity;
for(let u=0;u<=N;u++){
let pm=p**u,ph=p**h,good=true;
for(let x=0;x<m&&good;x++)for(let y=0;y<m;y++)if(mod(a[0]*x,pm)===0&&mod(a[1]*y,pm)===0&&mod(q[0]*x+q[1]*y,ph)!==0){good=false;break}
ck(good===(u>=threshold),"precision");if(good)first=Math.min(first,u);
if(u>=h){
let scaled=q.every((v,i)=>mod(v*p**(u-h),p**Math.min(s[i],u))===0);
ck(good===scaled,"scaledCriterion");
}
}
ck(first===(threshold<=N?threshold:Infinity),"threshold")
}
}
}
return {counts:C,total:Object.values(C).reduce((a,b)=>a+b,0),scope:"460 sampled 2D module triples over F2,F3,Z/4,Z/8,Z/9, shared rows and scaled targets; F2 three-line obstruction; 140 diagonal precision models with exhaustive input-fiber tests"}
}
console.log(JSON.stringify(verify(),null,2));