function verify(){
const C={restricted:0,partition:0,weighted:0,precision:0,physical:0};const ck=(v,k)=>{if(!v)throw Error(k);C[k]++};
let seed=62753;const rnd=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return(seed>>>8)%n};
const pop=x=>{let n=0;while(x){n+=x&1;x>>=1}return n};
for(const [p,h] of [[2,1],[3,1],[2,2],[2,3],[3,2]]){
let m=p**h,mod=x=>(x%m+m)%m,vec=x=>[x%m,Math.floor(x/m)],enc=(x,y)=>mod(x)+m*mod(y),add=(a,b)=>{let[x,y]=vec(a),[z,w]=vec(b);return enc(x+z,y+w)},scale=(a,k)=>{let[x,y]=vec(a);return enc(k*x,k*y)},span=(G,S=new Set([0]))=>{S=new Set(S);for(let g of G){let old=[...S];for(let k=1;k<m;k++)for(let x of old)S.add(add(x,scale(g,k)))}return S},len=S=>{let n=S.size,r=0;while(n>1){if(n%p)throw Error("length");n/=p;r++}return r},eq=(A,B)=>A.size===B.size&&[...A].every(x=>B.has(x));
for(let t=0;t<100;t++){
let M=span([rnd(m*m),rnd(m*m)]),N=span([rnd(m*m),rnd(m*m)]),T=span([rnd(m*m),rnd(m*m)]),tg=[...T],E=Array.from({length:5},()=>tg[rnd(tg.length)]),pT=tg.map(x=>scale(x,p)),full=31;
let bases=[M,N].map(A=>span(pT,A)),r=(i,s)=>len(span(E.filter((_,j)=>s&(1<<j)),bases[i]))-len(bases[i]),d=[M,N].map(A=>len(span(tg,A))-len(span(pT,A))),r1=Array.from({length:32},(_,s)=>r(0,s)),r2=Array.from({length:32},(_,s)=>r(1,s));
let best=Infinity,maxI=0,minPart=Infinity,dual=0,weight=E.map(()=>1+rnd(9)),cost=s=>weight.reduce((v,w,j)=>v+((s>>j&1)?w:0),0),bestCost=Infinity,bestDelete=-Infinity;
for(let s=0;s<32;s++){
let direct=[M,N].every(A=>{let B=span(E.filter((_,j)=>s&(1<<j)),A);return tg.every(x=>B.has(x))});
let byRank=r1[s]===d[0]&&r2[s]===d[1];ck(direct===byRank,"restricted");
if(direct){best=Math.min(best,pop(s));bestCost=Math.min(bestCost,cost(s))}
if(r1[s]===pop(s)&&r2[s]===pop(s))maxI=Math.max(maxI,pop(s));
minPart=Math.min(minPart,r1[s]+r2[full^s]);
if(r1[full^s]===d[0]&&r2[full^s]===d[1]){dual=Math.max(dual,pop(s));bestDelete=Math.max(bestDelete,cost(s))}
}
ck((best<Infinity)===(r1[full]===d[0]&&r2[full]===d[1]),"partition");
if(best<Infinity){ck(best===d[0]+d[1]-maxI&&maxI===minPart&&best===5-dual,"partition");ck(bestCost===cost(full)-bestDelete,"weighted")}
}
for(let t=0;t<100;t++){
let A=Array.from({length:3},()=>rnd(m*m)),Q=rnd(m*m),ms=Array.from({length:3},()=>rnd(h+1)),q=1+rnd(h);
let dot=(a,b)=>{let[x,y]=vec(a),[z,w]=vec(b);return x*z+y*w};
let direct=true;for(let x=0;x<m*m;x++)if(A.every((a,i)=>dot(a,x)%p**ms[i]===0)&&dot(Q,x)%p**q!==0){direct=false;break}
let S=span(A.map((a,i)=>scale(a,p**(h-ms[i]))));ck(S.has(scale(Q,p**(h-q)))===direct,"precision")
}
}
let a=[[1,1,0],[-3,-7,2],[-35,53,-36]];let det=a[0][0]*(a[1][1]*a[2][2]-a[1][2]*a[2][1])-a[0][1]*(a[1][0]*a[2][2]-a[1][2]*a[2][0]);ck(det===-32,"physical");
let v=[-3943,-3209,-600],f=a.map(r=>r.reduce((s,x,j)=>s+x*v[j],0));ck(f[0]===-7152&&f[1]===33092&&f[2]===-10472,"physical");
return {counts:C,total:Object.values(C).reduce((a,b)=>a+b,0),scope:"500 sampled module triples with 5 target candidates, all 32 subsets; 500 mixed precision input tests; exact physical 3x3 coefficient checks"}
}
console.log(JSON.stringify(verify(),null,2));
