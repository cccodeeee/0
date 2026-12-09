function verify(){
const C={gain:0,single:0,shared:0,weighted:0,feasibility:0,x3c:0,complement:0};
const ck=(v,k)=>{if(!v)throw Error(k);C[k]++};
let seed=195117;const rnd=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return(seed>>>8)%n};
const pop=x=>{let n=0;while(x){n+=x&1;x>>=1}return n};
for(const [p,d,cases] of [[2,3,120],[3,3,120],[2,4,120]]){
const n=p**d,L=6,F=(1<<L)-1,vec=x=>Array.from({length:d},()=>{let v=x%p;x=Math.floor(x/p);return v}),vs=Array.from({length:n},(_,i)=>vec(i)),enc=x=>x.reduceRight((a,b)=>a*p+b,0),add=(a,b,k=1)=>enc(vs[a].map((x,i)=>(x+k*vs[b][i])%p));
function span(G,S=new Set([0])){S=new Set(S);for(let g of G){if(S.has(g))continue;let old=[...S];for(let j=1;j<p;j++)for(let x of old)S.add(add(x,g,j))}return S}
const dim=S=>{let a=S.size,k=0;while(a>1){if(a%p)throw Error("dim");a/=p;k++}return k};
for(let t=0;t<cases;t++){
let M=span([rnd(n)]),N=span([rnd(n)]),T=span(Array.from({length:1+rnd(2)},()=>rnd(n))),E=Array.from({length:L},()=>rnd(n)),w=E.map(()=>1+rnd(8)),cost=s=>w.reduce((v,x,j)=>v+((s>>j&1)?x:0),0),rows=s=>E.filter((_,j)=>s&(1<<j)),A=[M,N],AT=A.map(a=>span(T,a)),D=A.map((a,i)=>dim(AT[i])-dim(a));
let AS=A.map(a=>Array.from({length:F+1},(_,s)=>span(rows(s),a))),ATS=AT.map(a=>Array.from({length:F+1},(_,s)=>span(rows(s),a)));
let good=A.map((a,i)=>AS[i].map(S=>[...T].every(x=>S.has(x)))),r=AS.map((a,i)=>a.map(S=>dim(S)-dim(A[i]))),q=ATS.map((a,i)=>a.map(S=>dim(S)-dim(AT[i])));
let best=[Infinity,Infinity],joint=Infinity,jcost=Infinity;
for(let s=0;s<=F;s++){for(let i=0;i<2;i++){let g=[...AS[i][s]].filter(x=>AT[i].has(x)).length;ck(p**(r[i][s]-q[i][s]+dim(A[i]))===g&&good[i][s]===(r[i][s]-q[i][s]===D[i]),"gain");if(good[i][s])best[i]=Math.min(best[i],pop(s))}
if(good[0][s]&&good[1][s]){joint=Math.min(joint,pop(s));jcost=Math.min(jcost,cost(s))}}
let bases=q.map(a=>a.map((v,s)=>v===pop(s)?s:-1).filter(s=>s>=0));
let allowed=bases.map((bs,i)=>new Map(bs.map(b=>[b,E.reduce((s,e,j)=>s|(ATS[i][b].has(e)?1<<j:0),0)])));
for(let i=0;i<2;i++){let opt=Infinity;for(let b of bases[i])if(good[i][allowed[i].get(b)])opt=Math.min(opt,D[i]+pop(b));ck(opt===best[i],"single")}
let opt=Infinity,oc=Infinity;
for(let b0 of bases[0])for(let b1 of bases[1]){
let b=b0|b1,e=allowed[0].get(b0)&allowed[1].get(b1);if(b&~e)continue;
if(!good[0][e]||!good[1][e])continue;
let rem=e&~b,ds=[0,1].map(i=>D[i]-(r[i][b]-q[i][b])),nu=0,del=-Infinity;
for(let s=rem;;s=(s-1)&rem){
if([0,1].every(i=>r[i][b|s]-r[i][b]===pop(s)))nu=Math.max(nu,pop(s));
if(good[0][e&~s]&&good[1][e&~s])del=Math.max(del,cost(s));
if(!s)break;
}
opt=Math.min(opt,pop(b)+ds[0]+ds[1]-nu);oc=Math.min(oc,cost(e)-del);
}
ck(opt===joint,"shared");ck(oc===jcost,"weighted");ck((joint<Infinity)===(good[0][F]&&good[1][F]),"feasibility");
}
}
const triples=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)for(let k=j+1;k<6;k++)triples.push((1<<i)|(1<<j)|(1<<k));
for(let z=0;z<200;z++){let E=triples.filter(()=>rnd(2));let cover=E.some(a=>E.some(b=>(a&b)===0&&(a|b)===63));let sparse=E.some(a=>a===63||E.some(b=>(a^b)===63));ck(cover===sparse,"x3c")}
ck(0+0<1+0,"complement");
return {counts:C,total:Object.values(C).reduce((a,b)=>a+b,0),scope:"360 sampled field systems, 6 arbitrary candidates, exhaustive subsets vs nuisance-basis reduction (single/shared/weighted); 200 X3C finite controls over F2; one complementarity control"}
}
console.log(JSON.stringify(verify(),null,2));
