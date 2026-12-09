function verify(){
let C={image:0,transition:0,submod:0,dp:0,lower:0,greedy:0};const ck=(b,k)=>{if(!b)throw Error(k);C[k]++};let seed=125377;const rnd=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return(seed>>>8)%n},pop=x=>{let k=0;while(x){k+=x&1;x>>=1}return k};
let witness=null;
for(let [p,h,models] of [[2,1,100],[3,1,80],[2,2,80]]){
let m=p**h,mod=x=>(x%m+m)%m,L=6,full=63,inputs=7,outputs=56,vals=Array.from({length:m**3},(_,x)=>Array.from({length:3},()=>{let v=x%m;x=Math.floor(x/m);return v}));
for(let z=0;z<models;z++){
let F=Array.from({length:3},()=>Array.from({length:3},()=>rnd(m)));
let pre=Array.from({length:L},()=>0);for(let j=0;j<3;j++)for(let i=0;i<3;i++)if(F[j][i])pre[j+3]|=1<<i;
for(let j=1;j<L;j++)for(let i=0;i<j;i++)if(rnd(6)===0)pre[j]|=1<<i;
let legal=Array.from({length:64},(_,s)=>pre.every((b,i)=>!(s&(1<<i))||(b&s)===b));
let values=(s,x)=>F.map((r,j)=>s&(1<<(j+3))?0:mod(r.reduce((v,a,i)=>v+((s&(1<<i))?a*x[i]:0),0))).join(",");
let lens=Array(64),sig=Array(64);for(let s=0;s<64;s++){sig[s]=vals.map(x=>values(s,x));let n=new Set(sig[s]).size,l=0;while(n>1){if(n%p)throw Error("len");n/=p;l++}lens[s]=l;let zero=sig[s].filter(v=>v==="0,0,0").length;ck(zero*p**l===vals.length,"image")}
for(let a=0;a<64;a++)for(let b=0;b<64;b++)ck(lens[a]+lens[b]>=lens[a&b]+lens[a|b],"submod");
for(let s=0;s<64;s++)if(legal[s])for(let v=0;v<L;v++)if(!(s&(1<<v))&&(pre[v]&s)===pre[v]){
let t=s|1<<v,seen=new Map();for(let j=0;j<vals.length;j++){let key=sig[s][j]+":"+(v<3?vals[j][v]:0),out=sig[t][j];if(v>=3)out+=":"+mod(F[v-3].reduce((a,b,i)=>a+b*vals[j][i],0));if(seen.has(key))ck(seen.get(key)===out,"transition");else seen.set(key,out)}}
let dp=Array(64).fill(Infinity),sum=dp.slice();dp[0]=sum[0]=0;for(let s=1;s<64;s++)if(legal[s])for(let v=0;v<L;v++)if(s&(1<<v)){let a=s^(1<<v);if(legal[a]){dp[s]=Math.min(dp[s],Math.max(dp[a],lens[s]));sum[s]=Math.min(sum[s],sum[a]+lens[s])}}
let best=Infinity,bs=Infinity;function walk(s,p,c){if(s===full){best=Math.min(best,p);bs=Math.min(bs,c);return}for(let v=0;v<L;v++)if(!(s&(1<<v))&&(pre[v]&s)===pre[v]){let t=s|1<<v;walk(t,Math.max(p,lens[t]),c+lens[t])}}walk(0,0,0);ck(dp[full]===best&&sum[full]===bs,"dp");
let lower=0;for(let k=0;k<=L;k++)lower=Math.max(lower,Math.min(...lens.filter((_,s)=>legal[s]&&pop(s)===k)));ck(lower<=best,"lower");
let s=0,peak=0,order=[];while(s!==full){let cand=[];for(let v=0;v<L;v++)if(!(s&(1<<v))&&(pre[v]&s)===pre[v])cand.push(v);cand.sort((a,b)=>lens[s|1<<a]-lens[s|1<<b]||a-b);let v=cand[0];s|=1<<v;order.push(v);peak=Math.max(peak,lens[s])}if(peak>best&&!witness)witness={p,h,F,pre,order,peak,best};ck(peak>=best,"greedy");
}}
return {counts:C,total:Object.values(C).reduce((a,b)=>a+b,0),witness,scope:"260 sampled 3-input 3-output DAGs over F2,F3,Z/4; all cut pairs, complete input enumeration, all legal topological schedules"}
}
console.log(JSON.stringify(verify(),null,2));
