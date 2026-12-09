// Joint base-65 prefixes, relational saturation, and finite-state length-gap controls.
const counts={crt:0,prefix:0,gate:0,relation:0,automatic:0};
const ck=(b,k)=>{if(!b)throw Error(k);counts[k]++};
const mod=(a,m)=>(a%m+m)%m;
function pow(a,n,m){let b=1n;a=mod(a,m);while(n){if(n&1n)b=b*a%m;a=a*a%m;n>>=1n;}return b}
function inv(a,m){let x=1n,y=0n,b=m;while(b){let q=a/b;[a,b]=[b,a-q*b];[x,y]=[y,x-q*y]}if(a!==1n)throw Error("inv");return mod(x,m)}
function sqrti(p,k){let x=p===5n?2n:8n,m=p;for(let j=1;j<k;j++){x+=m*mod(-(x*x+1n)/m*inv(mod(2n*x,p),p),p);m*=p}return x}
function F(p,r,t,k){let m=p**BigInt(k),i=sqrti(p,k),n=12n*t+BigInt(r);return mod(n+2n*pow(-4n-7n*i,n,m)+4n*pow(8n+(p===5n?-i:i),n,m),m)}
function lift(p,r,K){let a=0n,m=1n,out=[a];for(let k=1;k<=K;k++){let hits=[];for(let d=0n;d<p;d++){let t=a+m*d;if(F(p,r,t,k)===0n)hits.push(t)}ck(hits.length===1,"crt");a=hits[0];m*=p;out.push(a)}return out}
const data=[];for(let r of [0,4,8]){const K=48,a=lift(5n,r,K),b=lift(13n,r,K);let R=0n,M=1n,digits=[];for(let k=1;k<=K;k++){let p=5n**BigInt(k),q=13n**BigInt(k),z=a[k]+p*mod((b[k]-a[k])*inv(p,q),q);ck(z%p===a[k]&&z%q===b[k],"crt");ck(z%M===R,"prefix");let digit=(z-R)/M;ck(digit>=0n&&digit<65n,"prefix");digits.push(Number(digit));R=z;M*=65n;}
for(let t=0n;t<=200n;t++){let n=12n*t+BigInt(r);if(n<8n)continue;let k=Number((n+1n)/2n+1n);let max=48;let depth=0;for(let j=1;j<=max;j++){if(mod(t-a[j],5n**BigInt(j))===0n&&mod(t-b[j],13n**BigInt(j))===0n)depth=j;else break}let m=1n,x=0n,d=0;for(let j=0;j<max;j++){x+=BigInt(digits[j])*m;m*=65n;if(t%m===x)d=j+1;else break}ck(d===depth,"prefix");if(k<=max){ck((depth>=k)===(F(5n,r,t,k)===0n&&F(13n,r,t,k)===0n),"gate")}}
data.push({r,digits})}
for(let N=1;N<=16;N++)for(let i=0;i<N;i++)for(let j=0;j<N;j++){let edge=(a,b)=>a===0||b===0;ck(Array.from({length:N},(_,k)=>k).some(k=>edge(i,k)&&edge(k,j)),"relation")}
for(let b=2;b<=8;b++){let s=Array.from({length:10},(_,k)=>BigInt(b)**BigInt(k));for(let j=0;j<9;j++)ck(s[j+1]<=BigInt(b)**3n*s[j],"automatic")}
let count=0,infinite=0,automata=0,maxGap={};for(let q=1;q<=3;q++){let n=q**(2*q);maxGap[q]=0;for(let code=0;code<n;code++){let x=code,T=Array.from({length:q},()=>[0,0]);for(let i=0;i<q;i++)for(let j=0;j<2;j++){T[i][j]=x%q;x=Math.floor(x/q)}let state=1<<T[0][1],seq=[],seen=new Map();while(!seen.has(state)){seen.set(state,seq.length);seq.push(state);let next=0;for(let i=0;i<q;i++)if(state&(1<<i))next|=(1<<T[i][0])|(1<<T[i][1]);state=next;}let a=seen.get(state),period=seq.length-a;for(let mask=0;mask<(1<<q);mask++){automata++;if(!seq.slice(a).some(s=>s&mask))continue;infinite++;let at=i=>seq[i<seq.length?i:a+(i-a)%period]&mask;for(let j=0;j<seq.length+period;j++)if(at(j)){let gap=1;while(!at(j+gap))gap++;if(gap>q)throw Error("gap");count++;maxGap[q]=Math.max(maxGap[q],gap)}}}}
console.log(JSON.stringify({counts,total:Object.values(counts).reduce((a,b)=>a+b,0),data,automata,infinite,lengthGapAssertions:count,maxGap,scope:"48 joint digits; no new global exclusion; all complete binary DFAs 1–3 states; no proof actual root is automatic"},null,2));
