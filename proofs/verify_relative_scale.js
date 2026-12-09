const C={scale:0,norm:0,congruence:0,quotient:0,extension:0,diagonal:0,additional:0};
const ck=(x,k)=>{if(!x)throw Error(k);C[k]++};
const mod=(x,m)=>(x%m+m)%m;
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c];
const norm=([a,b])=>a*a+b*b;
const terms=[[0,0],[1,0],[2,0],[0,1],[1,1],[2,1]];
for(let code=0;code<729;code++){let x=code,A=terms.map(()=>{let a=x%3-1;x=Math.floor(x/3);return a});for(let [p,q] of [[1,3],[1,2],[1,1],[3,2],[2,1],[3,1],[4,1]])for(let c=1;c<=3;c++){let H=new Map();for(let j=0;j<6;j++){let e=terms[j][0]*q+terms[j][1]*p,Hj=BigInt(A[j]*c**terms[j][1]);H.set(e,(H.get(e)||0n)+Hj)}let nz=[...H].filter(([e,v])=>v!==0n).sort((a,b)=>a[0]-b[0]),D=Math.max(...H.keys()),B=100n,S=0n;for(let j=0;j<6;j++){let [i,k]=terms[j];S+=BigInt(A[j]*c**k)*B**BigInt(D-i*q-k*p)}ck(nz.length?S*nz[0][1]>0n:S===0n,"scale")}}
let a=[1n,0n],b=[1n,0n],M=1n;
for(let s=1;s<=128;s++){a=mul(a,[-33n,-56n]);b=mul(b,[63n,16n]);M*=65n;let n=4n*BigInt(s),u=n+4n*(a[0]*a[0]-a[1]*a[1])+8n*(b[0]*b[0]-b[1]*b[1]);
ck(norm(a)===M*M&&norm(b)===M*M,"norm");ck(a.every(x=>x*x>=2n*M-1n)&&b.every(x=>x*x>=2n*M-1n),"norm");ck(u<=12n*M*M-48n*M+24n+n&&u>=-12n*M*M+48n*M-24n+n,"norm");ck(u<12n*M*M&&u> -12n*M*M,"norm");ck(mod(u-n-12n,1024n)===0n,"congruence");
for(let q of [-8n,-4n,0n,4n,8n])ck((mod(q*M*M-n-12n,1024n)===0n)===(mod(q-n-12n,1024n)===0n),"quotient")}
function depth(t,d,B=65n){let w=0;for(let x of d){if(t%B!==BigInt(x))break;t/=B;w++}return w}
for(let r of [0,4,8]){let K=12+r,d=Array(K+2).fill(0);d[0]=1;d[K]=1;d[K+1]=2;let e=Array(K+2).fill(1);for(let t=1;t<=500;t++){let n=12*t+r;let v=depth(BigInt(t),d),w=depth(BigInt(t),e);ck(v<=n/2||v===n,"extension");ck((v===n)===(t===1),"extension");ck(w<=n/2,"extension")}}
function inv(a,m){let b=m,x=1n,y=0n;while(b){let q=a/b;[a,b]=[b,a-q*b];[x,y]=[y,x-q*y]}if(a!==1n)throw Error("not invertible");return mod(x,m)}
let T=1n,B=65n,checks=[],digits=[1];
for(let j=1;j<=60;j++){let p=j%2?5n:13n,k=BigInt(j+1),m=p**k,num=BigInt(j-31),den=17n,rat=mod(num*inv(den,m),m);let d=1;while(mod(T+BigInt(d)*B, m)===rat)d++;ck(d<=64,"diagonal");T+=BigInt(d)*B;B*=65n;digits.push(d);checks.push([p,m,rat])}
for(let [p,m,rat] of checks)ck(mod(T,m)!==rat,"diagonal");
{let M=256n,B=1n,T=1n,weights=[];for(let j=1;j<=1024;j++){B=B*65n%M;T=mod(T+B,M);if(j%4===0){ck(B===1n,"additional");weights.push(B)}}
for(let target=0;target<256;target++){let delta=Number(mod(BigInt(target)-T,M));let q=T+weights.slice(0,delta).reduce((a,b)=>a+b,0n);ck(mod(q,M)===BigInt(target),"additional")}}
console.log(JSON.stringify({counts:C,total:Object.values(C).reduce((a,b)=>a+b,0),scope:"finite controls only; n=4..512; synthetic quotient and digit extension tests"},null,2));