// Node.js: exact finite controls for relation-aware products and precision images.
function verify(){
const C={hilbert:0,relations:0,generators:0,stable:0,smith:0,gradedLength:0};const ck=(b,k)=>{if(!b)throw Error(k);C[k]++};
for(let k=0;k<=20;k++){
let S=new Set(),standard=new Set(),naive=0;
for(let a=0;a<=k;a++)for(let b=0;b<=k-a;b++)for(let c=0;c<=k-a-b;c++){
let x=2*a+b,y=b+2*c;S.add(x+","+y);naive++;
let t=Math.floor(b/2),A=a+t,B=b-2*t,D=c+t;
ck(2*A+B===x&&B+2*D===y&&A+B+D<=k,"relations");
if(b<=1){let q=x+","+y;ck(!standard.has(q),"relations");standard.add(q)}
}
ck(S.size===(k+1)**2&&standard.size===S.size&&naive===(k+1)*(k+2)*(k+3)/6,"hilbert");
for(let s of S){let [x,y]=s.split(",").map(Number);ck(S.has(y+","+x),"stable")}
}
for(let m=2;m<=7;m++){let G=Array.from({length:m+1},(_,i)=>[m-i,i]);let keys=new Set(G.map(x=>x.join(",")));ck(keys.size===m+1&&G.every(x=>x[0]+x[1]===m),"generators");for(let k=0;k<=6;k++){let S=new Set(["0,0"]);for(let j=0;j<k;j++){let T=new Set(S);for(let s of S){let [x,y]=s.split(",").map(Number);for(let [u,v]of G)T.add((x+u)+","+(y+v))}S=T}ck(S.size===(k+1)+m*k*(k+1)/2,"hilbert")}}
let seed=82071;function rnd(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return(seed>>>9)%n}
function mod(x,m){return(x%m+m)%m}
function val(x,p,h){if(!x)return h;let v=0;while(x%p===0){x/=p;v++}return v}
function smith(B,p,h){let m=p**h,A=B.map(r=>r.map(x=>mod(x,m))),s=[],r=A.length,c=A[0].length;for(let k=0;k<Math.min(r,c);k++){let e=h,i0=-1,j0=-1;for(let i=k;i<r;i++)for(let j=k;j<c;j++){let v=val(A[i][j],p,h);if(v<e){e=v;i0=i;j0=j}}if(e===h)break;[A[k],A[i0]]=[A[i0],A[k]];for(let i=0;i<r;i++)[A[i][k],A[i][j0]]=[A[i][j0],A[i][k]];let q=p**e,u=A[k][k]/q,inv=1;while(mod(u*inv,m)!==1)inv++;A[k]=A[k].map(x=>mod(x*inv,m));for(let i=k+1;i<r;i++){let t=A[i][k]/q;A[i]=A[i].map((x,j)=>mod(x-t*A[k][j],m))}for(let j=k+1;j<c;j++){let t=A[k][j]/q;for(let i=0;i<r;i++)A[i][j]=mod(A[i][j]-t*A[i][k],m)}s.push(e)}return s}
function size(A,m){let r=A.length,c=A[0].length,S=new Set();for(let n=0;n<m**c;n++){let v=n,x=[];for(let j=0;j<c;j++){x.push(v%m);v=Math.floor(v/m)}S.add(A.map(row=>mod(row.reduce((s,a,j)=>s+a*x[j],0),m)).join(","))}return S.size}
for(let [p,h,n]of [[2,3,80],[3,2,80],[2,2,80]]){let m=p**h;for(let k=0;k<n;k++){
let A=Array.from({length:3},()=>Array.from({length:3},()=>mod(rnd(m)*p**rnd(h),m)));
let s=smith(A,p,h);for(let t=1;t<=h;t++){let len=s.reduce((a,e)=>a+Math.max(t-e,0),0);ck(size(A,p**t)===p**len,"smith")}
}}
for(let h=1;h<=7;h++)for(let k=0;k<=12;k++){
let len=0;for(let degree=0;degree<=k;degree++)for(let x=0;x<=2*degree;x++){let e=x%2;len+=Math.max(h-e,0)}
ck(len===h*(k+1)**2-k*(k+1)/2,"gradedLength")}
return {counts:C,total:Object.values(C).reduce((a,b)=>a+b,0),scope:"formal monomial identities, Veronese monomial counts, 240 sampled 3x3 modular matrices with exhaustive image comparison at all precisions, weighted quadratic feature length"}
}
console.log(JSON.stringify(verify(),null,2));