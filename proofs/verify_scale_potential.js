// Additional scale-potential and intermediate-stage counterexample controls.
const counts={potential:0,cycle:0,integral:0,lag:0};
const ck=(ok,k)=>{if(!ok)throw Error(k);counts[k]++};
const edges=[];for(let j=0;j<3;j++)for(let i=0;i<3;i++)if(i!==j)edges.push([j,i]);
for(let n=0;n<4096;n++){
let v=n,E=[];for(let [j,i] of edges){let w=v%4;v=Math.floor(v/4);if(w!==3)E.push([j,i,w-1])}
let H=Array.from({length:3},()=>Array(3).fill(Infinity));for(let [j,i,w] of E)H[j][i]=w;
let neg=false;for(let j=0;j<3;j++)for(let i=0;i<3;i++)if(j!==i){if(H[j][i]+H[i][j]<0)neg=true;for(let l=0;l<3;l++)if(l!==j&&l!==i&&H[j][i]+H[i][l]+H[l][j]<0)neg=true;}
let s=[0,0,0];for(let k=0;k<2;k++){let a=s.slice();for(let [j,i,w] of E)a[i]=Math.min(a[i],s[j]+w);s=a}
const feasible=E.every(([j,i,w])=>w+s[j]-s[i]>=0);
ck(feasible===!neg,"cycle");if(feasible){ck(s.every(Number.isInteger),"potential");for(let [j,i,w] of E)ck(w+s[j]-s[i]>=0,"integral")}
}
const A=[[0,1,0],[0,0,0],[0,0,0]],B=[[0,0,0],[0,0,1],[0,0,0]],rv=(v,A)=>A[0].map((_,i)=>v.reduce((s,x,j)=>s+x*A[j][i],0)),L=[1,0,0];
const LA=rv(L,A),LB=rv(L,B),LAB=rv(LA,B),LBA=rv(LB,A);
ck(L[2]===0&&LA[2]===0&&LB[2]===0&&LAB[2]-LBA[2]===1,"lag");
console.log(JSON.stringify({counts,total:Object.values(counts).reduce((a,b)=>a+b,0),scope:"4096 directed 3-vertex graphs, absent or -1/0/1 edges, all simple cycles checked; 3D lag counterexample"},null,2));
