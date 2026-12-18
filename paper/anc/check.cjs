'use strict';
// Independent finite checks with integer recursions and Jacobi rotations.
const assert = require('node:assert/strict');
function growth(s) {
  const n=s*s, children=Array(n).fill(0), nbr=[];
  // Recursive bisection, encoding which remaining children obstruct deletion.
  function split(x,y,w) {
    if(w===1)return;
    const t=w/2, v=x+s*y;
    for(const [u,k] of [[v+t,1],[v+t*s,s],[v+t+s*t,s]])children[u-k]|=1<<u;
    for(let a of [x,x+t])for(let b of [y,y+t])split(a,b,t);
  }
  split(0,0,s);
  for(let j=0;j<n;j++){
    const list=[];
    if(j%s)list.push(j-1);
    if(j%s!==s-1)list.push(j+1);
    if(j>=s)list.push(j-s);
    if(j+s<n)list.push(j+s);
    nbr.push(list);
  }
  const memo=new Map([[1,[1n,1n]]]);
  function last(set){
    if(memo.has(set))return memo.get(set);
    let a=0n,b=0n;
    for(let j=1;j<n;j++)if((set>>j)&1) {
      const cnt=nbr[j].filter(t=>(set>>t)&1).length;
      if(!cnt)continue;
      let [ta,tb]=last(set^(1<<j));
      if(!(children[j]&set))a+=ta;
      b+=BigInt(cnt)*tb;
    }
    memo.set(set,[a,b]);return [a,b];
  }
  let [a,b]=last((1<<n)-1);
  console.log("growth",s,"tree",String(a),"all",String(b));
}
function walks(L,s) {
  // Explicit DFS from the right. Only maximum excursion matters in a line.
  let total=0,checksum=0;
  function visit(t,d,far) {
    if(d===0){
      const roots=Math.floor((far+1)/s);
      assert.ok(roots<=1+t/(2*s));
      total++;
      checksum+=(1+t)*(1+roots)**3;
    }
    if(t<20){
      if(d>0)visit(t+1,d-1,far);
      if(d<L-1)visit(t+1,d+1,Math.max(d+1,far));
    }
  }
  visit(0,0,0);
  console.log("walks",L,s,"count",total,"checksum",checksum);
}
function mat(n,fn){return Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>fn(i,j)))}
function diagExp(H){
  const n=H.length,Q=mat(n,(i,j)=>Number(i===j));
  for(let step=0;step<10000;step++){
    let u=0,v=0,w=0;
    for(let i=0;i<n;i++)for(let j=0;j<i;j++)if(Math.abs(H[i][j])>w){
      u=i;v=j;w=Math.abs(H[i][j]);
    }
    if(w<1e-17)return Q.map(row=>row.reduce((sum,x,j)=>sum+Math.exp(-H[j][j])*x*x,0));
    const z=(H[v][v]-H[u][u])/(2*H[u][v]);
    const t=(z>=0?1:-1)/(Math.abs(z)+Math.hypot(1,z));
    const c=1/Math.hypot(1,t),s=t*c;
    H[u][u]-=t*H[u][v]; H[v][v]+=t*H[u][v]; H[u][v]=H[v][u]=0;
    for(let k=0;k<n;k++){
      if(k!==u && k!==v){
        const a=H[k][u],b=H[k][v];
        H[k][u]=H[u][k]=c*a-s*b;
        H[k][v]=H[v][k]=s*a+c*b;
      }
      const a=Q[k][u],b=Q[k][v];
      Q[k][u]=c*a-s*b;Q[k][v]=s*a+c*b;
    }
  }
  throw Error("Jacobi failed");
}
function summary(label,P) {
  const z=P.reduce((x,y)=>x+y,0),a=(P[1]+P[3])/z,b=(P[2]+P[3])/z,c=P[3]/z;
  assert.ok(Math.abs(a-b)<1e-9*a && c>0 && c<=a*(1+1e-12));
  const fmt=x=>x.toExponential(8).replace(/e([+-])(\d)$/, 'e$10$2');
  console.log(label,"Z A B AB ratio",...[z,a,b,c,c/(a*b)].map(fmt));
}
function weak(den){
  const K=[[0,0,0,0],[0,96,0,12],[0,0,96,12],[0,12,12,192]];
  const flip=[1,0,3,2];
  const H=mat(16,(u,v)=>{
    const i=u>>2,j=u%4,k=v>>2,l=v%4;
    return (i===k?K[j][l]:0)+(j===l?K[i][k]:0)-(k===flip[i]&&l===flip[j]?1/den:0);
  });
  const p=[0,0,0,0];
  diagExp(H).forEach((w,i)=>p[(i>=4?1:0)+(i%4?2:0)]+=w);
  summary("weak 1/"+den,p);
}


function ladder(){
  // Construct the full hopping adjacency by matching disjoint row substrings.
  // Block diagonalize by merging all matrix indices linked by an off-diagonal.
  const size=1024, parent=Array.from({length:size},(_,i)=>i);
  const edges=Array.from({length:size},()=>new Set());
  const strings=parent.map(i=>i.toString(2).padStart(10,'0'));
  function root(x){while(parent[x]!==x)x=parent[x];return x}
  for(const [i,state] of strings.entries()){
    for(let x=0;x<2;x++){
      if(!state.startsWith("10",x)||!state.startsWith("10",3+x))continue;
      let y=[...state];
      for(let k of [x,3+x]){y[k]='0';y[k+1]='1'}
      for(let k of [6+x,8+x])y[k]=String(1-Number(y[k]));
      const j=parseInt(y.join(''),2);
      parent[root(i)]=root(j);
      edges[i].add(j);edges[j].add(i);
    }
  }
  const sets=new Map();
  for(let i=0;i<size;i++){
    let r=root(i);
    if(!sets.has(r))sets.set(r,[]);
    sets.get(r).push(i);
  }
  const counts={},p=[0,0,0,0];
  for(let block of sets.values()){
    counts[block.length]=(counts[block.length]||0)+1;
    const H=mat(block.length,(i,j)=>i===j?
      48*strings[block[i]].slice(6).replaceAll("0","").length :
      -Number(edges[block[i]].has(block[j])));
    const w=diagExp(H);
    for(const [i,b] of block.entries()){
      const s=strings[b],a=s.startsWith("001")&&s.slice(6,8)==="11";
      const both=s.startsWith("001",3)&&s.endsWith("11");
      p[Number(a)+2*Number(both)]+=w[i];
    }
  }
  console.log("ladder block sizes",Object.entries(counts).map(([k,v])=>k+"x"+v).join(" "));
  summary("ladder",p);
}
for(let s of [2,4])growth(s);
for(let [l,s] of [[6,2],[8,4],[9,3]])walks(l,s);
for(let d of [8,64,512])weak(d);
ladder();
