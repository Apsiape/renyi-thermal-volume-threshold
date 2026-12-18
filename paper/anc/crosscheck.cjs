'use strict';
// Return moments, moving plaquette blocks and two-qubit divergences.
const assert = require('node:assert/strict');

function moment(s) {
  // Compute the diagonal moment of order 2*(n-1) by collecting incoming edges.
  const n=s*s, size=1<<n;
  const pop=Array.from({length:size},(_,i)=>i.toString(2).split('1').length-1);
  const mask=Array.from({length:n},(_,i)=>{
    let m=0;
    if(i>=s)m|=1<<(i-s);
    if(i+s<n)m|=1<<(i+s);
    if(i%s)m|=1<<(i-1);
    if((i+1)%s)m|=1<<(i+1);
    return m;
  });
  let u=Array(size).fill(0n);
  u[1]=1n;
  for(let k=1;k<=2*(n-1);k++){
    const v=Array(size).fill(0n);
    for(let i=1;i<size;i++){
      v[i]=BigInt(8*pop[i])*u[i];
      for(let j=0;j<n;j++) {
        const c=pop[mask[j]&i];
        if(c)v[i]+=BigInt(c)*u[i^(1<<j)];
      }
    }
    u=v;
    if(k===n-1)console.log('all',s,String(u[size-1]));
  }
  console.log('moment',s,String(u[1]));
}
const matrix=(n,f)=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>f(i,j)));
function thermal(H) {
  // Cyclic Jacobi on the full two-position block. Eigenvectors stored as rows.
  const n=H.length, V=matrix(n,(i,j)=>+(i===j));
  for(let p=0;p<100;p++){
    let done=true;
    for(let i=0;i<n;i++) for(let j=i+1;j<n;j++){
      const x=H[i][j],d=(H[j][j]-H[i][i])/2;
      if(Math.abs(x)<1e-21)continue;
      done=false;
      const t=x/(d+(d<0?-1:1)*Math.hypot(d,x)),c=1/Math.sqrt(1+t*t),s=c*t;
      for(let k=0;k<n;k++){
        const a=V[i][k],b=V[j][k];
        V[i][k]=c*a-s*b;V[j][k]=s*a+c*b;
        if(k!==i&&k!==j){
          const h=H[i][k],w=H[j][k];
          H[i][k]=H[k][i]=c*h-s*w;
          H[j][k]=H[k][j]=s*h+c*w;
        }
      }
      H[i][i]-=x*t;H[j][j]+=x*t;
      H[i][j]=H[j][i]=0;
    }
    if(done)return V.map((_,i)=>V.reduce((a,v,k)=>a+Math.exp(-H[k][k])*v[i]**2,0));
  }
  throw Error('no convergence');
}
function plaquette() {
  // Enumerate 32^4 labels explicitly. Row type = 2*east + flip at west;
  // north and the full eastern label's bits are immaterial in a moving block.
  let seen=0;
  const table=matrix(16,()=>0);
  // columns of table: 0 multiplicity, 1 exact A, 2 exact B, 3 both
  for(let a=0;a<32;a++)for(let b=0;b<32;b++)
  for(let c=0;c<32;c++)for(let d=0;d<32;d++){
    if((a>>3)!==1||(b>>3)!==1||(c>>3)!==2||(d>>3)!==2)continue;
    const i=(a&4?2:0)+(a&1),j=(c&4?2:0)+(c&1);
    const A=a===9&&b===8,B=c===17&&d===16;
    let row=table[i*4+j];
    row[0]++; if(A)row[1]++; if(B)row[2]++;if(A&&B)row[3]++;
    seen++;
  }
  assert.equal(seen,4096);
  let total=0,A=0,B=0,J=0;
  const K=linked=>[[0,0,0,0],[0,8,0,linked],[0,0,8,linked],[0,linked,linked,16]];
  const g=65536;
  // Assemble the moving token subspace in basis [data A, data B, left/right].
  for(let i=0;i<4;i++)for(let j=0;j<4;j++){
    let [cnt,ca,cb,cj]=table[4*i+j];
    let ka=K(i>>1),kb=K(j>>1);
    const H=matrix(32,(x,y)=>{
      const a=x>>3,b=(x>>1)&3,c=y>>3,d=(y>>1)&3;
      if((x&1)===(y&1))return g/8*((a===c?kb[b][d]:0)+(b===d?ka[a][c]:0));
      return (a^c)===2*(i%2)&&(b^d)===2*(j%2)?-1:0;
    });
    const w=thermal(H);
    // Compare to two static vacuum contributions.
    total+=cnt*(w.reduce((a,x)=>a+x,0)-2);
    for(let x=1;x<32;x+=2) {
      if((x>>3)===2)A+=ca*w[x];
      if(((x>>1)&3)===2)B+=cb*w[x];
      if(x===21)J+=cj*w[x];
    }
  }
  const f=Math.exp(-100);
  const excess=256*f+6*(64*f)**2+4*(64*f)**3+(64*f)**4+total*f**4;
  const factor=f**4/(1+excess);
  A*=factor;B*=factor;J*=factor;
  console.log('plaquette Z-1, hop correction/e^-400, A B AB ratio',
              ...[excess,total,A,B,J,J/A/B].map(v=>v.toExponential(12)));
}
moment(2);moment(4);plaquette();


function orders(den){
  // Exponentiate each parity sector analytically. Use trace and determinant
  // identities for the sandwich powers, without computing its eigenvalues.
  const g=64,l=1/den,d=Math.hypot(g,l),r=l*l/(d+g);
  const small=r/(2*d),u=Math.exp(r),v=Math.exp(-g-d),b=Math.exp(-g)*Math.cosh(l);
  const a=(1-small)*u+small*v,c=small*u+(1-small)*v;
  const z=a+2*b+c,p=[a/z,b/z,b/z,c/z],q=[(a+b)**2,(a+b)*(b+c),(a+b)*(b+c),(b+c)**2].map(x=>x/z/z);
  const even=l*(u-v)/(2*d*z),odd=Math.exp(-g)*Math.sinh(l)/z;
  const measured2=Math.log(p.reduce((acc,t,i)=>acc+t*t/q[i],0)+4*even*even/(q[0]+q[3])+2*odd*odd/q[1]);
  for(let al of [1.5,2,3]){
    const basis=Math.log(p.reduce((acc,t,i)=>acc+t*(t/q[i])**(al-1),0))/(al-1);
    let sum=0;
    for(let i of [0,1]){
      const k=(al-1)/al,tr=p[i]/q[i]**k+p[3-i]/q[3-i]**k;
      const det=Math.exp(-2*g)/z/z/(q[i]*q[3-i])**k;
      sum+=al===3?tr**3-3*tr*det:al===2?tr**2-2*det:
           Math.sqrt(tr+2*Math.sqrt(det))*(tr-Math.sqrt(det));
    }
    const tilde=Math.log(sum)/(al-1);
    console.log('pair',den,al,'basis, sandwiched, measured(2)',
                ...[basis,tilde,measured2].map(x=>x.toPrecision(10)));
  }
}
orders(8);orders(512);
