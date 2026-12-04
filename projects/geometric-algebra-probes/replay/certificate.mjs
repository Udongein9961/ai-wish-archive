// Independent 16-dimensional Jordan-Wigner action for the matched-marginal example.
import assert from 'node:assert/strict';
const probe=[0,2,4,7], families=[[],[]];
for(const i of [0,1]) for(const j of [0,1]) for(const k of [0,1])
  families[(i+j+k)%2].push([i,2+j,4+k,6]);

// Phase is an exponent of i. A word acts on a ket from right to left.
function act(word,ket) {
  let phase=0;
  for(const g of word.toReversed()) {
    const q=g>>>1;
    for(let bit=0;bit<q;bit++) phase+=2*((ket>>>bit)&1);
    if(g%2) phase+=1+2*((ket>>>q)&1);
    ket^=1<<q;
  }
  return [ket,phase%4];
}
function matrixNorm(family,weights,probe) {
  let sum=0;
  for(let col=0;col<16;col++) {
    const real=Array(16).fill(0), imag=Array(16).fill(0);
    for(const [i,a] of family.entries()) for(const [word,sign] of [[[...a,...probe],1],[[...probe,...a],-1]]) {
      const [row,p]=act(word,col);
      real[row]+=weights[i]*sign*[1,0,-1,0][p];
      imag[row]+=weights[i]*sign*[0,1,0,-1][p];
    }
    for(let row=0;row<16;row++) sum+=real[row]**2+imag[row]**2;
  }
  return sum/16;
}
const normSquared=families.map(f=>matrixNorm(f,[1,1,1,1],probe));
assert.deepEqual(normSquared,[16,0]);
const blades=[];
for(let a=0;a<8;a++) for(let b=a+1;b<8;b++)
  for(let c=b+1;c<8;c++) for(let d=c+1;d<8;d++) blades.push([a,b,c,d]);
const mask=word=>word.reduce((s,i)=>s|(1<<i),0);
function subsets(word) {
  const [a,b,c,d]=word;
  return [[a],[b],[c],[d],[a,b],[a,c],[a,d],[b,c],[b,d],[c,d],[a,b,c],[a,b,d],[a,c,d],[b,c,d]];
}
const weights=blades.map((_,i)=>(i*17)%11-5);
const table=new Float64Array(256), own=new Float64Array(256);
for(const [i,word] of blades.entries()) {
  own[mask(word)]=weights[i]**2;
  for(const sub of subsets(word)) table[mask(sub)]+=weights[i]**2;
}
for(const p of blades) {
  let degree=-8*own[mask(p)];
  for(const sub of subsets(p)) degree+=(-2)**(sub.length-1)*table[mask(sub)];
  assert.equal(4*degree,matrixNorm(blades,weights,p));
}
console.log(JSON.stringify({families,probe,normalizedCommutatorNormSquared:normSquared,
  weightedCurvaturesVerified:blades.length},null,2));
