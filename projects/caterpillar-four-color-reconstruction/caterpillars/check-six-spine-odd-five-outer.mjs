import assert from 'node:assert/strict';
import { specialization, spineTwoColors } from './coloring-polynomial.mjs';
import { wordsThrough, coefficientsThrough } from './six-spine-coefficient-data.mjs';

const tails = new Map();
for(const index of [0,1]) {
  const shape=Array(6).fill(7).with(index,5);
  const words=wordsThrough(shape,13).filter(({word,weight})=>word[index]===0&&weight===13);
  tails.set(index,words.length);
}
assert.equal(tails.get(0),3);

let lowChecks=0, algebraChecks=0;
for(const i of [0,1,4,5]) for(let j=0;j<24;j++) {
  const leaves=Array.from({length:6},(_,k)=>7+2*((j*(k+1)+3*k)%7)).with(i,5);
  const x=leaves.map(BigInt);
  const T=x.reduce((a,b)=>a+b,0n), A=x[0]+x[2]+x[4], B=T-A;
  const words=wordsThrough(leaves,13);
  const pos=words.filter(({word})=>word.every(c=>c!==0));
  const base=coefficientsThrough(pos,x,13);
  const altNoQuartic=coefficientsThrough(pos.filter(({weight})=>weight===9),x,13);
  const alt=spineTwoColors(6,Number(A),Number(B));
  const F=specialization(leaves.map(n=>n+1));
  const expected12=i===0||i===5?1n:2n;
  const expected13=i===0?A+3n:i===5?B+3n:
    T-x[i===1?0:5]+5n+BigInt(tails.get(1));
  assert.equal(F[12]-base[12],expected12);
  assert.equal(F[13]-base[13]-(alt[13]-altNoQuartic[13]),expected13);
  lowChecks++;
}

const Q=(x,y,z)=>5n*x*x+6n*y*y-8n*x*y+8n*x*z-8n*y*z;
const W=(x,y,z)=>122n*x*x+126n*y*y+162n*z*z-84n*x*y+36n*x*z-108n*y*z;
for(let a=-8;a<=8;a+=2)for(let b=-8;b<=8;b+=2)for(let c=-8;c<=8;c+=2) {
  const [x,w,z]=[a,b,c].map(BigInt), y=x+z-w;
  assert.equal(Q(x,x-z-w,-z)-Q(x,y,z),-8n*z*(x-w));
  assert.equal(W(x,x-z-w,-z)-W(x,y,z),-96n*z*(2n*x-3n*w));
  assert.equal(Q(x,x+z+w,z)-Q(x,y,z)-4n*w,4n*w*(2n*(x+z)-1n));
  assert.equal(Q(x,x-z+w,-z)-Q(x,y,z)-4n*w,-8n*x*(z-w)-4n*w);
  assert.equal(W(x,x-z+w,-z)-W(x,y,z),-48n*x*(4n*z-7n*w));
  const x0=y+w;
  assert.equal(Q(x0+z,y,-z)-Q(x,y,z)-4n*z,4n*z*(x0-1n));
  assert.equal(Q(y-w-z,y,z)-Q(x,y,z)+4n*w,-4n*w*(y-z-1n));
  assert.equal(Q(2n*y-x,y,-z)-Q(x,y,z)+4n*(x-y),4n*(x-y)*(1n-y));
  algebraChecks++;
}
console.log({lowChecks,algebraChecks,nearEndNextWords:tails.get(1)});
