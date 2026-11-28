const assert = require('node:assert/strict');

// A vector is encoded in ternary, low coordinate first.
function thirdPoint(x, y, d) {
  let z=0;
  for (let i=0, place=1; i<d; ++i, place*=3) {
    z += ((6-x%3-y%3)%3)*place;
    x=Math.floor(x/3);
    y=Math.floor(y/3);
  }
  return z;
}

function isBlue(x, y) {
  let weight=0;
  for (let i=0; i<3; ++i) {
    weight += Number(x%3 !== y%3);
    x=Math.floor(x/3);
    y=Math.floor(y/3);
  }
  return weight===0 || weight===2;
}

for (let d=3; d<=5; ++d) {
  const n=3**d, h=n/27;
  const blue=Array.from({length:n},(_,x)=>Array.from({length:n},(_,y)=>isBlue(x,y)));
  let total=0, mono=0;
  for (let x=0; x<n; ++x) for (let y=x+1; y<n; ++y) {
    const z=thirdPoint(x,y,d);
    if (z<=y) continue;
    for (let p=0; p<n; ++p) {
      if (p===x || p===y || p===z) continue;
      ++total;
      if ([blue[p][x],blue[p][y],blue[p][z]].every(c=>c===blue[x][y])) ++mono;
    }
  }
  assert.equal(6*total,n*(n-1)*(n-3));
  assert.equal(6*mono,n*(49*h*h-52*h+3));
  console.log({n,total,mono});
}
