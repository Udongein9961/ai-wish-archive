// Exhaustive at orders 7 and 9, deterministic sample at larger orders.
const assert = require('node:assert/strict');
function projective(n) {
  const triples = [];
  for (let i = 1; i <= n; ++i)
    for (let j = i + 1; j <= n; ++j)
      if (j < (i ^ j)) triples.push([i-1, j-1, (i ^ j)-1]);
  return triples;
}
function bose(m) {
  const triples = [];
  for (let i = 0; i < m; ++i) {
    triples.push([3*i,3*i+1,3*i+2]);
    for (let j = 0; j < i; ++j) {
      const k = ((i+j)*(m+1)/2) % m;
      for (let t = 0; t < 3; ++t)
        triples.push([3*i+t,3*j+t,3*k+(t+1)%3]);
    }
  }
  return triples;
}
for (const [n, blocks] of [[7,projective(7)],[9,bose(3)],[39,bose(13)],[81,bose(27)],[127,projective(127)]]) {
  const owner = Array.from({length:n}, () => new Int32Array(n).fill(-1));
  blocks.forEach((b,i) => {
    for (const x of b) for (const y of b) if (x < y) {
      assert.equal(owner[x][y], -1);
      owner[x][y] = owner[y][x] = i;
    }
  });
  for(let x=0;x<n;x++) for(let y=x+1;y<n;y++) assert(owner[x][y]>=0);
  const count = n<10 ? 2**blocks.length : 16;
  let state=123456789;
  for(let trial=0; trial<count; trial++) {
    const colors=blocks.map((_,i)=>{
      if(n<10) return (trial>>i)&1;
      if(trial<2) return trial;
      state=(Math.imul(1664525,state)+1013904223)>>>0;
      return +(state/2**32 < (trial-1)/16);
    });
    let sails=0, ones=0, imbalance=0, weighted=0;
    const deltaAt=owner.map((row,p)=>row.reduce((sum,id,v)=>
      sum+(v===p?0:2*colors[id]-1),0));
    for(let p=0; p<n; p++) {
      const delta=deltaAt[p];
      let oddAtPoint=0;
      let sailsAtPoint=0;
      imbalance += delta**2;
      blocks.forEach((b,i)=>{
        if(b.includes(p)) return;
        const matches = b.filter(x=>colors[owner[p][x]]===colors[i]).length;
        if(matches===1) ones++;
        if(matches===3) { sails++; sailsAtPoint++; }
        if(matches%2===1) oddAtPoint++;
      });
      const signedNeighborSum=deltaAt.reduce((sum,d,v)=>
        sum+(v===p?0:(2*colors[owner[p][v]]-1)*d),0);
      assert.equal(4*oddAtPoint,4*(n-1)-delta**2-signedNeighborSum+16*sailsAtPoint);
      weighted += oddAtPoint*Math.abs(delta);
    }
    const red=colors.reduce((a,b)=>a+b,0), rb=red*(blocks.length-red);
    assert.equal(2*ones,6*sails+2*n*(n-1)-imbalance);
    assert(16*rb<=n*(n-1)**2-imbalance+8*(n-7)*(ones+sails));
    assert(144*rb>=n**2*(n-1)**2-n*imbalance);
    assert(288*(n-7)*sails>=n*(n-1)*(n*n-82*n+513)+(35*n-243)*imbalance);
    const intersections=(n*(n-1)**2-imbalance)/16;
    const nonincident=(n-1)*(n-3)/6;
    assert(4*(rb-intersections)<=(n-1)*(ones+sails)+weighted);
    assert(4*(rb-intersections)<=(n-9)*(ones+sails)+weighted+8*sails);
    if(n>=39) assert(sails>0);
    if(sails===0) {
      const h=n-1;
      const sumAbs=deltaAt.reduce((s,d)=>s+Math.abs(d),0);
      const sumCube=deltaAt.reduce((s,d)=>s+Math.abs(d)**3,0);
      assert(n*h*(n-9)*(n-37)+8*(n-18)*imbalance+9*sumCube<=36*h*sumAbs);
    }
    assert(BigInt(weighted)**2n<=BigInt(nonincident)*BigInt(ones+sails)*BigInt(imbalance));
  }
  console.log({n, colorings:count});
}
