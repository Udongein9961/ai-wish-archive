const words = [[0],[1],[2],[3]];
for (let length=1;length<6;length++) {
  const previous = words.splice(0);
  for (const word of previous) for (let color=0;color<4;color++) {
    if (color!==word.at(-1)) words.push([...word,color]);
  }
}

export function wordsThrough(leaves,degree) {
  return words.flatMap(word=>{
    const weight=word.reduce((sum,c,i)=>sum+(c===0?leaves[i]:c),0);
    return weight<=degree ? [{word,weight}] : [];
  });
}

export function coefficientsThrough(stencil,leaves,degree) {
  const out=Array(degree+1).fill(0n);
  for (const {word,weight} of stencil) {
    const loads=[0n,0n,0n,0n];
    for (const [i,c] of word.entries()) loads[c]+=leaves[i];
    const L=loads[0]+loads[2]+loads[3], M=loads[0]+loads[1]+loads[3];
    out[weight]++;
    if (weight+1<=degree) out[weight+1]+=L;
    if (weight+2<=degree) out[weight+2]+=L*(L-1n)/2n+M;
    if (weight+3<=degree) out[weight+3]+=L*(L-1n)*(L-2n)/6n+L*M-loads[0]-loads[3]+loads[1]+loads[2];
  }
  return out;
}

const fieldTable = [2,3,4,5,6,7,8].map(q=>{
  const weights=[0,1,2,3].map(i=>q**i%13);
  const sum=weights.reduce((a,b)=>a+b,0);
  const local=[weights];
  for (let n=1;n<=12;n++) {
    local.push(weights.map((color,c)=>local[n-1][c]*((sum-color)%13)%13));
  }
  return local;
});

export function fieldThirteen(leaves) {
  return fieldTable.map(table=>{
    let state;
    for (const n of leaves) {
      const local=table[n===0?0:1+(n-1)%12];
      const prev=state;
      const total=prev?.reduce((a,b)=>a+b,0)??0;
      state=local.map((power,c)=>power*(prev?total-prev[c]:1)%13);
    }
    return state.reduce((a,b)=>a+b,0)%13;
  });
}
