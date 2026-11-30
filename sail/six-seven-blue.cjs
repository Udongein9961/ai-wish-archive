// Necessary conditions from the wholly exterior blue blocks of a red six-clique.
const fs = require('node:fs');
const path = require('node:path');
const assert = require('node:assert/strict');
const root = __dirname;
const load = name => JSON.parse(fs.readFileSync(path.join(root, name)));
const pop = Array.from({length: 64}, (_, x) => x.toString(2).split('1').length - 1);
const privatePairs = Array.from({length: 64}, (_, i) => i).filter(i => pop[i] === 2);
const bit = i => 1 << i;
const index = x => 31 - Math.clz32(x);
function weight(x) {
  x -= (x >>> 1) & 0x55555555;
  x = (x & 0x33333333) + ((x >>> 2) & 0x33333333);
  return (((x + (x >>> 4)) & 0x0f0f0f0f) * 0x01010101) >>> 24;
}

function hasMatching(adj, available, need) {
  if (!need) return true;
  let pivot = -1, choices = 0, least = 28, seen = 0;
  for (let pts = available; pts; pts &= pts-1) {
    const v = index(pts & -pts), neighbors = adj[v] & available;
    if (!neighbors) continue;
    ++seen;
    const degree = weight(neighbors);
    if (degree < least) { pivot = v; choices = neighbors; least = degree; }
  }
  if (seen < 2*need) return false;
  const rest = available ^ bit(pivot);
  while (choices) {
    const t = choices & -choices;
    choices ^= t;
    if (hasMatching(adj, rest^t, need-1)) return true;
  }
  return least !== 1 && hasMatching(adj, rest, need);
}

function blueDegrees(masks) {
  const forcedRed=Array.from({length:27},()=>0);
  for(let r=1;r<=32;r*=2) {
    const row=[];
    for(let i=15;i<27;++i) if(r&masks[i]) row.push(i);
    const pairings=row.length===2?[[row]]:[
      [[row[0],row[1]],[row[2],row[3]]], [[row[0],row[2]],[row[1],row[3]]],
      [[row[0],row[3]],[row[1],row[2]]]];
    const admissible=pairings.filter(p=>p.every(([x,y])=>(masks[x]&masks[y])===r));
    assert(admissible.length);
    if(admissible.length===1) for(const [x,y] of admissible[0]) {
      forcedRed[x]|=bit(y);forcedRed[y]|=bit(x);
    }
  }
  const triangles = [];
  for (let i = 0; i < 25; ++i) for (let j = i+1; j < 26; ++j) {
    if(forcedRed[i]&bit(j)) continue;
    const union = masks[i] | masks[j];
    for (let k = j+1; k < 27; ++k) {
      if((forcedRed[i]|forcedRed[j])&bit(k)) continue;
      if ((union | masks[k]) !== 63) continue;
      // A private point whose two root endpoints are red neighbors of each
      // of three free points sees all three in blue, barring their blue block.
      if (i >= 15 && pop[masks[i] & masks[j] & masks[k]] >= 2) continue;
      triangles.push([i,j,k]);
    }
  }
  const adjacent = Array.from({length:27}, () => new Int32Array(27));
  for (const [i,j,k] of triangles) {
    adjacent[i][j] |= bit(k); adjacent[i][k] |= bit(j);
    adjacent[j][i] |= bit(k); adjacent[j][k] |= bit(i);
    adjacent[k][i] |= bit(j); adjacent[k][j] |= bit(i);
  }
  const floors = [];
  for (let i = 0; i < 27; ++i) {
    const masksAt = adjacent[i], available = (bit(27)-1)^bit(i);
    let d = 6;
    while (d <= 10 && !hasMatching(masksAt, available, 10+pop[masks[i]]-d)) ++d;
    floors.push(d);
  }
  return {floors, triangles};
}

function profileGroups() {
  const table=load('neighbor-types-33.json').signedProfiles;
  const rows=new Map();
  for (const row of table) for (const flip of [false,true]) {
    const counts=Array.from({length:5},(_,j)=>row[flip ? 10-j : 6+j] || 0);
    rows.set(counts.join(','),counts);
  }
  const groups=[];
  for (let sevens=0; sevens<=6; ++sevens) {
    groups.push([]);
    for (const counts of rows.values()) {
      const left=counts.slice(); left[0]-=6-sevens; left[1]-=sevens;
      if(left.some(x=>x<0)) continue;
      const B=80+36+sevens-counts.reduce((s,v,j)=>s+(6+j)*v,0)/3;
      assert(Number.isInteger(B));
      groups[sevens].push({left,B});
    }
  }
  return groups;
}

function permitsFloors(floors, left) {
  let need=0,supply=0;
  if (floors[11]) return false;
  for (let d=10;d>=6;--d) {
    need += floors[d]; supply += left[d-6];
    if (need>supply) return false;
  }
  return true;
}

// For any nonnegative weights on the six roots, every exterior blue block
// supplies at least their total weight, counting a root once per occurrence.
function coverRows(masks,floors) {
  const rows=[];
  for(let q=1;q<64;++q) {
    const entries=Array.from({length:5},()=>new Int8Array(7));
    let sum=0;
    for(let i=0;i<27;++i) {
      const a=pop[q&masks[i]];
      ++entries[floors[i]-6][a];
      sum+=a*(10+pop[masks[i]]);
    }
    rows.push({entries,sum,required:pop[q]});
  }
  rows.sort((a,b)=>b.required-a.required);
  return rows;
}

function permitsCover(rows, profile) {
  for(const {entries,sum,required} of rows) {
    const open=new Int8Array(7);
    let budget=sum-required*profile.B;
    for(let k=0;k<5;++k) {
      let supply=profile.left[k];
      for(let a=0;a<=6;++a) open[a]+=entries[k][a];
      for(let a=6;a>=0 && supply>0;--a) {
        const take=Math.min(supply,open[a]);
        budget-=take*a*(6+k);open[a]-=take;supply-=take;
      }
      assert(supply===0);
    }
    if(budget<0) return false;
  }
  return true;
}

function main() {
  const data = load('six-general-33-max7.json').signatures;
  const groups = profileGroups(), survivors=[], hist={}, first={};
  for (let id=0;id<data.length;++id) {
    const free=data[id], masks=[...privatePairs,...free];
    const columns=Array.from({length:6},(_,i)=>free.filter(x=>x&bit(i)).length);
    assert(columns.every(k=>k===2 || k===4));
    const sevens=columns.filter(k=>k===4).length;
    const {floors} = blueDegrees(masks);
    const counts=new Int8Array(12);
    for(const floor of floors) ++counts[floor];
    const profiles=groups[sevens].filter(p=>permitsFloors(counts,p.left));
    if(profiles.length) first[sevens]=(first[sevens]||0)+1;
    const rows=profiles.length?coverRows(masks,floors):[];
    const alive=profiles.some(p=>permitsCover(rows,p));
    if(alive) survivors.push(id);
    const key=sevens+','+alive;
    hist[key]=(hist[key]||0)+1;
  }
  console.log(JSON.stringify({total:data.length, surviving:survivors.length, first, hist}));
  if(process.argv[2]) fs.writeFileSync(process.argv[2],JSON.stringify(survivors)+'\n');
  if(process.argv[3]) {
    const small=survivors.filter(i=>data[i].every(m=>pop[m]<=3));
    fs.writeFileSync(process.argv[3],JSON.stringify(small)+'\n');
  }
}

if (require.main===module) main();
module.exports={blueDegrees,profileGroups,permitsFloors,privatePairs,pop,coverRows,permitsCover,hasMatching};
