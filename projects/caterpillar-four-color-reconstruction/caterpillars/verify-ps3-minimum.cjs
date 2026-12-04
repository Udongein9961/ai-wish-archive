"use strict";

// Search for distinct second principal specializations within third-specialization classes.
// Coefficients are encoded as base-B digits, where B exceeds the total number
// of proper 3-colorings of an n-vertex tree. Thus BigInt equality is exact.
const maximum = Number(process.argv[2] ?? 18);
for (let order = 4; order <= maximum; order++) {
  const base = 1n << BigInt(order + 2);
  const square = base * base;
  const powers = [1n, base, square];
  const leaf = [base + square, 1n + square, 1n + base];
  const weight = [powers];
  for (let count = 1; count < order; count++) {
    weight.push(weight[count - 1].map((previous, color) => previous * leaf[color]));
  }

  const groups = new Map();
  const witnesses = [];
  const composition = [];
  let count = 0;
  let ordinaryThirdCollisionCount = 0;

  function visit(remaining, previous, alternating, sign) {
    for (let part = composition.length === 0 ? 2 : 1; part <= remaining; part++) {
      const last = part === remaining;
      if (last ? part < 2 || composition.length === 0 : remaining - part < 2) continue;
      composition.push(part);
      const row = weight[part - 1];
      const next = previous === undefined ? row : [
        row[0] * (previous[1] + previous[2]),
        row[1] * (previous[0] + previous[2]),
        row[2] * (previous[0] + previous[1]),
      ];
      const nextAlternating = alternating + sign * (2 - part);
      if (last) {
        let keep = true;
        for (let index = 0; index < composition.length / 2; index++) {
          const opposite = composition.length - 1 - index;
          if (composition[index] === composition[opposite]) continue;
          keep = composition[index] < composition[opposite];
          break;
        }
        if (keep) {
          count++;
          const sum = next[0] + next[1] + next[2];
          const key = sum.toString(36);
          const imbalance = Math.abs(nextAlternating);
          const group = groups.get(key);
          if (group !== undefined) {
            ordinaryThirdCollisionCount += group.length;
            for (const entry of group) {
              if (entry.imbalance !== imbalance) {
                witnesses.push([entry.composition, composition.slice()]);
              }
            }
            group.push({composition: composition.slice(), imbalance});
          } else {
            groups.set(key, [{composition: composition.slice(), imbalance}]);
          }
        }
      } else {
        visit(remaining - part, next, nextAlternating, -sign);
      }
      composition.pop();
    }
  }

  visit(order, undefined, 0, 1);
  console.log(JSON.stringify({
    order, count, ordinaryThirdCollisionCount, witnessCount: witnesses.length, witnesses,
  }));
}
