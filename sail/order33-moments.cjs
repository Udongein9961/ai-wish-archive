// Necessary absolute deviation profiles of a sail-free STS(33).
const assert = require('node:assert/strict');
const maxima = [0,0,0,0,0], byLargest = [0,0,0,0,0];
let tested = 0, retained = 0, maxA = 0, maxB = 0, maxThrees = 0, bestFour = -Infinity;
for (let d=0; d<=33; d++) for (let c=0; c+d<=33; c++)
  for (let b=0; b+c+d<=33; b++) for (let a=0; a+b+c+d<=33; a++) {
    tested++;
    const k=a+b+c+d, A=a+2*b+3*c+4*d, B=a+4*b+9*c+16*d, C=a+8*b+27*c+64*d;
    const bound=Math.min(6336+288*A-450*B-36*C+10*A*A,
                         6336+(594-18*k)*A-486*B-36*C+10*A*A);
    if (d) bestFour=Math.max(bestFour,bound);
    if (bound<0) continue;
    retained++;
    const largest=d?4:c?3:b?2:a?1:0;
    byLargest[largest]++;
    maxima[largest]=Math.max(maxima[largest],Math.floor(bound/18));
    maxA=Math.max(maxA,A);
    maxB=Math.max(maxB,B);
    maxThrees=Math.max(maxThrees,c);
  }
assert.deepEqual([tested,retained,maxA,maxB,maxThrees,bestFour],
                 [66045,185,33,34,1,-1826]);
console.log({tested,retained,maxA,maxB,maxThrees,bestFour,byLargest,maxima});
