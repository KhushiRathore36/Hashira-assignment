// Polynomial Solver using BigInt (High Precision)
// Run with: node polynomialSolver.js

function toBigInt(value, base) {
  // Convert from any base (2–36) to BigInt
  return BigInt(parseInt(value, base));
}

// Gaussian elimination with BigInt arithmetic
function gaussianElimination(A, Y) {
  const n = A.length;
  const coeffs = Array(n).fill(0n).map(BigInt);

  // Convert to rational arithmetic (numerator, denominator)
  const frac = (num, den = 1n) => ({ num, den });
  const simplify = f => {
    const g = gcd(f.num, f.den);
    return { num: f.num / g, den: f.den / g };
  };
  const gcd = (a, b) => (b === 0n ? a : gcd(b, a % b));
  const add = (a, b) => simplify({ num: a.num * b.den + b.num * a.den, den: a.den * b.den });
  const sub = (a, b) => simplify({ num: a.num * b.den - b.num * a.den, den: a.den * b.den });
  const mul = (a, b) => simplify({ num: a.num * b.num, den: a.den * b.den });
  const div = (a, b) => simplify({ num: a.num * b.den, den: a.den * b.num });

  // Convert matrix A and Y to fraction form
  const AF = A.map((row, i) => [...row.map(v => frac(v)), frac(Y[i])]);

  // Forward elimination
  for (let i = 0; i < n; i++) {
    // Normalize pivot
    const pivot = AF[i][i];
    for (let j = i; j <= n; j++) {
      AF[i][j] = div(AF[i][j], pivot);
    }

    // Eliminate below
    for (let k = i + 1; k < n; k++) {
      const factor = AF[k][i];
      for (let j = i; j <= n; j++) {
        AF[k][j] = sub(AF[k][j], mul(factor, AF[i][j]));
      }
    }
  }

  // Back substitution
  const CF = Array(n);
  for (let i = n - 1; i >= 0; i--) {
    let sum = frac(0n);
    for (let j = i + 1; j < n; j++) {
      sum = add(sum, mul(AF[i][j], CF[j]));
    }
    CF[i] = sub(AF[i][n], sum);
  }

  // Convert to decimal string
  return CF.map(f => Number(f.num) / Number(f.den));
}

// Solve polynomial coefficients
function solvePolynomial(data) {
  const k = data.keys.k;

  const points = [];
  for (const key of Object.keys(data)) {
    if (key === "keys") continue;
    const x = BigInt(key);
    const base = parseInt(data[key].base);
    const y = toBigInt(data[key].value, base);
    points.push([x, y]);
  }

  points.sort((a, b) => (a[0] < b[0] ? -1 : 1));
  const selected = points.slice(0, k);

  // Build Vandermonde matrix
  const A = [];
  const Y = [];
  for (const [x, y] of selected) {
    const row = [];
    for (let j = 0; j < k; j++) {
      row.push(x ** BigInt(j));
    }
    A.push(row);
    Y.push(y);
  }

  const coeffs = gaussianElimination(A, Y);

  // Print polynomial equation
  console.log("\nPolynomial Equation:");
  let equation = "P(x) = ";
  coeffs.forEach((c, i) => {
    equation += c.toString();
    if (i > 0) equation += "*x";
    if (i > 1) equation += "^" + i;
    if (i < coeffs.length - 1) equation += " + ";
  });
  console.log(equation);

  // Print coefficients
  console.log("\nPolynomial Coefficients:");
  coeffs.forEach((c, i) => console.log(`a${i} = ${c}`));

  // Verify predicted values
  console.log("\nVerification (x, actual, predicted):");
  for (const [x, y] of points) {
    let predicted = 0;
    for (let i = 0; i < coeffs.length; i++) {
      predicted += coeffs[i] * Math.pow(Number(x), i);
    }
    console.log(`x=${x} | actual=${y} | predicted≈${predicted}`);
  }
}

// -------------------- TEST CASES --------------------

const test1 = {
  keys: { n: 4, k: 3 },
  "1": { base: "10", value: "4" },
  "2": { base: "2", value: "111" },
  "3": { base: "10", value: "12" },
  "6": { base: "4", value: "213" }
};

const test2 = {
  keys: { n: 10, k: 7 },
  "1": { base: "6", value: "13444211440455345511" },
  "2": { base: "15", value: "aed7015a346d635" },
  "3": { base: "15", value: "6aeeb69631c227c" },
  "4": { base: "16", value: "e1b5e05623d881f" },
  "5": { base: "8", value: "316034514573652620673" },
  "6": { base: "3", value: "2122212201122002221120200210011020220200" },
  "7": { base: "3", value: "20120221122211000100210021102001201112121" },
  "8": { base: "6", value: "20220554335330240002224253" },
  "9": { base: "12", value: "45153788322a1255483" },
  "10": { base: "7", value: "1101613130313526312514143" }
};

console.log("==== Running Test Case 1 ====");
solvePolynomial(test1);

console.log("\n==== Running Test Case 2 ====");
solvePolynomial(test2);
