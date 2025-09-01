
import fs from 'fs';
import path from 'path';


/** Resolve and validate the input JSON file path from CLI args. */
function resolveInputPath() {
  const [, , inputPath] = process.argv;
  if (!inputPath) {
    console.error('Usage: hashira-poly <path-to-json>');
    process.exit(1);
  }
  const abs = path.isAbsolute(inputPath) ? inputPath : path.join(process.cwd(), inputPath);
  return abs;
}

/** Read and parse a JSON file. Exits on malformed JSON. */
function readJsonFile(absPath) {
  const raw = fs.readFileSync(absPath, 'utf8');
  try {
    return JSON.parse(raw);
  } catch (e) {
    console.error('Invalid JSON file:', e.message);
    process.exit(1);
  }
}

/** Convert a single character in [0-9a-zA-Z] to its numeric digit value. */
function charToDigit(ch) {
  const code = ch.codePointAt(0);
  if (code >= 48 && code <= 57) return code - 48; // 0-9
  if (code >= 97 && code <= 122) return 10 + (code - 97); // a-z
  if (code >= 65 && code <= 90) return 10 + (code - 65); // A-Z
  return NaN;
}

/** Parse a non-negative integer string in the given base (2..36) into BigInt. */
function parseIntegerInBase(valueStr, base) {
  if (!Number.isInteger(base) || base < 2 || base > 36) {
    throw new Error(`Unsupported base: ${base}. Expected 2..36.`);
  }
  const b = BigInt(base);
  let acc = 0n;
  for (const ch of valueStr.trim()) {
    const dv = charToDigit(ch);
    if (!Number.isInteger(dv) || dv < 0 || dv >= base) {
      throw new Error(`Invalid digit '${ch}' for base ${base}`);
    }
    const d = BigInt(dv);
    acc = acc * b + d;
  }
  return acc;
}


class BigRat {
  constructor(n, d = 1n) {
    if (d === 0n) throw new Error('Division by zero');
    let num = BigInt(n);
    let den = BigInt(d);
    if (den < 0n) { num = -num; den = -den; }
    const g = BigRat.gcd(BigInt(num >= 0n ? num : -num), den);
    this.n = num / g;
    this.d = den / g;
  }
  static gcd(a, b) { while (b !== 0n) { const t = a % b; a = b; b = t; } return a; }
  static add(a, b) { return new BigRat(a.n * b.d + b.n * a.d, a.d * b.d); }
  static sub(a, b) { return new BigRat(a.n * b.d - b.n * a.d, a.d * b.d); }
  static mul(a, b) { return new BigRat(a.n * b.n, a.d * b.d); }
  static div(a, b) { if (b.n === 0n) throw new Error('Division by zero'); return new BigRat(a.n * b.d, a.d * b.n); }
  toString() { return this.d === 1n ? this.n.toString() : `${this.n}/${this.d}`; }
  toBigIntExact() { if (this.d !== 1n) throw new Error('Not an integer'); return this.n; }
}

/** Add two polynomials (coeff arrays of BigRat, low -> high degree). */
function addPolynomials(a, b) { 
  const m = Math.max(a.length, b.length);
  const res = new Array(m).fill(null);
  for (let i = 0; i < m; i++) {
    const ai = a[i] || new BigRat(0n);
    const bi = b[i] || new BigRat(0n);
    res[i] = BigRat.add(ai, bi);
  }
  return res;
}

/** Multiply a polynomial by a scalar BigRat. */
function scalePolynomial(p, s) { return p.map(c => BigRat.mul(c, s)); }

/** Multiply polynomial p by (x - root), where root is BigInt. */
function multiplyByLinearFactor(p, root) { 
  const r = new Array(p.length + 1).fill(new BigRat(0n));
  r[0] = BigRat.mul(p[0] || new BigRat(0n), new BigRat(-root));
  for (let i = 1; i < r.length; i++) {
    const prev = p[i - 1] || new BigRat(0n);
    const cur = p[i] || new BigRat(0n);
    r[i] = BigRat.sub(prev, BigRat.mul(cur, new BigRat(root)));
  }
  return r;
}

/** Lagrange interpolation: given k distinct points (x_i, y_i),
 * returns the coefficient array of the unique degree-(k-1) polynomial.*/
function interpolatePolynomialLagrange(points) {
  const k = points.length;
  let result = [new BigRat(0n)];
  for (let i = 0; i < k; i++) {
    let numer = [new BigRat(1n)];
    let denom = new BigRat(1n);
    const xi = points[i].x;
    for (let j = 0; j < k; j++) if (j !== i) {
      numer = multiplyByLinearFactor(numer, points[j].x);
      denom = BigRat.mul(denom, new BigRat(xi - points[j].x));
    }
    const scale = BigRat.div(new BigRat(points[i].y), denom);
    const term = scalePolynomial(numer, scale);
    result = addPolynomials(result, term);
  }
  return result;
}

/** Evaluate a polynomial (BigRat coeffs) at integer x (BigInt). */
function evaluatePolynomial(coeffs, x) {
  let sum = new BigRat(0n);
  let pow = new BigRat(1n);
  const bx = new BigRat(x);
  for (const c of coeffs) {
    sum = BigRat.add(sum, BigRat.mul(c, pow));
    pow = BigRat.mul(pow, bx);
  }
  return sum;
}

/** Build and sort points from raw input JSON. */
function buildPointsFromData(data) {
  return Object.entries(data)
    .filter(([key]) => key !== 'keys')
    .map(([key, entry]) => {
      const base = Number(entry.base);
      const valStr = String(entry.value);
      const y = parseIntegerInBase(valStr, base);
      const x = BigInt(key);
      return { x, y };
    })
    .sort((a, b) => (a.x < b.x ? -1 : a.x > b.x ? 1 : 0));
}

/** Check polynomial matches all points exactly (as integers). */
function validatePolynomial(coeffs, points) {
  for (const p of points) {
    const yhat = evaluatePolynomial(coeffs, p.x);
    try {
      if (yhat.toBigIntExact() !== p.y) return false;
    } catch {
      return false;
    }
  }
  return true;
}
/** Format coefficients for output (index + value as string). */
function formatCoefficients(coeffs) {
  return coeffs.map((c, idx) => ({ index: idx, value: c.toString() }));
}

/** Generate all k-sized combinations of indices [0..n-1]. */
function generateIndexCombinations(n, k) {
  const result = [];
  const combo = [];
  function backtrack(start, remaining) {
    if (remaining === 0) { result.push(combo.slice()); return; }
    for (let i = start; i <= n - remaining; i++) {
      combo.push(i);
      backtrack(i + 1, remaining - 1);
      combo.pop();
    }
  }
  backtrack(0, k);
  return result;
}

/** If polynomial mismatches any point, return the first mismatch detail, else null. */
function findFirstMismatch(coeffs, points) {
  for (const p of points) {
    const yhat = evaluatePolynomial(coeffs, p.x);
    try {
      const yh = yhat.toBigIntExact();
      if (yh !== p.y) return { x: p.x.toString(), expected: p.y.toString(), got: yh.toString() };
    } catch {
      return { x: p.x.toString(), expected: p.y.toString(), got: yhat.toString() };
    }
  }
  return null;
}

function main() {
  const abs = resolveInputPath();
  const data = readJsonFile(abs);
  const n = Number(data.keys?.n);
  const k = Number(data.keys?.k);
  if (!Number.isInteger(n) || !Number.isInteger(k) || k < 1) {
    console.error('Invalid keys.n or keys.k');
    process.exit(1);
  }
  const points = buildPointsFromData(data);

  if (points.length < k) {
    console.error(`Not enough points: have ${points.length}, need k=${k}`);
    process.exit(1);
  }
  if (points.length !== n) {
    console.error(`Warning: keys.n=${n} but found ${points.length} points.`);
  }
  // Search all k-of-n subsets to find a polynomial that validates all points
  let coeffs = null;
  let ok = false;
  const subsets = generateIndexCombinations(points.length, k);
  for (const idxs of subsets) {
    const subset = idxs.map(i => points[i]);
    const candidate = interpolatePolynomialLagrange(subset);
    if (validatePolynomial(candidate, points)) {
      coeffs = candidate;
      ok = true;
      break;
    }
  }
  // Fallback to first k points if no validating subset found
  if (!coeffs) {
    const used = points.slice(0, k);
    coeffs = interpolatePolynomialLagrange(used);
  }

  if (!ok) {
    const mismatch = findFirstMismatch(coeffs, points);
    if (mismatch) {
      console.error(`Warning: no validating subset found. First mismatch at x=${mismatch.x}: expected ${mismatch.expected}, got ${mismatch.got}`);
    } else {
      console.error('Warning: no validating subset found.');
    }
  }

  const out = formatCoefficients(coeffs);
  console.log(JSON.stringify({ degree: coeffs.length - 1, coefficients: out }, null, 2));
}
main();


