// Run with node --test tests/models.test.js. No browser or external modules required.
const test = require("node:test");
const assert = require("node:assert/strict");
const fs = require("node:fs");
const vm = require("node:vm");
const path = require("node:path");
const source = fs.readFileSync(path.join(__dirname, "../biodrop/scripts/models.js"), "utf8");
const { compareFits, modelText } = vm.runInNewContext(source + "\n({compareFits, modelText})");
const row = (a, b, p, q) => ["id", "label", 100, a, p, -1, 1, b, q, -1, 1, null];

test("BH cutoff is strict, model order is fixed and sign changes are independent", () => {
  const { counts, genes, sharedOpposite } = compareFits([
    row(1, 2, 0.05, 0.0499999),
    row(1, -1, 0.001, 0.05),
    row(-1, 0, 0.1, 0.5),
    row(-1, 1, 0, 0.04),
    row(-1, 1, 0.1, 0.6),
    row(1, 1, 0.001, 0.03),
  ]);
  assert.deepEqual({ ...counts }, { both: 2, a: 1, b: 1, neither: 2, missing: 0 });
  assert.equal(genes.filter((g) => g.opposite).length, 3);
  assert.equal(sharedOpposite, 1);
  assert.equal(genes.find((g) => g.category === "a").row[4], 0.001);
  assert.equal(genes.find((g) => g.category === "b").row[4], 0.05);
  assert.equal(genes[0].best, 0);
});

test("missing values in either fit never become an exclusive hit or a reversal", () => {
  for (let i = 3; i <= 10; i++) {
    const r = row(-1, 1, 0.001, 0.001);
    r[i] = i % 2 ? Infinity : null;
    const { counts, genes } = compareFits([r]);
    assert.equal(counts.missing, 1);
    assert.equal(counts.a + counts.b + counts.both + counts.neither, 0);
    assert.equal(genes[0].opposite, false);
  }
});

test("TSV text cannot add cells or become a spreadsheet formula", () => {
  assert.equal(modelText("CRISPLD2"), "CRISPLD2");
  assert.equal(modelText(" =1+1"), "' =1+1");
  assert.equal(modelText("a\tb\nc"), "a b c");
});
