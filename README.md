# Bitstream Bias Audit

**Reproducible statistical analysis of synthetic bit streams** • Python 3.10+ • standard library only

## Research question

Can two exact statistical tests distinguish a fair independent bit stream from
a stream with marginal bias or short-range dependence? In particular, can a
stream look balanced in its number of zeros and ones but still fail a test of
independence?

This is a controlled, offline educational project. All observations are generated
locally; the experiment does not analyze real systems, production secrets,
or deployed cryptographic generators.

## Results

Default run: 200 trials per source, 2,048 bits per trial, 600 trials total.
Master seed: `20261216`. Family-wise significance level: 0.05.

| Synthetic source | Mean proportion of ones | Mean pair agreement | Frequency flags | Agreement flags | Either flag |
|---|---:|---:|---:|---:|---:|
| Fair IID | 50.10% | 49.79% | 5/200 (2.5%) | 5/200 (2.5%) | 9/200 (4.5%) |
| Marginal bias | 56.16% | 50.74% | 200/200 (100%) | 10/200 (5.0%) | 200/200 (100%) |
| Markov dependence | 50.08% | 62.02% | 16/200 (8.0%) | 200/200 (100%) | 200/200 (100%) |

**Main finding:** the dependent source was nearly balanced but the pair
agreement test detected deviations in all 200 trials. The frequency test
flagged only 16 of those trials. The observed false-positive proportion
for the fair source was 4.5% (approximate 95% Wilson interval: 2.39–8.33%).

For both synthetic alternatives, the observed combined detection rate was
100% (200/200; Wilson interval approximately 98.12–100%). This does not
establish perfect detection for unseen streams.

These are the actual outputs of the committed default experiment, not
anticipated or manually selected example results.

## Quick start

Clone or download this repository, then run from its root:

```bash
python -m unittest discover -s tests -v
python -m bit_audit.experiment --out reproduced
```

Expected summary for the default seed:

```text
iid_fair        frequency=  5/200 agreement=  5/200 any=  9/200
iid_biased      frequency=200/200 agreement= 10/200 any=200/200
markov_sticky   frequency= 16/200 agreement=200/200 any=200/200
```

To compare the generated outputs with the committed evidence on Linux/macOS:

```bash
diff -r results reproduced
```

An empty diff means the files match. On any OS with Python:

```bash
python -c "from pathlib import Path; assert all((Path('results')/f).read_bytes() == (Path('reproduced')/f).read_bytes() for f in ('trials.csv','summary.json')); print('Both outputs match')"
```

Explore sensitivity to sample size, repetitions and a new seed:

```bash
python -m bit_audit.experiment --bits 256 --trials 500 --seed 42 --out sensitivity
```

No third-party packages or network connection are needed.

## Methodology

### 1. Synthetic sources

| Source | Generation rule | Expected proportion of ones | Expected pair agreement |
|---|---|---:|---:|
| Fair IID | Independent Bernoulli(0.50) bits | 0.50 | 0.50 |
| Marginal bias | Independent Bernoulli(0.56) bits | 0.56 | 0.5072 |
| Markov dependence | Fair initial bit; repeat previous bit with probability 0.62 | 0.50 | 0.62 |

For independent bits with probability p of being one, pair agreement has
probability p² + (1 − p)². For the Markov source, the transition rule is
symmetric, so an initially uniform bit remains marginally uniform.
Python's seeded `random.Random` is used solely for deterministic simulation,
not for generating cryptographic keys or claiming cryptographic security.
A master generator supplies a recorded 64-bit seed for each trial.

### 2. Statistical hypotheses

The joint null hypothesis is that observations are independent fair bits.

- **Frequency test:** count ones in n observations. Under the null,
  the count follows Binomial(n, 0.5).
- **Pair agreement test:** use disjoint pairs (0,1), (2,3), and so on.
  Count pairs whose two bits are equal. Under the null, the count follows
  Binomial(floor(n/2), 0.5). An unpaired final bit is omitted from this
  test, but included in the frequency test.

For a count k out of m trials, define r = min(k, m − k).
The exact two-sided p-value under the symmetric fair-binomial null is:

```text
p = min(1, 2 × sum[ C(m,j), j = 0..r ] / 2^m)
```

The implementation computes cumulative integer binomial coefficients using
their recurrence, avoiding floating-point accumulation of many tail
probabilities. Only the final ratio is converted to a float.

### 3. Decision rule

Each trial includes two tests. With a family-wise alpha of 0.05,
Bonferroni uses a per-test threshold of 0.025. A test is flagged when its
p-value is no greater than that cutoff. A trial is flagged if either test
is flagged. The union bound controls the probability of at least one
false flag under the joint null at no more than alpha; it does not require
the two test statistics to be independent.

The interval for each observed flag rate is an approximate 95% Wilson
score interval. It quantifies finite Monte Carlo sampling variability
under the usual independent-replicate model.

## Interpretation and limitations

- A balanced marginal distribution does not imply independent observations.
  The Markov stream illustrates this distinction.
- Pair agreement is not a pure measure of dependence: a marginally biased
  IID source also changes expected pair agreement. A flag rejects the
  fair-IID null; it does not uniquely diagnose a cause.
- Frequency-test flags in the Markov condition are not a false-positive
  estimate under the fair-IID null: dependence itself violates that null
  and changes the sampling variability of the frequency statistic.
- The two tests cannot detect every possible nonrandom pattern, higher-order
  dependency, or long-range structure.
- Results are specific to the chosen signal strengths, sample sizes, and
  trial count. Failure to flag is not evidence that a sequence is secure.
- No attack advantage, key recovery, real-world exploitability, entropy
  certification, or standards compliance is demonstrated.

## Evidence and independent verification

- [results/summary.json](results/summary.json): experiment settings,
  observed rates, counts and confidence intervals.
- [results/trials.csv](results/trials.csv): all 600 trials with their
  individual seeds, statistics, p-values and decisions.
- [tests/test_audit.py](tests/test_audit.py): known-value tests, exhaustive
  enumeration of short sequences, joint-null checks, boundary handling,
  source validation and reproducible exports.

A reviewer can independently reproduce any CSV row, including its raw bit
stream, using the recorded seed:

```python
import csv
from bit_audit.core import audit, generate

with open("results/trials.csv", newline="") as f:
    row = next(csv.DictReader(f))

bits = generate(row["source"], int(row["n"]), int(row["trial_seed"]))
result = audit(bits, alpha=0.05)
assert result["ones"] == int(row["ones"])
assert result["agreements"] == int(row["agreements"])
assert result["p_frequency"] == float(row["p_frequency"])
assert result["p_agreement"] == float(row["p_agreement"])
print(result)
```

The GitHub Actions workflow is configured to run the tests and compare the
default results against the committed files on Python 3.10 and 3.12.
All 12 automated tests and reproducibility checks passed successfully on Python 3.10 and 3.12 using GitHub Actions.

## Repository layout

```text
bit_audit/
  core.py          # generators and exact statistical tests
  experiment.py    # CLI, Monte Carlo, and result export
tests/
  test_audit.py    # independent and deterministic verification
results/
  trials.csv       # raw per-trial metrics
  summary.json     # aggregate results and experiment configuration
.github/workflows/
  ci.yml           # reproducibility checks
README.md
```

## Development note

This initial educational project was prepared with AI assistance. Portfolio
users should independently run, inspect and explain the code, and distinguish
their own later contributions from the initial scaffold. It is not a claim
of prior professional cryptanalysis experience.
