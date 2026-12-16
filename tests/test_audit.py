import itertools
import math
import tempfile
import unittest
from pathlib import Path

from bit_audit.core import audit, exact_fair_binomial_pvalue, generate
from bit_audit.experiment import run, write_results, wilson_interval


class ExactTest(unittest.TestCase):
    def test_known_values(self):
        self.assertEqual(exact_fair_binomial_pvalue(0, 4), 0.125)
        self.assertEqual(exact_fair_binomial_pvalue(1, 4), 0.625)
        self.assertEqual(exact_fair_binomial_pvalue(2, 4), 1.0)

    def test_independent_exhaustive_reference(self):
        for n in range(1, 9):
            outcomes = list(itertools.product((0, 1), repeat=n))
            for k in range(n + 1):
                observed_distance = abs(2 * k - n)
                reference = sum(abs(2 * sum(x) - n) >= observed_distance
                                for x in outcomes) / len(outcomes)
                self.assertEqual(exact_fair_binomial_pvalue(k, n), reference)

    def test_large_n_symmetry(self):
        self.assertEqual(exact_fair_binomial_pvalue(990, 2048),
                         exact_fair_binomial_pvalue(1058, 2048))
        self.assertEqual(exact_fair_binomial_pvalue(1024, 2048), 1.0)

    def test_frequency_balanced_but_dependent(self):
        result = audit([0, 0, 1, 1] * 50)
        self.assertFalse(result["frequency_flag"])
        self.assertTrue(result["agreement_flag"])
        self.assertTrue(result["any_flag"])

    def test_constant_stream(self):
        self.assertTrue(audit([1] * 200)["frequency_flag"])

    def test_odd_tail_handling(self):
        result = audit([0, 0, 1, 0, 1])
        self.assertEqual((result["n"], result["pairs"], result["agreements"]), (5, 2, 1))

    def test_joint_null_control_exhaustive(self):
        # Exact enumeration, independently of Monte Carlo.
        for n in (4, 8, 12):
            outcomes = itertools.product((0, 1), repeat=n)
            flags = sum(audit(x)["any_flag"] for x in outcomes)
            self.assertLessEqual(flags / (2 ** n), 0.05)

    def test_validation(self):
        for bits in ([], [1], [0, 2]):
            with self.assertRaises(ValueError):
                audit(bits)
        with self.assertRaises(ValueError):
            audit([0, 1], alpha=1)
        with self.assertRaises(ValueError):
            exact_fair_binomial_pvalue(5, 4)


class SimulationTest(unittest.TestCase):
    def test_sources_repeatable(self):
        for source in ("iid_fair", "iid_biased", "markov_sticky"):
            self.assertEqual(generate(source, 64, 42), generate(source, 64, 42))

    def test_generator_extremes(self):
        self.assertEqual(generate("iid_biased", 32, 1, 1), [1] * 32)
        sticky = generate("markov_sticky", 32, 1, 1)
        self.assertEqual(sticky, [sticky[0]] * 32)
        alternating = generate("markov_sticky", 32, 1, 0)
        self.assertTrue(all(a != b for a, b in zip(alternating, alternating[1:])))

    def test_experiment_repeatable_and_exports(self):
        rows, summary = run(128, 5, 42, 0.05)
        self.assertEqual((rows, summary), run(128, 5, 42, 0.05))
        self.assertEqual(len(rows), 15)
        with tempfile.TemporaryDirectory() as a, tempfile.TemporaryDirectory() as b:
            for directory in (a, b):
                write_results(rows, summary, Path(directory))
            for name in ("trials.csv", "summary.json"):
                self.assertEqual((Path(a) / name).read_bytes(), (Path(b) / name).read_bytes())

    def test_interval(self):
        low, high = wilson_interval(10, 20)
        self.assertLess(low, 0.5)
        self.assertGreater(high, 0.5)
        self.assertTrue(math.isclose(low + high, 1.0))


if __name__ == "__main__":
    unittest.main()
