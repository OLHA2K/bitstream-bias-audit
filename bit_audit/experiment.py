"""Run a deterministic Monte Carlo experiment and export inspectable results."""
import argparse
import csv
import json
import math
from pathlib import Path
from random import Random

from .core import audit, generate

SOURCES = ("iid_fair", "iid_biased", "markov_sticky")
FLAGS = ("frequency_flag", "agreement_flag", "any_flag")


def wilson_interval(k: int, n: int) -> list[float]:
    """Approximate 95% Wilson score interval for a binomial proportion."""
    z = 1.959963984540054
    p = k / n
    denominator = 1 + z * z / n
    center = (p + z * z / (2 * n)) / denominator
    margin = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / denominator
    return [max(0.0, center - margin), min(1.0, center + margin)]


def run(n: int, trials: int, seed: int, alpha: float) -> tuple[list[dict], dict]:
    if n < 2 or trials < 1 or not 0 < alpha < 1:
        raise ValueError("require n >= 2, trials >= 1, and 0 < alpha < 1")
    master = Random(seed)
    rows = []
    groups = []
    for source in SOURCES:
        subset = []
        for trial in range(trials):
            trial_seed = master.getrandbits(64)
            row = {"source": source, "trial": trial, "trial_seed": trial_seed}
            row.update(audit(generate(source, n, trial_seed), alpha))
            subset.append(row)
        rows.extend(subset)
        group = {
            "source": source,
            "mean_one_rate": sum(r["one_rate"] for r in subset) / trials,
            "mean_agreement_rate": sum(r["agreement_rate"] for r in subset) / trials,
        }
        for flag in FLAGS:
            k = sum(r[flag] for r in subset)
            group[flag] = {"count": k, "rate": k / trials, "wilson_95": wilson_interval(k, trials)}
        groups.append(group)
    return rows, {
        "config": {"bits_per_trial": n, "trials_per_source": trials, "seed": seed,
                   "familywise_alpha": alpha, "per_test_alpha": alpha / 2,
                   "biased_p_one": 0.56, "markov_p_stay": 0.62},
        "groups": groups,
    }


def write_results(rows: list[dict], summary: dict, out: Path) -> None:
    out.mkdir(parents=True, exist_ok=True)
    with (out / "trials.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    (out / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bits", type=int, default=2048)
    parser.add_argument("--trials", type=int, default=200)
    parser.add_argument("--seed", type=int, default=20261216)
    parser.add_argument("--alpha", type=float, default=0.05)
    parser.add_argument("--out", type=Path, default=Path("results"))
    args = parser.parse_args()
    try:
        rows, summary = run(args.bits, args.trials, args.seed, args.alpha)
    except ValueError as exc:
        parser.error(str(exc))
    write_results(rows, summary, args.out)
    for group in summary["groups"]:
        print(f"{group['source']:15} frequency={group['frequency_flag']['count']:3}/{args.trials} "
              f"agreement={group['agreement_flag']['count']:3}/{args.trials} "
              f"any={group['any_flag']['count']:3}/{args.trials}")


if __name__ == "__main__":
    main()
