"""Offline checks of published aggregate tables. Uses only the standard library.

The checks verify adjustment, row identity and consistency across exported
tables. They cannot establish validity of instruments or independence of cohorts.
No genetic effects are reconstructed from reported odds ratios.
"""
import argparse
import csv
import math
from collections import Counter, defaultdict
from pathlib import Path


def require(condition, message):
    """Do not let Python optimisation turn failed checks into successful runs."""
    if not condition:
        raise ValueError(message)


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def probability(value):
    p = float(value)
    require(math.isfinite(p) and 0 <= p <= 1, "Invalid probability")
    return p


def holm(values):
    """Return adjusted values in input order, preserving ties and capping at 1."""
    ordered = sorted(range(len(values)), key=values.__getitem__)
    adjusted = [None] * len(values)
    running = 0.0
    for rank, index in enumerate(ordered):
        candidate = (len(values) - rank) * probability(values[index])
        running = min(1.0, max(running, candidate))
        adjusted[index] = running
    return adjusted


def test_family(name, data, expected_size, raw, adjusted, identity):
    """Demand the complete family, including non-significant fitted models."""
    keys = [tuple(row[x] for x in identity) for row in data]
    require(len(data) == len(set(keys)) == expected_size, f"{name}: incomplete or duplicate keys")
    calculated = holm([probability(r[raw]) for r in data])
    for key, actual, row in zip(keys, calculated, data):
        # Electronic tables have finite printed precision, including very small P.
        reference = probability(row[adjusted])
        require(math.isclose(actual, reference, rel_tol=2e-8, abs_tol=1e-290)
                and (actual < .05) == (reference < .05), f"{name}: adjustment differs at {key}")
    print(f"{name}: {len(keys)} fitted tests, {sum(x < .05 for x in calculated)} adjusted P < 0.05")
    return {key for key, p in zip(keys, calculated) if p < .05}


def ocular_checks(directory):
    def table(index):
        paths = list(directory.glob(f"E{index:02d}_*.csv"))
        require(len(paths) == 1, f"Expected exactly one E{index:02d} table")
        return rows(paths[0])

    keys = ("cohort", "trait", "outcome")
    forward = test_family("Forward", table(5), 9338, "p", "holm_all", keys)
    amd = test_family("Retina to AMD", table(8), 78, "p", "holm_78", keys)
    # The follow-up list spans two adjustment families. Never adjust just this list.
    selected = table(24)
    actual = {(int(r["family_size"]), tuple(r[k] for k in keys)) for r in selected}
    expected = {(9338, k) for k in forward} | {(78, k) for k in amd}
    require(actual == expected and len(selected) == len(actual), "Follow-up selection differs")

    reverse = table(6)
    fitted = [r for r in reverse if r["p_reverse"] not in ("", "NA")]
    missing = Counter(r["outcome"] for r in reverse if r["p_reverse"] in ("", "NA"))
    require(missing == {"DRY_AMD": 313, "WET_AMD": 313}, "Unexpected reverse coverage")
    test_family("Reverse NMR", fitted, 8451, "p_reverse", "holm_reverse", ("trait", "outcome"))
    test_family("Reverse molecular", table(7), 243, "p", "holm_243",
                ("eye_exposure", "cohort", "metabolite_outcome"))

    pairs = table(11)
    for pair in pairs:
        first, second = float(pair["beta_CA"]), float(pair["beta_FI"])
        require(all(map(math.isfinite, (first, second))), "Non-finite exposure comparison")
        larger = max(probability(pair["p_CA"]), probability(pair["p_FI"]))
        joint = larger if first * second > 0 else 1
        require(math.isclose(joint, probability(pair["p_concordant"]), rel_tol=2e-8),
                "Paired test differs")
    test_family("Concordant pairs", pairs, 58, "p_concordant", "holm_58", ("trait", "outcome"))

    # Conditional strength concerns distinguishability of the exposures. It is
    # separate from the nominal or adjusted P value for either coefficient.
    panels = defaultdict(list)
    for row in table(13):
        panels[row["model"]].append(row)
    require(set(panels) == {"CLSA_external", "CLSA_selected", "METSIM_external"}, "Panel missing")
    for name, panel in sorted(panels.items()):
        test_family(name, panel, 58, "p", "p_holm_58", ("exposure", "outcome"))
        for r in panel:
            if r["outcome"] == "medianDiameter_artery":
                strength = float(r["conditional_F"])
                require(math.isfinite(strength) and strength >= 0, "Invalid conditional F")
                print(f"  {r['exposure']}: conditional F = {strength:.4g}")


def cardiovascular_checks(path):
    # The two cardiovascular endpoints share one Holm denominator. Ocular
    # lookup columns in this file are descriptive and excluded from that family.
    data = rows(path)
    require(len({r["rsID"] for r in data}) == len(data) == 799, "Unexpected panel membership")
    tests = [{"id": r["rsID"], "outcome": outcome, "raw": r[outcome + "_p"],
              "adj": r[outcome + "_Holm_1598"]} for r in data for outcome in ("CHD", "CAVS")]
    hits = test_family("Cardiovascular lookup", tests, 1598, "raw", "adj", ("id", "outcome"))
    coronary, valve = ({s for s, e in hits if e == outcome} for outcome in ("CHD", "CAVS"))
    print(f"CHD {len(coronary)}, CAVS {len(valve)}, both {len(coronary & valve)}, "
          f"distinct variants {len(coronary | valve)}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tables", type=Path, help="Directory of electronic E tables")
    parser.add_argument("--cardiovascular", type=Path, help="Optional All_799_instruments.csv")
    args = parser.parse_args()
    ocular_checks(args.tables)
    if args.cardiovascular is not None:
        cardiovascular_checks(args.cardiovascular)
    else:
        print("Cardiovascular checks skipped. No instrument table supplied.")

