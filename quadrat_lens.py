#!/usr/bin/env python3
"""Compare exact expected taxon richness under two sampling designs."""

import argparse
from collections import Counter
from decimal import Decimal
from fractions import Fraction
from itertools import combinations
import json
from math import comb
from pathlib import Path
import re
import sys
from typing import Optional, Sequence


MAX_INPUT_BYTES = 1024 * 1024
MAX_TAXA = 256
MAX_SITES = 128
MAX_PLOTS_PER_SITE = 4096
MAX_INDIVIDUALS_PER_SITE = 100_000
MAX_COMB_WORK = 1_000_000


class InputError(ValueError):
    """Invalid input or an audit beyond supported resource limits."""


def _integer(value: object, label: str) -> int:
    if type(value) is not int or value < 0:
        raise InputError(f"{label} must be a nonnegative integer")
    return value


def _label(value: object, context: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise InputError(f"{context} must be a nonempty string")
    return value


def _comb_cost(n: int, k: int) -> int:
    return min(k, n - k) if k <= n else 0


def _prepare_expectation(population: int, prevalence: Sequence[int], effort: int):
    population = _integer(population, "population")
    effort = _integer(effort, "effort")
    if effort > population:
        raise InputError("effort exceeds population size")
    counts: Counter[int] = Counter()
    for frequency in prevalence:
        frequency = _integer(frequency, "taxon prevalence")
        if frequency > population:
            raise InputError("taxon prevalence exceeds population size")
        if frequency:
            counts[frequency] += 1
    if not effort or effort == population or not counts:
        cost = 0
    else:
        cost = _comb_cost(population, effort)
        cost += sum(_comb_cost(population - f, effort) for f in counts)
    return counts, cost


def _expectation(population: int, counts: Counter[int], effort: int) -> Fraction:
    if not effort or not counts:
        return Fraction(0)
    present_taxa = sum(counts.values())
    if effort == population:
        return Fraction(present_taxa)
    denominator = comb(population, effort)
    absences = sum(
        times * comb(population - frequency, effort)
        for frequency, times in counts.items()
        if effort <= population - frequency
    )
    return Fraction(present_taxa * denominator - absences, denominator)


def _fraction_text(value: Fraction) -> str:
    # A valid binomial can exceed Python's default integer-to-text digit limit.
    # Decimal(int) is exact and fixed-point formatting does not change precision.
    numerator = format(Decimal(value.numerator), "f")
    if value.denominator == 1:
        return numerator
    return numerator + "/" + format(Decimal(value.denominator), "f")


def expected_richness(population: int, prevalence: Sequence[int], effort: int) -> Fraction:
    """Compute exact E[S] for sampling effort units without replacement.

    Prevalence is the number of units containing each taxon: occupied quadrats
    for whole-unit sampling, or counts of individuals for pooled sampling.
    """
    counts, cost = _prepare_expectation(population, prevalence, effort)
    if population > MAX_INDIVIDUALS_PER_SITE or cost > MAX_COMB_WORK:
        raise InputError("expectation exceeds the exact-calculation limit")
    return _expectation(population, counts, effort)


def _variance(population, prevalence, effort, occupied_masks, remaining):
    """Sum moments of *absent* taxa. S = observed taxa - absences.

    Each unordered pair contributes twice to E[absences²]. Plot unions
    must retain co-occurrence. Distinct taxa share no individual.
    """
    if not effort or effort == population or not any(prevalence):
        return Fraction(0), remaining
    observed = [i for i, frequency in enumerate(prevalence) if frequency]
    singles = Counter(prevalence[i] for i in observed)
    if occupied_masks is None:
        unions = Counter(prevalence[i] + prevalence[j] for i, j in combinations(observed, 2))
    else:
        popcount = getattr(int, "bit_count", lambda x: bin(x).count("1"))
        unions = Counter(popcount(occupied_masks[i] | occupied_masks[j])
                         for i, j in combinations(observed, 2))
    sizes = set(singles) | set(unions)
    remaining -= _comb_cost(population, effort)
    remaining -= sum(_comb_cost(population-size, effort) for size in sizes)
    if remaining < 0:
        raise InputError("variance exceeds the exact-calculation limit. Use fewer sites or a smaller draw")
    ways = comb(population, effort)
    miss = {size: comb(population-size, effort) if population-size >= effort else 0 for size in sizes}
    first = sum(times * miss[size] for size, times in singles.items())
    second = first + 2 * sum(times * miss[size] for size, times in unions.items())
    return Fraction(ways * second - first**2, ways**2), remaining


def audit(layouts: object, plots: int, individuals: int, *, variance=False, include_totals=False) -> dict:
    """Validate input and return a JSON-ready, ordered site comparison."""
    plots = _integer(plots, "--plots")
    individuals = _integer(individuals, "--individuals")
    if not isinstance(layouts, dict):
        raise InputError("layouts JSON must be an object")
    taxa = layouts.get("taxa")
    if not isinstance(taxa, list) or not 1 <= len(taxa) <= MAX_TAXA:
        raise InputError(f"taxa must be an array of 1 to {MAX_TAXA} names")
    names = [_label(taxon, f"taxa entry {n}") for n, taxon in enumerate(taxa, 1)]
    if len(set(names)) != len(names):
        raise InputError("taxa names must be unique")
    sites = layouts.get("sites")
    if not isinstance(sites, list) or not 1 <= len(sites) <= MAX_SITES:
        raise InputError(f"sites must be an array of 1 to {MAX_SITES} sites")

    seen = set()
    reports = []
    remaining_work = MAX_COMB_WORK
    for n, site in enumerate(sites, 1):
        if not isinstance(site, dict):
            raise InputError(f"site {n} must be an object")
        name = _label(site.get("name"), f"site {n} name")
        if name in seen:
            raise InputError(f"duplicate site name {name!r}")
        seen.add(name)
        label = f"site {name!r}"
        rows = site.get("plots")
        if not isinstance(rows, list) or not 1 <= len(rows) <= MAX_PLOTS_PER_SITE:
            raise InputError(f"{label} plots must have 1 to {MAX_PLOTS_PER_SITE} surveyed rows")
        if plots > len(rows):
            raise InputError(f"--plots exceeds surveyed plots in {label}")
        masks = [0] * len(names)
        occupied = [0] * len(names)
        pooled = [0] * len(names)
        empties = total = 0
        for i, row in enumerate(rows, 1):
            if not isinstance(row, list) or len(row) != len(names):
                raise InputError(f"{label} plot {i} must have one count per taxon")
            row_total = 0
            for j, count in enumerate(row):
                count = _integer(count, f"{label} plot {i}, taxon {names[j]!r} count")
                row_total += count
                if total + row_total > MAX_INDIVIDUALS_PER_SITE:
                    raise InputError(f"{label} exceeds {MAX_INDIVIDUALS_PER_SITE} individuals")
                if count:
                    if variance:
                        masks[j] |= 1 << (i-1)
                    occupied[j] += 1
                    pooled[j] += count
            if not row_total:
                empties += 1
            total += row_total
        if individuals > total:
            raise InputError(f"--individuals exceeds total individuals in {label}")
        quadrat, quadrat_work = _prepare_expectation(len(rows), occupied, plots)
        individual, individual_work = _prepare_expectation(total, pooled, individuals)
        remaining_work -= quadrat_work + individual_work
        if remaining_work < 0:
            raise InputError("exact-calculation limit exceeded; use fewer sites or a smaller draw")
        reports.append({
            "name": name,
            "surveyed_plots": len(rows),
            "empty_plots": empties,
            "total_individuals": total,
            "quadrat_richness": _fraction_text(_expectation(len(rows), quadrat, plots)),
            "individual_richness": _fraction_text(_expectation(total, individual, individuals)),
        })
        if variance:
            qvar, remaining_work = _variance(len(rows), occupied, plots, masks, remaining_work)
            ivar, remaining_work = _variance(total, pooled, individuals, None, remaining_work)
            reports[-1]["quadrat_variance"] = _fraction_text(qvar)
            reports[-1]["individual_variance"] = _fraction_text(ivar)
        if include_totals:
            reports[-1]["pooled_counts"] = pooled
    result = {"plots": plots, "individuals": individuals, "sites": reports}
    if include_totals:
        result.update({"schema": "quadrat-lens.pooled.v1", "taxa": names})
    return result


def _unique_keys(pairs):
    obj = {}
    for key, value in pairs:
        if key in obj:
            raise InputError("layouts JSON contains a duplicate object key")
        obj[key] = value
    return obj


def _invalid_constant(value):
    raise InputError(f"layouts JSON contains an invalid constant: {value}")


def _json_int(value):
    if len(value) > 20:
        raise InputError("layouts JSON contains an integer outside supported bounds")
    return int(value)


def _read_layouts(path: Path):
    try:
        with path.open("rb") as stream:
            raw = stream.read(MAX_INPUT_BYTES + 1)
    except OSError as exc:
        raise InputError(f"could not read layouts: {exc}") from exc
    if len(raw) > MAX_INPUT_BYTES:
        raise InputError(f"layouts input exceeds {MAX_INPUT_BYTES} bytes")
    try:
        return json.loads(
            raw.decode("utf-8-sig"),
            object_pairs_hook=_unique_keys,
            parse_constant=_invalid_constant,
            parse_int=_json_int,
        )
    except InputError:
        raise
    except (ValueError, RecursionError) as exc:
        raise InputError(f"invalid layouts JSON: {exc}") from exc


def _effort_arg(value: str) -> int:
    if not re.fullmatch(r"[0-9]{1,6}", value):
        raise argparse.ArgumentTypeError("must be a nonnegative integer (up to six digits)")
    return int(value)


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("layouts", type=Path, help="JSON with taxa and surveyed site plots")
    parser.add_argument("--plots", required=True, type=_effort_arg, help="quadrats drawn without replacement")
    parser.add_argument("--individuals", required=True, type=_effort_arg, help="individuals drawn without replacement")
    parser.add_argument("--variance", action="store_true",
                        help="include exact richness variance across draws from these observed units")
    parser.add_argument("--include-totals", action="store_true",
                        help="include labels and pooled counts for Canopy Census")
    args = parser.parse_args(argv)
    try:
        report = audit(_read_layouts(args.layouts), args.plots, args.individuals,
                       variance=args.variance, include_totals=args.include_totals)
    except InputError as exc:
        parser.exit(2, f"{parser.prog}: error: {exc}\n")
    json.dump(report, sys.stdout, indent=2)
    sys.stdout.write("\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
