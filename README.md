# Quadrat Lens

**The same species totals can tell different stories at plot scale.**

Quadrat Lens compares two sampling designs: draw complete survey quadrats, or
pool the surveyed individuals and draw them one by one. It reports exact
expected richness (expected number of distinct taxa) for each design, along
with how many surveyed plots were empty. It runs locally with Python 3.9+ and no
third-party dependencies.

## A four-plot experiment

Both fictional sites contain four individuals each of A, B, C and D across the
same number of equal-sized plots. Each line below is an entire quadrat.

| Plot | Clumped | Mixed |
| --- | --- | --- |
| 1 | AAAA | ABCD |
| 2 | BBBB | ABCD |
| 3 | CCCC | ABCD |
| 4 | DDDD | ABCD |

```sh
python3 quadrat_lens.py examples/arrangement.json --plots 1 --individuals 4
```

One complete plot gives expected richness **1 vs. 4**. Four individuals drawn
from the whole site give **265/91 ≈ 2.9121** at both sites. The latter loses the
information about which individuals were observed together. The two draws
represent **different sampling designs**, not inherently equal survey costs.

Try plot depths 1 through 4 and individual draws 4, 8, 12 and 16. Both designs
converge to observed richness when every unit in their respective pool is used.
The two designs at smaller depths are not interchangeable.

## Keep completed surveys that found nothing

```sh
python3 quadrat_lens.py examples/empty-control.json --plots 1 --individuals 4
```

The same three nonempty plots plus one surveyed empty plot yield an expectation
of **3**, not **4**, when drawing one plot. An all-zero row denotes a
**surveyed** plot with no observed individuals. A plot not visited or with
missing data is **not** a zero; do not invent or silently discard observations.

## When both means are exactly one

```sh
python3 quadrat_lens.py examples/same-mean.json --plots 1 --individuals 2 --variance --include-totals
```

| Layout | Richness from one plot |
| --- | --- |
| Together | 0 or 2 with equal probability. The exact mean is 1 and variance is 1. |
| Separate | Always 1. The exact mean is 1 and variance is 0. |

The same two taxa occur in two of four plots each. Co-occurrence changes the
spread of possible outcomes. Pooled sampling gives both sites mean `5/3` and
variance `2/9`. These are population moments of the draws from *these observed
units*. They do not measure uncertainty about unseen species or a larger region.

The optional variance counts pairs of absent taxa. For each pair, a draw
misses both only when it avoids the union of their occupied units. Plot
unions retain overlap. Pooled individuals belong to only one taxon each.
Summing single misses and twice each joint miss gives the second moment
of the number absent. Subtract its squared mean to get richness variance.

### Compare the pooled totals

`--include-totals` adds the taxon labels and raw count vectors, which may be
sensitive. Save this JSON and use a sibling checkout of
[Canopy Census](https://github.com/DamienHarry/canopy-census) to decompose
pairwise differences. The receiving tool requires positive site totals.

```sh
python3 quadrat_lens.py examples/arrangement.json --plots 1 --individuals 4 --include-totals > pooled.json
python3 ../canopy-census/canopy.py pooled.json --quadrat-report
```

Both sites have exactly the same pooled composition, so the two Bray–Curtis
distances are zero. You still need the original layout to reproduce the
difference in plot richness.

## Your own data

Input JSON contains a `taxa` list and `sites`, an array of named sites. Each
site has a `plots` array, one row per completed survey unit; a row lists
nonnegative integer counts in `taxa` order. Keep your plot identifiers and
effort/protocol details separately; the tool cannot verify comparable surveys.
Both depths must fit the observed pool at every site. Zero effort returns zero.
The CLI limits input to 1 MiB, 256 taxa, 128 sites, 4,096 plots per site,
and 100,000 individuals per site; large exact calculations may also be rejected
with a request to narrow the input or draw.

For M equally weighted units and a taxon present in q units, its chance of
appearing in a sample of k units without replacement is
`1 − choose(M − q, k) / choose(M, k)`. Add those probabilities across taxa.
For plots, q counts plot presences, not individuals; for pooled individuals,
q counts individuals of that taxon. Impossible numerator combinations are zero.

The JSON report uses fraction strings (`"265/91"`, `"4"`) to retain exact
values. All examples are invented. The tool describes resampling of the observed data. It cannot infer unseen taxa.
A pooled comparison is also available separately in
[Canopy Census](https://github.com/DamienHarry/canopy-census); no upstream code
is bundled. See vegan's notes on
[sample-based accumulation](https://vegandevs.github.io/vegan/reference/specaccum.html)
and [individual rarefaction](https://vegandevs.github.io/vegan/reference/rarefy.html).

**中文速览：** 两块模拟样地的物种总数完全相同。随机抽一个完整样方，聚集布局预期只看到 1 种，混合布局则看到 4 种；把个体混在一起抽，就看不出这一区别。已调查但没发现个体的样方也要保留，不能和未调查混为一谈。

Run `python3 -m unittest -v` for tests. [MIT](LICENSE).
