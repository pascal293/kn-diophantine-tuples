# Diophantine m-tuples with shifted product-sum property

Code and data accompanying the paper

> P. Kande, *Diophantine m-tuples with shifted product-sum property xy + k(x+y) + n = z²* (preprint, 2026).

A set of distinct positive integers {a₁, …, a_m} is a **(k,n)-Diophantine m-tuple** if
aᵢaⱼ + k(aᵢ + aⱼ) + n is a perfect square for all i < j. With bᵢ = aᵢ + k, the case n = 0
is a D(−k²)-tuple with all elements ≥ k + 1.

The scripts below reproduce every computational statement of the paper. All arithmetic
that decides a result is exact (Python integers); high-precision floating point
(`mpmath`, 110–120 digits) is used only inside the Baker–Davenport reduction.

## Requirements

Python ≥ 3.8 and

```
pip install -r requirements.txt
```

## Scripts

| Script | Paper | What it does | Typical run time |
|---|---|---|---|
| `scripts/exhaustive_search.py` | Tables 1–2, Prop. 4.11 | Exhaustive search for (k,0)-triples and quadruples with all elements ≤ N. | seconds per k for N = 10⁴ |
| `scripts/verify_families.py` | Thm. 4.6, Thm. 4.8 | Symbolic check (sympy) of the construction from N = X² + 4k² = uu′ and of the two polynomial families; numerical check for all odd 11 ≤ k ≤ 5000 with 5 ∤ k. | < 1 min |
| `scripts/chain_type_quadruples_E0.py` | Prop. 4.16, Thm. 4.17 | Lists all D(−k²)-quadruples containing two regular triples for k ∈ E₀ ∪ {16} and checks that each contains an element ≤ k. | seconds |
| `scripts/baker_triple_2_6_23.py` | Thm. 4.20 | Proves that the (3,0)-triple {2, 6, 23} does not extend: Nagell bound, Matveev's theorem, Dujella–Pethő reduction, final check. | seconds |
| `scripts/pipeline_k3_triples_with_6.py` | Thm. 4.21 | Same method for all (3,0)-triples {6, a, c} with c ≤ X. | a few minutes for X = 10⁴ |

### Examples

```
python3 scripts/exhaustive_search.py 1 30 10000
python3 scripts/verify_families.py
python3 scripts/chain_type_quadruples_E0.py
python3 scripts/baker_triple_2_6_23.py
python3 scripts/pipeline_k3_triples_with_6.py 10000
```

`pipeline_k3_triples_with_6.py` also exposes `treat_triple(a, c, k)`, which works for any k
when the triple contains k² − k. As a check of the implementation, for k = 7 it recovers the
missing element of the (7,0)-quadruple {10, 42, 115, 318} from each of its sub-triples
containing 42:

```python
exec(open('scripts/pipeline_k3_triples_with_6.py').read().split('if __name__')[0])
print(treat_triple(10, 115, k=7)['extensions'])   # [318]
```

## Data

`results/results_k3_triples_with_6_X10000.json` contains, for each of the 102 triples of
Theorem 4.21, the number of solution classes of the two Pell-type equations, the final
reduced bound on the exponent, and the (empty) list of extensions.

## Licence

MIT (see `LICENSE`).
