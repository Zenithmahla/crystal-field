# crystal-field

A crystal field theory calculator. Given a metal ion and geometry, it works out the d-orbital occupancy, CFSE, high-spin vs low-spin ground state, spin-only magnetic moment and expected Jahn–Teller distortion.

I wrote this for CML 2032 (inorganic chemistry) at IIT Delhi. Most of the questions we practise come down to the same steps: count d electrons, fill t₂g/e_g, compare Δ with P, count unpaired electrons. Writing those steps as code made me pin down the rules exactly. For example, CFSE must count the pairing energy relative to the free ion, not total pairs, and Jahn–Teller depends on uneven filling of a degenerate set.

## Example

```
$ python examples.py
complex         d^n  config       pred.  obs.  n mu_so/BM  CFSE/Do      JT
[Cr(H2O)6]2+      4  t2g^3 eg^1    high  high  4     4.90     -0.6  strong
[Mn(H2O)6]3+      4  t2g^3 eg^1    high  high  4     4.90     -0.6  strong
[Mn(H2O)6]2+      5  t2g^3 eg^2    high  high  5     5.92      0.0    none
[Fe(H2O)6]3+      5  t2g^3 eg^2    high  high  5     5.92      0.0    none
[Fe(H2O)6]2+      6  t2g^4 eg^2    high  high  4     4.90     -0.4    weak
[Fe(CN)6]4-       6  t2g^6 eg^0     low   low  0     0.00     -2.4    none
[CoF6]3-          6  t2g^4 eg^2    high  high  4     4.90     -0.4    weak
[Co(NH3)6]3+      6  t2g^6 eg^0     low   low  0     0.00     -2.4    none
[Co(H2O)6]2+      7  t2g^5 eg^2    high  high  3     3.87     -0.8    weak

9/9 spin states predicted correctly
```

The Δo and pairing energy values are the ones tabulated in standard inorganic texts such as Huheey. The pairing energies are free-ion estimates, so a complex with Δo close to P would be a borderline case.

In code:

```python
import crystal_field as cf

n = cf.d_count("Co", 3)                        # 6
c = cf.predict(n, delta_o=23000, P=21000)      # [Co(NH3)6]3+
c.label(), c.spin, c.unpaired, c.mu_spin_only  # ('t2g^6 eg^0', 'low', 0, 0.0)
```

## Rules used

| | |
|---|---|
| Orbital energies | octahedral t₂g −0.4Δo, e_g +0.6Δo; tetrahedral e −0.6Δt, t₂ +0.4Δt; square planar from the standard splitting diagram |
| High spin | Hund's rule: singly occupy every orbital before pairing |
| Low spin | Aufbau: fill each level completely before the next |
| Spin state | Compare CFSE·Δ + (extra pairs)·P for both options (only d⁴–d⁷ octahedral have a choice) |
| Moment | μ_so = √(n(n+2)) BM |
| Jahn–Teller | Uneven e_g occupancy → strong; uneven t₂g only → weak |

## CFSE across the d series

<img src="figures/cfse.png" width="480">

The high-spin curve has the "double hump" with zeros at d⁰, d⁵ and d¹⁰. This explains the shape of the lattice and hydration enthalpies of M²⁺ ions across the first row. The gap between the octahedral and tetrahedral curves is the octahedral site preference energy (printed by `examples.py`). It is largest for d³ and d⁸, which is why Cr³⁺ and Ni²⁺ strongly prefer octahedral sites in spinels. In Fe₃O₄, Fe²⁺ (d⁶) gains some energy on an octahedral site while Fe³⁺ (d⁵) gains none. So Fe²⁺ takes octahedral sites and pushes half the Fe³⁺ onto tetrahedral ones, which makes magnetite an inverse spinel.

## Running it

```
pip install matplotlib numpy pytest
python examples.py
pytest tests
```

## Limitations

- This is pure crystal field theory with point charges. It ignores covalency and π-bonding, which is why it can't tell you *why* CN⁻ is a strong-field ligand, only what happens once Δo is large.
- Spin-only moments ignore orbital contributions. Those matter for octahedral Co²⁺ (observed about 4.7–5.2 BM, not 3.87) and for most second- and third-row metals.
- Next step: add Tanabe–Sugano diagrams so the tool can relate Δo to the d–d bands in a UV-vis spectrum.
