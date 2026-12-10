"""
Crystal field theory calculator for d-block complexes.

For a metal ion, d-electron count and geometry it works out:
  - orbital occupancy (high spin and low spin where both are possible)
  - CFSE in units of Delta, and the number of extra electron pairs
  - which spin state is lower in energy, given Delta_o and P
  - unpaired electrons and spin-only magnetic moment
  - whether a Jahn-Teller distortion is expected
"""

from dataclasses import dataclass
from math import sqrt

# d-orbital energies relative to the barycentre, in units of the
# splitting for that geometry (Delta_o for oct/square planar, Delta_t for tet).
# Square planar values are the usual angular-overlap-style ones quoted in
# terms of Delta_o.
LEVELS = {
    "octahedral": [("t2g", 3, -0.4), ("eg", 2, 0.6)],
    "tetrahedral": [("e", 2, -0.6), ("t2", 3, 0.4)],
    "square planar": [("dxz,dyz", 2, -0.514), ("dz2", 1, -0.428),
                      ("dxy", 1, 0.228), ("dx2-y2", 1, 1.228)],
}

# group number of first-row transition metals (d count = group - oxidation state)
GROUP = {"Sc": 3, "Ti": 4, "V": 5, "Cr": 6, "Mn": 7, "Fe": 8,
         "Co": 9, "Ni": 10, "Cu": 11, "Zn": 12,
         "Ru": 8, "Rh": 9, "Pd": 10, "Ag": 11, "Os": 8, "Ir": 9, "Pt": 10, "Au": 11}


def d_count(metal, oxidation_state):
    n = GROUP[metal] - oxidation_state
    if not 0 <= n <= 10:
        raise ValueError(f"{metal}({oxidation_state}) gives d{n}")
    return n


def _fill(n, levels, high_spin):
    """Return occupancy as a list of per-level electron counts.
    high_spin=True: one electron in every orbital before any pairing (Hund).
    high_spin=False: strict aufbau, fill each level completely first."""
    occ = [0] * len(levels)
    if high_spin:
        left = n
        for i, (_, deg, _) in enumerate(levels):  # singly occupy
            put = min(deg, left)
            occ[i] += put
            left -= put
        for i, (_, deg, _) in enumerate(levels):  # then pair
            put = min(deg, left)
            occ[i] += put
            left -= put
    else:
        left = n
        for i, (_, deg, _) in enumerate(levels):
            put = min(2 * deg, left)
            occ[i] = put
            left -= put
    return occ


def _unpaired(occ, levels):
    total = 0
    for k, (_, deg, _) in zip(occ, levels):
        total += k if k <= deg else 2 * deg - k
    return total


@dataclass
class Configuration:
    n_d: int
    geometry: str
    spin: str
    occupancy: dict          # level name -> electrons
    cfse: float              # in units of Delta for this geometry
    extra_pairs: int         # pairs beyond the free ion (Hund) configuration
    unpaired: int
    jahn_teller: str         # 'none', 'weak' or 'strong'

    @property
    def mu_spin_only(self):
        return sqrt(self.unpaired * (self.unpaired + 2))

    def label(self):
        return " ".join(f"{name}^{k}" for name, k in self.occupancy.items())

    def energy(self, delta, P):
        """Total CFT energy relative to the free ion (same units as inputs)."""
        return self.cfse * delta + self.extra_pairs * P


def configuration(n_d, geometry="octahedral", spin="high"):
    levels = LEVELS[geometry]
    occ = _fill(n_d, levels, high_spin=(spin == "high"))
    cfse = sum(k * e for k, (_, _, e) in zip(occ, levels))
    unpaired = _unpaired(occ, levels)
    free_ion_unpaired = n_d if n_d <= 5 else 10 - n_d
    extra_pairs = (free_ion_unpaired - unpaired) // 2

    jt = "none"
    if geometry == "octahedral":
        t2g, eg = occ
        if eg % 2 == 1:
            jt = "strong"
        elif t2g % 3 != 0:
            jt = "weak"

    return Configuration(n_d, geometry, spin,
                         {name: k for k, (name, _, _) in zip(occ, levels)},
                         round(cfse, 3) + 0.0, extra_pairs, unpaired, jt)


def has_spin_choice(n_d, geometry):
    return geometry == "octahedral" and 4 <= n_d <= 7


def predict(n_d, delta_o, P, geometry="octahedral"):
    """Return the ground-state configuration for given Delta_o and P (cm^-1)."""
    hs = configuration(n_d, geometry, "high")
    if not has_spin_choice(n_d, geometry):
        if geometry == "square planar":
            return configuration(n_d, geometry, "low")
        return hs
    ls = configuration(n_d, geometry, "low")
    return ls if ls.energy(delta_o, P) < hs.energy(delta_o, P) else hs
