import os
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import crystal_field as cf


@pytest.mark.parametrize("n, cfse, unpaired", [
    (0, 0.0, 0), (1, -0.4, 1), (3, -1.2, 3), (4, -0.6, 4),
    (5, 0.0, 5), (6, -0.4, 4), (8, -1.2, 2), (9, -0.6, 1), (10, 0.0, 0),
])
def test_octahedral_high_spin(n, cfse, unpaired):
    c = cf.configuration(n, "octahedral", "high")
    assert c.cfse == pytest.approx(cfse)
    assert c.unpaired == unpaired


@pytest.mark.parametrize("n, cfse, unpaired, pairs", [
    (4, -1.6, 2, 1), (5, -2.0, 1, 2), (6, -2.4, 0, 2), (7, -1.8, 1, 1),
])
def test_octahedral_low_spin(n, cfse, unpaired, pairs):
    c = cf.configuration(n, "octahedral", "low")
    assert c.cfse == pytest.approx(cfse)
    assert c.unpaired == unpaired
    assert c.extra_pairs == pairs


def test_tetrahedral():
    assert cf.configuration(2, "tetrahedral").cfse == pytest.approx(-1.2)
    c = cf.configuration(7, "tetrahedral")          # e.g. [CoCl4]2-
    assert c.cfse == pytest.approx(-1.2) and c.unpaired == 3


def test_square_planar_d8_is_diamagnetic():
    c = cf.predict(8, 0, 0, geometry="square planar")   # [Ni(CN)4]2-
    assert c.unpaired == 0 and c.occupancy["dx2-y2"] == 0


def test_spin_only_moments():
    assert cf.configuration(5, "octahedral").mu_spin_only == pytest.approx(5.92, abs=0.01)
    assert cf.configuration(9, "octahedral").mu_spin_only == pytest.approx(1.73, abs=0.01)


def test_jahn_teller():
    assert cf.configuration(9, "octahedral").jahn_teller == "strong"          # Cu(II)
    assert cf.configuration(4, "octahedral", "high").jahn_teller == "strong"  # Cr(II)
    assert cf.configuration(7, "octahedral", "low").jahn_teller == "strong"   # LS Co(II)
    assert cf.configuration(1, "octahedral").jahn_teller == "weak"            # Ti(III)
    assert cf.configuration(3, "octahedral").jahn_teller == "none"
    assert cf.configuration(6, "octahedral", "low").jahn_teller == "none"


def test_spin_crossover_point():
    # d6 switches to low spin when 2.0 Delta_o exceeds 2P, i.e. Delta_o > P
    assert cf.predict(6, 17000, 18000).spin == "high"
    assert cf.predict(6, 19000, 18000).spin == "low"


def test_d_count():
    assert cf.d_count("Fe", 2) == 6
    assert cf.d_count("Cu", 2) == 9
    assert cf.d_count("Pt", 2) == 8
