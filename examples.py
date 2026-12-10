"""Checks the spin-state predictions against classic complexes and makes the
CFSE plot used in the README."""

import matplotlib.pyplot as plt
import numpy as np

import crystal_field as cf

plt.rcParams.update({"font.size": 10, "figure.dpi": 130})

# Delta_o of the complex and free-ion pairing energy P, both in cm^-1.
# Values as tabulated in standard inorganic texts (e.g. Huheey, Keiter &
# Keiter); P values are free-ion estimates, so treat them as approximate.
COMPLEXES = [
    # formula,              metal, ox, Delta_o,  P,     observed spin
    ("[Cr(H2O)6]2+",        "Cr",  2,  13900,  23500, "high"),
    ("[Mn(H2O)6]3+",        "Mn",  3,  21000,  28000, "high"),
    ("[Mn(H2O)6]2+",        "Mn",  2,   7800,  25500, "high"),
    ("[Fe(H2O)6]3+",        "Fe",  3,  13700,  30000, "high"),
    ("[Fe(H2O)6]2+",        "Fe",  2,  10400,  17600, "high"),
    ("[Fe(CN)6]4-",         "Fe",  2,  33000,  17600, "low"),
    ("[CoF6]3-",            "Co",  3,  13000,  21000, "high"),
    ("[Co(NH3)6]3+",        "Co",  3,  23000,  21000, "low"),
    ("[Co(H2O)6]2+",        "Co",  2,   9300,  22500, "high"),
]


def table():
    print(f"{'complex':<15}{'d^n':>4}  {'config':<12}{'pred.':>6}{'obs.':>6}"
          f"{'n':>3}{'mu_so/BM':>9}{'CFSE/Do':>9}{'JT':>8}")
    correct = 0
    for name, M, ox, delta, P, obs in COMPLEXES:
        n = cf.d_count(M, ox)
        c = cf.predict(n, delta, P)
        correct += c.spin == obs
        print(f"{name:<15}{n:>4}  {c.label():<12}{c.spin:>6}{obs:>6}"
              f"{c.unpaired:>3}{c.mu_spin_only:>9.2f}{c.cfse + 0.0:>9.1f}{c.jahn_teller:>8}")
    print(f"\n{correct}/{len(COMPLEXES)} spin states predicted correctly")


def cfse_plot():
    n = np.arange(11)
    hs = [-cf.configuration(k, "octahedral", "high").cfse for k in n]
    ls = [-cf.configuration(k, "octahedral", "low").cfse for k in n]
    # Delta_t ~ 4/9 Delta_o for the same metal and ligand
    tet = [-cf.configuration(k, "tetrahedral", "high").cfse * 4 / 9 for k in n]

    fig, ax = plt.subplots(figsize=(5.5, 3.8))
    ax.plot(n, hs, "o-", label="octahedral, high spin")
    ax.plot(n, ls, "s--", label="octahedral, low spin")
    ax.plot(n, tet, "^-", label="tetrahedral (Δt = 4/9 Δo)")
    ax.set_xlabel("d electrons")
    ax.set_ylabel("−CFSE  /  Δo   (pairing not included)")
    ax.set_xticks(n)
    ax.legend(frameon=False)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig("figures/cfse.png")

    # octahedral site preference energy, used for spinel structures
    print("\nOctahedral site preference (HS oct - tet, in Delta_o):")
    print("  " + "  ".join(f"d{k}:{hs[k]-tet[k]:.2f}" for k in n))


if __name__ == "__main__":
    table()
    cfse_plot()
