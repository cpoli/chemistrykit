r"""
Bose-Einstein and Fermi-Dirac statistics reduce to Maxwell-Boltzmann
=======================================================================

Bose and Einstein (1924-25) and Fermi and Dirac (1926) found the mean
occupancy of a single-particle state of energy :math:`\varepsilon` for
indistinguishable bosons and fermions:

.. math::

    \bar n_{\text{BE}}=\frac{1}{e^{(\varepsilon-\mu)/k_BT}-1},\qquad
    \bar n_{\text{FD}}=\frac{1}{e^{(\varepsilon-\mu)/k_BT}+1},\qquad
    \bar n_{\text{MB}}=e^{-(\varepsilon-\mu)/k_BT}

When :math:`(\varepsilon-\mu)/k_BT\gg1`, i.e. every state is sparsely
occupied, both quantum distributions collapse onto the classical
Maxwell-Boltzmann one. For an ideal gas the fugacity is
:math:`z=e^{\mu/k_BT}\approx n\Lambda^3`, so the "degeneracy parameter"
:math:`n\Lambda^3`, computed with
:func:`~chemistrykit.statmech.thermal_de_broglie_wavelength`, says how
close to the quantum regime a real gas is. (These occupancies are
written out with NumPy here; the package's partition functions use the
classical limit throughout.)
"""

# %%
import matplotlib.pyplot as plt
import numpy as np
import scipy.constants as sc

from chemistrykit.constants import K_B
from chemistrykit.statmech import thermal_de_broglie_wavelength

x = np.linspace(-3.0, 6.0, 400)  # (epsilon - mu) / k_B T
n_mb = np.exp(-x)
n_fd = 1.0 / (np.exp(x) + 1.0)
x_be = x[x > 0.05]
n_be = 1.0 / np.expm1(x_be)

fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
axes[0].semilogy(x, n_mb, color="black", label="Maxwell-Boltzmann")
axes[0].semilogy(x_be, n_be, color="crimson", label="Bose-Einstein")
axes[0].semilogy(x, n_fd, color="steelblue", label="Fermi-Dirac")
axes[0].axhline(1.0, color="gray", linestyle=":", linewidth=0.8)
axes[0].set_ylim(1e-3, 30.0)
axes[0].set_xlabel(r"$(\varepsilon - \mu) / k_BT$")
axes[0].set_ylabel(r"mean occupancy $\bar n$")
axes[0].set_title("Three statistics merge when occupancy is small")
axes[0].legend()

# %%
# Degeneracy parameter n Lambda^3 for real gases at 1 bar: whenever it is
# tiny, every state has occupancy ~ n Lambda^3 << 1 and the classical limit
# (right half of the left panel) applies.

T = np.logspace(0.0, 3.0, 300)
n = 1.0e5 / (K_B * T)
gases = [("He", 4.0026, "crimson"), ("H2", 2.016, "darkorange"), ("Ar", 39.948, "steelblue")]
for name, mass_u, color in gases:
    axes[1].loglog(T, n * thermal_de_broglie_wavelength(mass_u * sc.atomic_mass, T) ** 3, color=color, label=name)
axes[1].axhline(1.0, color="gray", linestyle="--", label=r"$n\Lambda^3 = 1$ (quantum regime)")
axes[1].set_xlabel("T (K)")
axes[1].set_ylabel(r"$n\Lambda^3$ at 1 bar")
axes[1].set_title("How far real gases are from quantum degeneracy")
axes[1].legend()
fig.tight_layout()

for x_check in (1.0, 3.0, 6.0):
    rel_be = (1.0 / np.expm1(x_check) - np.exp(-x_check)) / np.exp(-x_check)
    rel_fd = (1.0 / (np.exp(x_check) + 1.0) - np.exp(-x_check)) / np.exp(-x_check)
    print(f"(eps-mu)/kT = {x_check}: BE differs from MB by {rel_be:+.2%}, FD by {rel_fd:+.2%}")

plt.show()

# %%
# Check
# -----
# BE > MB > FD everywhere, merging (to 0.3%) once occupancy is small; helium
# at 1 bar is classical at room temperature (n Lambda^3 ~ 1e-6) and becomes
# degenerate near 1 K.
assert np.all(n_be > np.exp(-x_be)) and np.all(n_fd < n_mb)
assert abs(1.0 / np.expm1(6.0) - np.exp(-6.0)) / np.exp(-6.0) < 3e-3
degeneracy_he = n * thermal_de_broglie_wavelength(4.0026 * sc.atomic_mass, T) ** 3
assert degeneracy_he[np.argmin(np.abs(T - 300.0))] < 1e-5 and degeneracy_he[0] > 1.0
