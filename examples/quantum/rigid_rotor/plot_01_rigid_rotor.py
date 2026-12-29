r"""
Dennison's rigid rotor: rotational levels and the microwave spectrum
======================================================================

Dennison (1926) solved Schrodinger's equation for a rotating diatomic
molecule, giving levels :math:`E_J=J(J+1)\hbar^2/2I`.
Builds an HCl-like :class:`~chemistrykit.quantum.systems.rigid_rotor.RigidRotor`
from its atomic masses and bond length
(:meth:`~chemistrykit.quantum.systems.rigid_rotor.RigidRotor.from_diatomic`),
plots its energy-level diagram (each level's height showing its
:math:`(2J+1)`-fold degeneracy), and shows that the :math:`J\to J+1`
microwave absorption lines are evenly spaced by :math:`2B`.
"""

# %%
import matplotlib.pyplot as plt
import numpy as np
import scipy.constants as sc

from chemistrykit.quantum.systems.rigid_rotor import RigidRotor
from chemistrykit.quantum.visualizers.quantum_plots import plot_energy_levels

rotor = RigidRotor.from_diatomic(mass1=1.008 * sc.atomic_mass, mass2=34.97 * sc.atomic_mass, bond_length=127.5e-12)
print(f"Moment of inertia I = {rotor.moment_of_inertia:.4e} kg m^2")
print(f"Rotational constant B = {rotor.rotational_constant / sc.h / sc.c / 100.0:.4f} cm^-1")

J_values = np.arange(0, 6)
energies_cm1 = np.array([rotor.energy(J) for J in J_values]) / sc.h / sc.c / 100.0
for J, e in zip(J_values, energies_cm1, strict=True):
    print(f"J={J}: E={e:.3f} cm^-1, degeneracy={rotor.degeneracy(J)}")

# %%
# Each level is genuinely (2J+1)-fold degenerate -- drawn here as that
# many short segments at the same height:

all_energies_with_degeneracy = np.concatenate([np.full(rotor.degeneracy(J), rotor.energy(J)) for J in J_values]) / sc.h / sc.c / 100.0

fig, ax = plt.subplots(figsize=(6, 5))
plot_energy_levels(all_energies_with_degeneracy, ax=ax, color="steelblue")
ax.set_ylabel("energy (cm^-1)")
ax.set_title("Rigid-rotor levels (HCl-like), each drawn (2J+1)-fold degenerate")
fig.tight_layout()

# %%
# The J -> J+1 absorption transitions are evenly spaced by 2B -- the
# defining signature of a rigid-rotor rotational spectrum:

transition_J = np.arange(0, 5)
transition_energies_cm1 = np.array([rotor.transition_energy(J) for J in transition_J]) / sc.h / sc.c / 100.0
spacings = np.diff(transition_energies_cm1)
print(f"Transition spacings (should all equal 2B): {spacings}")

fig2, ax2 = plt.subplots(figsize=(6, 4))
ax2.stem(transition_energies_cm1, np.ones_like(transition_energies_cm1))
ax2.set_xlabel("wavenumber (cm^-1)")
ax2.set_ylabel("absorption (arb. units)")
ax2.set_title("Predicted rigid-rotor microwave spectrum")
fig2.tight_layout()

plt.show()

# %%
# Check
# -----
# HCl's rotational constant is about 10.6 cm^-1, levels are (2J+1)-fold
# degenerate, and the J -> J+1 lines are spaced by exactly 2B.
B_cm = rotor.rotational_constant / sc.h / sc.c / 100.0
assert abs(B_cm - 10.59) < 0.1
assert [rotor.degeneracy(J) for J in J_values] == [2 * J + 1 for J in J_values]
np.testing.assert_allclose(spacings, 2 * B_cm, rtol=1e-10)
