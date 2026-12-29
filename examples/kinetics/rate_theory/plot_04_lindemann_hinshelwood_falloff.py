r"""
Lindemann-Hinshelwood falloff of a unimolecular rate constant
=============================================================

A unimolecular decomposition needs collisions to energize the molecule,
so its first-order rate constant depends on pressure.
:class:`~chemistrykit.kinetics.LindemannHinshelwood` gives the
steady-state result :math:`k_{uni}=k_1k_2[M]/(k_{-1}[M]+k_2)`. It rises
linearly at low pressure, where activation is the bottleneck, saturates
at :math:`k_\infty=k_1k_2/k_{-1}` at high pressure, and falls to half of
:math:`k_\infty` at :math:`[M]_{1/2}=k_2/k_{-1}`. Left: the falloff curve,
checked against a direct integration of the full three-step mechanism
(:meth:`~chemistrykit.kinetics.LindemannHinshelwood.network`). Right:
Lindemann's linearization :math:`1/k_{uni}` against :math:`1/[M]`. Real
data curve away from this straight line, the discrepancy that led to
Hinshelwood's, and later RRK and RRKM, energy-dependent :math:`k_2`.
"""

# %%
import matplotlib.pyplot as plt
import numpy as np

from chemistrykit.kinetics import LindemannHinshelwood

lh = LindemannHinshelwood(k1=0.1, k_minus1=10.0, k2=100.0)
M = np.logspace(-1, 4, 200)

# Integrate the full mechanism for several [M]; the step must resolve A*'s
# lifetime 1/(k_-1[M] + k2), and the run lasts about 8 lifetimes of A.
M_check = np.array([0.3, 3.0, 30.0, 300.0])
k_numeric = []
for m in M_check:
    dt = 0.2 / (lh.k_minus1 * m + lh.k2)
    result = lh.network(m).integrate((0.0, 8.0 / float(lh.rate_constant(m))), dt=dt)
    A, t = result.concentration("A"), result.t
    i = len(t) // 2
    k_numeric.append(-np.log(A[-1] / A[i]) / (t[-1] - t[i]))

fig, axes = plt.subplots(1, 2, figsize=(12, 4.8))
axes[0].loglog(M, lh.rate_constant(M), color="darkorange", label=r"steady-state $k_{uni}$")
axes[0].loglog(M, lh.k0 * M, ":", color="gray", label=r"low-pressure limit $k_1[M]$")
axes[0].axhline(lh.k_inf, color="gray", linestyle="--", label=r"$k_\infty$")
axes[0].axvline(lh.M_half, color="steelblue", linewidth=0.8, label=r"$[M]_{1/2}$")
axes[0].loglog(M_check, k_numeric, "ko", label="full mechanism, integrated")
axes[0].set_xlabel("bath-gas concentration [M]")
axes[0].set_ylabel(r"$k_{uni}$ (s$^{-1}$)")
axes[0].set_title("Pressure falloff")
axes[0].legend()

inv_M = 1.0 / M
axes[1].plot(inv_M, lh.inverse_rate_constant(M), color="darkorange")
axes[1].set_xlim(0, 1.0)
axes[1].set_ylim(0, lh.inverse_rate_constant(1.0) * 1.05)
axes[1].set_xlabel("1/[M]")
axes[1].set_ylabel(r"$1/k_{uni}$ (s)")
axes[1].set_title(r"Lindemann plot: intercept $1/k_\infty$, slope $1/k_1$")
fig.tight_layout()

# %%
# The two agree to within the steady-state approximation's own error,
# of order :math:`k_1[M]/(k_{-1}[M]+k_2)`, about 1% here.

for m, k in zip(M_check, k_numeric, strict=True):
    print(f"[M] = {m:7.1f}: steady state {float(lh.rate_constant(m)):.4f}, integrated {k:.4f} s^-1")

plt.show()

# %%
# Check
# -----
# ``k_uni = k1 k2 [M]/(k_-1 [M] + k2)``: the full mechanism agrees, k_uni is
# k_inf/2 at ``[M] = k2/k_-1``, and 1/k_uni = 1/k_inf + 1/(k1 [M]) is linear.
np.testing.assert_allclose(k_numeric, lh.rate_constant(M_check), rtol=0.02)
np.testing.assert_allclose(lh.rate_constant(lh.M_half), lh.k_inf / 2, rtol=1e-12)
np.testing.assert_allclose(lh.inverse_rate_constant(M), 1 / lh.k_inf + 1 / (lh.k1 * M), rtol=1e-12)
