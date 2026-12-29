.. _unsteady-aero:

Unsteady aerodynamics (dynamic stall)
=====================================

The aerodynamics component optionally augments the steady blade-element formulation
(:ref:`sec-blade-element`) with the Beddoes--Leishman 4-state (incompressible) dynamic
stall model, corresponding to ``UAMod=4`` in OpenFAST
(Branlard et al., 2022; Hansen, Gaunaa & Madsen, 2004). The implementation lives in
``src/interfaces/components/unsteady_aerodynamics.{hpp,cpp}``.

Enabling the model
------------------

Unsteady aerodynamics is off by default. Enable it on the aerodynamics builder:

.. code-block:: cpp

   builder.Aerodynamics()
       .EnableAero()
       .EnableUnsteadyAero()   // or .SetUnsteadyAeroInput(UnsteadyAerodynamicsInput{...})
       ...;

``UnsteadyAerodynamicsInput`` holds the model constants (defaults from Branlard et al., 2022):
:math:`A_1=0.165`, :math:`A_2=0.335`, :math:`b_1=0.0455`, :math:`b_2=0.3`, :math:`T_{f,0}=3`,
:math:`T_{p,0}=1.7`, :math:`T_u \in [0.001, 50]` s, and the distance from the aerodynamic center to
the "3/4 chord" point, :math:`d_{34} = 0.5c` (the 3/4 chord for an aerodynamic center at 1/4
chord). Per-section values of :math:`\alpha_0` and :math:`C_{l,\alpha}` may be supplied via
``AerodynamicSection::ua_alpha0`` and ``ua_cl_alpha``; otherwise they are computed from the static
polars (minimum drag within :math:`\pm 20^\circ`, triweight-smoothed :math:`C_n` slope with a
:math:`2^\circ` radius to find the linear region, maximum :math:`C_l` slope within
:math:`\pm 20^\circ`). Sections without a positive lift-curve slope (e.g. a cylindrical tower) use
the steady polars (threshold ``cl_alpha_min``, default 0.1 per radian).

Model
-----

With inputs :math:`\alpha_{34}`, :math:`U_{ac}`, and pitch rate :math:`\omega`
(positive nose-up, about the section span axis), and :math:`T_u = c/(2U_{ac})`,
:math:`T_p = T_{p,0} T_u`, :math:`T_f = T_{f,0} T_u`:

.. math::

   \begin{aligned}
   \dot{x}_1 &= -T_u^{-1} b_1 x_1 + T_u^{-1} b_1 A_1 \alpha_{34} \\
   \dot{x}_2 &= -T_u^{-1} b_2 x_2 + T_u^{-1} b_2 A_2 \alpha_{34} \\
   \dot{x}_3 &= -T_p^{-1} x_3 + T_p^{-1} C_l^p \\
   \dot{x}_4 &= -T_f^{-1} x_4 + T_f^{-1} f_s^{st}(\alpha_F), \qquad x_4 \in [0,1]
   \end{aligned}

with :math:`\alpha_E = \alpha_{34}(1-A_1-A_2) + x_1 + x_2`,
:math:`C_l^p = C_{l,\alpha}(\alpha_E-\alpha_0) + \pi T_u \omega`,
:math:`\alpha_F = x_3/C_{l,\alpha} + \alpha_0`. The outputs are

.. math::

   \begin{aligned}
   C_{l,dyn} &= C_{l,circ} + \pi T_u \omega \\
   C_{d,dyn} &= C_d(\alpha_E) + \left[(\alpha_{ac}-\alpha_E) + T_u\omega\right] C_{l,circ}
               + \left[C_d(\alpha_E) - C_d(\alpha_0)\right]\Delta C''_{d,f} \\
   C_{m,dyn} &= C_m(\alpha_E) - \frac{\pi}{2} T_u \omega
   \end{aligned}

with :math:`C_{l,circ} = x_4(\alpha_E-\alpha_0)C_{l,\alpha} + (1-x_4)C_{l,fs}(\alpha_E)` and
:math:`\Delta C''_{d,f} = (\sqrt{f_s^{st}(\alpha_E)}-\sqrt{x_4})/2 - (f_s^{st}(\alpha_E)-x_4)/4`.
The dynamic coefficients are projected onto the section frame with :math:`\alpha_{ac}` exactly as
in the steady formulation.

In the Kynema-FMB section frame (local :math:`x` along the span, local :math:`y` along the chord
toward the trailing edge) the airfoil normal toward the suction side is :math:`-z`, so
:math:`\omega` is the local :math:`x` component of the section angular velocity and
:math:`\boldsymbol{v}_{34} = \boldsymbol{v}_{ac} - \omega d_{34}\hat{\boldsymbol{z}}`.

Time integration
----------------

States are advanced with fourth-order Runge--Kutta, with inputs linearly interpolated between the
previous and current evaluation times. The interval is sub-stepped so that
:math:`\Delta t_{sub}\,\lambda_{max} \le 1`, keeping the integration stable for stiff sections
(small chord, high speed) at any structural time step. The model is initialized to its steady
states at the first evaluation.

State storage
-------------

Steady aerodynamics keeps no history: every evaluation depends only on the current kinematics and
inflow. When unsteady aerodynamics is enabled, each ``AerodynamicBody`` owns an
``std::optional<UnsteadyAerodynamics>`` containing

=================  ==========================================================================
``constants``      Model constants (immutable)
``sections``       Per-section parameters derived once from polars: :math:`\alpha_0`,
                   :math:`C_{l,\alpha}`, :math:`f_s^{st}`, :math:`C_{l,fs}` tables (immutable)
``state_prev``     States :math:`x_{1..4}` and inputs at the last accepted step (history)
``state``          States and inputs at the latest evaluation time (trial)
``state_save``     Copy of ``state_prev`` for ``SaveState``/``RestoreState``
=================  ==========================================================================

This mirrors the structural ``State`` (``q_prev``/``q``) and ``TurbineInterface::state_save``:

* ``TurbineInterface::UpdateAerodynamicLoads`` evaluates the model at the current structural time,
  integrating from ``state_prev``. It does not modify ``state_prev``, so it can be repeated within
  a step (predictor--corrector, FSI iterations) with identical results.
* ``TurbineInterface::Step`` commits ``state`` to ``state_prev`` when the step converges.
* ``TurbineInterface::SaveState``/``RestoreState`` also save/restore ``state_prev``.
* Checkpoint files append the ``state_prev`` of every body after the structural state, tagged so
  that older checkpoints (without unsteady data) can still be read. On restart, restore the time
  step index (``SetTimeStepIndex``) so the evaluation time does not precede the saved history.
