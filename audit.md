# Checks and limits of the partial results

## Physical conventions

The velocity plane uses spatial four-velocity. Integrating these components against proper time gives spatial displacement. There is no lab-time constraint. The sign convention in Section 1 follows by differentiating the two displayed orthonormal fields. The signed area counts winding multiplicity, including for a self-intersecting curve. Reversing the convention would give the reflected extremal. Reflection by itself reverses the objective.

## Checks on Sections 2–4

The control variation uses a finite set of directions and allows measurable velocities, including stretches of waiting. The correction of a strictly positive spanning combination is quadratic. The costate equation includes the frame term until the maximum condition has been established. On a set of zero momentum the ordinary derivatives of a vanishing absolutely continuous vector vanish almost everywhere on that set. Pairing with the actual velocity still yields the constancy of momentum norm minus the coordinate multiplier.

At the positive turn an abnormal multiplier gives a boost contraction of magnitude greater than its initial upper bound. A zero of the normal momentum would force positive rapidity rate even on the zero set, obstructing closure. Constant geodesic curvature is excluded by the integral of the ambient spatial acceleration. These cases cover possible degeneracies in the constraint derivatives.

For the second variation one may test the translated stationary arcs with compactly supported fields even though their endpoints move under translation. The restricted Jacobi fields have derivative jumps at simple roots. The first nonzero interval of any nonzero combination produces an atom there, which cannot equal a continuous constraint density. This excludes five or more turns. A single negative turn is inconsistent with zero mean and positive area. The four negative and two positive traversals in (10) then exhaust the path.

## Short times

At zero curvature, before imposing zero mean, integrating the two boost contractions against the corresponding velocity components gives the signed area twice plus the term from the time-dependent boost. Integrating the derivative of the second power of the weight times the sine gives the equation for the mean in Section 5. Keeping the mean free in this step is what allows a Jacobian test.

The half-angle primitive in Section 10 is differentiated at fixed endpoint. Differentiating after substituting the relation between the endpoint and the multiplier would add a spurious boundary term. The signed interval checks bracket the multiplier to within $1.1\cdot10^{-40}$. Strict monotonicity is analytic. The coefficient in (13) increases on the bracket. A separate 65-decimal-digit numerical integration of the original trigonometric expression agrees. The tests reject reversed, collapsed and same-side brackets.

## Long times

The two-circle comparison controls time spent at bounded values of $x$ and the zero mean forces both turning amplitudes to diverge. No sign for $h-1$ is assumed. The quartic factorization can be checked by comparing leading, cubic and constant coefficients and evaluating at the two turning roots. The positive moment is eliminated exactly from the closure and duration residuals before taking limits, since the positive root is almost double. The analytic continuation argument in Section 8 derives derivative estimates on a smaller box from bounds uniform on a larger complex polydisk. Pointwise asymptotics alone would not justify the uniqueness conclusion.

In the deficit calculation, eliminating the first moment contributes a term of order $S/b^4$. The negative reciprocal moment retains a term $L/(2t)$ from the first-order Taylor expansion at small argument. Its positive counterpart has the opposite sign with different traversal multiplicity. Their combination contributes to the shift by three inside the final square. Independent recalculation of these expansions and of the three limiting Jacobian rows gave the same constants.

An exploratory floating-point continuation in the negative amplitude became unreliable near the nearly double root. We discarded it for quantitative use. In the supplied first diagnostic the initial fit uses the factors in (14). The subsequent high-precision checks evaluate the unfactored expression with the turn identities, separate the endpoint regions and use quadrature orders 24 and 36. The moment and closure residuals, with the moment divided by $b^2$, are below $10^{-9}$ in the recorded run. The checks compare at the same fitted point, so their differences exclude parameter-fitting error.

The independent second diagnostic recovers $e$ from the derivative of the quartic at $b$. It fits the parameters by high-precision finite-difference Newton steps, after replacing each normalized excursion by the logistic function of an unrestricted real coordinate. The five output corrections are the discrepancies in (23), the first and second formulas of (20), the estimate for $b(S-\Omega-3\pi)$ in Section 9 and the positive square root extracted from the final expansion. Here the candidate angle replaces the unknown maximum. Each row was evaluated on two grids. At $L=8$ the independent results agree with the first diagnostic to at least ten decimal places in $t,E$. The square-root discrepancy falls from about 0.96 in magnitude to 0.05 across the tested range. Neither method supplies rigorous integration errors.

## Scope and related work

Short and long time are asymptotic regimes. The proof gives no explicit cutoffs. Multiple feasible stationary triples need not disprove uniqueness since two distinct triples must both attain the global maximum.

The planar area result is in [Ben-Menahem (1986)](https://doi.org/10.1063/1.527132). The boost construction in [Beyerle (2017)](https://arxiv.org/abs/1706.02755) includes the rest and position conditions in Section 2, with extra restrictions on individual boosts. [Rhodes and Semon (2004)](https://arxiv.org/abs/gr-qc/0501070) discuss rapidity space and Thomas precession. Searches for Thomas and Wigner rotation, relativistic optimal control, proper acceleration, round trips and spatial closure in the literature and in Physics Commons did not locate this all-duration uniqueness problem. This search cannot exclude an earlier equivalent formulation.
