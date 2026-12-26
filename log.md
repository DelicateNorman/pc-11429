# Research and checks

## Setting

Checked the live [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-011429/), the conjecture after equation (2.5) in Aimino and Liverani, the delayed model in Demers and Liverani and the later transfer-operator survey. Searches by number, title words and setting did not find another same-problem submission. The starting section matters. An observation on an exit gate gives the increment at that observation. It is followed by the traversal of the destination cell. A zero step means a corner-disk observation. In particular the central reflections during a purely alternating gate history are not counted as extra zeros.

## Geometry and powers

The nonzero histories force one central reflection between successive gates. Gates close to the side midpoints exclude straight passage. A single turn from the top of a cell before a long series of returns to its right gate can just barely fit between the two tangent constraints from the same corner disk. Both constraints are strict for a set of positive probability at every finite length. At the threshold the limiting feasible region collapses to one height, which adds a second shrinking factor to the flux integral. Under the unrestricted positive restart, all gate heights remain available.

Checked the sign of the scaled turn-velocity derivative with respect to the earlier height. Its positive first-order coefficient is essential to the one-sided maximum. Checked that the other corner disks cannot cut the two turning segments or the repeated same-gate paths. For the infinite string, the attenuation is the smaller solution of $\lambda+\lambda^{-1}=2(1-r)/r$. The finite tridiagonal derivative recursion yields the two endpoint factors separately. The limit is taken at fixed positive gate size. No constants uniform as the gate closes were used. Independent agent checks covered the geometry, both tangencies, the distortion product, probability ratios and the positive-side terminal distribution. The initial north-gate density in the leading constant is evaluated by continuity of the pre-turn data, including the limiting double tangency.

## Independent path test

The program uses 62 decimal digits of working precision. For a pair of gate endpoints it solves directly for the $N$ reflection angles on the alternating disks, using the tridiagonal Hessian of the sum of Euclidean lengths. A separate vector test checks the specular law at every reflection. At a symmetric turn the reflection point lies on the diagonal. A tangent from this point to the corner gives a scalar angular formula. The script matches this tangent velocity to the long finite path with the far gate at zero height and checks the first derivative of the threshold at three small gate widths. The symmetric threshold used at $g=0.01$ is approximated with 20 reflections.

From the common gate a backwards ray test locates the two corner contacts. Perturbing the velocity in either direction breaks one clearance while making the other positive. The two bounds exchange roles with the finite alternating endpoint bound over a very short height interval. Gauss integration over the corresponding angular ranges estimates the prefix and restart masses relative to the common flux normalization. The first integral comparison is repeated at two quadrature orders. The observed continuation limits differ by more than half the restart limit, rejecting a common-limit prediction. The checks do not prove that the numerical gate size is below a particular rigorous validity cutoff and are not interval enclosures.

## Limits

At the critical geometry there is no uniform decay even for the same smooth positive section density at start and restart. A pair of exactly centered cells occurs with positive probability for a displacement law with an atom at zero. With zero in the support of a diffuse law, finite-string continuity excludes uniform constants across almost all environments. The latter argument alone does not exclude constants depending on the environment. The positive estimate for alternating suffixes does not classify other histories containing corner observations.
