---
title: "A permanent difference in one-step predictions for a Lorentz gas with open gates"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-11429"
---

# Result

For the cell-boundary section of Aimino and Liverani [AL, Section 2], regular positive densities and the no-free-passage geometry in [PC-11429](https://openrsi.foundation/openrsi-physics/commons/p/PC-011429/) do **not** in general give loss of memory uniform over positive-probability histories. The difference can stay bounded away from zero even when the earlier history consists of just **one** extra step. We give a geometric transition with an exponential forgetting regime for the same comparison on the other side of a parameter threshold.

In this section a crossing records a unit step into the next cell and a corner-disk collision records a zero step. A central collision is internal and does not record a step. Start on the section just before reading a step, as in [AL, (2.3)–(2.4)]. A regular density below can be any $C^1$ density bounded above and bounded away from zero relative to the usual billiard flux measure on the section. We only need these conditions on the gate parts used, away from directions tangent to the gates. In particular one can use the **same constant** density for the start and the restart.

Take corner radius $R=1/2-g$ and central radius $r=kg$ for small $g>0$. The gate length is $2g$. The central disks in two horizontally adjacent cells $A,B$, with $B$ on the right, are centered. Other disks may have arbitrary displacements of magnitude at most $g/4$.

Let $E$ be crossing from $A$ to $B$ and $W$ its reverse. Let $S$ be a step south from the cell immediately above $A$ into $A$. Denote by $w_N$ the string of $N+1$ alternating steps $E,W,E,\ldots$, starting at $E$. Compare the next-step distributions after
$$
                       S w_N\qquad\hbox{and}\qquad w_N
$$
where the latter is restarted in $A$. These are ordinary cell histories, specifying no continuous data at the common gate. Let $p_N^S,p_N^0$ be the respective probabilities to **continue** the alternating string by one step.

**Theorem.** There is a smooth threshold
$$
 k_*(g)=2\sqrt2+(4-6\sqrt2)g+O(g^2).
$$
For small positive $g$ and $k$ in a fixed sufficiently small neighborhood of $2\sqrt2$ put
$$
        \lambda=\frac{1-\sqrt{1-2r}}{1+\sqrt{1-2r}}\in(0,1).
$$

- At $k=k_*(g)$ both histories have positive probability at every length. Then $p_N^0\to\lambda$ and $p_N^S\to\lambda^2$. Thus even convergence to zero of the prediction error fails.
- At $k<k_*(g)$ both histories have positive probability at every length and the total variation distance of their next-step laws is $O(\rho^N)$ for some $\rho<1$. Both continuation probabilities tend to $\lambda$.
- At $k>k_*(g)$ the longer history is eventually impossible. The restarted history alone has $p_N^0\to\lambda$ in all three cases.

The result for $k<k_*$ concerns these comparisons. We also give a sufficient regularity and overlap condition at the common gate for arbitrary earlier histories preceding the alternating string. We do not claim a classification of all itineraries or all parameter ranges.

The counterexample applies to genuinely aperiodic environments. At the threshold, independent displacements with a positive atom at zero and a nontrivial second component give the required pair with positive probability at the prescribed location. More generally, if zero belongs to the support of the displacement law, constants uniform in histories **and** almost all environments are impossible, including for smooth laws. We discuss the quantifiers below. This does not assert failure for almost every fixed environment with a diffuse law and environment-dependent constants. The delayed observations of [DL, Theorem 8.20] are different. The open-gate difficulty is discussed in [DL2, Section 8.4].

# Local geometry

Use coordinates with $A$ centered at the origin. Set $a=k/\sqrt2$. All expansions below on bounded scaled gate coordinates hold with any fixed finite number of derivatives, by the smooth equations given below. Take $g$ small throughout. The disks have strictly positive separation since $R+r+g/4<1/\sqrt2$ and $2R<1$. A segment joining opposite gates passes within $g$ of the cell center and is blocked by the central disk, even with the allowed shift. A segment between adjacent gates is blocked by the common corner disk. Its midpoint is at distance at most $(1/2+g)/\sqrt2<R$ from the corner. A straight inward ray cannot return immediately through the same gate. Thus every passage has a collision. The radii also satisfy [AL, Section 2] and the strict narrow-gate conditions of [DL, (8.24)–(8.25)] for sufficiently small $g$.

Between two successive nonzero steps without an intervening zero there must be exactly one central reflection, since a reflected ray cannot hit that same disk again without another collision. For the same gate or two adjacent gates the joining path reflected on the central disk is uniquely determined before testing for corner obstructions. In fact the segment between the two prescribed gate points is separated from the central disk. A specular external reflection minimizes the sum of distances to the endpoints over that disk, by convexity and the inward gradient at the reflection point. The minimum cannot be interior and is unique by strict convexity of the disk. At a minimizer the outward unit normal $n$ is in the direction of the sum of the two unit vectors from the reflection point to the endpoints. Our minima below are transverse since both vectors have positive normal component, uniformly by their $g=0$ limits. For opposite gates a central reflection alone cannot join them. A transverse reflected path would minimize by the same argument but its length would exceed that of the direct segment through the disk.

## Repeated same-gate reflections

Use the east gate of a centered cell, with endpoints $(1/2,gx),(1/2,gy)$, $|x|,|y|\le1$. Let $P=kg n$ be the central reflection point. Its normal is smooth down to $g=0$, since at zero the normalized sum of unit vectors in the defining equation is constant in $n$, equal to $(1,0)$. The implicit function theorem and compactness apply uniformly. Thus
$$
             n_y=g(x+y)+O(g^2),\qquad P_y=O(g^2).
$$
Both segments stay in the open horizontal strip of width $2g$ for interior gate coordinates, so no corner disk blocks them. Define the scaled vertical component directed from $P$ toward the first endpoint,
$$
 H(x,y)=\frac{x-k n_y}{|(1/2,gx)-P|}
       =2x+2kg(x-y)+O(g^2).                                     \tag{1}
$$
The actual vertical component is $gH$. The formula also holds at the west gate by symmetry. We have $H_1>0,\ H_2<0$ (subscripts denote partial derivatives), $H(-x,-y)=-H(x,y)$, and
$$
          H_1(0,0)=\frac{1-r}{1/2-r},\qquad
          H_2(0,0)=-\frac r{1/2-r}.
$$
Indeed the normal equation linearized at zero heights gives $n_y=g(x+y)$ to first order in the heights, since $2(1/2-r)+2r=1$.

## The turn from north to east

Write $v$ for the north coordinate and $u$ for the east coordinate, so the endpoints are $(gv,1/2)$ and $(1/2,gu)$. Use $P=kg n$ for this reflection. At $g=0$ the normal is $(1,1)/\sqrt2$ independently of the parameters. Expanding the two unit directions gives
$$
 P_y/g=a+ag(u-v)+O(g^2),\qquad P_x/g=a+ag(v-u)+O(g^2).
$$
Thus the scaled eastward leg's vertical velocity is
$$
 M(v,u)=\frac{u-P_y/g}{|(1/2,gu)-P|}
       =2(u-a)+g\{4a(u-a)-2a(u-v)\}+O(g^2).                      \tag{2}
$$
In particular $M_v=2ag+O(g^2)>0$.

For the eastward leg define
$$
 D(v,u)=\frac{1}{g}\left(
 \frac{1/2-gu}{\sqrt{1+[(P_y-gu)/(1/2-P_x)]^2}}-R\right)
             =1-u-g(a-u)^2+O(g^2).                               \tag{3}
$$
The fraction is the distance from the northeast corner center to the line. The perpendicular foot lies on this segment, since from the gate the slope toward the center disk is positive and $O(g)$ in inward horizontal coordinates. The distance along the leg to the foot is positive and $O(g)$, with the leg length close to $1/2$. The southeast disk is harmless since the heights increase toward $P$ and start above $-g$. The two western disks are also avoided since $P_x>0$. The north leg is treated by reflection in the diagonal. Thus the necessary and sufficient clearance tests are
$$
                     D(v,u)>0,\qquad D(u,v)>0.                    \tag{4}
$$
Grazing equalities are omitted as null sets. We will use $D_u=-1+O(g)$, $D_v=O(g^2)$ in the displayed argument order.


# The alternating string

Let $x_0=u,x_1,\ldots,x_N=t$ be the successive heights divided by $g$ at the common gate for $w_N$. For $N\ge1$, matching velocity at intermediate gate crossings means exactly
$$
        H(x_i,x_{i-1})+H(x_i,x_{i+1})=0,\qquad 1\le i<N.          \tag{5}
$$
The horizontal velocity has fixed sign there, and matching vertical components suffices. For a triple with outside values $x,y$ the middle value is a smooth function $f(x,y)$, symmetric in $x,y$. It maps $[-1,1]^2$ into a small interior interval since (1) gives $f=O(g)$. Its two partial derivatives are $kg/2+O(g^2)$, strictly positive. Also $f(0,0)=0$ and
$$
       f_1(0,0)=f_2(0,0)=\frac r{2(1-r)}
                           =\frac{\lambda}{1+\lambda^2}.          \tag{6}
$$
These facts follow by implicit differentiation using (1). Thus simultaneous substitution on all the interior coordinates is a contraction in sup norm with constant $q<1$ independent of $N$, which we take strictly larger than the maximum row sum.

Every $u,t$ in $(-1,1)$ therefore gives a unique orbit segment. Denote the solution by $x_i^N(u,t)$. At its beginning in the direction from $A$ into $B$ the scaled vertical velocity is
$$
                 p_N(u,t)=-H(u,x_1^N(u,t)).
$$
At its end the scaled vertical velocity is $H(t,x_{N-1}^N(u,t))=-p_N(t,u)$ by symmetry. The infinite one-sided version of (5), with $x_0=u$, likewise has a unique bounded solution in $[-1,1]$, written $X_i(u)$. Define
$$
                   p_\infty(u)=-H(u,X_1(u)).
$$
The contraction gives smooth dependence also for the infinite sequence, by the implicit function theorem on bounded sequences since the derivative of substitution has norm less than one. Dependence on small $g,k$ is smooth through $g=0$. We have $X_i(u)=O(q^i)$, and
$$
       x_i^N(u,t)=X_i(u)+O(q^{N-i})=X_{N-i}(t)+O(q^i).           \tag{7}
$$
Indeed the effect of changing a boundary value travels only one site per substitution. Iterate from zero interiors for the first estimate. For (7) start at the one-sided solution with the final boundary changed. The sup error after $j$ substitutions is $O(q^j)$ and sites more than $j$ from the changed boundary still agree with the original values. In particular $p_\infty(u)=-2u-2kgu+O(g^2)$ with derivatives, since $X_1(u)=O(g)$.

## Transmission of endpoint changes

For fixed $g,k$ there are positive continuous functions $J(u),L(t)$ on the closed gate interval, with $J$ Lipschitz, such that uniformly on that interval
$$
 \partial_t p_N(u,t)=\lambda^{N-1}J(u)L(t)(1+O(\rho^N)),           \tag{8}
$$
where here and below $0<\rho<1$ can increase from line to line. Also
$$
 p_N(u,t)-p_\infty(u)
       =\lambda^{N-1}\left(J(u)G(t)+O(\rho^N)\right),
               \qquad G(t)=\int_0^t L(s)\,ds.                     \tag{9}
$$

We give the distortion argument. Put $A_i=f_1(x_{i-1}^N,x_{i+1}^N)$ and $B_i=f_2(x_{i-1}^N,x_{i+1}^N)$. Differentiating (5) in its fixed point form gives
$$
    r_0=0,\qquad r_i=\frac{B_i}{1-A_i r_{i-1}},\qquad
             \partial_t x_1^N=\prod_{i=1}^{N-1}r_i.               \tag{10}
$$
Indeed $\partial_t x_i^N=r_i\partial_t x_{i+1}^N$ and $\partial_t x_N^N=1$. The recursion maps $[0,1]$ into a compact subinterval of $(0,1)$ and contracts the last input by a uniform factor $\beta<1$, for fixed small $g>0$. At the zero orbit its constant-coefficient version fixes $\lambda$ by (6).

Define $r_i^-(u)$ by (10) from zero with coefficients evaluated on $X_j(u)$. Then $r_i^-(u)=\lambda+O(\rho^i)$ by (7) and the geometric contraction. More explicitly the error is bounded by $\beta$ times the preceding error plus $Cq^{i-1}$. Each $\log r_i^-$ has Lipschitz constant $O(\rho^i)$ in $u$, by the same estimate for differences, since a change in $u$ affects $X_j$ by at most $Cq^j$ times that change.

At the right end use index $j=N-i$ and the coefficients $f_{1,2}(X_{j+1}(t),X_{j-1}(t))$. Define $r_j^+(t)$ by the same fraction with previous input $r_{j+1}^+(t)$, iterating **from larger $j$**. Starting at a distant index with any value in $[0,1]$ gives the same limit by contraction. Here $r_j^+=\lambda+O(\rho^j)$ since all coefficient errors for indices at least $j$ are $O(q^{j-1})$.

For $i\le N/2$, (7) and the recursion give $r_i-r_i^-=O(q^{N-i-1})$, summing the errors of all earlier coefficients with weights $\beta^{i-m}$ at sites $m\le i$. For $i>N/2$, the analogous comparison to $r_{N-i}^+$ has error $O(\rho^i)$ since the coefficient errors at $m$ are $O(q^{m-1})$ and the initial discrepancy is bounded. Taking logs in the product, subtracting $(N-1)\log\lambda$, and extending each half to an infinite sum therefore gives total error $O(\rho^N)$ after enlarging $\rho$. Including the factor $-H_2(u,x_1^N)$ proves (8), with
$$
 J(u)=-H_2(u,X_1(u))\prod_{i\ge1}\frac{r_i^-(u)}{\lambda},
 \qquad L(t)=\prod_{j\ge1}\frac{r_j^+(t)}{\lambda}.
$$
Finally $p_N(u,X_N(u))=p_\infty(u)$, and $X_N(u)=O(q^N)$. Integrate (8) to obtain (9).

# Probabilities on the section

In the gate coordinates $(u,p)$ the crossing point has height $gu$ and vertical velocity $gp$. The flux element is $g^2\,du\,dp$, by the cosine factor for the angle. Thus on the common string it becomes
$$
                         g^2\partial_t p_N(u,t)\,du\,dt.          \tag{11}
$$
There is no multiplicity since (10) and $H_2<0$ give $\partial_t p_N>0$. Conversely all interior endpoint pairs in this formula give the requested alternating itinerary by the strip clearance in Section 2.

For the restarted law let $b(u,p)$ be its density on the east gate. By (8)–(11) the probability of $w_N$ is
$$
                  c_0\lambda^{N-1}(1+O(\rho^N)),\qquad c_0>0 .    \tag{12}
$$
Indeed up to the constant $g^2$, the leading density after extracting $\lambda^{N-1}$ is $b(u,p_\infty(u))J(u)L(t)$. Hence the continuation probability is the ratio for $N+1$ to $N$, tending to $\lambda$.

With the added prefix we must arrive at that gate from the north. The test on $(u,t)$ is
$$
         M(v,u)=p_N(u,t)\quad\text{for some }-1<v<1
                   \text{ satisfying (4)}.                       \tag{13}
$$
The $v$ is unique by (2). The previous gate's incident density is evaluated at its point and direction determined by $v,u$, a positive $C^1$ multiplier $b_S(v,u)$ on the relevant region. Its value at the double tangency below means the limit from clear turns. The initial north-gate coordinate and incident direction extend smoothly there by the central reflection formula, before testing the two corner clearances. This direction stays transverse to the north gate and its coordinate is interior for each fixed $g>0$. No continuation of the actual ray through a corner tangency is required. Formula (11) is otherwise unchanged, by preservation of the flux element from the north gate to the east gate. For example the sum of lengths of the two legs is a generating function, with endpoint arclength derivatives the negative incoming and positive outgoing tangential components, since the variation at the reflection point cancels. Taking the exterior derivative gives equality of the area elements in arclength and tangential velocity. The earlier step in [AL] is read at the north gate before the traversal of $A$, so no dynamics in the cell above $A$ needs to be specified.


# The threshold and the extra power

Set $F(v,u)=M(v,u)-p_\infty(u)$. On the whole square of scaled coordinates
$$
 F_u=4+O(g),\qquad F_v=2ag+O(g^2).
$$
There is a unique $\sigma$ near one with $D(\sigma,\sigma)=0$, and
$$
                 \sigma=1-g(a-1)^2+O(g^2)<1 .
$$
On the closed feasible set $D(v,u),D(u,v)\ge0$, $F$ is maximized uniquely at $(\sigma,\sigma)$. To see this, write
$$
       d_1=D(v,u),\qquad d_2=D(u,v).
$$
The mean derivative matrix from $(\sigma,\sigma)$ to $(v,u)$ in coordinate order $(u,v)$ has diagonal $-1+O(g)$ and off-diagonals $O(g^2)$. Its inverse has the same estimates. Multiplying by the mean derivatives of $F$ gives, for $d_i\ge0$,
$$
 F(\sigma,\sigma)-F(v,u)\asymp d_1+g d_2.                         \tag{14}
$$
The constants are strictly positive since $a$ is near two. In particular for fixed $g$ this bounds the distance from the maximizer up to a constant.

From (1)–(3) and the expansion for $p_\infty$,
$$
 F(\sigma,\sigma)=4-2a+
         g\{-4(a-1)^2+4a(1-a)+2k\}+O(g^2).
$$
Its $k$ derivative at $g=0$ is $-\sqrt2$. The implicit function theorem gives the claimed $k_*(g)$ as the unique nearby zero, with the expansion in Section 1. Above that threshold (14) and (9) rule out the longer word for all sufficiently large $N$.

## Critical size

Take $k=k_*(g)$ and write $\delta=\lambda^{N-1}$. For any passing pair in (13), (9) and (14) give
$$
                  |u-\sigma|+|v-\sigma|\le C_g\delta .
$$
Put $u=\sigma+\delta U$ and $v=\sigma+\delta V$. For bounded $U$, the root in (13) exists locally near $\sigma$ for large $N$ by $M_v>0$ and $\sigma<1$. Uniformly for bounded $U$ and all $t$,
$$
             V=\frac{J(\sigma)G(t)-F_u U}{F_v}+O(\rho^N),         \tag{15}
$$
with derivatives evaluated at the maximizing pair. This follows by expanding $F$ and (9), using Lipschitz continuity of $J$. The two clearance tests divided by $\delta$ now become
$$
          D_u U+D_v V>0,\qquad D_v U+D_u V>0                      \tag{16}
$$
up to errors $O(\rho^N)$, again enlarging $\rho$ if needed. The limiting tests use the leading value in (15). For fixed $t$ their left sides are affine in $U$, with nonzero slopes of opposite sign. Indeed $D_u=-1+O(g)$, $D_v=O(g^2)$ and $F_u/F_v$ is positive of order $1/g$.

The limiting region has finite positive area in $(U,t)$. It is bounded by the linear version of (14), and has interior for $t<0$ since $G(t)<0$ and one may take $U=V=J(\sigma)G(t)/(F_u+F_v)<0$. These strict tests persist on an open set. Outside the limiting region discrepancies in the tests occur only within $O(\rho^N)$ of the two affine boundaries for fixed $t$, so the area of the symmetric difference is $O(\rho^N)$. Here one may work in a single bounded $U$ interval large enough for both regions, using the preceding localization.

Integrating (11) with the multiplier $b_S(v,u)$ gives
$$
                  \Pr(Sw_N)=c_S\lambda^{2(N-1)}(1+O(\rho^N)),
                             \qquad c_S>0.                        \tag{17}
$$
The coefficient is $g^2 b_S(\sigma,\sigma)J(\sigma)$ times the integral of $L(t)$ over the limiting region. The extra factor $\delta$ comes from $du=\delta\,dU$. All sufficiently long strings have positive mass and hence so do their prefixes. Taking consecutive ratios proves the asserted $\lambda^2$ continuation limit. The two grazings themselves have zero probability. The bias comes from the shrinking set of **regular** trajectories near them.

# Noncritical overlap and a sufficient condition for forgetting

For $k<k_*(g)$ we have $F(\sigma,\sigma)>0$. There exists a solution $F(v,u)=0$ strictly within both clearances. In fact along $v=u$ the difference $F$ is strictly increasing and negative at $u=0$, while both clearances are positive for $0\le u<\sigma$.

For each $t$ compare (13) with the limiting test $F(v,u)=0$ and (4). The latter selects an open set of $u$ of positive length independent of $t$. In $L^1(du)$ the feasible indicator multiplied by $b_S(v,u)$ differs from the limiting multiplier by $O(\lambda^{N-1})$ uniformly in $t$. Here is a direct verification. Feasibility of a root in the gate interval is tested at $v=\pm1$. Both limiting functions $F(\pm1,u)$ have derivative greater than two, and the perturbation in (9) is uniformly $O(\lambda^{N-1})$, so the two root domains differ on length at most that order. Where both roots exist their difference is $O_g(\lambda^{N-1})$. Along the limiting root $v(u)$, the derivative $-F_u/F_v$ is negative of order $1/g$. The root domain is an interval since both endpoint tests are increasing. Thus $D(v(u),u)$ has strictly negative derivative bounded away from zero, and $D(u,v(u))$ strictly positive derivative of order $1/g$. This bounds the length where either clearance test can change. Smoothness of $b_S$ handles the common interior. Constants may depend on the fixed geometry.

Equations (8) and (11) now give $\Pr(Sw_N)=c\lambda^{N-1}(1+O(\rho^N))$ with $c>0$. For both the prefix and restart the marginal density of $t$, after conditioning, is
$$
                       \frac{L(t)}{\int_{-1}^1 L(s)\,ds}
                             +O(\rho^N)                            \tag{18}
$$
uniformly. We explain why this estimate controls the **whole** next-step distribution.

At the terminal gate the entering scaled vertical velocity is $-p_N(t,u)$, within $O(\lambda^{N-1})$ of $-p_\infty(t)$ uniformly. Use the reflection symmetry between the two cells for the horizontal orientation. For the next step to be a return across the common gate, this velocity must be $-H(t,y)$ for some $|y|<1$. The limiting test has two boundary functions $H(t,\pm1)-p_\infty(t)$ with derivative $4+O(g)$. Thus replacing the entering velocity by its limit can change the answer only on a set of $t$ of length $O(\lambda^{N-1})$. A north exit before any corner collision is exactly the reversed turn test $M(v,t)=p_N(t,u)$ with (4), by time reversal. The preceding root and clearance comparison applies with $t$ as first-gate height. For a south exit use vertical reflection. An exit to the opposite gate without a corner collision is impossible by Section 2. All remaining regular cases give a corner collision and hence zero step. Therefore the next step is a function of $t$ alone except on a set of exponentially small conditional probability, with the same limiting tests for both laws. Equation (18) proves the total variation estimate.

More generally let $b_*(u,p)$ be the density at the first common gate supplied by an earlier history, possibly unnormalized, relative to the gate flux there. Assume after positive scalar rescaling that it is bounded by a common constant, and for some $\eta>0$ that
$$
 \int_{-1}^1 b_*(u,p_\infty(u))\,du\ge\eta,\qquad
 \int_{-1}^1\sup_{|p-p_\infty(u)|\le h}
       |b_*(u,p)-b_*(u,p_\infty(u))|\,du\le C h^\eta
$$
for all sufficiently small $h$ uniformly over the histories considered, using specified representatives. Then the next-step estimate is exponential uniformly over those histories with the same alternating suffix. Indeed (9) and this integral bound give (18) by (8) and (11), since $J$ is bounded below by a positive constant. The terminal tests are unchanged. A uniformly positive, uniformly bounded and uniformly Lipschitz incoming family suffices. So do piecewise Lipschitz densities with a uniformly bounded number of jumps along transverse curves giving the displayed bound, and a positive uniform overlap. This is a condition on the incoming density **after the earlier history**. The smooth initial law before the extra south step need not have this property when pushed forward with that restriction.

# Environmental quantifiers

At the specified pair of cells, the result with an atom at zero holds on the event of both displacements being zero. All radii and separation margins are fixed and all other displacements may vary in the indicated ball. An iid law with a nontrivial second component gives an aperiodic configuration almost surely, by independence along multiples of each of the countably many nonzero lattice vectors.

For a law having zero in its support, every finite string probability used in the critical comparison varies continuously at the centered pair. Indeed for almost every initial state, the finite itinerary of crossings and collisions through the required number of steps is locally constant under small center perturbations. Only finitely many reflections occur before these steps, and grazing or endpoint hits have zero measure by smooth billiard flux and the finite-step maps. One can also stop at the first disagreement with the prescribed word. Apply bounded convergence with the same section density. Thus for each sufficiently large $N$ there is a neighborhood of the centered pair on which both histories are possible and the error on the continuation step exceeds $\lambda(1-\lambda)/2$. Each such neighborhood has positive probability. This rules out any constants uniform over histories and a full-measure set of environments. A single environment may have constants depending on it under a diffuse law, a different question.

# References

- [AL] R. Aimino and C. Liverani, [Deterministic walks in random environment](https://arxiv.org/abs/1804.11114), Section 2, especially the conjecture after (2.5).
- [DL] M. F. Demers and C. Liverani, [Projective cones for sequential dispersing billiards](https://arxiv.org/abs/2104.06947), Section 8.5 and Theorem 8.20.
- [DL2] M. F. Demers and C. Liverani, [Recent progress in the application of transfer operators to dispersing billiards](https://arxiv.org/abs/2606.10155), Sections 5.6 and 8.4.

