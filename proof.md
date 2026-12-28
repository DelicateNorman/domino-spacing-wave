# Can patterned domino spacing beat the fastest uniform wave?

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)

Equal contributions. Research note for review, 28 December 2026.

## 1. Question and results

Consider a wave of rigid domino pendulums on fixed pivots with pin-on-rail contacts. Assume persistent contact, no tangential force, and perfectly plastic impact. In a dense row the differences in gap size can be tiny compared with the thickness. But they change both the energy released and the inertia of all the blocks pushing the front.

The contact is deliberately isolated from other interference by mounting neighboring bodies in different planes. This is a model of a mechanical cascade, not a prediction for unmodified solid tiles. We ask whether a periodic spacing pattern can beat the leading speed of the best uniform row in the following thin, dense regime. The limiting problem is stated first. The derivation from rigid mechanics is in Sections 2–5.

Let $p$ be any positive periodic piecewise constant function, with finitely many intervals per period and $\min p>4/9$. The period $P>0$ is arbitrary. For a front at $x$, solve backwards into the row using distance $t$:
$$
 u_{tt}(x,t)=p(x-t)u(x,t),\qquad u(x,0)=1,\quad u_t(x,0)=0.
 \tag{1}
$$
Keep $u,u_t$ continuous at coefficient jumps. Define
$$
 L(x)=\int_0^\infty u(x,t)^{-2}\,dt,\qquad
 J(x)=\int_0^\infty u(x,t)^{-4}\,dt .
 \tag{2}
$$
Let $W$ be the positive periodic solution of
$$
 W'=p(3-2L)-W/J .
 \tag{3}
$$
Use brackets $\langle\cdot\rangle$ for a period average. The normalized travel time is
$$
 C[p]=\left\langle p\sqrt{J/W}\right\rangle .
 \tag{4}
$$

**Open question.** Is $C[p]\ge 1$ for every such pattern? There is no restriction on the period, the number of intervals or the mean gap within this class. A single strictly faster pattern would answer no.

For constant $p=r^2$, $u=\cosh(rt)$, $L=1/r$, $J=2/(3r)$ and $W/J=3r^2-2r$. Thus
$$
 C^2=\frac{r^3}{3r-2}\ge1,\qquad
 r^3-3r+2=(r-1)^2(r+2).
$$
Equality occurs for the uniform pattern $p=1$. The normalized speed is $1/C$. The benchmark refers only to the dense regime specified below.

**Partial results for review.** We give a mechanical limit uniform in the number of blocks per period, including a check of the signs of the contact reactions. Every fixed nonzero periodic modulation about $p=1$ increases time to second order. The corresponding Fourier multiplier is positive but decays at high frequency. A pair of interval certificates also shows that reversing the sequence of the very same gaps can change the leading speed. A comparison based only on their histogram would miss this effect.

## 2. A row with variable gaps

Use hinged pendulums with the mass distribution of uniform rectangular dominoes of height $H$, thickness $dH$ and mass $m$. Lengths in the geometry are in units of $H$. Each rotates forward about a fixed lower leading edge with a stop against backward rotation from the upright position. Pivots may exert arbitrary reactions. These are not free blocks on a smooth floor. Take the time unit
$$
 \tau=\sqrt{I_*/(mgH)}=\sqrt{H(1+d^2)/(3g)}
$$
where $I_*$ is one moment of inertia about the pivot. The pitch between pivots is $d+s_i$. Let the nominal clear gap be
$$
 s_i=\tfrac92 d^3 p_i,\qquad
 4/9<a\le p_i\le b<\infty,\qquad h=\tfrac32 d^2,\qquad x_i=ih .
 \tag{5}
$$
The sequence has an arbitrary integer period $N$. For its associated profile use $p(x)=p_i$ on $[x_i,x_{i+1})$, of period $P=Nh$. Throughout the limit $d\to0$ all uniform estimates may depend on $a,b$. The scale is motivated by the uniform row of van Leeuwen [1]: the net height drop per block changes sign at $s=2d^3/(1-d^2)$. We keep a strict margin in the scaled gap; we do not infer propagation from a net height drop alone.

While block $i$ leads, write its angle from vertical as $\theta\in[0,\theta_c]$, $\theta_c=\arcsin s_i$. The block $j$ places behind has angle $\phi_j$ given by
$$
 \phi_0=\theta,\qquad
 \phi_{j+1}=F_{i-j-1}(\phi_j),\qquad
 F_k(z)=z+\arcsin((d+s_k)\cos z-d).
 \tag{6}
$$
A massless pin at the upper leading corner of the rear body runs against a massless straight guide fixed to the next body along its trailing edge. Equation (6) sets the pin on this line. Its height measured along that guide is $\cos(F_k(z)-z)-(d+s_k)\sin z$ which is positive and at most one for the small angles here. Use an ideal zero-radius pin and allow the guide to extend slightly beyond the edge. Each pair has its own axial contact lane, with the bodies and linkages otherwise free of interference. Only the indicated frictionless contacts transmit forces between bodies.

This distinction is essential. If a small gap sits behind larger ones, $F_k(z)$ can be less than $z$ in the wake. The leading edge below the pin could then penetrate a coplanar solid tile. Isolating the pin keeps the normal, moment arms and kinematic relation of the uniform train [1] without imposing a false constraint on full rectangles. Hinged domino cascades have also been studied as actuators [5]; we do not identify our passive model with their driven device.

Let $w_j=\partial_\theta\phi_j$. Define
$$
 I_i(\theta)=\sum_{j\ge0}w_j^2,\qquad
 D_i(\theta)=\int_0^\theta\sum_{j\ge0}
 w_j(\xi)(\sin\phi_j(\xi)-d\cos\phi_j(\xi))\,d\xi .
 \tag{7}
$$
Use energy units $mgH/2$. Thus $D_i$ is potential energy released, using single-body potential $\cos z+d\sin z$; no infinite absolute energy is needed. Between impacts,
$$
 I_i(\theta)\dot\theta^2=K_i+D_i(\theta),
$$
where $K_i$ is post-impact kinetic energy. At impact take the orthogonal projection of all angular velocities onto the new common tangent. This plastic law neglects gravity over the instantaneous impact. The old tangent components recur unchanged since $F_i(0)=\theta_c$, $F_i'(0)=1$, and the new leading coordinate adds a unit component. Hence
$$
 I_{i+1}(0)=1+I_i(\theta_c),\qquad
 K_{i+1}=\left(1-\frac1{I_{i+1}(0)}\right)(K_i+D_i(\theta_c)).
 \tag{8}
$$
This is the variable-spacing extension of [1, preprint Eqs. (35), (39)]. A developed train means an infinite wake with $N$-periodic $K_i$, moving forward. It is not a statement about initiation by a prescribed push.

## 3. Uniform limit of the moving wake

Fix $i$ and any $0\le\theta\le\theta_c$. Put $A_j=\phi_j/(3d)$. Taylor expansion of (6) gives
$$
 A_{j+1}=A_j+h(p_{i-j-1}-A_j^2)+O(h^2),\quad
 F'_{i-j-1}(\phi_j)=1-2h A_j+O(h^2).
 \tag{9}
$$
These estimates are uniform: the maps of the scaled coordinate preserve $[0,B]$ for any fixed $B>\sqrt b$ and sufficiently small $d$. Indeed they are increasing there, have positive increment at zero and negative increment at $B$. Also $A_0=O(h)$. For $A_j\le\sqrt a/2$ the increment is at least $ah/2$; once past this level the sequence stays above it by monotonicity of each map. Thus $w_j$ is positive and at most $C e^{-c jh}$: each $F'$ is at most one by the exact formula and at most $1-ch$ after a bounded scaled distance. This justifies (7).

Consider
$$
 A(t)=u_t(x_i,t)/u(x_i,t),\qquad w(t)=u(x_i,t)^{-2}.
$$
Then
$$
 A'=p(x_i-t)-A^2,\quad w'=-2Aw,\qquad A(0)=0,\quad w(0)=1.
$$
The profile on each backward cell is exactly the corresponding coefficient in (9). Comparison places $A$ between $\sqrt a\tanh(\sqrt a\,t)$ and $\sqrt b\tanh(\sqrt b\,t)$, and $w$ between the corresponding squared hyperbolic secants in reverse order.

We give error details because a fixed-number-of-blocks limit can miss patterns on the scale of the wake. The continuous equation has local one-step error $O(h^2)$ relative to the Euler expression in (9), with no jump in the cell interior. The error in $A$ is multiplied at most by $1-h(A_j+A(jh))$ before adding $O(h^2)$. This factor is nonnegative, at most one, and at most $1-ch$ after bounded scaled distance. Thus $\sup_j |A_j-A(jh)|=O(h)$. Summing the log derivative estimate gives
$$
 |\log w_j-\log w(jh)|\le C jh^2,\qquad
 |w_j-w(jh)|\le C jh^2 e^{-c jh}.
$$
The second estimate uses the larger of the two weights times the log error. Riemann sums of $w,w^2,Aw$ have error $O(h)$ because their total variations are uniformly bounded, by the differential equations and exponential decay.

In particular $\int_0^\infty Aw\,dt=1/2$. Substitution in (7) gives, uniformly over the step,
$$
 h I_i(\theta)=J(x_i)+O(h),\qquad
 \frac{h}{d} D_i'(\theta)=\frac32-L(x_i)+O(h).
 \tag{10}
$$
Since $L\le1/\sqrt a<3/2$, the continuous-motion torque is indeed positive for small $d$. Integrating to $\theta_c=\tfrac92 d^3 p_i+O(d^9)$,
$$
 D_i(\theta_c)=h p_i(3-2L(x_i))+O(h^2).
 \tag{11}
$$

## 4. Evolution with front position

For completeness, at fixed old position $y\le x$ write
$$
 v_x(y)=u(x,x-y),\qquad
 b_x(y)=v_x(y)^{-2},\qquad
 B_x(y)=\int_y^x b_x(z)\,dz .
$$
Here subscripts label the front, not derivatives. Then $v_x''(y)=p(y)v_x(y)$ in the old coordinate and its terminal data at $x$ are $1,0$. At a point of continuity of $p$, the derivative with respect to the front solves the same equation with terminal data $0,-p(x)$. Reduction of order gives
$$
 \partial_x v_x(y)=p(x)v_x(y) B_x(y),\qquad
 \partial_x b_x(y)=-2p(x)b_x(y)B_x(y).
$$
The functions are continuous as the front passes a jump, by continuous transfer of terminal data. These derivatives are integrable in the moment formulas by exponential decay and $B_x\le1/\sqrt a$. Hence
$$
 L'=1-pL^2,\qquad
 J'=1-4p M,\qquad
 M=\int_{-\infty}^x b_x(y)^2 B_x(y)\,dy .
 \tag{12}
$$
Comparison with constant profiles $a,b$ gives
$$
 1/\sqrt b\le L\le 1/\sqrt a,\quad
 2/(3\sqrt b)\le J\le 2/(3\sqrt a),\quad
 1/(4b)\le M\le 1/(4a).
$$
The last bounds follow by comparing both nonnegative factors pointwise with the constant cases, for which (12) gives $M$. In particular both $L,J$ are Lipschitz with constant $b/a-1$ independent of the pattern. By (3) there is a unique positive periodic $W$, given by integrating the source from $-\infty$ against $\exp(-\int_y^x J^{-1})$. It is bounded above, bounded away from zero and uniformly Lipschitz.

By (8), (10) and (11) the discrete return map is an affine contraction with multiplier $1-h/J(x_i)+O(h^2)$ and additive term $h p_i(3-2L(x_i))+O(h^2)$. Thus it has a unique positive periodic orbit. On the continuous periodic solution a single step of this map has error $O(h^2)$, since (3) has Lipschitz right hand side along the solution within each cell. Taking the maximum discrepancy over one period bounds it by itself times $1-ch$ plus $O(h^2)$, so $K_i=W(x_i)+O(h)$. The time for step $i$ in units of $\tau$ is therefore
$$
 \int_0^{\theta_c}\sqrt{\frac{I_i(\theta)}{K_i+D_i(\theta)}}\,d\theta
 =\frac{9d^3}{2\sqrt h}\left[p_i\sqrt{\frac{J(x_i)}{W(x_i)}}+O(h)\right].
$$
Average over steps and divide the mean pitch $H(d+O(d^3))$ by the mean physical time. With physical speed $V$,
$$
 \boxed{\ \frac{d\,V}{\sqrt{3gH/(1+d^2)}}=
        \sqrt{\frac{2}{27}}\,\frac1{C[p]}+O_{a,b}(d^2)\ }.
 \tag{13}
$$
The error uses only within-cell Lipschitz bounds on the factor multiplying $p$. In particular the expansion is uniform even as $N$ varies. The diverging ideal speeds here assume instantaneous impacts and perfectly rigid motion. The regime need not describe a material with finite sound speed.

Conversely every fixed finite-layer profile can be approximated by repeating each of its values on a whole number of mesh cells. Take $h=P/N$ and round the endpoints. Convergence of $C$ follows from bounded convergence: transfer solutions converge on finite backward intervals by Gronwall and local $L^1$ convergence of the coefficients, and the tails in (2) and (3) decay uniformly. This also allows rational layer data and a rational period for any strict violation (rescale to a unit period to vary $P$). Consequently a counterexample is mechanically realizable in this limiting model. A proof of the inequality would rule out any leading advantage even for varying periods on each fixed gap band.

## 5. Do the pins really push?

The bilateral equations alone would not ensure admissibility. Let $T(z)=(\sin z-d\cos z)/2$ denote free angular acceleration. With $F=F_k$ and $z=dv$ in the compact scaled range of Section 3,
$$
 2\big[T(F(z))-F'(z)T(z)\big]
 =d^3\left(\tfrac92 p_k+\tfrac12 v^2-v\right)+O(d^5)>0.
 \tag{14}
$$
Indeed $F(z)-z=d^3(\tfrac92p_k-v^2/2)+O(d^5)$ and $1-F'=d^2v+O(d^4)$. Also $F''=-d+O(d^3)<0$ uniformly. Define
$$
 A_j^*=\frac{T(\phi_j)-w_j'\dot\theta^2}{w_j},
$$
where $w_j'$ denotes head-angle differentiation. This is the head acceleration that would give body $j$ its free acceleration. These numbers strictly increase into the wake: (14) gives the increase of $T(\phi_j)/w_j$ and the log derivative $w_j'/w_j$ changes by $(F''/F')w_j<0$ on adding one link. The log derivatives are bounded for each fixed $d$ by summing this formula using exponential decay.

Differentiation of the energy equation shows that $\ddot\theta$ is the weighted average of $A_j^*$ with weights $w_j^2$. All terms converge by the preceding bounds. For the contact of $j$ on $j-1$ ($j\ge1$), let $b_j=\cos(\phi_j-\phi_{j-1})$ and $a_j=b_j F'_{i-j}(\phi_{j-1})$. These positive dimensionless moment arms act on the rear and forward bodies respectively. A positive scaled normal force $f_j$ pushes body $j-1$ forward with torque $a_j f_j$ and retards body $j$ by $b_j f_j$. Use $w_{j-1}a_j=w_j b_j$. Summing the equations of motion of the front $j$ bodies with weights $w_\ell$ gives
$$
 w_j b_j f_j=\sum_{\ell<j} w_\ell^2(\ddot\theta-A_\ell^*)>0.
$$
Every finite prefix has mean strictly below the full mean. Conversely defining $f_j$ this way enforces each equation by subtraction. The forces remain bounded down the wake: use the negative complementary sum and the geometric decay of $w_\ell/w_j$ beyond the initial layer.

At collision use the new tangent weights. The new head changes speed from zero to $\omega_+>0$, while old velocities $w_j\omega_-$ change to $w_j\omega_+$, $j\ge1$, with $\omega_+<\omega_-$. The total weighted change is zero by projection. Each finite prefix has strictly positive weighted change since all omitted changes are negative. By the same moment-arm calculation all contact impulses are compressive. Before first contact with an upright neighbor the head clears that neighbor's guide because $\sin\theta<s_i$. Upright stops do not oppose the new positive velocity. This constructs unilateral reactions along the specified motion, without asserting uniqueness among other possible impact conventions.

## 6. Response to a small pattern

Take $p=1+\varepsilon f$ with fixed real bounded periodic $f$ (piecewise constant suffices). We show a positive second-order penalty for every nonzero direction. The argument extends to smooth waves for which (1)–(4) make sense as well.

Set $R=1/L$, $Y=W/J$. From (12) and (3),
$$
 R'=p-R^2,\qquad (JY)'=p(3-2/R)-Y.
$$
Use expansions $R=1+\varepsilon r_1+\varepsilon^2r_2+\cdots$ and $Y=1+\varepsilon y_1+\varepsilon^2 y_2+\cdots$. Then
$$
 r_1'+2r_1=f,\qquad r_2'+2r_2=-r_1^2.
$$
Averaging the equation for $JY$ over a period at each order, and using $\langle f r_1\rangle=2\langle r_1^2\rangle$, yields
$$
 \langle y_1\rangle=2\langle f\rangle,\qquad
 \langle y_2\rangle=\langle r_1^2\rangle.
$$
Thus
$$
 C=1+\varepsilon^2\left\langle
 -\tfrac12r_1^2-\tfrac12 f y_1+\tfrac38 y_1^2
 \right\rangle +O_f(\varepsilon^3).
 \tag{15}
$$

For explicit differentiation under the history integral, $A=u_t/u$ solves $A'=p(x-t)-A^2$ in $t$. Its first three parameter derivatives have zero initial data and satisfy linear equations with damping $2A$ and bounded sources by induction. The damping has a uniform positive lower bound after unit distance for small $|\varepsilon|$. The derivatives of $u^{-m}$ for $m=2,4$ therefore grow at most as a cubic polynomial in $t$ times a uniform exponential decay, using $\log u=\int A$. The representation of $W$ following (12) admits the same argument by differentiation of the integrating factor. These bounds justify the expansions and period averages.

Write $J=2/3+\varepsilon J_1+\cdots$. Differentiating (1) at zero gives the perturbation of $u$:
$$
 u_1(x,t)=\int_0^t \sinh(t-s)\cosh s\, f(x-s)\,ds .
$$
Hence $J_1$ is convolution against the following kernel on $s\ge0$:
$$
 G(s)=-4\cosh s\int_s^\infty\operatorname{sech}^5 t\ \sinh(t-s)\,dt
 =\tfrac13(\operatorname{sech}^2 s-4 e^{-2s}).
$$
For the evaluation, the two integrals with $\sinh t$ and $\cosh t$ replacing $\sinh(t-s)$ give $\operatorname{sech}^4(s)/4$ and $2/3-\tanh s+\tanh^3(s)/3$ respectively.

For frequency $k=2\pi m/P$, $m\in\mathbb Z$, put
$$
 h_k=\frac1{2+ik},\quad j_k=\int_0^\infty G(s)e^{-iks}\,ds,\quad
 z_k=\frac{1+2h_k-ikj_k}{1+2ik/3}.
$$
These are the multipliers taking $f$ to $r_1,J_1,y_1$, respectively, using $(J_1+2y_1/3)'=f+2r_1-y_1$. With the convention $\widehat f_k=\langle f e^{-ikx}\rangle$, (15) becomes
$$
 C=1+2\varepsilon^2\sum_k D(k)|\widehat f_k|^2+O_f(\varepsilon^3),
 \qquad D(k)=-\frac{|h_k|^2}4-\frac{\Re z_k}4+\frac{3|z_k|^2}{16}.
 \tag{16}
$$
For a unit cosine at nonzero frequency the quadratic coefficient is exactly $D(k)$.

## 7. Positivity of the frequency response

We claim
$$
 (1+k^2)D(k)>1/32,\qquad
 \lim_{|k|\to\infty} k^2 D(k)=1/16.
 \tag{17}
$$
Use evenness. For $k\ge32$ replace $j_k$ by the first four boundary terms
$$
 j_k^{(0)}=\frac{-1}{ik}+\frac{8/3}{(ik)^2}
 -\frac{6}{(ik)^3}+\frac{32/3}{(ik)^4}.
$$
The remainder is bounded by $16/k^4$ after four integrations by parts. In fact for $q=\operatorname{sech}^2 s$ we have $q''''=q(16-120q+120q^2)$ of modulus at most $16q$; also $\int_0^\infty |(4e^{-2s})''''|\,ds=32$. Thus $|z_k-z_k^{(0)}|\le24/k^4$; the expression for $z_k^{(0)}$ immediately gives $|z_k^{(0)}|\le4/k$ by the triangle inequality. Consequently $|D(k)-D^{(0)}(k)|\le8/k^4$. Substitution gives
$$
 D^{(0)}(k)=\frac{k^8-6k^6-161k^4+204k^2+3072}
 {4k^6(k^2+4)(4k^2+9)}>\frac{0.060}{k^2}.
$$
For the inequality divide numerator by $k^8$ and discard its two positive lower terms, using $1/k^2\le1/1024$ throughout. These bounds prove both assertions on the tail.

For $0\le k\le32$ use the interval calculation in **response.py** (112-bit Arb). For a real midpoint $m$, the transform of $\operatorname{sech}^2 s$ on the half line is
$$
 S(m)=1-\frac{im}2\left[\psi(1+im/4)-\psi(1/2+im/4)\right]
$$
with $\psi$ the digamma function. Indeed integrate by parts using $1-\tanh s=2/(e^{2s}+1)$ and substitute $v=e^{-2s}$; the integral of $v^{im/2}/(1+v)$ on $[0,1]$ is the digamma difference divided by two, by pairing adjacent terms of its geometric series.

Use $j_m=(S(m)-4/(2+im))/3$. Since $G<0$ on the half line,
$$
 |j_k-j_m|\le |k-m|\int_0^\infty s|G(s)|\,ds
 = |k-m|(1-\log 2)/3.
$$
Enlarge both real and imaginary midpoint balls by this radius using the largest distance to either endpoint. The code then evaluates (16) with a real frequency interval, accepting only a strict lower bound as in (17) over the entire interval. Failed boxes are bisected, with failure of the proof if the depth cap is reached. The run used 14,981 terminal boxes, maximum depth 15. The mesh endpoints and midpoints are exact dyadics.

This rules out improvement along any one fixed nonzero direction (up to changes on null sets) at sufficiently small amplitudes. It does not prove a uniform neighborhood of optimality over all periods and directions. The deterioration at large $|k|$ is real.

## 8. Checking a pattern without simulating impacts

The code **verify.py** takes repeating rational lists of positive equal-width layers. Repetitions allow unequal rational widths. It gives a sufficient test for $C<1$ or $C>1$. Its caps on list size, history and mesh are implementation limits; failure to decide is not a sign certificate.

For a query position march backward starting with $(u,v)=(1,0)$, where $v=u_t$. On a segment of length $\ell$ with $p=A^2$, write $c=\cosh(A\ell)$, $s=\sinh(A\ell)$. The update is
$$
 (u,v)\mapsto(cu+sv/A,\ Asu+cv).
$$
Before that update put $z=v/u$, $w=s/(Ac+zs)$. Add to the accumulating pair $L,J$ the increments
$$
 \frac{w}{u^2},\qquad
 \frac{w-zw^2+(z^2-A^2)w^3/3}{u^4}.
$$
These follow by setting $\xi=\tanh(At)/A$ and using $\xi/(1+z\xi)$ as the integration variable on the segment. Once $u>10^5$, the future solution grows at least as $u\cosh(\sqrt a\,t)$ with $t$ measured from this cut. Bound the remaining moments by $1/(\sqrt a\,u^2)$ and $1/(\sqrt a\,u^4)$, respectively. The code adds symmetric errors.

Subdivide each layer into 7,200 equal steps for the examples. At each step enlarge the midpoint $L,J$ enclosures by half the step length times $b/a-1$, by (12). This bounds $J$ and the source $F=p(3-2L)$ over that step. Require strictly positive lower bounds. Use the lower endpoints of $F,J$ as constant data in (3) for a lower comparison solution; use both upper endpoints for an upper one. Indeed $F-W/J$ increases in both for $W\ge0$. The comparison holds for periodic solutions as well by iteration from the remote past.

For step length $\Delta$, the constant-data flow is $w\mapsto e w+FJ(1-e)$, $e=\exp(-\Delta/J)$. Compose around the period and solve the scalar affine fixed point for each comparison. Each comparison solution stays between its two step endpoints by monotonicity on the step. The code bounds the integrand in (4) on each whole step and sums, using 140-bit ball arithmetic.

Here are outward rounded intervals at period six, with layers read in the direction of increasing $x$.

| Profile in order | Enclosure of $C$ |
|:---|:---|
| $2/3,\ 4/3$ | $[1.02121,1.02243]$ |
| $2/3,\ 1,\ 4/3$ | $[1.01093,1.01170]$ |
| $4/3,\ 1,\ 2/3$ | $[1.01242,1.01321]$ |
| $1/2,\ 3/2$ | $[1.07107,1.07401]$ |
| $3/2$ | $[1.04751,1.04752]$ |

The middle three-layer pair proves directional dependence despite identical gap histograms. The first four patterns all have mean one. The implementation also checks three unresolved and six invalid cases, including the uniform optimum, an insufficient mesh and a deliberately inadequate history cap.

## 9. Independent calculations and limits of the evidence

As a check independent of the layer formulas, **audit.py** integrates the four differential equations for $u,u_t$ and both running moments directly, then interpolates the moments separately on each interval, integrates (3) and accumulates (4). We recover the periodic initial condition by integrating from two trial values, using affinity of the scalar return. The first, uncapped-step run missed the $10^{-10}$ closure target by giving $1.35\cdot10^{-10}$ residual. Limiting the step to half a mesh interval brought this below $8\cdot10^{-12}$ on both grids for all three tests.

| Profile | 28 subdivisions | 56 subdivisions |
|:---|---:|---:|
| $2/3,\ 4/3$ | 1.02182572 | 1.02182215 |
| $2/3,\ 1,\ 4/3$ | 1.01131690 | 1.01131681 |
| $4/3,\ 1,\ 2/3$ | 1.01281768 | 1.01281718 |

The same program computes the response using the unreduced $u_1$ integral for a complex harmonic and high precision quadrature for both moments. At frequencies $1,4,10$ the coefficients are approximately $0.10006172$, $0.00290019$, $0.00054382$, agreeing with (16).

**blocks.py** uses the original angle recursion and contact derivatives, Gauss quadrature inside each rotation, and the periodic affine energy map (8). Here $P=6$, so $d=2/\sqrt N$. Values are the left side of (13) divided by $\sqrt{2/27}$.

| $N$ | uniform $p=1$ | $2/3,\ 4/3$ |
|---:|---:|---:|
| 60 | 1.05216 | 1.00062 |
| 120 | 1.03180 | 0.99592 |
| 240 | 1.01732 | 0.98873 |
| 480 | 1.00902 | 0.98404 |
| predicted limit | 1 | about 0.97864 |

These are numerical cross-checks, not interval computations. The angle calculation truncates the wake at scaled distance 12 and samples four quadrature points per integral; it does not certify a particular finite apparatus. **scan.py** explores the continuum model using midpoint approximations. Finite surveys cannot establish global optimality.

## 10. Sources and distinctions

1. J. M. J. van Leeuwen, [The domino effect](https://doi.org/10.1119/1.3406154), Am. J. Phys. 78, 721 (2010). We use the [2004 preprint](https://arxiv.org/abs/physics/0401018v1) for all equation references: (1)–(7), (12)–(19), (24)–(27), (35), (39)–(44), (79). Its row is uniform. The separate contact lanes and variable gap limit are our formulation.
2. J. M. J. van Leeuwen, [Domino Magnification](https://arxiv.org/abs/1301.0615v2) (2013), Eqs. (19)–(26). This treats scale changes and explicitly considers a potential barrier during a step.
3. D. Cantor and K. Wojtacki, [Effects of Friction and Spacing on the Collaborative Behavior of Domino Toppling](https://doi.org/10.1103/PhysRevApplied.17.064021), Phys. Rev. Applied 17, 064021 (2022), for frictional simulations and anomalies.
4. D. Ding et al., [How fast are elastic domino waves?](https://doi.org/10.1007/s10035-023-01389-w), Granular Matter 26, 27 (2024); [preprint](https://arxiv.org/abs/2204.07997), discussion of finite contact time and breakdown of isolated collisions. This is different physics from the persistent-contact plastic train.
5. Y. Shi, Z. Jiang and J. H. Pikul, [Harnessing Cascading Dominoes for Peristaltic Wave Motion](https://doi.org/10.1109/LRA.2022.3150886), IEEE Robot. Autom. Lett. 7, 4726 (2022), for jointed dominoes as a mechanical design context.
