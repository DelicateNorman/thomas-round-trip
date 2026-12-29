# The largest Thomas rotation on a round trip

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)

A traveler carrying a freely suspended gyroscope starts at rest, moves in a plane and comes back to the same spatial point at rest. The proper acceleration has magnitude at most one and the traveler has a prescribed proper time $S$. What motion maximizes the accumulated rotation of the gyroscope?

We count the signed rotation continuously, including complete turns. In units with light speed one, write $\Omega(S)$ for the maximum in the positive convention below.

## Partial results

Every optimizer uses full acceleration almost everywhere. After choosing the axes, one component of spatial four-velocity makes precisely three turns, visiting a negative minimum twice and a positive maximum once. We reduce the global problem to three scalar equations. For all sufficiently short trips the maximizing path is unique up to rotation, with
$$
 \Omega(S)=0.05431353305\ldots\, S^2+O(S^4).
$$
For all sufficiently long trips we also prove uniqueness up to rotation, and find
$$
 \Omega(S)=S-3\pi-
 \frac{2}{S}\left[\log S+\log\log S-3-\log 2+o(1)\right]^2 .
$$

## Open question

For **every** $S>0$, is the maximizing planar velocity history unique up to a fixed spatial rotation? The signs are fixed so we maximize a signed angle. Our two uniqueness results leave a bounded range of intermediate durations open.

\newpage

# 1. Relativistic model

Use the Minkowski metric $-d\gamma^2+dx^2+dy^2$. Write the four-velocity as $U=(\gamma,x,y)$, with $\gamma=\sqrt{1+x^2+y^2}$. Here $x,y$ are the spatial components of four-velocity, so they are derivatives of the lab position with respect to proper time $t$. The lab velocity is $(x,y)/\gamma$. The admissible histories are absolutely continuous, with
$$
 (x,y)(0)=(x,y)(S)=(0,0),\qquad
 \int_0^S (x,y)\,dt=(0,0),
$$
$$
 x'^2+y'^2-\frac{(xx'+yy')^2}{1+x^2+y^2}\le1
 \quad\text{a.e.} \tag{1}
$$
No bound on lab time is imposed. The maximum of interest is
$$
 \Omega(S)=\max \int_0^S \frac{xy'-yx'}{1+\gamma}\,dt . \tag{2}
$$
Equivalently, put $y=\sqrt{1+x^2}\sinh\eta$ and $\gamma=\sqrt{1+x^2}\cosh\eta$. In coordinates $(x,\eta)$ the acceleration bound is speed at most one in the metric
$$
 g=\frac{dx^2}{1+x^2}+(1+x^2)d\eta^2 .
$$
Then (2) is $\max\int x\,d\eta$. The exterior derivatives of both angle forms equal the area form $dx\wedge dy/\gamma=dx\wedge d\eta$, so their integrals agree on all closed curves.

A Fermi–Walker transported spin perpendicular to $U$ has ambient derivative parallel to $U$. It is therefore parallel along the velocity hyperboloid. For the positive orthonormal frame $\sqrt{1+x^2}\,\partial_x,(1+x^2)^{-1/2}\partial_\eta$, the covariant derivative of the first vector has second component $x\,d\eta$. Thus parallel spin accumulates angle $-\int x\,d\eta$ in this frame. We count the opposite sign in (2). Reflection of the trip reverses this sign and preserves feasibility.

\newpage

## A scaled family including the short-trip limit

For the analysis allow duration $T$ and replace the metric by
$$
 g_\rho=dx^2+dy^2-\rho\frac{(x\,dx+y\,dy)^2}{1+\rho(x^2+y^2)}
       =\frac{dx^2}{1+\rho x^2}+(1+\rho x^2)d\eta^2,\qquad \rho\ge0 .
$$
Here
$$
 \gamma=\sqrt{1+\rho(x^2+y^2)},\qquad
 y=\sqrt{1+\rho x^2}\,\frac{\sinh(\sqrt\rho\,\eta)}{\sqrt\rho}
$$
by continuity at zero. Keep the same rest and zero-integral constraints, and maximize the signed area
$$
 {\cal A}=\int x\,d\eta=\int\frac{x\,dy-y\,dx}{1+\gamma}.
$$
Write $M_\rho(T)$ for this maximum. Scaling $t$ by $S$ and the two spatial four-velocity components by $S$ gives
$$
 \Omega(S)=M_1(S)=S^2 M_{S^2}(1). \tag{3}
$$

The maxima exist. The speed bound gives a compact range on any fixed time interval by integrating the radial inequality $|r'|\le\sqrt{1+\rho r^2}$ for $r=\sqrt{x^2+y^2}$. It then bounds ordinary speeds. Uniform limits retain the metric Lipschitz bound, and area converges by uniform convergence of the coefficients and weak-star convergence of the derivatives along a subsequence. These arguments are uniform for bounded $\rho$ and duration. The maximum is positive, for instance by following a sufficiently small circular loop based at the origin and then the image of that loop by central inversion, with identical timings. Rest for unused time if necessary.

The mean constraint in (1) distinguishes this problem from the isoperimetric problem for a velocity curve alone. A circle of positive radius passing through the velocity origin lies strictly on one side of a line through that origin except at contact. It cannot itself give the required return.


\newpage

# 2. Full acceleration and first integrals

Write $X=(x,y)$ for the point in the velocity plane, $V=X'$ for its tangent and $J$ for positive quarter turn in the metric. Denote metric inner products by brackets. We prove the following facts for every $\rho\ge0$.

**Structure theorem.** Every maximizing history is analytic and has unit speed. After a fixed rotation there exist constants $h>0$, $\lambda>0$ and $B$ with $|B|<h$ such that, writing $r=h+\lambda x$,
$$
 r>0,\qquad
 r(1+\rho x^2)\eta'=x+B,\qquad
 (r x')^2=(1+\rho x^2)r^2-(x+B)^2 . \tag{4}
$$
The velocity coordinate $x$ starts with negative derivative and ends with positive derivative. It has precisely three interior critical points. Moreover $x(T-t)=x(t)$ and $y(T-t)=-y(t)$.

## First variation with a speed bound

We record the multiplier argument, including the possible abnormal case. In a smooth orthonormal frame write $X'=E(X)u$ with measurable $|u|\le1$. There is an absolutely continuous tangent vector $P$ along the curve, a multiplier $\alpha\ge0$ and a linear coordinate function $l=\lambda_1 x+\lambda_2 y$, not all $P,\alpha,l$ zero, satisfying
$$
 \nabla_t P=\alpha JV+\operatorname{grad}l,\qquad
 \langle P,V\rangle=|P|. \tag{5}
$$
Here $\nabla_t$ is covariant differentiation. The sign of $l$ is chosen to subtract $\int l$ from the objective.

\newpage

For details, vary the control toward arbitrary other bounded controls in the unit disk. Each finite list of such directions gives a smooth map of the coefficients near zero to
$$
 (X(T),\ \int_0^T X\,dt,\ {\cal A}).
$$
The initial state stays fixed. Smoothness follows by differentiating the integral equation on a compact neighborhood of the trajectory and using the linear variation equation. For nonnegative coefficients summing to at most one all controls are feasible for the speed constraint.

The convex cone generated by these first variations cannot contain the unit positive objective vector in its interior in $\mathbb R^5$. Otherwise a finite list would represent that vector by strictly positive coefficients on spanning columns. Indeed represent the vertices of a small cross-polytope about it and average. Scale this combination by a small positive number. The error in the desired output is quadratic and can be corrected in five independent columns by the inverse function theorem, keeping the coefficients positive. This would give a strictly better feasible path. Separation, or a normal annihilating the span for a lower-dimensional cone with sign chosen appropriately, gives a nontrivial multiplier nonpositive on all variations and nonnegative on the objective vector.

Absorb the endpoint term of the area variation into the endpoint multiplier, calling the resulting vector $P(T)$. The remaining area variation in a field $Y$ is $-\int\langle JV,Y\rangle$. Solve the differential equation in (5) backwards. Integration by parts makes the multiplier pairing $\int\langle P,\nabla_t Y\rangle$. In the variation of $V=E(X)u$, the term $\nabla_Y E\,u$ is a skew rotation of $V$ and has zero pairing with a parallel $P$. To obtain this parallelism without presupposing it, first solve the linear equation with the additional term $-C_t^*P$ on the right of (5), where $C_t Y=\nabla_Y E\,u$. Then the pairing is exactly
$$
 \int_0^T\langle P,E(X)(\widetilde u-u)\rangle\,dt\le0 .
$$
Choosing a pointwise maximizing $\widetilde u$ gives the second assertion in (5). The added term now vanishes since $C_tY$ is perpendicular to $V$. This proves (5).

\newpage

## First integrals and exclusion of zero momentum

Rotate the axes so that $l=\lambda x$, $\lambda\ge0$. Since $V=P/|P|$ where $P\ne0$, (5) gives
$$
 |P|=h+\lambda x .
$$
This identity holds on the full interval. On the zero set of $P$ both $P$ and its norm have derivative zero almost everywhere there, and pairing (5) with $V$ gives $l'=0$ there as well.

The infinitesimal boosts $K_x=\gamma\partial_x$ and $K_y=\gamma\partial_y$ in spatial coordinates are Killing fields. They preserve the metric, as follows directly from its expression in Section 1, or from Lorentz invariance after scaling. In $(x,\eta)$ coordinates $K_y=\partial_\eta$. For any Killing field $K$, $\langle P,\nabla_t K\rangle=0$ by (5). Contracting with the boosts gives
$$
 \frac{d}{dt}\langle P,K_x\rangle=-\alpha y'+\lambda\gamma,\qquad
 \langle P,K_y\rangle=\alpha x+B . \tag{6}
$$
Here we used the area form in Section 1.

First $h\ge0$ by the initial condition. If $h=0$ and $\lambda>0$, then $x\ge0$, so its mean forces $x\equiv0$, contradicting positive area. If $h=\lambda=0$, then $P=0$, so $\alpha>0$ and $V=0$, again impossible.

Suppose $\alpha=0$. For $\lambda=0$ the trajectory is a unit geodesic and cannot return. For $\lambda>0$, $x$ has a strictly positive maximum because of positive area and the mean constraint. There $P\ne0$ and the velocity is smooth. At a positive turning point (6) requires
$$
 |B|=(h+\lambda x)\sqrt{1+\rho x^2}>h ,
$$
contradicting $|B|\le h$ at the initial point. Thus we may normalize $\alpha=1$.

\newpage

If $P$ ever vanishes, $\lambda>0$ and $B=h/\lambda$ by (6). Where $P\ne0$ we would have $\eta'=1/[\lambda(1+\rho x^2)]>0$. On the zero set (5) gives $V=\lambda J\operatorname{grad}x=\lambda\partial_\eta$ almost everywhere there. This also has positive $\eta'$ and precludes return. Hence $r=|P|$ is everywhere positive. Analyticity follows from the ordinary equations (5) and $V=P/r$. Equations (4) now hold by (6) and unit speed.

## Excluding constant curvature

Let $N=JV$ and $\nabla_t V=\kappa N$. The normal component of (5) reads
$$
 r\kappa=1+\lambda N x , \tag{7}
$$
where $Nx$ is the derivative of the coordinate $x$ in the direction $N$.

In fact no closed, unit-speed, zero-mean path through zero can have constant curvature. For constant $\kappa$, pairing $\nabla_t V$ with either boost and integrating shows that the initial and terminal velocity tangents agree, since both coordinate increments vanish. Also their ordinary spatial components satisfy
$$
 V'=\rho X+\kappa N,\qquad N'=-\kappa V.
$$
For $\rho>0$ this follows by taking spatial components in the embedding $(\gamma/\sqrt\rho,x,y)$ on the hyperboloid of radius $1/\sqrt\rho$. The normal acceleration of the embedding is $\rho$ times the position, and the normal component in $N'$ vanishes by orthogonality. The formulas at $\rho=0$ are the Euclidean ones. Thus $N=N(0)-\kappa X$. Integrating the first equation and using the mean constraint gives $0=\kappa T N(0)$, forcing a geodesic. Such a path cannot close, as also follows by solving $X''=\rho X$.

In particular $\lambda>0$ by (7). At the two endpoints (6) gives equal $y'$ and a strictly positive difference of $x'$ since
$$
 h[x'(T)-x'(0)]=\lambda\int_0^T\gamma\,dt .
$$
This proves the asserted endpoint signs and $|B|<h$.


\newpage

# 3. There are precisely three turns

Define
$$
 \Delta(x)=(1+\rho x^2)(h+\lambda x)^2-(x+B)^2 .
$$
The range of $x$ is some $[-a,b]$ with $a,b>0$ by the mean and positive area. The endpoint roots of $\Delta$ are simple and there are no interior roots. Indeed analyticity and nonconstancy give isolated critical points. Differentiating $x'^2=\Delta/r^2$ off those points gives $x''=\tfrac12(\Delta/r^2)'$ with the right derivative taken in $x$. This equation continues to the turns. A multiple root would give an equilibrium by uniqueness. Simple roots must be endpoints since $\Delta$ is nonnegative over the range.

Thus the trajectory starts toward $-a$, turns alternately at $-a,b$ and approaches the terminal point from below. There are $2m+1$ turns for some $m\ge1$. Reversing the $x$ history gives the same initial data for its scalar second-order equation, so $x(T-t)=x(t)$. By (4), $\eta(T-t)=-\eta(t)$ and hence $y(T-t)=-y(t)$.

## Three regular constraints on curves

On nearby immersed curves with endpoints fixed, use arclength $ds$ and vary the three constraints
$$
 \int ds=T,\qquad \int x\,ds=\int y\,ds=0 . \tag{8}
$$
Admissible curves so obtained can be parametrized by unit speed. For a normal field $fN$ vanishing at both endpoints, the first variation of $\int v\,ds$ is $\int(Nv-\kappa v)f\,dt$. Indeed the speed variation is $-\kappa f$. The variation of area is $-\int f\,dt$. Therefore (7) says that
$$
 {\cal J}={\cal A}-\int(h+\lambda x)\,ds
$$
is stationary for all fixed-end variations.

\newpage

The three constraint derivatives on smooth compactly supported normal fields are independent. Otherwise some nonzero coefficient triple would give $v=c+d x+e y$ with $v\kappa=Nv$ along the arc. Thus $\nabla_t(vV)=\operatorname{grad}v$. Contracting this relation with $K_y$ gives $e\int\gamma\,dt=0$ since $v=c$ at the endpoints and $y'$ agrees there. Hence $e=0$. If $d=0$ we get a geodesic. Otherwise subtracting the multiple $\lambda/d$ of this curvature equation from (7) gives
$$
 (h-\lambda c/d)\kappa=1 ,
$$
also impossible by Section 2.

Consequently the second variation $Q$ of ${\cal J}$ is negative semidefinite on the kernel of the three constraint derivatives. To see this, take any smooth field in that kernel and use three compactly supported fields with invertible derivative matrix for (8). Correct the constraints exactly by the implicit function theorem with coefficients of order two. Stationarity removes their contribution to the second derivative of ${\cal J}$, and maximality gives the assertion.

## Translation in the $\eta$ coordinate

We give the second variation argument to account for paths with repeated oscillations. In normal coordinates along the curve, use the variation
$$
 X_f(t)=\exp_{X(t)}(f(t)N(t)).
$$
All calculations are along the parametrized path, so self-intersections require no injectivity of a tubular coordinate map. The second variation on scalar fields has the form
$$
 Q(f,g)=\int_0^T[-r f'g'+V_0(t)fg]\,dt \tag{9}
$$
for a smooth $V_0$. Indeed the area integrand is linear in velocity. The velocity Hessian of minus weighted arclength on the normal direction is $-r$. The remaining mixed term is a multiple of $(fg)'$ and can be integrated by parts. By density and the same three correcting fields the sign assertion extends to the constraint kernel in $H^1_0$.

\newpage

The normal component of $K_y=\partial_\eta$ is
$$
 f_0=\langle K_y,N\rangle=x'.
$$
It solves $(r f_0')'+V_0 f_0=0$. Indeed shifting $\eta$ by a constant maps the stationary arc into another stationary arc for the same functional, as the metric, weight and area integrand $x\,d\eta$ are unchanged. Differentiating stationarity against arbitrary compactly supported tests gives zero second variation pairing for the full field $K_y$. A tangential field has the same vanishing pairing by reparametrizing the arc, using a cutoff equal to one near the test support. Subtracting the tangential part proves the equation via (9). In both differentiations any variation of the test field pairs with the vanishing first variation.

Between each two consecutive interior critical points of $x$, restrict $f_0$ to that interval and extend it by zero. These $2m$ functions belong to $H^1_0$ and have disjoint nonzero sets, with derivative products zero almost everywhere for distinct intervals. All mutual pairings in (9) vanish, including each self-pairing by integration by parts. If $2m>3$, a nontrivial linear combination $f$ satisfies the three linearized constraints. Then $Q(f,f)=0$ and negative semidefiniteness forces $Q(f,g)=0$ for every $g$ in the constraint kernel, by testing $f+t g$ with both signs of $t$.

This would make $Q(f,\cdot)$ a linear combination of the three constraint derivatives, hence integration against a continuous function. But the distribution $(r f')'+V_0 f$ has a nonzero point mass at the left endpoint of the first interval with nonzero coefficient. Indeed $r>0$ and $x''\ne0$ there. This contradiction forces $m=1$, completing the structure theorem.

\newpage

# 4. Three equations for the open problem

Here is a finite-dimensional equivalent test. Given $\rho,T$, take $h>0,\lambda>0,|B|<h$ for which the component of $\{\Delta>0\}$ containing zero has finite endpoints $-a,b$, both simple roots, and $r=h+\lambda x>0$ throughout its closure. Define
$$
 {\cal I}(f)=4\int_{-a}^0\frac{f(x)}{\sqrt{\Delta(x)}}\,dx
             +2\int_0^b\frac{f(x)}{\sqrt{\Delta(x)}}\,dx.
$$
Then the conditions are
$$
 {\cal I}(r)=T,\qquad {\cal I}(xr)=0,\qquad
 {\cal I}\left(\frac{x+B}{1+\rho x^2}\right)=0, \tag{10}
$$
and the value to maximize among their solutions is
$$
 {\cal I}\left(\frac{x(x+B)}{1+\rho x^2}\right). \tag{11}
$$
These are ordinary convergent integrals at simple turning points. For the original problem use $\rho=1,T=S$.

To verify equivalence, every maximizing path gives these data by (4) since it covers the negative interval four times and the positive interval twice. Conversely each solution gives a feasible path by integrating (4) from zero through the successive turns $-a,b,-a$ to zero with no pauses. The third equation closes $\eta$ and the symmetry then forces zero integral of $y$. Unit speed and the remaining constraints follow directly. The path is unique for these data in the selected axes.

Two different maximizing triples cannot give rotated copies of one history. Indeed in a common coordinate system the multipliers of (8) are unique by independence in Section 3, so the direction of $\lambda$ fixes the rotation and $B$ is recovered at the start. Hence the question asks whether exactly one maximizing triple occurs for every $S>0$.


\newpage

# 5. Short trips

We prove uniqueness at $\rho=0$ and then for all sufficiently small $S>0$ in (1).

## The Euclidean constant

At $\rho=0$ take any solution in Section 4, writing
$$
 V=(\sin\theta,-\cos\theta),\qquad z=B/h.
$$
The closure of $\eta$ puts $-B$ strictly between the two turns, since $x+B$ must change sign. At the negative turn $a-B=h-\lambda a>0$ and at the positive turn $b+B=h+\lambda b>0$. Thus $\lambda<1$. By (4) and (7),
$$
 x+B=-r\cos\theta,\qquad
 r=\frac{h-\lambda B}{1+\lambda\cos\theta},\qquad
 \frac{dt}{d\theta}=\frac{r}{1+\lambda\cos\theta}.
$$
The curvature relation also follows by differentiating the first equation. On the second half, from the positive turn through one negative turn to the end, $\theta$ runs from $\pi$ to $\beta(z)=5\pi/2+\arcsin z$. Thus closure of $y=\eta$ is
$$
 F_0(\lambda,z)=
 \int_\pi^{\beta(z)}\frac{\cos\theta}{(1+\lambda\cos\theta)^2}\,d\theta=0 .
 \tag{12}
$$
At closure (6) gives
$$
 r\sin\theta=-y+\lambda(t-T/2),\quad
 2h\sqrt{1-z^2}=\lambda T,\quad r y'=x+B.
$$
We derive the remaining mean constraint even for paths satisfying only the duration and closure equations. Multiplying the first and third identities by $x'$ and $y'$ respectively and integrating gives, with $D=\int x\,dt$,
$$
 \int r\sin^2\theta\,dt={\cal A}-\lambda D,\qquad
 \int r\,dt=2{\cal A}-\lambda D=hT+\lambda D .
$$

\newpage

In particular the first integral is $hT/2$. Integrate
$$
 (r^2\sin\theta)'=\lambda r\sin^2\theta+\lambda r-(x+B).
$$
The endpoint difference on the left is $\lambda hT$. Therefore
$$
 (1-\lambda^2)D=hT(\lambda/2-z).
$$
This gives $z=\lambda/2$. Conversely the same formulas hold for nearby triples satisfying duration and closure, so this elimination is regular.

The function $F_0(\lambda,\lambda/2)$ decreases strictly on $0\le\lambda<1$, with strictly negative derivative. The integral of the differentiated integrand is negative and the moving upper limit adds a nonpositive term. The function starts at one and tends to $-\infty$ by integrating near $\pi$. Its unique zero $\lambda_0$ fixes the unique triple by the equations above, since a maximizer exists. We obtain
$$
 M_0(T)=C T^2,\qquad C=\frac{\lambda_0}{4\sqrt{1-\lambda_0^2/4}} .
 \tag{13}
$$

## Continuation of all maximizers

The equations (10) are real analytic near this triple in $(h,z,\lambda,\rho)$, since the simple roots depend analytically on the data and a square-root substitution removes each endpoint singularity. At $\rho=0$ duration fixes $h$ regularly since duration is proportional to $h$ at fixed $(z,\lambda)$. Closure then has nonzero gradient by (12), with its omitted factor nonzero. On its zero set the remaining equation is a nonvanishing multiple of $\lambda/2-z$, transverse by the strict derivative just proved. Thus the analytic implicit function theorem gives a single local solution branch for fixed $T=1$.

\newpage

To see that every maximizer for small $\rho$ is captured, take a sequence $\rho\downarrow0$. By Section 1 a subsequence converges uniformly with weak-star convergent derivatives. Its limit maximizes at zero since a Euclidean maximizer remains feasible for $\rho>0$, and its objective converges to the Euclidean one.

Rotate each trajectory as in Section 2. Before taking limits normalize the nonnegative multipliers by $\alpha+h+\lambda=1$. The identity $|P|=h+\lambda x$ bounds $P$ uniformly. Equation (5) bounds its ordinary derivative in the spatial chart. Thus a subsequence gives convergent constants and uniformly convergent fields. The linear dependence of (5) on $V$, including the connection term, allows passage to the limit by testing against smooth functions, as does the pairing identity $\langle P,V\rangle=|P|$. The limit multipliers are nontrivial by normalization. Section 2 rules out $\alpha=0$, so dividing by $\alpha$ gives convergence to the unique Euclidean triple, with $B$ read at the initial point. This proves the assertion by compactness.

The value (11) is analytic on the local branch. By (3) and (13),
$$
 \Omega(S)=CS^2+O(S^4),\qquad
 \lambda_0=0.21598358349\ldots,\quad C=0.05431353305\ldots .
$$
The numerical prefixes can be checked by the ball-arithmetic test supplied with this note. They are not needed for the uniqueness proof.


\newpage

# 6. Large excursions

We return to $\rho=1,T=S$ and study all maximizing triples as $S\to\infty$. For the rest of the proof $t=a/b$ denotes a ratio of amplitudes. Proper time will no longer be denoted by $t$.

Two equal hyperbolic circles, the second obtained by rotating the first through $\pi$ about the origin, give
$$
 \Omega(S)\ge 2\big(\sqrt{(S/2)^2+4\pi^2}-2\pi\big)>S-4\pi .
$$
Indeed each passes through zero and is traversed at unit speed. In polar distance $R$ about its center the metric is $dR^2+\sinh^2 R\,d\phi^2$ by the hyperboloid embedding. Its perimeter and area are $2\pi\sinh R$ and $2\pi(\cosh R-1)$.

Since $x\eta'\le |x|/\sqrt{1+x^2}$, the time spent in any fixed bounded $x$ interval is bounded independently of $S$. Thus both $a,b$ tend to infinity. If one stayed bounded along a subsequence, almost all time would be spent on the other side at magnitude exceeding twice that bound plus one, contradicting the zero mean of $x$.

Closure in (10) gives $-a<-B<b$, so the root identities are
$$
 h-\lambda a=\frac{a-B}{\sqrt{1+a^2}},\qquad
 h+\lambda b=\frac{b+B}{\sqrt{1+b^2}} .
$$
Using $|B|<h$, the second gives $h\le 1+h/b$. The first then gives $\liminf h\ge1$. Hence $h\to1$, $\lambda(a+b)\to0$ and $r\to1$ uniformly on the excursion.

\newpage

## The two factors near the positive turn

Put $F=\sqrt{h^2-B^2}$. Factoring the quartic gives
$$
 \frac{\Delta(bz)}{F^2}=(1+z/t)(1-z)(1-vz-qz^2),\qquad
 \begin{aligned}
 v&=\frac{[2h+(b-a)\lambda]\lambda a b^2}{F^2},\\
 q&=\frac{\lambda^2 ab^3}{F^2}.
 \end{aligned} \tag{14}
$$
In particular $v,q>0$ for large $S$ and $e=1-v-q>0$ by simplicity at $b$. Also $q(1+t)=o(v)$ and, from the linear coefficient,
$$
 B=h\lambda+\frac{F^2}{2b}(1-1/t+v).
$$
Thus $B\to0$, $F\to1$. Write
$$
 H_\pm(z)=F/\sqrt{\Delta(\pm bz)},\qquad
 r_\pm(z)=h\pm\lambda b z ,
$$
on $[0,d_\pm)$, where $d_+=1,d_-=t$. Use the normalized moments
$$
 P_\pm=\int_0^{d_\pm} r_\pm H_\pm\,dz,\qquad
 M_\pm=\int_0^{d_\pm} z r_\pm H_\pm\,dz.
$$
The equations of (10) become
$$
 S/b=(4P_-+2P_+)/F,\qquad M_+=2M_-,\qquad Z_+=2Z_- , \tag{15}
$$
with
$$
 Z_\pm=\int_0^{d_\pm}
 \frac{z\pm B/b}{z^2+b^{-2}} H_\pm(z)\,dz .
$$

\newpage

We claim
$$
 t\longrightarrow\infty,\quad v\longrightarrow1,\quad
 E=\log(1/e)\asymp t. \tag{16}
$$
All comparison constants below may be taken uniform along any sequence of maximizers under discussion.

First $1+vz-qz^2\ge1$ on $[0,t]$ for large $S$. Thus $M_-\le C_1 t^2$, while restricting $M_+$ to $[1/4,1/2]$ gives $M_+\ge c_1/\sqrt{1+1/t}$. This bounds $t$ away from zero. It also gives, from (14) and the root identities,
$$
 \lambda a=O(b^{-2}),\quad q(1+t)=O(b^{-2}),\quad
 B=O(b^{-1}),\quad h,F,r=1+O(b^{-2}). \tag{17}
$$

If $t$ stayed bounded on a subsequence then $M_+$ would stay bounded and $e$ could not tend to zero, since
$$
 1-vz-qz^2=(1-z)(1+qz)+ez \tag{18}
$$
gives a logarithmic divergence at $z=1$ in that limit. With $t$ in a compact positive interval and $e$ bounded below we have $Z_\pm=\log b+O(1)$. Indeed near zero $H_\pm=1+O(z)$ uniformly, the $B/b$ term contributes $O(1/b)$, and away from zero the endpoint singularities have uniformly bounded integrals. This contradicts (15).

Now $t\to\infty$ and $M_-\ge c_2 t$ by restricting to $t/4\le z\le t/2$ in (14). Hence $e\to0$ and $v\to1$. Consequently $H_-$ is comparable to $(1-z/t)^{-1/2}/(1+z)$ and $M_-\asymp t$. By (18), $M_+\asymp 1+E$, proving (16).


\newpage

# 7. Reduced equations at large time

Set $L=\log b$, $k=b^{-2}$. We first eliminate the logarithmic singularity at the positive endpoint from the closure and duration equations. Write
$$
 c_b=\frac{1+B/b}{(1+k)r_+(1)},\qquad
 Z_* = Z_+-c_b M_+,\qquad P_* = P_+-M_+ .
$$
We will show that
$$
 \begin{aligned}
 Z_-&=L+o(1),& Z_*&=L+1+o(1),& P_*&=1+o(1),\\
 P_-&=\log(4t)+o(1),&
 M_-&=2t-\log(4t)+o(1).
 \end{aligned} \tag{19}
$$

For the negative side (14) gives
$$
 H_-(z)=\frac{(1-z/t)^{-1/2}}{1+z}
 \left[1+O\left((e+k)\frac{z}{1+z}\right)\right]
$$
by (17). In $Z_-$ the error contributes $O(e+k)$ since the extra factor $z$ removes the singularity at zero and the tail is integrable uniformly. The $B/b$ term contributes $O(1/b)$. We may replace $(1-z/t)^{-1/2}$ by one and extend to infinity with error $O((1+\log t)/t)$, by splitting at $t/2$. Thus the main integral is
$$
 \int_0^\infty\frac{z}{(z^2+k)(1+z)}\,dz
 =\frac{L+\pi/(2b)}{1+k}.
$$
For $P_-$ the main integral is
$$
 R(t)=\int_0^t\frac{dz}{(1+z)\sqrt{1-z/t}}
 =2\sqrt{\frac{t}{t+1}}\operatorname{arsinh}\sqrt{t}
 =\log(4t)+o(1).
$$

\newpage

For $M_-$ the corresponding integral is $2t-R(t)$. Both formulas have relative error $O(e+k)$. We will get $t=O(L)$ before using additive $o(1)$ errors here.

On the positive side $(1-z)H_+(z)$ is bounded and tends to one for $0\le z<1$, giving the claim for $P_*$. In $Z_*$ we may replace $r_+(z)/r_+(1)$ by one since the difference is $O(k(1-z))$. The terms involving $B/b$ then give $o(1)$ since
$$
 \frac{1}{z^2+k}-\frac{z}{1+k}
 =\frac{(1-z)(1+z+z^2+k)}{(z^2+k)(1+k)} .
$$
The remaining expression is
$$
 \int_0^1\frac{z(1+z)}{(z^2+k)(1+k)}(1-z)H_+(z)\,dz .
$$
Replacing $(1-z)H_+$ by one costs $o(1)$ by dominated convergence on $[1/2,1]$ and the bound $1+O((t^{-1}+q+e)z)$ on $[0,1/2]$. The integral with this replacement is $L+1+o(1)$.

Thus $2c_b M_-=2Z_--Z_*=L-1+o(1)$ by (15). This gives $4t\sim L$. Now $(e+k)t=o(1)$ by (16), proving (19) in full. The closure and duration equations yield
$$
 4t=L+2\log(4t)-1+o(1),\qquad
 S/b=8t+2+o(1). \tag{20}
$$
In particular $L\sim\log S$, $\log b=\log S-\log\log S-\log 2+o(1)$, and
$$
 \frac{S}{2b}=\log S+\log\log S-\log 2+o(1). \tag{21}
$$

\newpage

## The positive moment

For later use (14) and (18) give
$$
 M_+= E-\frac{E}{2t}+\log 4-1+o(1). \tag{22}
$$
Indeed, set $u=1-z$. The expression $(1-z)(1+qz)+ez$ differs from $u+e$ by a relative $O(q+e)$. Replacing it by $u+e$ and replacing $r_+$ by one therefore costs $O((k+e)(1+E))=o(1)$. Subtract the endpoint numerator $1/\sqrt{1+1/t}$ from $z/\sqrt{1+z/t}$. The remainder is $O(u)$ and its integral against $[u(u+e)]^{-1/2}$ tends to $-1$. The constant term gives
$$
 \frac{2\operatorname{arsinh}(1/\sqrt e)}{\sqrt{1+1/t}}
 = E-\frac{E}{2t}+\log4+o(1),
$$
as $E\asymp t$. From $M_+=2M_-=L-1+o(1)$ we conclude
$$
 E=L+2-\log4+o(1). \tag{23}
$$
In particular the positive turn remains simple at every finite duration but approaches a second root in the rescaled polynomial (14).


\newpage

# 8. Uniqueness for sufficiently large $S$

We strengthen the localization above to uniqueness using uniform derivative bounds. The following argument concerns the three real equations (15) near every possible maximizing triple. It does not require estimates on derivatives of a selected maximizer.

## Local coordinates

Take $(L,t,E)$ as variables. For large $S$ every maximizing triple has these coordinates within $o(1)$ of
$$
 L_0=\log S-\log\log S-\log 2,\qquad
 t_0=\tfrac14(\log S+\log\log S-\log 2-1),\qquad
 E_0=L_0+2-\log4 .
$$
This follows from (20), (21) and (23). Set
$$
 s=1/t,\quad p=ab^2\lambda,\quad m=bB,\qquad
 k=\exp(-2L),\quad e=\exp(-E).
$$
By (14), (16) and (17), $(p,m)\to(1/2,1)$. The two formulas for $h$ are
$$
 h=\frac{1+km}{\sqrt{1+k}}-skp
 =\frac{1-skm}{\sqrt{1+s^2k}}+kp .
$$
Divide the difference of these last expressions by $k$ and set it equal to zero. This is analytic at $k=0$, with value $(1+s)(m-(1-s)/2-p)$ there. The other equation is
$$
 1-e=v+q,\qquad
 v=\frac{[2h+(s-1)kp]p}{h^2-km^2},\qquad
 q=\frac{skp^2}{h^2-km^2}.
$$
At $s=k=e=0$ this equation gives $2p=1$. Hence the system has an invertible Jacobian in $(p,m)$ at the limiting data. It defines $p,m$ uniquely and analytically near those data, including for complex $(s,k,e)$.

\newpage

## Uniform estimates in a neighborhood

We detail why (19) and (22) hold with $o(1)$ remainders having first derivatives $o(1)$ on a fixed small real box about $(L_0,t_0,E_0)$. Work first in a complex polydisk of fixed radius $1/10$ about this center. Use the analytic parameters just constructed. For the negative integrals take the ray $z=tu$, $0\le u\le1$. The positive integrals keep their real segment. Square roots are continued from the positive choices. The small quantities $k,e$ stay in sectors of half-angle $1/5$ about the positive real axis, and $\arg t=o(1)$. In particular
$$
 |z^2+k|\gtrsim |z|^2+|k|,\qquad
 |(1-z)(1+qz)+ez|\gtrsim (1-z)+|e|
 \quad (0\le z\le1)
$$
where the first bound also holds on the negative-side ray. The remaining factors besides those estimated above are bounded away from zero after removing $1-u$ on that ray and $1-z$ on the positive interval, since $1+vz-qz^2=(1+z)(1+O(|e|+|k|))$ for $z=tu$. These estimates give holomorphic integrals, locally dominated at fixed $S$ by integrable inverse square roots at the ends.

For clarity, the real estimates in Section 7 extend as follows.

* Along the ray, $|1+z|\gtrsim1+|z|$. The relative error in $H_-$ is bounded by a constant times $(|e|+|k|)|z|/(1+|z|)$. The integral $R(t)$ continues by its closed form. The infinite integral for $Z_-$ can be rotated to the positive real ray by contour deformation since the enclosed sector contains no poles and the tail decays quadratically. The split at $u=1/2$ gives the same error bound using $|t|$.

\newpage

* On the positive side $(1-z)H_+$ remains bounded with the same expansion at zero in absolute-value estimates. On every closed subinterval away from one it converges uniformly to one. The estimates for $Z_*,P_*$ thus apply uniformly. For (22), the endpoint subtraction still leaves a numerator bounded by a constant times $1-z$. The elementary integral of $[u(u+e)]^{-1/2}$ continues with logarithm $\log(1/e)=E$ on this sector.

All these estimates are uniform since $|E|,|L|,|t|$ grow proportionally on the polydisk, and $(|k|+|e|)|t|\to0$. Cauchy's estimates on the concentric polydisk of half the radius now give the claimed derivative control.

## The Jacobian

In the real box use the three residuals
$$
 \begin{aligned}
 R_1&=Z_*+2c_bM_- -2Z_-,\\
 R_2&=\log[(4P_-+2P_*+4M_-)/F]+L-\log S,\\
 R_3&=M_+-2M_- .
 \end{aligned}
$$
These vanish simultaneously exactly when (15) holds. Their leading expressions with errors $o(1)$ in value and first derivatives are
$$
 \begin{aligned}
 &4t-2\log(4t)-L+1,\\
 &\log(8t+2)+L-\log S,\\
 &E-E/(2t)+\log4-1-4t+2\log(4t).
 \end{aligned}
$$
Here $c_b,F=1+O(|k|)$ on the polydisk. The Jacobian in $(L,t,E)$ converges uniformly to the matrix with rows $(-1,4,0),(1,0,0),(0,-4,1)$. It is invertible, as is any average of the Jacobians along a segment in this box for sufficiently large $S$, by uniform closeness. Integrating along a segment between two zeros therefore forces equality. Since every maximizing triple is in the box and the coordinate recovery is unique, this proves uniqueness for sufficiently long trips.


\newpage

# 9. Asymptotic rotation

Write $g(x)=1/(1+x^2)$. By closure, ${\cal I}(xg)=-B{\cal I}(g)$. Equations (10) and (11) give exactly
$$
 S-\Omega(S)=(1-1/h)S+(\lambda/h){\cal I}(x)
                  +(1+B^2){\cal I}(g). \tag{24}
$$
Since ${\cal I}(x)=-(\lambda/h){\cal I}(x^2)$, the middle term is $O(S b^{-4})=o(1/b)$ by (17) and (20). The local coordinates of Section 8 yield
$$
 p=1/2+O(k+e),\quad m=1-1/(2t)+O(k+e),\qquad
 h=1+k\left[\tfrac12-1/t+O(k+e)\right].
$$
Indeed these are the values of $p,m$ at $k=e=0$ for any small $s$, followed by the expansion of the positive-turn formula for $h$. Thus
$$
 (1-1/h)S=(4t-7+o(1))/b.
$$

We need one extra order in the integral of $g$. Put
$$
 G_\pm=\int_0^{d_\pm}\frac{H_\pm(z)}{z^2+k}\,dz,\qquad
 {\cal I}(g)=\frac{4G_-+2G_+}{bF}.
$$
For the negative side the relative error estimate in Section 7 with its factor $z/(1+z)$ costs $O((k+e)(1+L))=o(1)$ here. Replace $(1-z/t)^{-1/2}$ by $1+z/(2t)$ and extend to infinity. Up to $t/2$ the integrated error is $O(\log(2t)/t^2)$ from the quadratic remainder, and the tails are $O(1/t^2)$. Using $1/(1+z)=1-z/(1+z)$ and the integral for $Z_-$ gives
$$
 G_-=\pi b/2-L+L/(2t)+o(1).
$$

\newpage

For the positive side subtract an exact multiple of the positive moment. As in Section 7 we may replace $r_+(z)/r_+(1)$ by one in this subtraction with error $O(k)$. This gives
$$
 G_+-\frac{M_+}{(1+k)r_+(1)}
 =\int_0^1\frac{1+z+z^2+k}{(z^2+k)(1+k)}
             (1-z)H_+(z)\,dz+o(1).
$$
Here $(1-z)H_+(z)$ can be replaced by $1-z/(2t)$ with integrated error $o(1)$. On $[0,1/2]$ the pointwise error is $O(z^2/t^2+(q+e)z)$ by (14) and (18). On the remaining interval bounded convergence applies. The rational factor alone integrates to
$$
 \frac{b\arctan b+\tfrac12\log((1+k)/k)+1}{1+k}
 =\pi b/2+L+o(1).
$$
The constant $-1$ from truncating the arctangent cancels the last $+1$. Multiplying the rational factor by $z$ gives integral $L+O(1)$. Since $M_+=L-1+o(1)$,
$$
 G_+=\pi b/2+L-L/(2t)+L-1+o(1).
$$
Hence $4G_-+2G_+=3\pi b+L/t-2+o(1)=3\pi b+2+o(1)$. In (24) this gives
$$
 S-\Omega(S)=3\pi+\frac{4t-5+o(1)}{b}
            =3\pi+\frac{2}{S}\left(\frac{S}{2b}-3+o(1)\right)^2 .
$$
The last equality uses $S/(2b)=4t+1+o(1)$ and $t\to\infty$. Substitution of (21) gives the expansion stated at the outset.

The two uniqueness arguments leave the intermediate durations open. In particular, a change of maximizing branch at some finite duration is not ruled out by the endpoint asymptotics.


\newpage

# 10. Checks and context

## A scalar check for Section 5

At fixed upper endpoint $\beta=\beta(z)$ let
$$
 w=\sqrt{\frac{(1-\lambda)(1+z)}{(1+\lambda)(1-z)}} .
$$
The half-angle substitution gives
$$
 \int_\pi^\beta\frac{d\theta}{1+\lambda\cos\theta}
 =\frac{\pi+2\arctan w}{\sqrt{1-\lambda^2}} .
$$
The negative derivative in $\lambda$ at fixed $z$ is (12). Substituting $z=\lambda/2$ afterwards gives the formula in the interval check. A separate direct integration evaluates (12) without this substitution of the half-angle expression.

## Large excursions

For a numerical diagnostic set $L=\log b$ and fit $t,E$ to the two return equations. Evaluate the unfactored polynomial of Section 3 at high precision in (10) and (11), writing $D=S-{\cal A}$. Rounded results follow.
$$
\begin{array}{r|rrrr}
 L&S/b-8t&4t-L-2\log(4t)& E-L& b(D-3\pi)-4t\\\hline
 8&1.859&-0.781&0.331&-6.008\\
 16&1.914&-0.869&0.441&-5.592\\
 32&1.950&-0.925&0.515&-5.332\\
 64&1.973&-0.959&0.559&-5.180\\\hline
 \text{limit for maxima}&2&-1&2-\log4&-5
\end{array}
$$
The finite rows check the calculations on candidate branches. No optimality claim for those rows is required or certified.

## Related work

S. Ben-Menahem, [The Thomas precession and velocity-space curvature](https://doi.org/10.1063/1.527132), J. Math. Phys. 27 (1986), 1284–1286, gives the parallel transport and planar area interpretation. G. Beyerle, [Visualization of Thomas-Wigner rotations](https://arxiv.org/abs/1706.02755) (2017), Sections 2 and 4, studies spatial return at rest using a sequence of boosts of equal proper duration and acceleration magnitude. We optimize over the full absolutely continuous class in (1).
