# Rainbow angles without order labels

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)

19 December 2026 UTC. Equal problem proposers. New question and proofs for review.

**Question.** In geometrical optics, the rainbow rays are stationary points of the deflection function. If we receive just their unsigned angles for the first $N$ internal reflection orders, does angular accuracy $N^{-1-\epsilon}$ suffice for consistent recovery of the radial index profile, for every fixed $\epsilon>0$? We know the list is complete and count coincidences with multiplicity. We do not know which angle came from which order.

Here we study a specific class of analytic profiles close to a homogeneous sphere of refractive index $4/3$. The inverse question concerns data increasingly fine compared with the $1/N$ angular spacing scale. The spacing is not assumed to be uniform.

**Results proposed for review.**

- With order labels, the largest profile ambiguity for *exact* agreement through $N$ orders is $2^{-N+o(N)}$, even with the angles folded into $[0,\pi]$.
- Without labels, two fixed distinct profiles have bottleneck distances $O(\log N/N)$ for all $N\ge2$. Thus every fixed power $N^{-\beta}$ with $\beta<1$ is insufficient.
- For a fixed known rational limiting rotation number, the unlabeled data suffice for consistency at any vanishing tolerance. This restricted result is not uniform over rotation numbers.

![Two profiles from section 5 and the largest angular gap with and without labels. The sorted comparison uses the same folded angles as the labeled one. These plots illustrate a fixed pair, not the worst-case ambiguity.](orders.png){width=97%}

Only the ray positions are used. This ideal inverse problem presumes order coverage, not an experimental claim about resolving arbitrarily faint high orders. Neither intensity, polarization, time of flight nor the full deflection curve is supplied.

\newpage

## 1. Profile class and ray integral

Take unit radius, exterior index 1, surface index $4/3$ and $A=16/9$. Define the optical radius $q=r n(r)$, $s=q^2$. Parametrize the physical radius and index by
$$
 r_g(q)=q A^{-1/2}\exp(g(q^2)),\qquad n_g(r_g(q))=\sqrt A\exp(-g(q^2)),
                  \quad 0\le q\le\sqrt A .
$$
The function $g$ is holomorphic on $|s-1|<2$, real on $[0,A]$, with $g(A)=0$ and $|g'|\le10^{-3}$ throughout the disk. Thus $1+2s g'(s)>0$ on the real interval. The sphere is transparent and isotropic; every admitted ray with nonzero impact parameter has just one radial turning value. These assumptions exclude complications such as multiple competing primary bows in other profiles [1,2].

Write $i$ for the angle of incidence, $t=\pi/2-i$ and $b=\cos t$. Bouguer's invariant gives the angular turn from boundary to closest approach:
$$
 T_g(t)=\int_{r_g(b)}^1\frac{b\,dr}{r\sqrt{r^2n_g(r)^2-b^2}}
 =\arccos(b/\sqrt A)+b\sqrt{A-b^2}\,F_g(b^2),                               \tag{1}
$$
$$
                   F_g(x)=2\int_0^1 g'(x+(A-x)v^2)\,dv .
$$
Indeed $d\log r=dq/q+g'(s)\,ds$. Endpoint values use limits. The transform $F_g$ is holomorphic on the same disk by convexity and has modulus at most $0.002$. It obeys
$$
 g(x)=-\frac1\pi\int_x^A\sqrt{\frac{A-y}{y-x}}F_g(y)\,dy,\qquad 0\le x<A .     \tag{2}
$$
To see this, write $\sqrt{A-y}F_g(y)=\int_y^A g'(s)(s-y)^{-1/2}\,ds$ and interchange integrations. The inner beta integral is $\pi$. Formula (2) also produces a polynomial $g$ for any polynomial $F$: the forward map on $g'$ multiplies $(A-x)^j$ by the positive beta integral $\int_0^1 (1-u)^j u^{-1/2}\,du$, so is onto in each degree.

For $p-1$ internal reflections the signed deviation is $2pT_g(t)-2t$, by adding the internal turns and the two boundary contributions [1, equations (1), (3)–(4), (7)–(10)]. The primary corresponds to $p=2$. We observe its stationary value after folding, not the internal turning angle itself.

\newpage

## 2. The high-order sequence

For real $p\ge2$ define
$$
 Y_g(p)=\min_{0\le t\le\pi/2}(2pT_g(t)-2t),\qquad
 \theta_g(p)=\arccos(\cos Y_g(p)).                                          \tag{3}
$$
Only integer orders are observations. There is a unique minimizing $t_g(p)$, the only stationary point. Here are details of the uniform estimates.

With $g=0$ the first and second derivatives of $T$ are
$$
 \frac{\sin t}{\sqrt{A-\cos^2 t}},\qquad
 \frac{(A-1)\cos t}{(A-\cos^2 t)^{3/2}} .
$$
The second exceeds $0.37$ up to $\pi/4$, and the first exceeds $0.62$ from $\pi/4$ onwards. Cauchy's estimates on $0\le x\le1$ give $|F'|\le0.002$, $|F''|\le0.004$. In (1), $x=\cos^2 t$ has first two derivatives bounded by 1 and 2, and $\sqrt{A-x}$ has first two $t$-derivatives bounded by $0.57$ and $1.51$. By the product rule the added term changes the first derivative by less than $0.007$ and the second by less than $0.03$. Since $T'(0)=0$, precisely one point satisfies $T'(t)=1/p$. It lies before $\pi/4$ and decreases strictly with $p$.

Put $\lambda_g=2T_g(0)$ and $E_g(p)=Y_g(p)-\lambda_g p$. Uniformly,
$$
 \begin{aligned}
 t_g(p)&\asymp 1/p,\qquad 1-\cos^2(t_g(p))=O(p^{-2}),\\
 E_g(p)&=-1/(T_g''(0)p)+O(p^{-3}),\qquad
 E_g'(p)=2(T_g(t_g(p))-T_g(0))>0,\\
 E_g''(p)&=-2/(p^3 T_g''(t_g(p)))<0,\qquad
 \left(Y_g(p)/p\right)'=2t_g(p)/p^2 .
 \end{aligned}                                                              \tag{4}
$$
The expansion follows by even analyticity at zero and stationary substitution. Cauchy estimates in a fixed complex neighborhood of zero give uniform Taylor bounds. For each fixed profile $E_g$ is analytic in $1/p$ near zero with only odd powers by the analytic inverse function theorem. In particular $E_g$ approaches zero from below. The rotation number $\omega_g=\lambda_g/(2\pi)$ lies between $0.229$ and $0.231$.

For $p=2,\ldots,N+1$ let $d_N$ be the maximum difference of the two **sorted** lists of $\theta$ values, in absolute value. This is the minimum maximum discrepancy over permutations by uncrossing any inverted pair. The question is whether the supremum of $\|n_g-n_h\|_\infty$ over $d_N\le N^{-1-\epsilon}$ tends to zero.

\newpage

## 3. Exact labeled data: upper bound

Let $D_N$ be the worst uniform physical index difference under **same-order** exact agreement in (3) for $p=2,\ldots,N+1$. We show
$$
                               \lim D_N^{1/N}=1/2 .                           \tag{5}
$$

**Unfolding.** At each order either $Y_g-Y_h$ or $Y_g+Y_h$ lies in $2\pi\mathbb Z$. The latter can happen at only $O(\log N)$ orders, uniformly. In fact on $[P,2P]$, $(Y_g+Y_h)/(2\pi)$ is strictly concave with absolute second derivative $\le C/P^3$ by (4). On a subinterval of length $\xi P$, the triangle from any three graph points has area at most $C'\xi^3$, by linear interpolation through the outer points. Choose fixed $\xi$ making this less than $1/2$. Three integer lattice points would have to be collinear by the integer determinant, contradicting strict concavity. A bounded number of subintervals covers the dyadic range.

Hence some consecutive pair in the upper half has $Y_g-Y_h\in2\pi\mathbb Z$ at both orders. The difference of these two multiples equals $\lambda_g-\lambda_h+O(N^{-2})$ by (4). The rotation interval forces that multiple to be zero; hence $|\lambda_g-\lambda_h|=O(N^{-2})$. It follows that apart from $O(\log N)$ orders (also discarding any bounded initial range needed), $Y_g=Y_h$ exactly: at large $p\le N+1$ the difference has modulus bounded by $O(1/N)+O(1/p)$.

**Zeros in the optical coordinate.** Between each consecutive pair of these unfolded matches apply Rolle's theorem to $(Y_g-Y_h)/p$. By (4) the two stationary $t$ values coincide at an intermediate real $p$. There $T_g'=T_h'$. Writing $F=F_g-F_h$, the bounded-on-subdisks holomorphic function
$$
                     B(x)=(A-2x)F(x)+2x(A-x)F'(x)
$$
therefore vanishes at the corresponding $x=\cos^2 t$ by (1). The zeros are distinct by strict monotonicity. There are at least $N-O(\log N)$ of them, with $\sum |1-x_j|=O(1)$ by (4) and the ordering of the disjoint intervals. This step does not suppose the impact parameters are known.

\newpage

## 4. Analytic continuation and matching ambiguity

Fix $1<\rho<2$. On $|x-1|\le\rho$ the bound on $B$ is uniform in the profiles by the derivative estimates. Divide by the disk Blaschke factors for the preceding zeros and use the maximum modulus principle. For $x\in[0,A]$, $w=(x-1)/\rho$, $w_j=(x_j-1)/\rho$,
$$
 \prod_j\left|\frac{w-w_j}{1-\bar w_j w}\right|
 \le \rho^{-\#\{j\}}\exp(C_\rho\textstyle\sum_j|1-x_j|).
$$
Indeed $|w|\le1/\rho$ and $|w_j|<1/\rho$. Thus $\|B\|_{[0,A]}\le C_\rho'\rho^{-N+O(\log N)}$. The derivative in $b$ of $b\sqrt{A-b^2}F(b^2)$ is $B(b^2)/\sqrt{A-b^2}$. Integrating from the nearer endpoint gives $\|F\|_{[0,A]}\le C\|B\|_{[0,A]}$. This calculation beyond $b=1$ uses analytic continuation, not extra measured rays.

Equation (2) bounds $\|g-h\|_{[0,A]}$ by $C\|F\|_{[0,A]}$. At a fixed positive physical radius the log-radius map $\tfrac12\log(s/A)+g(s)$ has derivative at least $1/(2A)-0.001$, hence the two inverse values of $s$ differ by at most $C\|g-h\|$. The index formula, also at zero by continuity, gives the same bound for the physical error. Letting $\rho\uparrow2$ proves the upper half of (5).

**Lower construction.** Use the homogeneous profile as reference. Its squared impacts are $u_p=1-(A-1)/(p^2-1)$. Vary one root $r_p$ in each interval $[u_p-d,u_p+d]$, $d=0.01(N+1)^{-3}$, and prescribe
$$
             F(x)=\lambda_N\prod_{p=2}^{N+1}(r_p-x)/2^{N},
 \qquad \lambda_N=c_0(N+1)^{-5}.                                            \tag{6}
$$
Here the divisor $2^N$ applies once to the entire product. The intervals are disjoint with gaps exceeding $2d$ by the explicit $u_p$. By (2) take the polynomial $g$ with transform $F$. Each normalized factor on the disk is bounded by $1+|1-r_p|/2$, whose product is uniformly bounded. Differentiating the product costs at most $O(N)$. In (2) substitute $y=x+(A-x)v$ to see $\|g'\|_{\rm disk}=O(N\lambda_N)$. Take the fixed positive $c_0$ sufficiently small.

\newpage

## 5. Completing (5); what sorting can hide

By the derivative bounds of section 2, the change in each minimizing $t$ from the reference is $O(N\lambda_N)$, by a uniform bound for the perturbation of $T'$ and the lower bound for $T''$. The corresponding change in squared impact is less than $d/2$ by decreasing $c_0$ further. On the two faces $r_p=u_p\pm d$, the change in the objective at both the original and new minimizers has the same strict sign, reversed between faces: only the $p$th factor in (6) changes its sign there. Indeed the other roots remain outside this impact interval in fixed order. The change in the **minimum** lies between the changes at those two minimizers. After one fixed sign choice per component, Poincaré–Miranda applied to the continuous changes in the $N$ minima gives a simultaneous zero.

For all such choices, $\prod r_p$ is bounded below by a positive constant since $r_p>0.7$ and $\sum(1-r_p)=O(1)$. On $0\le x\le 1/(4N)$ the product of the $(r_p-x)$ is still bounded below uniformly. The integrand in (2) at zero has one sign up to the first root. On the rest, $x\ge0.7$, all but a fixed number of factors $|r_p-x|$ are bounded by $0.9$ since $A-1<0.8$. Thus the initial contribution dominates:
$$
 |g(0)|\ge c\,\lambda_N\,2^{-N}/\sqrt N
$$
for large $N$. This gives a physical index difference of the same lower order at the center and proves (5).

**A fixed pair with very similar sorted lists.** Let $\omega=[0;4,2,1,7,1,1,1,\ldots]$ be a simple continued fraction with a constant tail of ones. Set
$$
 H=\frac{\pi\omega-\arccos(3/4)}{2\sqrt{A-1}},\quad
 D=(A+2)/3,\quad g_\pm(s)=(s-A)\left[H\pm 0.0004\left((s+A)/2-D\right)\right].
$$
Then $|H|<0.000007$ (for instance bracket $\arccos(3/4)$ between $0.72273424$ and $0.72273426$ by Taylor's formula). On the disk $|g_\pm'|\le|H|+0.0004(2+|D-1|)<0.001$. The transforms satisfy $F_\pm(x)=2H\pm(4/3)0.0004(x-1)$, hence both rotation numbers equal $\omega$. Their center indices differ by more than $0.0007$.

\newpage

## 6. Loss of labels

**Obstruction at coarser resolution.** On the circle measured in turns, each normalized signed value $Y(p)/(2\pi)$ for the preceding pair differs from $p\omega$ by $O(1/p)$. For a rotation with bounded partial quotients the first $N$ points have interval counting error $O(\log N)$, and in any block of length $P$ distinct points are separated by at least $c/P$.

For completeness, a consecutive block of a convergent denominator $q$ is within $1/q$ of a shifted uniform grid after reordering, by comparison to that convergent. Thus its interval count differs from the uniform prediction by a bounded number. Greedy decomposition of $N$ uses boundedly many copies of each denominator since successive ratios are bounded; the denominators grow at least geometrically every two steps. The separation estimate follows also by taking the first convergent denominator $q>2P$, which is $O(P)$, and for an index difference $0<j<P$ comparing $j\omega$ to the rational multiple (distance to an integer at least $1/q$, perturbation below $P/q^2$).

On every dyadic block $P\le p<2P$, the perturbation $O(1/P)$ changes interval membership only within $O(1/P)$ of the two boundaries. Separation limits this to $O(1)$ changes. Summing yields $O(\log N)$ counting error for either list, uniformly over circular intervals. Folding maps the uniform circle to uniform probability on $[0,\pi]$, and each initial angular interval pulls back to a circular arc. Consequently the $j$th sorted angle in either list is $j\pi/N+O(\log N/N)$, including possible ties by using both open and closed intervals. This proves the asserted bound on $d_N$.

**A positive special case.** Restrict both profiles to any one *fixed known rational* $\omega_g=\omega_h=a/q$ in lowest terms. Then for every $\delta_N\downarrow0$ the worst-case uniform profile error subject to $d_N\le\delta_N$ tends to zero.

Indeed the profiles form a compact family for local uniform convergence on the open disk, by normality and the constraints, which are closed under such convergence. The physical indices converge uniformly by section 4. If the assertion fails, pass to two limiting profiles with distinct indices. For both sequences, all high orders lie uniformly close to the finite set of folded angles of $2\pi j/q$ by (4). On closed intervals separated from this set there are only boundedly many possible order indices, independent of $N$. Thus the two infinite limiting lists agree with multiplicity away from the finite set: test by continuous functions supported there, using uniform continuity and the matching tolerance.

\newpage

## 7. Recovering the phase of a rational tail

Choose a residue giving an unfolded limiting angle $\theta_0\in(0,\pi)$ modulo $2\pi$; such a residue exists by section 2. On the immediate **left** of $\theta_0$, only that residue contributes for all sufficiently large $p$. Indeed $E<0$, so the opposite residue approaches from the right. Shrink the interval to exclude the finitely many extraneous angles, ignoring any exactly at the endpoint. Each remaining list consists of a strictly increasing tail indexed by a single arithmetic progression. Equality of the lists gives
$$
                       E_g(p)=E_h(p+kq)
$$
on that progression for some fixed integer $k$. The leading coefficients of $1/p$ must agree, and the coefficient of $1/p^2$ forces $k=0$, by (4) and the nonzero leading coefficient. Thus there are infinitely many unfolded same-order matches. The Rolle argument of section 3 gives zeros of $B$ accumulating at the interior point $x=1$, forcing $B=0$ identically. Equations (1)–(2) then give $g=h$, the required contradiction.

The restriction to one fixed rational number is essential **to this argument**. It provides neither a bound uniform in its denominator nor a proof for arbitrary common or distinct irrational rotations. The sorted-list obstruction is too coarse to resolve $N^{-1-\epsilon}$ errors. Our question concerns pairs that may themselves depend on $N$.

**Checks and scope.** The symbolic script constructs a different polynomial profile by placing **double** zeros of $F$ at the first four reference squared impacts. This preserves the stationary positions as well as the values, giving an elementary finite ambiguity check. The proof of the sharper exponential lower bound instead moves simple zeros and uses a simultaneous sign argument. A separate calculation checks (1) by setting $q=b\sec v$: the direct integrand in the new variable is $1+2q^2 g'(q^2)$. The bounds above are analytic and do not rely on the plotted order count.

**References**

[1] J. A. Adam, [“Rainbows” in Homogeneous and Radially Inhomogeneous Spheres: Connections with Ray, Wave, and Potential Scattering Theory](https://doi.org/10.1007/978-1-4614-6345-0_3), 2013, [preprint](https://arxiv.org/abs/1405.3545v1), sections 2.1–2.2 and the inverse problem discussion on p. 6.

[2] J. A. Adam and P. Laven, [Rainbows from inhomogeneous transparent spheres: a ray-theoretic approach](https://doi.org/10.1364/AO.46.000922), Applied Optics 46 (2007).

[3] P. Massoli, [Rainbow refractometry applied to radially inhomogeneous spheres: the critical case of evaporating droplets](https://doi.org/10.1364/AO.37.003227), Applied Optics 37 (1998).
