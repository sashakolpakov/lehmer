# Every compatible order point and ideal class at a fixed binary cardinality

Let $\alpha$ be a nontorsion algebraic unit with a conjugate on the unit circle. Write $H=\ln M(\alpha)$. Suppose either $\alpha$ is a Salem number below $2^{1/4}$ or

~~~math
              H\le 1/200 .
~~~

Write $O=\mathbb Z[\alpha]$, $P$ for the minimal polynomial and $s$ for the number of conjugates on the unit circle, counting both members of every complex pair. Constants and starting widths in this note may depend on $\alpha$. There is no restriction on the number of expanding conjugates.

**Theorem.** Put $h_n=\frac12\sum_{i=0}^{n-1}\alpha^i$. For some $c>0$, every sufficiently large $n$ and every integer $k$ with $|k-n/2|\le cn$, the following hold.

1. Every $z\in O$ with $z-k\in(\alpha-1)O$ occurs as a sum of exactly $k$ distinct powers from $1,\alpha,\ldots,\alpha^{n-1}$ provided at every embedding $\sigma$ one has

~~~math
       |\sigma(z-h_n)|\le c
       \begin{cases}
           |\sigma\alpha|^n,& |\sigma\alpha|>1,
           \\ n,& |\sigma\alpha|=1,
           \\ 1,& |\sigma\alpha|<1.
       \end{cases}                                                     \tag{1}
~~~

2. For every finite-index ideal $I$ of index $D$, those sums fill **all** of

~~~math
                      k+((\alpha-1)O+I)/I
~~~

in $O/I$ whenever $n^s e^{nH}\ge C D$, with a constant $C$ independent of $I,n,k$. Conversely filling this coset requires $n^s e^{nH}\gg D$.
3. At every prime reduction $\alpha\mapsto x\in\mathbb F_p$ with $x\ne1$, this gives every element of $\mathbb F_p$ at every one of the indicated cardinalities once $n^s e^{nH}\ge Cp$. For instance, the first even width at which sums with exactly half the sites cover the field is

~~~math
                    \frac{\ln p-s\ln\ln p}{H}+O_\alpha(1).
~~~

In particular the number of distinct sums at each such count in the order itself is $\asymp_\alpha n^s e^{nH}$. For the lower bound in this statement use part 2 with $I=mO$ and $m=\lfloor(n^s e^{nH}/C)^{1/\deg P}\rfloor$, since the indicated coset has size at least $m^{\deg P}/|P(1)|$. The upper bound follows by packing as below.

This extends [coverage for a small Salem number](../../research/lehmer-mahler-measure/a-single-binary-window-covers-every-small-salem-reduction-at-the-volume-threshold.md) to several expanding places under the displayed measure hypothesis and keeps the count as an integer coordinate. For the general small-measure case the proof uses [triangular rounding](a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#the-matrix-rounding-theorem) on every second site. The remaining sites correct an error in a fixed finite set. For the Salem case we give a separate approximation argument that includes the count coordinate. Neither argument gives a lower bound for the infimum of the positive log measures.

## A bounded approximation at all embeddings

We first work with a nontorsion unit $\gamma$ having a unit-circle conjugate and $h=\ln M(\gamma)\le1/100$. Use the real embedding space with one complex coordinate for each complex pair. Add one real coordinate for the count, and write $b_i=(\gamma^i,1)$ for the resulting vectors. Negative powers make sense since $\gamma$ is a unit.

We claim that for a centered interval of exponents $[-L,R]$ with $L,R$ tending to infinity and $|L-R|\le3$, the binary sums of the $b_i$ approximate, to bounded absolute error in every coordinate, the box about $\tfrac12\sum b_i$ with radii

~~~math
         c_0|\beta|^R\quad (|\beta|>1),\qquad
         c_0|\beta|^{-L}\quad (|\beta|<1),\qquad
         c_0(L+R+1)\quad (|\beta|=1\text{ or count}).                 \tag{2}
~~~

Here $\beta$ runs through the conjugates of $\gamma$. The error and $c_0>0$ depend only on $\gamma$. We also need the one-sided version on $[0,R]$, approximating just the expanding, unit-circle and count coordinates with $L=0$ in the corresponding radii. It holds as well for $\gamma^{-1}$, whose log measure is the same.

For the one-sided assertion, reverse the order of the coefficients. At the expanding conjugates use $\lambda=\beta^{-1}$, and let $\mu$ run over the inverse unit-circle conjugates and $1$. Include all conjugate pairs in these lists. For $0<r<1$ sufficiently close to one take

~~~math
 A(z)=\prod_\lambda\frac{1-z/\lambda}{1-\bar\lambda z}
         \prod_\mu\frac{1-z/\mu}{1-r z/\mu}
       =\sum_{i\ge0}a_i z^i .
~~~

It has real coefficients, $a_0=1$ and no pole in the closed disk. Its boundary modulus is at most $e^h(2/(1+r))^{s_\gamma+1}$, where $s_\gamma$ counts the unit-circle conjugates. Since $e^{1/50}-1<1/48$, Parseval gives $\sum_{i\ge1}a_i^2<1/48$ for such an $r$.

For any real $|v_i|\le1/32$ on $0\le i\le R$, triangular rounding gives signs $t_i$ with

~~~math
       t_i-v_i=\sum_{j=0}^i a_{i-j}u_j,\qquad |u_j|\le50 .
~~~

For each $\xi$ among the $\lambda,\mu$ the function $A(z)/(1-z/\xi)$ has absolutely summable coefficients since the apparent pole cancels. The degree-$`R`$ coefficient after multiplication by $\sum_{j=0}^R u_j z^j$ therefore gives

~~~math
           \left|\sum_{i=0}^R(t_i-v_i)\xi^{i-R}\right|\le C_\gamma .
~~~

This is a bounded error in the original expanding and unit-circle coordinates, as well as the count. Changing signs to bits halves the errors and adds the midpoint.

We justify the available real input box. Prescribe $\sum_i v_i\lambda^i$ arbitrarily small at each contracting $\lambda$, respecting conjugation. If there are $a$ such points the first $a$ coefficients suffice by Vandermonde, using $|v_i|\le1/64$. To adjust the values at the $\mu$, add the coefficients of $Q(z)B(z)$, where $Q(z)=\prod_\lambda(z-\lambda)$ and $B$ has degree at most $R-\deg Q$. For target values of size at most $\epsilon R+O_\gamma(1)$ the coefficients of $B$ can be taken real of size $O_\gamma(\epsilon+1/R)$. Indeed divide the targets by $Q(\mu)$ and use the evaluation matrix $V=(\mu^i)$ for $B$. The matrix $`VV^*/R`$ tends to the identity by geometric summation. The right inverse $`V^*(VV^*)^{-1}`$ has entries $O_\gamma(1/R)$ and respects conjugation. Multiplication by $Q$ costs a bounded factor. This fits the remaining $1/64$ budget for small enough $\epsilon$. The factors $\xi^{-R}$ recover the asserted radii.

For (2) use $[0,R]$ to target the expanding and oscillating coordinates and the count. Use $[-L,-1]$ to target the contracting coordinates with its oscillating and count offsets zero. The latter interval uses $\gamma^{-1}$ and a fixed shift. Each half contributes only a bounded error at the other half's expanding places, by geometric summation. Decreasing $c_0$ gives (2).

## The same approximation for Salem numbers below the square root of two

Here we prove (2) for a Salem number $1<\gamma<\sqrt2$ without the small-measure assumption. We adapt the [two-sign argument](../../research/lehmer-mahler-measure/many-distinct-binary-sums-at-every-prime-reduction-of-a-salem-number-below-the-square-root-of-two.md#two-real-paths-force-a-decrease) to include a constant coordinate and to center the box at the midpoint. This will give the theorem for Salem numbers $\alpha<2^{1/4}$ by using $\gamma=\alpha^2$.

Let $z=(z_1,\ldots,z_u)$ consist of one member of each unit-circle pair of $\gamma$. Their arguments in turns are independent over the rationals together with one. Indeed an automorphism of the normal closure sending $z_j$ to $\gamma$ sends only its inverse to $\gamma^{-1}$. Taking absolute values in a multiplicative relation isolates the exponent at $j$.

Put $\rho=\gamma^2$. Choose an odd $M$ with $A=\gamma^M$ so large that $\delta_0=(2-\rho)A-1>0$. Choose $k$ with

~~~math
           \rho^k(1-\gamma^{-1})>A,\qquad (k+1)\delta_0>2A .
~~~

Use pairs of signs $b,a$ at positions $2i,2i+M$ in descending order of $i$. The updates for the expanding, neutral and count errors are

~~~math
      y'=\rho y+b+Aa,\qquad
      Z'=UZ+b(1,\ldots,1,1)+a(z^M,1),
      \qquad U=\mathop{\mathrm{diag}}(z_1^2,\ldots,z_u^2,1).
~~~

The last coordinate is real. For either low sign $b$, some high sign $a$ keeps $|y'|\le A$ whenever $|y|\le A$, since $|\rho y+b|\le2A$.

For a real unit direction $w$ in the space of $Z$ put

~~~math
        f_w(t)=\langle w,(t,1)\rangle,\qquad
        g_w(t)=|f_w(z^M t)|-|f_w(t)|,\qquad t\in\mathbb T^u .
~~~

At a step with $j$ steps remaining after it the projection of the two signs on $w$ at the end is $b f_w(t)+a f_w(z^M t)$ with $t=z^{2j}$. The low sign opposite to $f_w(t)$ gives the upper bound $g_w(t)$. We will improve that upper bound by a fixed positive amount on each sufficiently long group of steps.

For any fixed $w$ write $f_w(t)=c+\sum r_i\cos\phi_i$ in shifted angular coordinates with $r_i\ge0$. Consider the $k+1$ high projections $f_w(z^{M-2j}t)$ for $0\le j\le k$.

* If $|c|\ge\sum r_i$, choose $t$ where these projections are all nonzero, necessarily of the same sign. Such points exist since none of the finitely many trigonometric polynomials vanishes identically. All maximizing high signs on these steps would be equal. This is impossible since a constant high sign forces drift of $y$ in its direction by at least $\delta_0$ on every step. Thus one high contribution loses at least twice the smallest absolute high projection, even with all low signs prescribed.
* If $|c|<\sum r_i$, choose $t$ with $f_w(t)=0$ and **at most one** of the high projections zero. To see existence, start all active coordinates at angle $\theta$ with $\cos\theta=-c/\sum r_i$ and $0<\theta<\pi$. With one active coordinate, the cosine takes the specified value at only two angles and the distinct shifts, including zero, give distinct angles. With at least two active coordinates, the level surface $f_w=0$ is smooth near this point. For the shifted projection at exponent $v=M-2j$ to have vanishing tangential derivative there, the values $\sin(\theta+v\arg z_i)$ must agree at all active coordinates. For the first two active coordinates this requires $2\theta+v(\arg z_1+\arg z_2)=\pi$ modulo $2\pi$, relabeling them if needed. The alternative of equal angles is excluded by independence. At most one $v$ can meet this condition. All other projections can be made nonzero at once by a small perturbation on the level surface, since each zero set with nonzero derivative has empty interior locally.

In the second case, try both first low signs and then the same prescribed low signs for the next $k$ steps. Choose any high signs keeping the real state bounded on each path. If both paths took maximizing high signs except possibly at the one exceptional index, their final real states would differ by

~~~math
              2\rho^k |1+\epsilon A\rho^{-j}|
                \ge 2\rho^k(1-\gamma^{-1})>2A
~~~

for some $`\epsilon\in\{0,\pm1\}`$, since $M-2j$ is odd. Thus one path saves at least twice the minimum absolute nonexceptional high projection. The change of the first low sign costs at most $2|f_w(t)|$.

Both arguments give a positive saving on a product neighborhood of the chosen direction and torus point by continuity. Compactness gives finitely many such neighborhoods covering the sphere in their direction coordinates and a common saving $\delta>0$. Every string of $H_0$ successive points under multiplication by $z^{-2}$ meets each of the finitely many torus neighborhoods for sufficiently large fixed $H_0$, by minimality and compactness. We can therefore save $\delta$ on each group of $H_0+k$ steps, using the prescribed low signs elsewhere.

The functions $g_w$ have torus mean zero. Their rotation averages tend uniformly to zero in both $w$ and the starting point by trigonometric polynomial approximation and compactness. Fix a sufficiently large multiple $B$ of $H_0+k$. In each block of $B$ steps choose $w$ along $U^B Z$ for the incoming $Z$, arbitrary at zero. The added vector then has projection at most $-c_1B$ for some $c_1>0$ and norm at most $K=2B\sqrt{u+1}$. Thus

~~~math
             \|Z_{\rm end}\|^2\le\|Z\|^2-2c_1 B\|Z\|+K^2 .
~~~

Above a fixed threshold the norm decreases by at least $c_1 B/2$, and below it the norm stays bounded after one block. Consequently after $N$ steps the final errors are bounded for every initial $|y|\le A$ and $`\|Z\|\le c_1N/4`$, using arbitrary admissible signs on a final incomplete block. Starting from the negative targets scaled by $\rho^{-N}$ and $U^{-N}$ gives the signed approximation on the paired sites.

For a full word of length $m$ take $N=\lfloor(m-M+1)/2\rfloor$. The missing top sites have exponents at least $2N$ and number at most $M$. Give them signs greedily in decreasing order to minimize the absolute running sum at $\gamma$. Its final magnitude is at most the largest missing power, at most $\gamma^{M+2N-1}=\gamma^{-1}A\rho^N$. This leaves a fixed fraction of the paired expanding range for a centered target. The unpaired bottom sites below $M$ have bounded cost. All unpaired sites have bounded neutral and count cost. Changing signs to bits now gives the one-sided midpoint approximation. The inverse unit has the same conjugates, so two halves give (2) as before.

## Every integer correction can be made outside a prescribed interval

Define

~~~math
    O_\gamma=\mathbb Z[\gamma],\qquad
    G_\gamma=\sum_{i\in\mathbb Z}\mathbb Z b_i
       =\{(z,k)\in O_\gamma\times\mathbb Z:
                              z-k\in(\gamma-1)O_\gamma\}.
~~~

The equality follows by writing $z=k+(\gamma-1)Q(\gamma)$. Both $O_\gamma$ and $G_\gamma$ are full lattices in their respective spaces, since $(\gamma-1)O_\gamma$ has finite index. The shift $(z,k)\mapsto(\gamma z,k)$ preserves $G_\gamma$ in both directions.

First ignore the count. Let $F$ be the set of $z\in O_\gamma$ having a finite representation by digits $0,\pm1$ on powers outside $[-I,I]$ for every $I$. Disjoint representation and shifting show that $F$ is an ideal. We show $F\ne0$ by the packing argument in the [Salem covering proof](../../research/lehmer-mahler-measure/a-single-binary-window-covers-every-small-salem-reduction-at-the-volume-threshold.md#which-signed-moves-can-be-placed-arbitrarily-far-out).

A product of intervals and complex disks of product of radii $V$, counted with real dimensions, contains $O_\gamma(1+V)$ order points. Indeed scale by the inverse radii and use the nonzero integer norm of a difference to get separation at least $V^{-1/\deg\gamma}$ in the maximum norm. The one-sided approximation, by comparing volumes of bounded error boxes, gives at least $c_1 e^{mh}m^{s_\gamma}$ binary sums on an interval of length $m$ for large $m$. The same holds after any shift and for the inverse unit.

Fix $I$ and take binary sums independently on $[I+1,M]$ and $[-M,-I-1]$. Counting endpoints in each interval without multiplicity, the number of pairs giving any one sum is at most

~~~math
                        C_1(1+e^{-2Ih}M^{s_\gamma}).
~~~

Indeed their differences in one interval also occur up to sign in the other. At expanding places the negative interval bounds the difference by $O_\gamma(|\beta|^{-I})$, at contracting places the positive one gives $O_\gamma(|\beta|^I)$ and the other coordinates cost $O(M)$. Apply the packing bound. Since $s_\gamma>0$, for all sufficiently large $M$ depending on $I$ the number of distinct pair sums is consequently at least $c_2 e^{2Mh} M^{s_\gamma}$, with $c_2>0$ independent of $I$. They lie in an embedding box of volume $O_\gamma(e^{2Mh}M^{s_\gamma})$ with all sides growing. Partition into cubes of sufficiently large fixed side. Two distinct sums lie in one cube, producing a nonzero difference in a fixed finite set. Some difference recurs for unbounded $I$, proving the claim.

The quotient $O_\gamma/F$ is finite. Powers of the unit are periodic there and generate the additive group, so every class is a binary sum arbitrarily far out by repetition of periods. The remaining error in $F$ can be represented beyond these sites. This proves $F=O_\gamma$.

Now include the count. The one-sided approximation gives at least $c_3 e^{mh}m^{s_\gamma+1}$ distinct pairs of value and count on $m$ sites. Packing without the count gives at most $C_2 e^{mh}m^{s_\gamma}$ distinct values. Thus there is a fixed ternary word with value zero and nonzero count $q$ (the signed coefficient sum). It can be shifted arbitrarily. Let $F'$ be the subgroup of $G_\gamma$ admitting ternary representations outside every prescribed finite set. It contains $(0,q)$. It projects onto all of $O_\gamma$ since for a given value we can first use $F=O_\gamma$, pass to a sequence with fixed count modulo $|q|$, and correct the count to one fixed representative by disjoint shifted copies of this zero-valued word with either sign. Hence $G_\gamma/F'$ is finite. The same periodicity and disjoint correction argument, now with the shift of the $b_i$, proves

~~~math
                                  F'=G_\gamma.                          \tag{3}
~~~

## Passing from bounded errors to exact equality

First suppose $\mathbb Q(\alpha^2)=\mathbb Q(\alpha)$ and set $\gamma=\alpha^2$. In the general small-measure case it has log measure $2H\le1/100$ and a unit-circle conjugate. In the Salem case it is Salem below $\sqrt2$, where the separate approximation argument above applies. Work on the centered interval $[-L,R]$ of length $n$ with $|L-R|\le1$, translating (1) and the target by multiplication by $\alpha^{-L}$. This preserves the count congruence since $\alpha$ acts as one modulo $(\alpha-1)O$. The target pair $y$ belongs to $G_\alpha$. Its deviations from the full midpoint in the expanding and contracting coordinates are at most $c|\beta|^{R+1}$ and $c|\beta|^{-L}$ for conjugates $\beta$ of $\alpha$, and at most $cn$ in the neutral and count coordinates.

The even positions generate $G_\gamma$ over the integers and the odd positions generate

~~~math
                 L_1=\{(\alpha z,k):(z,k)\in G_\gamma\}.
~~~

These are full sublattices of $G_\alpha$, since the fields coincide. Multiplication by $\alpha$ in the first entry is a fixed invertible linear map. Consequently (2) applies separately to both parities with comparable radii and bounded errors. For each parity the two exponent endpoints for $\gamma$ differ in absolute size by at most two. Fix $c$ small enough that twice the target deviations fit in the even approximation box.

There is a fixed finite set $S$ of even positions on which binary choices realize every class of $G_\alpha/L_1$. Indeed the even vectors generate this quotient and recur periodically under the double shift. After rounding the even positions we may replace the bits on $S$ to prescribe the class of their total. This changes the error by a bounded amount $C_S$ in the full embedding space with count.

Let $C_0$ be the error of (2) on the even positions. The possible corrections in $L_1$ of norm at most $C_0+C_S$ form a finite set $T$, using the maximum of coordinate moduli. By (3) choose pairwise disjoint ternary representations of every element of $T$ on the odd positions. On their union prescribe baseline bits zero on positive coefficients and one on negative coefficients. Flipping the bits of any one representation adds its specified correction. The union is fixed before choosing $n$ and the target.

Start the odd positions with (2) at their own midpoint and then impose the baseline bits on this finite union. Their deviation from their midpoint is bounded independently of $n$ and the target. Subtract the resulting odd sum from $y$. At every embedding and in the count coordinate, the even radii grow to infinity, so for all sufficiently large $n$ the remaining target lies in the even approximation box. Approximate it by even bits with error at most $C_0$. Replace the bits on $S$ so the residual belongs to $L_1$. Its norm is at most $C_0+C_S$ and it therefore belongs to $T$. Flip the corresponding odd bits to finish. In particular the error set used to choose the odd baseline is independent of the cost of imposing that baseline.

## When squaring identifies conjugates

A Salem number never has $-\alpha$ among its conjugates. If $\mathbb Q(\alpha^2)\ne\mathbb Q(\alpha)$ then the degree over the smaller field is two, so $P(X)=Q(X^2)$ with $Q$ the minimal polynomial of $\gamma=\alpha^2$. Now $\ln M(\gamma)=H$. The unit-circle condition persists. By induction on degree use the theorem's first assertion for $\gamma$.

The order splits as $O=O_\gamma\oplus\alpha O_\gamma$. Write $z=z_0+\alpha z_1$ and let $n_0,n_1$ be the numbers of even and odd positions. The midpoint splits in the same way into the two midpoints for $\gamma$ at these widths. Evaluating at each pair of roots $\beta,-\beta$ of $P$ and taking the half-sum and the half-difference divided by $\beta$ shows that the two deviations satisfy (1) for $\gamma$ after choosing $c$ sufficiently small. Indeed $|2n_i-n|\le1$ and all embedding factors are fixed.

Reduction at $X=1$ identifies $O/(\alpha-1)O$ and $O_\gamma/(\gamma-1)O_\gamma$ with $\mathbb Z/Q(1)\mathbb Z$, since $P(1)=Q(1)\ne0$. Thus the two component residues add to $k$ in this group. Choose $k_0$ in the residue class of $z_0$ within $|Q(1)|$ of $n_0 k/n$ and take $k_1=k-k_0$. Both are in the respective allowed count ranges for $c$ small enough and $n$ sufficiently large, and both meet the necessary congruence. Combine the two representations on the two parities. This completes the induction.

## Covering the ideal classes

Take any compatible class in $O/I$. Its representatives satisfying the count congruence form a translate of

~~~math
                          J=I\cap(\alpha-1)O .
~~~

This lattice has index between $D$ and $|P(1)|D$ in $O$. Each nonzero $a\in J$ has absolute field norm at least $D$, since $aO\subseteq I$. Scale the embedding coordinates by the reciprocals of the radii in (1), with complex coordinates counted twice. The product of radii is $V=c^{\deg P}e^{nH}n^s$. The scaled lattice has covolume $O_\alpha(D/V)$ and shortest length at least $(D/V)^{1/\deg P}$ by the norm bound. Minkowski's second theorem now bounds its last successive minimum by $C_\alpha(D/V)^{1/\deg P}$. Rounding in the basis of the real space supplied by independent vectors at this scale gives the same order of bound on covering radius, even if the vectors span only a sublattice. At the claimed volume every translated lattice therefore meets (1).

Conversely the compatible coset has at least $D/|P(1)|$ elements. All binary sums have embedding radii bounded by a fixed multiple of the radii in (1), by geometric summation and the trivial bound at unit-circle places. Packing gives $O_\alpha(e^{nH}n^s)$ distinct values and proves necessity. At a prime with $x\ne1$, the count congruence imposes no restriction modulo the kernel of reduction. Solving $nH+s\ln n=\ln p+O_\alpha(1)$ gives the asserted first even width.

## A divisibility consequence

For all sufficiently large $n$, a polynomial of length $n$ with every coefficient in $`\{-1,1\}`$ is divisible by $P$ for some choice of signs if and only if

~~~math
                       \overline P\mid 1+X+\cdots+X^{n-1}
                                     \quad\text{over }\mathbb F_2 .
~~~

Necessity follows by reduction. Conversely this congruence puts $h_n$ in $O$. Choose $k$ within $|P(1)|$ of $n/2$ in the class of $h_n$ modulo $(\alpha-1)O$. Apply (1) to $z=h_n$ and convert the bits to signs. More generally any such $k$ within the theorem's central range works. In particular let $\tau$ be the order of $X$ modulo $(X-1)\overline P$ over $\mathbb F_2$. At every sufficiently large multiple $n$ of $2\tau$ the signs can be balanced. Indeed $h_{n/2}\in O$ and

~~~math
      h_n=(1+\alpha^{n/2})h_{n/2}\equiv 2h_{n/2}
                    \equiv n/2\pmod{(\alpha-1)O}.
~~~

This recovers the [parity obstruction for a Salem number](../2026-12-09/exact-parity-omissions-and-littlewood-multiples-at-a-small-salem-number.md) in the present setting.
