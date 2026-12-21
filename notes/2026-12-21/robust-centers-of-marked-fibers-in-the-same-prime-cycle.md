# Robust centers of marked fibers in the same prime cycle

## A weaker order test

Use the notation of [the two minima in the same prime cycle](the-two-binary-minima-in-the-same-prime-cycle.md#a-comparison-at-the-original-bit-length). Thus $p$ is prime, $n=\lceil\log_2p\rceil$ and eligible $x\in\mathbb F_p^\times$ have order at least $n$. Write $S_x$ for the ordinary subset sums of the first $n$ powers, starting at exponent zero. The three statistics $a(x),s(x),t(x)$ are the negative log collision probability per site, $\ln|S_x|/n$ and the least log covolume per rank in the lattice of integer relations on these powers. Subscripts $p$ denote their separate minima.

**Theorem.** Suppose $t_p\to0$, put $L_p=\ln(1/t_p)$ and assume that some $Q$ with

~~~math
         L_p^8\le Q\le t_p^{-1/2}/16
~~~

has at least $\lceil L_p^6\rceil$ distinct primes $q\in[Q,2Q)$ with

~~~math
                         \mathop{\mathrm{ord}}_q p>240.                 \tag{1}
~~~

Then $s_p\sim a_p\sim t_p$. At every relative $1+o(1)$ minimizer of any one statistic all three are asymptotic to $t_p$. At every such multiplier and for each fixed $C>0$,

~~~math
            \ln |bS_x|=(1+o(1))nt_p,\qquad 1\le b\le t_p^{-C},
                                                                     \tag{2}
~~~

uniformly over integers $b$, where $bS_x$ is the sum of $b$ copies of $S_x$.

In particular at bit length $n$ and with a cutoff $\tau_n\to0$, the number of exceptions to the sufficient condition among primes with $t_p\le\tau_n$ is

~~~math
                  \ll \frac{2^n}n\exp(-c\tau_n^{-1/2})               \tag{3}
~~~

for some absolute $c>0$. This improves the [earlier sufficient condition](the-two-binary-minima-in-the-same-prime-cycle.md#how-many-primes-need-to-be-excluded) by allowing bounded order of $p$ modulo $q$ and using a longer range of strides. For orders between $3$ and $240$ we also get a uniform bound for the number of preimages in each relevant fiber. We do not yet deduce (2) at all exceptional primes.

## Marked fibers before and after reduction

As in the [fixed-prime proof](the-two-binary-minima-in-the-same-prime-cycle.md#which-roots-can-be-used-at-a-fixed-prime) work with $t=t(x)\sim t_p$, the polynomial gcd $G$ of the greatest-rank minimizing lattice at the lifted unit, and

~~~math
           L=\ln(1/t),\qquad D=\deg G,\qquad h=\ln M(G),\qquad
                              Y=n(t-h).
~~~

For monic integral polynomials $P$ with unit constant term let $d_P=\deg P$, $H_P=\ln M(P)$ and $E_P(v)$ be the log volume of their first $v$ coefficient shifts less $vH_P$. Write $E_P=E_P(n)$ and use zero for the constant polynomial one. We have $0<h<t$, $DL\ll Y$ and $E_G=Y+o(Y)$.

Our target is $DL=o(nt)$. Suppose instead $DL\gg nt$ on a subsequence. Then $Y\gg nt$, and for every $P$ of degree at most $D$ with a root in $\mathbb F_p$ of order at least $n$, the fitting shifts at that root give

~~~math
                         E_P\ge n(t-H_P)-o(Y).                       \tag{4}
~~~

Fix a prime of a common splitting field over $p$ and denote reduction there by a bar. Take any prime $q\to\infty$ with $q\le t_p^{-1/2}/8$, so $q^2t\le 1/32$ eventually. For $1\le i\le q$, let $G_i$ put at $y$ the $`i`$th largest multiplicity among the $q$ complex preimages under raising to the power $q$, including zeros. As in [the interleaving and width estimates](a-power-saving-in-the-degree-at-the-minimum-shift-volume.md#keeping-the-cost-of-the-first-powered-layer),

~~~math
  \sum_i d_{G_i}=D,\qquad \sum_i H_{G_i}=qh,\qquad
    \sum_i E_{G_i}(2qn)\le E_G(4q^2n)+Dqh\ll Y.                       \tag{5}
~~~

Here the last upper bound follows from the [width comparison (2)](the-global-minimum-and-collisions-at-small-primes.md#what-a-collision-would-cost) using $DL\ll Y$. We only need a constant in (5).

Call an actual power $y=z^q$ with $G(z)=0$ a marked output if $\bar y\in\mathbb F_p$ has order at least $n$. Write $r$ for the number of distinct preimages of $y$ in the roots of $G$. We have

~~~math
             rnt\le nqh+O(Y)+o(qY),\qquad q-r\gg q,                  \tag{6}
~~~

by applying (4) to the first $r$ layers and using (5) and $Y\gg nt$.

We need a property of each **individual complex fiber**. Label the $q$ preimages of $y$ by $\zeta^i z_0$, $i\in\mathbb F_q$, using a primitive $`q`$th root $\zeta$ and $z_0^q=y$. Reduction gives a bijection from these positions to the preimages of $\bar y$. Frobenius on the reduced preimages acts on the indices by $i\mapsto pi+b$ for some $b$.

We claim that the original multiplicity vector at $y$ is invariant under this permutation, even if different complex outputs reduce to the same $\bar y$. Indeed [the sorting network for the rotations](the-two-binary-minima-in-the-same-prime-cycle.md#when-the-rotated-polynomials-retain-their-common-roots) still commutes with reduction. We have $qD=o(n)$ and its total log resultant budget is at most

~~~math
     q(q-1)\big((n-D)h+E_G(n-D)\big)
         \le (1+o(1))q^2nt\le n/16<\ln p.
~~~

At every complex output reducing to $\bar y$ index the positions by their reduced preimages. The sum $F$ of their multiplicity vectors gives the multiplicities in $\bar G$. Commutation says that the decreasing rearrangement of $F$ equals the sum of the decreasing rearrangements. Any order sorting $F$ thus sorts **each** vector. In fact every prefix sum in that order is maximal for $F$, hence maximal at every summand. Swapping two ties in $F$ shows that each summand is constant on those ties. Frobenius preserves $F$, proving the claim.

Denote by $S\subset\mathbb F_q$ the support of the original multiplicity vector over a marked output, so $|S|=r$. Since $0<r<q$, its mean $u(S)=r^{-1}\sum_{i\in S}i$ is defined in $\mathbb F_q$. It is fixed by the affine Frobenius action. Thus the preimage at this mean reduces to a member of $\mathbb F_p$ of order at least $n$, whether or not it was originally a root of $G$.

## Detecting the same center five times

Fix $J=5$. Let $\mathcal T$ be the affine images $aS+b$ with $a\in\mathbb F_q^\times$ and $b\in\mathbb F_q$. We prove that there exist $T,T'\in\mathcal T$ such that

~~~math
           u(T)\ne u(T'),\qquad |T\triangle T'|<4J .                 \tag{7}
~~~

Suppose otherwise. Comparing $S$ and a nontrivial translate gives $\min(r,q-r)\ge 2J$, so neither an empty nor a full level can qualify in the construction below. For $X\subseteq\mathbb F_q$ and a center $u$ put

~~~math
   d_u^-(X)=\min_{T\in\mathcal T,\ u(T)=u}|T\setminus X|,
   \qquad d_u^+(X)=\min_{T\in\mathcal T,\ u(T)=u}|X\setminus T|.
~~~

Both minima are attained by the same $T$, since they maximize $|X\cap T|$ among sets of size $r$ with the prescribed center.

For a nonnegative vector $f$ on $\mathbb F_q$ use $`X_\lambda=\{i:f(i)>\lambda\}`$. Define the vector $c(f)$ with coordinates

~~~math
  c_{j,u}(f)=\int_0^\infty
     {\bf1}_{\{d_u^-(X_\lambda)\lt j,\ d_u^+(X_\lambda)\lt j\}}\,d\lambda,
                        \qquad 1\le j\le J,\quad u\in\mathbb F_q .
~~~

For integral labels these are nonnegative integers at most $m_f=\max f$. The map commutes with every affine permutation of the indices, acting also on the output centers.

For any one $f$ at most one center occurs among **all** admissible levels and all $j$. Indeed take any two qualifying sets $X\subseteq X'$ in this nested family. For their witnessing templates $T,T'$ we have

~~~math
                |T\setminus T'|
                 \le |T\setminus X|+|X'\setminus T'|\le 2(J-1).
~~~

Since $|T|=|T'|$ the symmetric difference is less than $4J$, forcing equality of centers under our supposition.

Moreover $c$ is positively homogeneous and

~~~math
                   \|c(f)-c(g)\|_2^2\le 2\|f-g\|_2^2 .              \tag{8}
~~~

To check this, fix an order of the coordinates. In this region the map is linear by summing lengths between successive ordered entries. The formulas agree on ties and involve at most one center throughout the region. As a prefix grows by one position, the largest possible intersection with a template of the prescribed center grows by zero or one.
Thus exactly one of the two distances changes, by one, with $d^-$ nonincreasing and $d^+$ nondecreasing. For each $j$ the qualifying prefix sizes form an interval, possibly empty. Its length in the level variable is zero or a difference of two coordinates. Different $j$ use disjoint endpoint coordinates, since a single prefix step can cross only one threshold. This proves (8) on the region and hence globally by subdividing line segments.

We give a useful form of this estimate for comparison of logarithmic energies. Set

~~~math
       R(f)=\sqrt{4\|f\|_2^2-\|c(f)\|_2^2},\qquad
       e_{fg}=c(f)\cdot c(g)+R(f)R(g)-4f\cdot g .
~~~

Then

~~~math
             0\le e_{fg}\le 4q m_fm_g,\qquad e_{ff}=0.               \tag{9}
~~~

For the lower bound normalize both vectors to norm one by homogeneity, omitting the immediate zero case. On this sphere $R\ge\sqrt2$ and $`\|c\|_2\le\sqrt2`$. Subtraction of squares gives $`|R(f)-R(g)|\le\|c(f)-c(g)\|_2`$. Hence the extended vectors $(c,R)$ have squared distance at most $`4\|f-g\|_2^2`$ by (8), and both have norm two. This is the required lower bound. Cauchy–Schwarz gives the upper bound.

### The five integral polynomials

Over any complex output $y'$ of roots of $G$, use $`f(i)=\mathop{\mathrm{mult}}_G(\zeta^i z'_0)`$ with $`(z'_0)^q=y'`$. Give $`\zeta^u z'_0`$ multiplicity $c_{j,u}(f)$ in $B_j$. Each $B_j$ is a monic integer polynomial with unit constant term. The rule is independent of the base preimage by translation equivariance and respects Galois conjugation by dilation equivariance. The selected roots are units since they differ from roots of $G$ by roots of unity.

In each fiber the total multiplicity for one $B_j$ is at most $m_f$, since at most one center qualifies. All preimages of the same output have the same complex modulus, so $d_{B_j}\le D$, $H_{B_j}\le h$. At the marked output defining $S$, all levels $0\le\lambda<1$ qualify at $u(S)$ for every $j$. Thus each $B_j$ has an eligible reduction and

~~~math
                   \sum_{j=1}^J E_{B_j}\ge 5Y-o(Y)                  \tag{10}
~~~

by (4).

### Comparing the angular energies

We show that (9) forces this same sum to be at most $4Y+o(Y)$. We give the details to track errors when $q$ is large.

Use the [split-density comparison (9)–(10)](the-global-minimum-and-collisions-at-small-primes.md#splitting-the-density-with-multiplicities) for $U=G_1(X^q)$ at cap $b=n+D$. Here $d_U\le qD=o(n)$ and $H_U\le qh$. At each root $z$ of $U$ use the label $`f(i)=\mathop{\mathrm{mult}}_G(\zeta^i z)`$. Write $V_f$ for the polynomial on the distinct roots with label $f$, so $U=\prod_f V_f^{m_f}$. These pairwise coprime monic polynomials have algebraic integer coefficients in $\mathbb Q(\zeta)$.

Write $\nu_f,\bar h_f$ for the split density and mean error of $V_f^{m_f}$ divided by $m_f$, and $\bar h_U=\sum m_f\bar h_f$. We use the limiting bounds of the linked proof, first sending the auxiliary splitting error to zero and then removing the common smoothing at each fixed input. For $P=\prod_f V_f^{a_f}$ with $0\le a_f\le m_f$ write $\nu_P=\sum a_f\nu_f$ and $\bar h_P=\sum a_f\bar h_f$. With the pairing of kernel $-\ln|2\sin\pi x|$ on the circle and its seminorm $`\|\cdot\|_V`$,

~~~math
 \begin{aligned}
       \tfrac12\|\nu_P\|_V^2&\le E_P(b-d_P)+d_P\bar h_P+d_P/2,
                       \\ E_P&\le\tfrac12\|\nu_P\|_V^2+n\bar h_P .
 \end{aligned}
~~~

We have $n\bar h_U/q\ll Y/L$. Indeed $\ln((b-d_U)/d_U)\gg L$ and the [saturated interval estimate](../2026-12-19/splitting-a-single-density-to-contract-colliding-powers.md#splitting-the-density-of-a-product) bounds $n\bar h_U$ by $O((E_U(b-d_U)+d_U)/L)$. Splitting shifts by residue modulo $q$ gives $E_U(b-d_U)\le qE_{G_1}(2qn)\ll qY$ by (5).

Take the first density bound for each rotation indexed by $i$ of $G$, using $a_f=f(i)$. Take the second bound for each rotation indexed by $u$ of each $B_j$, using $a_f=c_{j,u}(f)$. Rotations preserve the excess. In every cyclotomic embedding, keeping the labels on their original factors merely permutes rotation indices for these products. Use the average over embeddings. The mean and degree errors after division by $q$ are

~~~math
                O(D+D\bar h_U+Jn\bar h_U/q)=o(Y),
~~~

since $\sum_u c_{j,u}(f)\le m_f$. Therefore

~~~math
 \sum_j E_{B_j}-4 E_G
   \le \frac1{2q}\sum_{f,g}
       (c(f)\cdot c(g)-4 f\cdot g)
                           \langle\nu_f,\nu_g\rangle_V+o(Y)
~~~

in embedding average. Adding the term from $R(f)R(g)$ only increases the right side by positivity of the quadratic form. The resulting coefficients are $e_{fg}$ of (9). For $f\ne g$ the [folded resultant bound](../2026-12-19/splitting-a-single-density-to-contract-colliding-powers.md#estimates-for-subproducts) gives

~~~math
 \langle\nu_f,\nu_g\rangle_V
 \le d_{V_f}(H_{V_g}+\bar h_g)+d_{V_g}(H_{V_f}+\bar h_f)
                         -\ln|\mathop{\mathrm{Res}}(V_f,V_g)|.
~~~

The resultant contributes a nonnegative average log modulus, since it is a nonzero algebraic integer and $e_{fg}$ is fixed in the averaging. The diagonal coefficient is zero. By (9) the whole sum after division by $2q$ is at most

~~~math
                   O(d_U(H_U+\bar h_U))=O(q^2Dt)=o(Y).
~~~

Consequently $\sum_j E_{B_j}\le4E_G+o(Y)=4Y+o(Y)$, contradicting (10). This proves (7).

## Two different centers force short translation periods

Write $a=p\bmod q$. By Frobenius invariance every affine image $T$ of $S$ is invariant under the permutation $x\mapsto ax+(1-a)u(T)$. Suppose $a\ne1$. Composing the permutation for one set in (7) with the inverse for the other gives a nonzero translation $v$. Using invariance of the first set and the triangle inequality for symmetric difference yields

~~~math
                |T\triangle(T+v)|\le 2|T\triangle T'|<40 .
~~~

Conjugating by the first permutation gives this bound for every $a^i v$.

Here is an elementary bound on the number of such translations. Set $s=\min(r,q-r)$ and $`P_d=\{v:|T\triangle(T+v)|\le d\}`$. When $2\le d\le s/2$ put $k=\lfloor s/(2d)\rfloor\ge s/(4d)$. For the smaller side $A$ of $T$ and its complement, $|A\cap(A+v)|\ge3s/4$ for every $v\in kP_d$ by the triangle inequality. These intersections sum to $s^2$ over all translations. Thus $|kP_d|\le4s/3<q$, and Cauchy–Davenport gives

~~~math
                        |P_d|\le 1+\frac{4s}{3k}\le 6d .             \tag{11}
~~~

In particular, if $`\mathop{\mathrm{ord}}_q p>240`$ and $s\ge80$, taking $d=40$ contradicts the distinct translations $a^iv$. If $s<80$, (6) gives $r<80$ eventually. Frobenius has a single fixed point and all other orbits have length $`\mathop{\mathrm{ord}}_q p`$. It follows that $S$ consists just of the fixed point. Hence under (1) **each marked output has exactly one preimage among the roots of $G$, and this preimage reduces into $\mathbb F_p$**.

There is an additional consequence for $`3\le \mathop{\mathrm{ord}}_q p\le240`$. Put $K=1000$. For all large $q$ the $(K+1)^2$ translations $(i+ja)v$, $0\le i,j\le K$, are distinct. Indeed a collision would imply $a=b/c\bmod q$ for fixed nonzero bounded integers along a subsequence of fixed order $l\ge3$. Thus $b^l=c^l$ over the integers, impossible for an element of order at least three. All these translations lie in $P_{80K}$. Since $(K+1)^2>6\cdot80K$, (11) gives $s<160K$ and hence $r<160000$ by (6). This bound does not ensure that the preimages themselves reduce to the prime field.

## The two cuts and the number of exceptions

For (1) choose $m=\lceil L_p^6\rceil$ of the indicated primes. If $z$ is any nontorsion root of $G$ with $\bar z\in\mathbb F_p$, its reduction has order $\gg n/t$ by the [norm bound](the-two-binary-minima-in-the-same-prime-cycle.md#which-roots-can-be-used-at-a-fixed-prime). Thus $z^q$ is a marked output for every selected $q$. Every $w$ among the roots of $G$ satisfying $w^{q'}=z^q$ for selected $q,q'$ reduces to the prime field by the preceding argument at $q'$, and $w$ is nontorsion.

We can now apply the [two cuts at the same prime](the-two-binary-minima-in-the-same-prime-cycle.md#two-cuts-allowing-collisions-at-unmarked-roots). We detail the uniformity for the larger $Q$. The first cut takes the $`k_q`$th powered layer between $\sqrt{K_0}$ and $K_0=\lceil\sqrt{\ln m}\rceil$ by harmonic averaging. It only requires (5), and every marked root survives with all its multiplicity. In the second cut the maximum $q$-adic valuation of the height ratio among marked roots supplies an output seen at no other prime by the closure just proved. Sorting the first powered layers and averaging over $m^{1/8}\le j\le m^{1/4}$ then applies as before. All width comparisons for the powered lists and the pushed densities are by absolute factors, since $4qmn\le8n/t$ eventually. The total sorting corrections are $O(m^2DQt)=o(mY)$ and $mDQ/n=o(1)$. The $1+o(1)$ bounds used on the original divisors at width $n$ and half that width do not require comparing $E_G(n)$ with $E_G(4q^2n)$ to relative error tending to zero. The latter comparison is used only for the bounded sum (5).

Thus [the degree contradiction](the-two-binary-minima-in-the-same-prime-cycle.md#the-degree-contradiction) gives

~~~math
   \min\left\{n/Q,\frac{(1-o(1))mD}{K_0j}\right\}
            \ll\sqrt m\left(D+\frac{nt}{\ln Q}\right).
~~~

Both entries are too large, using $Q\le t_p^{-1/2}/16$ for the first and $m^{1/4}\ln Q/(K_0 L)\to\infty$ for the second since $DL\gg nt$. This proves $DL=o(nt)$. The [projected cube count and comparison of the minima](the-two-binary-minima-in-the-same-prime-cycle.md#binary-counts-and-repeated-sums) now give (2) and all the stated equivalences.

Finally take the largest dyadic $Q\le t_p^{-1/2}/16$. It exceeds $L_p^8$ eventually. By the [degree estimate used in the earlier count](the-two-binary-minima-in-the-same-prime-cycle.md#how-many-primes-need-to-be-excluded), $L_p=O(\ln\ln n)$, so the product of the primes in $[Q,2Q)$ is $2^{o(n)}$. There are $M\asymp Q/\ln Q$ such primes by the prime number theorem. In each invertible residue group at most $\sum_{i\le240}i=O(1)$ residues have order at most $240$, by counting roots of $X^i-1$. Failure of (1) forces at least half the $M$ residues to have such order, since $L_p^6=o(M)$. The Chinese remainder theorem bounds the failing fraction by

~~~math
                  2^M(O(1)/Q)^{M/2}\le \exp(-c_1 Q).
~~~

Apply [Brun–Titchmarsh as in the earlier count](the-two-binary-minima-in-the-same-prime-cycle.md#how-many-primes-need-to-be-excluded) and sum over dyadic $Q\ge\tau_n^{-1/2}/32$ to obtain (3).

The remaining order obstruction includes primes $p$ congruent to $1$ modulo many of the selected strides, for which this Frobenius symmetry gives no nontrivial translation. The argument also leaves open a uniform positive lower bound for the binary rates.
