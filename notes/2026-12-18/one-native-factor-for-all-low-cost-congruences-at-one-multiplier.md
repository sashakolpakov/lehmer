# One native factor for all low-cost congruences at one multiplier

Let $p$ be a sufficiently large prime, $n=\lceil\log_2 p\rceil$ and $x\in\mathbb F_p^\times$ of order at least $n$. Put $\mathfrak m=(p,T-z)$ for an integer lift $z$ of $x$. Call an ideal $I$ of $\mathbb Z[T]$ local here if it contains some power of $\mathfrak m$. This includes the unit ideal. Examples include the kernels for the first $t$ Hasse coefficients modulo $p$, the value at any lift modulo $p^t$, and the full joint reading modulo $\mathfrak m^t$. In every example depth one is the ordinary subset sum at $x$.

For any ideal $I$, including principal ideals $(P^k)$ over the integers, put
~~~math
 B_I(w,u)=\min_{M\subseteq I\cap\mathbb Z[T]_{\lt w}}
           \big((w-\mathop{\mathrm{rank}}M)u+\ln\det M\big)
                \qquad(w\ge1,\quad u>0).
~~~
Use Euclidean covolume, including $\det 0=1$. Write $M_I(w,u)$ for the greatest-rank minimizing lattice. At $u_0=\ln\sqrt2$, $\exp(2B_I(n,u_0))$ is the minimum of the integers $2^{n-h}\det(AA^{\mathsf T})$ on matrices of $h$ independent rows in the kernel. For the uniform binary word the negative logarithm of the largest probability and log support are both [comparable to $B_I(n,u_0)$](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md).

## The result

**Theorem.** Restrict the widths to $1\le w\le n$. There is an absolute $\eta>0$ with the following property. Suppose some proper local ideal and some $w,u$ give $B_I(w,u)\le\eta w$ with a nonzero minimizing lattice. Then there is **one** monic irreducible polynomial $P$ of a nontorsion unit, reducing to zero at $x$, and a choice of nonnegative integer $k(I)$ for every local ideal, with
~~~math
 \begin{aligned}
      k(\mathbb Z[T])&=0,\qquad k(\mathfrak m)=1,
                   \\ I\subseteq J&\ \Longrightarrow\ k(I)\ge k(J).
 \end{aligned}
~~~
The choices are independent of both $w$ and $u$. For all local $I$ and all these $w,u$, if **either** $B_I(w,u)$ or $B_{(P^{k(I)})}(w,u)$ is at most $\eta w$, then
~~~math
        \boxed{\displaystyle
          M_I(w,u)=M_{(P^{k(I)})}(w,u),\qquad
          B_I(w,u)=B_{(P^{k(I)})}(w,u).}                              \tag{1}
~~~
If the hypothesis fails, the ordinary support already has size at least $\exp(cn)$ by the binary comparison at $u_0$, choosing $\eta<u_0$.

Since $B_I(w,u)\le wu$, (1) holds throughout $0<u\le\eta$ with no other restriction. At those thresholds, as $t$ runs from zero to infinity, each of
~~~math
       I_t=(p,(T-z)^t),\qquad I_t=\mathfrak m^t
~~~
gives exactly the same ordered list of different minimizing lattices and costs as the native sequence $(P^k)$, $k=0,1,\ldots$, after consecutive repetitions are removed. The assertion holds for the entire functions of $(w,u)$ at once. Simplicity of the root after reduction is unnecessary. The lengths of the constant intervals may be different.

At larger thresholds the exact comparison in the low-cost range gives a [binary count at every prime](#the-binary-count-at-every-prime). For an ordinary subset sum of negative log peak $na$ with $a$ sufficiently small, the log support at $x$ differs from that at a root of this $P$ by at most
~~~math
                     Cn\exp(-c\ln(1/a)/a).                             \tag{2}
~~~
This works simultaneously for every slow local reading with the corresponding power of the same $P$. In general the comparison concerns probabilities and counts. [Exact equality of the underlying partitions](recovering-binary-derivative-classes-at-every-prime-from-one-slow-depth.md) is known in smaller ranges.

## Ordering the differences of exponent vectors

For monic integer $F$ with $F(0)\ne0$ let $T_F(l)$ be the volume of its first $l$ coefficient shifts. Use the finite family
~~~math
     \mathcal F=\{F:\deg F+\ln T_F(4n)\le\delta n\}
~~~
for a sufficiently small absolute $\delta>0$. The family includes $1$. Finiteness follows since $\ln T_F(l)\ge l\ln M(F)$ by Jensen and orthogonalization and the degree and measure bound the coefficients. Both end coefficients have modulus one.

For each $F$ record its vector $v(F)$ of multiplicities at the distinct monic irreducible factors that vanish at $x$ modulo $p$. Use the same coordinates for the whole family. Each such factor is noncyclotomic. Indeed the [projected cube bound](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#counting-the-projected-cube) using the first $n-\deg F$ shifts gives log support $O(\delta n)$ even modulo $F$ and hence modulo any factor. A cyclotomic factor marked at $x$ has order at least $n$. The [high-order root-of-unity bound](../../research/lehmer-mahler-measure/near-full-binary-entropy-for-prefixes-of-high-order-roots-of-unity.md) gives log support at least $c n$ there. Apply its finite version on the first $\lfloor c' n\rfloor$ sites for sufficiently small fixed $c'>0$. Choose $\delta$ small enough to exclude this.

We prove the stronger ordering
~~~math
          \boxed{\displaystyle
           \{v(A)+v(B): A,B\in\mathcal F\}
                   \text{ is totally ordered coordinatewise}.}        \tag{3}
~~~
The [finite Toeplitz estimate (4)](a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#a-finite-toeplitz-inequality-for-a-power-of-one-polynomial) and Cauchy–Schwarz give
~~~math
       \ln T_{AB}(4n)
          \le\tfrac12\big(\ln T_{A^2}(4n)+\ln T_{B^2}(4n)\big)
          \le4\delta n .
~~~
Indeed the squared volume is the Toeplitz determinant of the squared modulus on the circle. In its integral formula the factors for $A$ and $B$ multiply under the same positive measure. The formula follows by expanding the squared Vandermonde determinant under the integral.

For $U=AB$ and $V=CD$ with all four factors in $\mathcal F$ put $J=\gcd(U,V)$. Since the degrees sum to at most $4\delta n$, the [shift volume and resultant inequality (3)](a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations) at common width $4n$ gives
~~~math
          \ln|\mathop{\mathrm{Res}}(U/J,V/J)|
                  \le\ln T_U(4n)+\ln T_V(4n)\le8\delta n<\ln p .
~~~
Here shortening the shift lists cannot increase their volume since each new shift has a new leading coordinate one. Incomparability would leave an irreducible marked factor on both sides after cancellation, making this nonzero integer divisible by $p$. This proves (3).

List the distinct vectors of $\mathcal F$ in increasing order as
~~~math
                    0=v_0\lt v_1<\cdots\lt v_s .
~~~
They are comparable by (3) with a factor $1$ on both sides. Crucially, **all positive differences** $v_i-v_j$ for $i>j$ are themselves totally ordered, by moving the subtracted terms to opposite sides in (3). If $s>0$, choose any coordinate $P$ positive in the least such difference. Then
~~~math
                 0=v_0(P)\lt v_1(P)<\cdots\lt v_s(P).                        \tag{4}
~~~
The one coordinate distinguishes all changes. In particular every polynomial of vector $v_i$ is divisible by $P^i$.

Membership of $F\in\mathcal F$ in any local ideal $I$ depends only on $v(F)$, and is an upper interval in this ordering. Indeed every unmarked factor is invertible modulo $I$ since its residue modulo $\mathfrak m$ is a unit and some power of $\mathfrak m$ vanishes. By (4) choose $k(I)$ so that within $\mathcal F$
~~~math
                   F\in I\quad\Longleftrightarrow\quad P^{k(I)}\mid F. \tag{5}
~~~
Explicitly use zero for the unit ideal, and otherwise one plus the largest $v_i(P)$ outside the interval. This gives the required monotonicity and $k(\mathfrak m)=1$.

## Capturing every relevant minimizing lattice

Let $J$ be local or a principal ideal generated by a monic polynomial with constant coefficient $\pm1$. For $1\le w\le n$ suppose $B_J(w,u)\le\eta w$ and $M=M_J(w,u)$ is nonzero. Write $G$ for the primitive gcd of the rows with positive leading coefficient. We claim
~~~math
                           G\in\mathcal F\cap J.                        \tag{6}
~~~
The threshold $u$ may be arbitrarily large. We will pay for the codimension only once per block.

By [the minimizing-lattice comparison](exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) every rank-$`j`$ orthogonal quotient of $M$ by a primitive sublattice has determinant at most $e^{ju}$, directly by testing that sublattice. Every nonzero rank-$`j`$ sublattice of the projection of the kernel off the minimizing span has determinant strictly above $e^{ju}$ by lifting and using the tie rule. Consequently every isometric image of $M$ in the same kernel lies in $M$, since otherwise projecting the image contracts a quotient of too small a determinant. Here $M$ is primitive in its kernel by minimality. This proves uniqueness as well. Both types of ideal allow cancellation of $T$. Thus $M$ uses both ends of the word, since otherwise shifting it left or right would contradict this inclusion. In particular $G(0)\ne0$.

Let $W=mw$ be the smallest multiple of $w$ at least $5n$, so $W\le6n$. Take the lattice $N$ generated by all shifts of $M$ by $0,\ldots,W-w$. It spans all the multiples of $G$ below width $W$ over the rationals. Indeed after dividing the rows by $G$, take one of original degree $w-1$. Its shifts supply all multiples of that divided row that fit. The other divided rows generate the unit ideal modulo it and their shifts through exponents below its degree span the quotient. They fit since $W\ge2w$. By Gauss's lemma the saturation of $N$ in $\mathbb Z^W$ consists exactly of the shifts of $G$ and their integer combinations.

Start with the $m$ disjoint copies of $M$, then adjoin the other shifts one at a time. A rank gain of $j$ costs at most $ju$ in log determinant. Indeed the orthogonal projection of each new copy off the previous span contracts a rank-$`j`$ quotient of that copy. The old lattice can only become denser inside its own span. With $D=\deg G$ and $`h=\mathop{\mathrm{rank}}M`$ this proves
~~~math
        \ln T_G(W-D)\le\ln\det N
             \le m\ln\det M+(W-D-mh)u\le m B_J(w,u)\le6\eta n.         \tag{7}
~~~
For a local ideal the image of the saturation modulo $J$ is a finite $p$-group. Its size divides the saturation index, at most $\det N<p$. Hence $G\in J$ since $N$ lies in $J$. For a monic principal ideal this follows by division.

Jensen gives $\ln M(G)\le6\eta n/(W-D)$, so $G$ is monic with unit constant coefficient. For $D>0$ the [disjoint-block volume bound](a-quadratic-cost-for-repeated-roots-in-binary-return-lattices.md#iteration-with-several-marked-roots) gives $\ln T_G(W-D)\gg D\ln(W/D)$ since $W\ge2D$. Thus $D\ll\eta n$, and $W-D\ge4n$. Taking $\eta$ sufficiently small after $\delta$ proves (6).

The hypothesis in the theorem now ensures $s>0$ in (4), since a member of a proper local ideal reduces to zero at $x$. To prove (1), start on whichever side has cost at most $\eta w$. If its minimizer is nonzero, the gcd (6) is in the other ideal by (5), so all rows are in that ideal. The zero minimizer also gives a valid comparison. Thus the second cost is no larger. The argument in reverse gives equality, and the two greatest-rank minimizers agree by uniqueness.

Finally the two local filtrations in the theorem run through all upper intervals on the vectors. Indeed $`\mathop{\mathrm{ord}}_{T=x}\overline F`$ is additive on products, and strictly increases from $v_i$ to $v_{i+1}$. The order of $F$ at $\mathfrak m$ has the same properties since the associated graded ring is the polynomial ring over $\mathbb F_p$ on the initial classes of $p,T-z$, as seen by expansion in $T-z$. Unmarked factors have order zero and each marked factor has positive order. Every upper interval, including the empty one, therefore occurs in both filtrations. By (4) it also occurs in the filtration by powers of $P$. Applying (6) on both sides to any two ideals with the same interval proves the ordered-list assertion.

## The binary count at every prime

Take the uniform binary word at any $w\le n$ and read it modulo a proper local $I$ or modulo $P^{k(I)}$. Suppose the smaller of the two negative log peak probabilities divided by $w$ is $a$, sufficiently small. If starting from a local reading before choosing $P$, use its negative log peak for the initial application of the theorem. It ensures the hypothesis since $B_I(w,u_0)\le48aw<\eta w$.

**Claim.** Each class for either reading meets at most $\exp(w\epsilon(a))$ classes for the other, with
~~~math
                 \epsilon(a)=C\exp(-c\ln(1/a)/a).                      \tag{8}
~~~
Consequently the absolute difference of the two Rényi entropies of any common order in $[0,\infty]$ is at most $w\epsilon(a)$. This includes log support, Shannon entropy and negative log peak. Indeed passing to the common refinement splits each atom at most this many ways. The entropy increase lies between zero and the log of this bound by the power-mean inequality, or by conditioning for Shannon entropy.

To prove the claim, on the smaller-peak-cost side write $b=B(w,u_0)/w\le48a$. The [codimension bound (7)](retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md#integrating-the-deletion-estimate) gives codimension $O(wb/\ln(1/b))$. For clarity, at threshold $\sqrt b$ the minimizer on an initial half interval is nonzero by monotonicity of the cost in the width and small $b$. It uses both ends, so its translates make every coordinate active at width $w$, using the longer half interval if needed. For each active coordinate the rank-one quotient by its zero hyperplane has length at most $e^{\sqrt b}$. Thus each coordinate vector projects off the minimizing span to a vector of norm at most $\sqrt{1-e^{-2\sqrt b}}$. If the codimension is $l$, the volume of any $l$ independent projections is at least the reciprocal determinant of the minimizing lattice, by completing a basis of its saturation to an integer basis. Hadamard gives $l\ln(1/(1-e^{-2\sqrt b}))\le2wb$. The codimension cannot increase with threshold.

Testing the minimizer at $u_0$ allows raising the threshold to
~~~math
                           v=c_1\ln(1/a)/a
~~~
with $c_1>0$ sufficiently small and still have cost at most $\eta w$. Indeed the cost is at most $wb+O(vwb/\ln(1/b))$. By (1) both readings now have the same minimizing lattice $M$. In each kernel the projection off $M$, scaled by $e^{-v}$, has every sublattice of covolume at least one. Within any one class subtract one representative. The scaled projections of the differences have norms at most $e^{-v}\sqrt w$. The [stable Gaussian estimate (7)](simultaneous-recovery-of-all-binary-collision-multiplicities-at-slow-multipliers.md#counting-points-in-the-projection) with zero excess bounds the log number of such points by
~~~math
           -2w\ln(1-e^{-2v})+4\pi\mathrm e\,wv e^{-2v}
                           \le w\epsilon(a).
~~~
Equal projections give equal readings on both sides since $M$ is primitive in both kernels. This proves (8), hence (2). When starting from the local side alone, decreasing $a$ in (8) can only improve the estimate.

## A linear lower bound in the number of changes

Take either filtration after (1), let $B_t=B_{I_t}(n,u_0)$ and set
~~~math
                 j_t=\#\{0\le i\lt t:B_{i+1}>B_i\}.
~~~
Denote the negative log peak and collision probabilities of the reading at depth $t$ divided by $n$ by $a_1(t)$ and $a_2(t)$, respectively. Write $Y_t$ for the number of distinct readings. If $a_1(t)$ is sufficiently small and $t\ge1$, put $H=\ln M(P)$ for the same $P$ as at depth one and $l=j_t H$. Then
~~~math
      \boxed{\displaystyle
         \frac{\ln Y_t}n\ge a_b(t)\ge
              l\big(1-C\exp(-b\pi^2/(4\mathrm e\,l))\big)
                          \qquad (b=1,2).}                            \tag{9}
~~~
This gives the full small-rate slope at every prime with $H$ of one specified factor. The count $j_t$ uses only the finite integer minima at this $p,x$. It allows repeated depths to pass without a charge.

Indeed $B_i\le B_t\le48n a_1(t)$ for $i\le t$, so (1) and monotonicity give $k(I_t)\ge j_t$. By (8), $a_b(t)$ is at least the native cost per site at $P^{j_t}$ minus $\epsilon(a_1(t))$, since finer readings can only decrease either probability. The [native estimates (4)–(5)](a-sharp-linear-lower-bound-for-binary-hasse-readings.md#the-native-estimate-with-a-repeated-factor) first give $l\ll a_1(t)$, then give (9) directly if $a_b(t)<l$, since then $`\epsilon(a_1(t))=o(l\exp(-b\pi^2/(4\mathrm e\,l)))`$ as $l\to0$. Otherwise (9) is immediate.

## What controls the number of changes

Here use a fixed small threshold $u=\eta/2$ at width $n$, so (1) covers the entire list. Write
~~~math
            b=B_{\mathfrak m}(n,u)/n,\qquad
            d=\deg P,\qquad H=\ln M(P).
~~~
Suppose $b<u/2$. Then $b\ge H$ by (1) and Jensen, since a nonzero minimizer divisible by $P$ costs at least $H$ per occupied rank, and its average log volume per rank is at most $u$. Delete consecutive repetitions of the numbers $B_{I_t}(n,u)/n$ to get
~~~math
        0=b_0\lt b_1=b<\cdots\lt b_J=u,\qquad
        g(z)=\frac1u\sum_{j=0}^{J-1}(b_{j+1}-b_j)z^j .
~~~
There are absolute bounds
~~~math
 \boxed{\displaystyle
      \frac{c}{H+\sqrt{b-H}}\le 1+g'(1)\le J
                     \le C\min\{H^{-1},\sqrt{n/d}\}.}                  \tag{10}
~~~
This refines the [bound using only the ordinary peak](counting-strict-increases-in-the-lattice-cost-at-one-multiplier.md#an-abel-polynomial-with-the-repetitions-removed) when $b-H$ is small. The smaller fixed threshold permits working throughout the full order range. For example when $b-H=O(H^2)$, both $J$ and $1+g'(1)$ have order $1/H$.

By (1) it suffices to use the native sequence $C_t=B_{(P^t)}(n,u)/n$. As soon as $tH\ge u$ or $c_0dt^2/n\ge u$, the [quadratic minimum slope bound (1)](a-quadratic-cost-for-repeated-roots-in-binary-return-lattices.md) gives $C_t=u$, for an absolute $c_0>0$. This proves the upper estimate.

For the lower estimate put $e=b-H$ and use (7) with $w=n$ for the ordinary minimizer. Call its gcd $Q$ of degree $D$, and put $h_Q=\ln M(Q)$. Here $W=5n$, $P\mid Q$ and we may retain the unused codimension in (7), giving
~~~math
                D u+\ln T_Q(W-D)\le W b.
~~~
Subtract $W H$ and use Jensen and $H\le b<u/2$. It follows that $D\ll ne$, $H\le h_Q\le b$ and
~~~math
          \ln T_Q(v)-vh_Q\ll ne\qquad(1\le v\le 2n).
~~~
Indeed the excess is nondecreasing in $v$ by Jensen on the orthogonalized shifts. The [finite power estimate (4)](a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#a-finite-toeplitz-inequality-for-a-power-of-one-polynomial) applied after dividing $Q$ by $M(Q)$ gives
~~~math
                \ln T_{Q^m}(v)\le vm h_Q+C m^2ne
                   \qquad(m\ge1,\ 1\le v\le2n).                        \tag{11}
~~~
The circle-potential proof there applies to a real scalar times an integer polynomial. Scaling changes the mean log modulus and leaves the centered potential unchanged. In particular testing the shifts of $Q^t$ gives
~~~math
         \min(u,tH)\le C_t\le\min(u,tH+C t^2 e) \quad (t\ge1).        \tag{12}
~~~
When $tD\ge n$ the upper estimate follows from $t^2e\gg1$. Otherwise use (11) at $v=n-tD$, and include $tDu$ in the cost.

For an increment use [the auxiliary width and intersection argument (7)](counting-strict-increases-in-the-lattice-cost-at-one-multiplier.md#the-largest-increment-at-the-original-width) on the native ideal $(P^t)$. It uses cancellation of $T$ and the inclusion $Q(P^t)\subseteq(P^{t+1})$. To recall the comparison, at an equal-codimension step of width $n\le w\le2n$ the minimizing lattice consists of $h$ shifts of a primitive $F$, by saturation. If the initial minimizer is zero there is no increase. Replace the $h$ shifts by $v=(h-D)_+$ shifts of $FQ$ to get a lattice $R$. Intersect it with the padded width-$`n`$ minimizer $A$. The intersection lies in the new ideal at width $n$ and $A+R$ lies in the old ideal at width $w$. The covolume inequality for sum and intersection gives
~~~math
         n(C_{t+1}-C_t)\le Du+\ln T_{FQ}(v)-\ln T_F(h),
~~~
using $T_{FQ}(0)=1$. For $v>0$ apply Hölder in the common Toeplitz integral to get, for any integer $m\ge2$,
~~~math
  \ln T_{FQ}(v)\le(1-2/m)\ln T_F(v)
                      +m^{-1}\ln T_{F^2}(v)+m^{-1}\ln T_{Q^m}(v).
~~~
The ordinary finite power bound gives $\ln T_{F^2}(v)\ll n$ since $\ln T_F(v)\le\ln T_F(h)\le wu$ and $\deg F\le2n$. Now (11) gives $C_{t+1}-C_t\ll e+1/m+h_Q+me$. Take $m=\lceil e^{-1/2}\rceil+1$ to obtain
~~~math
                    C_{t+1}-C_t\ll H+\sqrt e .
~~~
Here $e>0$ since $D\ge1$. For $v=0$ the bound follows from $D\ll ne$. Removing repetitions preserves the increment bound. The coefficients of $g$ are probabilities, each at most $C(H+\sqrt e)$. Their mean index plus one is at least $c/(H+\sqrt e)$ by counting how many can fit in the first half of that reciprocal range. This proves (10).

In particular a uniform bound on $J$ or $g'(1)$ forces a uniform positive ordinary exponent by (10) and the binary comparison. The estimates still allow unboundedly many changes for factors with $H$ and $d/n$ both tending to zero.
