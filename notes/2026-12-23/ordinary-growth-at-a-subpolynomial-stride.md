# Ordinary growth at a subpolynomial stride

Let $p$ be an $n$-bit prime and let $x$ have order at least $n$ modulo $p$. Write

~~~math
      S_N(y)=\ln\left|\sum_{i=0}^{N-1}\{0,y^i\}\right|,
      \qquad L=\ln\ln n,\qquad l=\ln L .
~~~

All the readings below use ordinary binary words at this **same prime**. In particular the prime has only $n$ bits even at the largest stride.

## Two lengths

**Theorem.** There are positive absolute constants $c,C$ such that for all sufficiently large $n$ one can find a positive integer $t$ with

~~~math
     \boxed{\displaystyle
           t\le n^{C l^3/L^2},\qquad
           S_n(x^t)\ge c n\,\frac{l^2}{L^2}.}                        \tag{1}
~~~

One may instead require $t$ to be a power of two, with $t\ll n(\ln n)^3$.

At the shorter length

~~~math
                     N=\left\lfloor n\,\frac{l}{L^2}\right\rfloor
~~~

one gets an absolute positive rate when the stride is allowed a fixed small power of $n$. For every fixed $\epsilon>0$ we have, for sufficiently large $n$,

~~~math
     \boxed{\displaystyle
         \text{some }1\le t\le n^\epsilon
                     \text{ satisfies }\ S_N(x^t)\ge c_\epsilon N.}    \tag{2}
~~~

Here $`c_\epsilon>0`$ depends only on $\epsilon$. The two conclusions can use different strides.

There is a common alternative behind both statements. In each case test just the strides

~~~math
      1,q,q^2,\ldots,q^k,\qquad
      q=2^{\lfloor(\log_2 L)/2\rfloor},\qquad
      k=\min\{i:q^i\ge(\ln n)^5\}.
~~~

If none gives the stated growth, we obtain a nontorsion algebraic unit of degree $O(n/(\ln n)^2)$ reducing to $x^{q^k}$. We can then get a **constant positive rate at the full length $n$** at a further power-of-two stride, with total stride $O(n(\ln n)^3)$. At this further stride there is a binary collision at width $O(n)$ separating simultaneously at all lifts modulo $p^2$.

This leaves open a constant positive rate at stride one. For instance the length of a word obtained by substituting $T^t$ for $T$ in a polynomial on $N$ positions can be as large as $t(N-1)+1$.

## Recurrence volumes and a common root

Use monic integral polynomials $B$ with unit constant term. Let $`d_B=\deg B`$, $`H_B=\ln M(B)`$, and let $`V_B(m)`$ be the rational space of sequences of length $m$ satisfying the recurrence $B$ at all fitting positions. When $`m\ge d_B`$ the initial $`d_B`$ values are free. Write $`h_m(B)`$ for the log Euclidean covolume of its integer lattice, and set

~~~math
               R_m(B)=h_m(B)-mH_B .
~~~

For the polynomial one use zero throughout. The orthogonal integer lattice to the recurrence space consists of the fitting multiples of $B$, by monic division. These two saturated lattices have equal covolume by complementary minors. Thus

~~~math
       R_m(B)=E_B(m-d_B)-d_B H_B\ge-d_B H_B,                          \tag{3}
~~~

where $`E_B(v)`$ is the log volume of the first $v$ coefficient shifts minus $`vH_B`$. It is nondecreasing by Jensen and Parseval on the orthogonalized monic shifts.

Take $`m\ge d_B+d_D`$ and put $A=\gcd(B,D)$, $`J=\mathop{\mathrm{lcm}}(B,D)`$. Then

~~~math
     h_m(A)+h_m(J)\le h_m(B)+h_m(D),\qquad
     R_m(A)\le R_m(B)+R_m(D)+d_J H_J .                               \tag{4}
~~~

In fact the intersection of the two recurrence spaces is $`V_A(m)`$ and their sum is $`V_J(m)`$. Both extend uniquely inside the recurrence $J$, where the intersection assertion follows by Bézout and the sum assertion by dimension. Determinant submodularity gives the first inequality, since the integer intersection is saturated and the sum of the two lattices has finite index in the integer lattice of $`V_J(m)`$. Subtract the linear terms, which cancel by $AJ=BD$, and use (3) for the second inequality.

We need the following consequence of the index. If $B,D$ vanish at $y\bmod p$ and $`h_m(B)+h_m(D)<\ln p`$, then

~~~math
                              A(y)=0\bmod p.                         \tag{5}
~~~

Indeed if $A(y)\ne0$ modulo $p$, both reduced polynomials are divisible by $\overline A(T)(T-y)$. The initial-value bases reduce to bases of the corresponding recurrence spaces over the prime field. Their sum loses at least one rank modulo $p$ since the intersection has gained a dimension. Thus its integral index is divisible by $p$, so the right side of the first inequality of (4) exceeds or equals its left side plus $\ln p$. Both heights on the left are nonnegative. This proves (5). See also the [common marked factor argument](simultaneous-height-bounds-for-modular-dilates-at-the-original-bit-length.md#a-single-factor-chosen-before-testing-the-dilates).

## The degree lost on taking a power

For any $q\ge1$ write $B^{(q)}$ for the monic polynomial on the $`q`$th powers of the roots of $B$. When several roots have the same power, use the **maximum** of their multiplicities. This polynomial is integral with unit constant term by Galois invariance and integrality of the roots and their inverses. We have $`H_{B^{(q)}}\le qH_B`$. If $B(y)=0\bmod p$, then $B^{(q)}(y^q)=0\bmod p$, since $B(T)$ divides $B^{(q)}(T^q)$.

For $`m\ge2d_B`$ we claim

~~~math
        \boxed{\displaystyle
                 R_m(B^{(q)})\le R_{qm}(B)+d_B q H_B.}              \tag{6}
~~~

A direct projection bound for the uncorrected volumes would lose a term linear in $m$ when distinct roots have the same power.

To prove (6), put $D=B^{(q)}$ and project $`V_B(qm)`$ onto the positions $0,q,\ldots,(m-1)q$. Its image is $`V_D(m)`$. Indeed over the complex numbers the recurrence has basis $i^a z^i$ with $z$ a root and $0\le a$ below its multiplicity. The sampled sequences have precisely the basis span specified by the maximum multiplicities. Using the unique extensions of recurrence sequences, this projection intertwines shift by $q$ and shift by one. The kernel has dimension $`b=d_B-d_D`$, and its shift by $q$ has log Mahler measure of the characteristic polynomial equal to

~~~math
                             H'=qH_B-H_D .
~~~

This follows by dividing the characteristic polynomial of the full $q$-step shift by the characteristic polynomial on the quotient.

The log covolume of the integer kernel is at least $(m-b)H'$. For $b=0$ this holds since $H'=0$. Otherwise regard positions as $m$ consecutive blocks of length $q$. The first $b$ blocks distinguish kernel states, by Cayley–Hamilton for their block shift. In the coordinates of these first blocks the projected integer kernel has covolume at least one since it is an integral lattice. Denote the block shift in these coordinates by $U$. The last $b$ blocks are obtained by $U^{m-b}$, and they are disjoint from the first $b$ blocks. In orthonormal coordinates on the initial span, the graph of $U^{m-b}$ multiplies volumes by

~~~math
                 \prod_{i=1}^b(1+s_i^2)^{1/2}
                      \ge\prod_i\max(1,s_i)\ge e^{(m-b)H'},
~~~

where $`s_i`$ are its singular values. For the last inequality take the exterior power of order the number of expanding eigenvalues and bound its spectral radius by its operator norm, using order zero if necessary. Projecting onto the two sets of blocks only decreases volume. This proves the kernel estimate.

Factor the covolume of the original integer lattice into the kernel covolume and the covolume of its orthogonal quotient. Coordinate projection from that quotient is a contraction and gives a sublattice of finite index in the integer lattice of $`V_D(m)`$. Hence

~~~math
                  h_{qm}(B)\ge (m-b)H'+h_m(D).
~~~

Subtracting the two linear terms gives (6).

## At one small count, with no order hypothesis

Suppose $y\ne0\bmod p$, $N\le n$ is large, and $`0<\delta`$ is sufficiently small with

~~~math
                              S_N(y)\le\delta N .
~~~

There is a monic integral $G$ of positive degree with unit constant term such that $G(y)=0\bmod p$ and

~~~math
 \begin{aligned}
       d_G&\ll\delta N,\qquad H_G\ll\delta,
       \\ R_v(G)&\ll\delta N\left(1+\frac{\ln(v/N)}{\ln(1/\delta)}\right)
                                      \qquad(v\ge N).
 \end{aligned}                                                       \tag{7}
~~~

If $y$ has order at least $N$, every irreducible factor vanishing there is nontorsion. We allow torsion at the intermediate stages of the argument.

Here is a proof with this distinction explicit. At width $w\le N$ use the integral lattice of polynomials vanishing at $y$ modulo $p$. Among its sublattices $M$ minimize

~~~math
        \ln\det M+(\ln\sqrt 2)(w-\mathop{\mathrm{rank}}M),
~~~

taking greatest rank at ties. The [binary determinant comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) bounds this minimum by $48\delta N$. On $[N/2,N]$ the codimensions are $O(\delta N)$, positive since the full lattice has determinant $p$. Each minimizer is saturated in the vanishing lattice by minimality. It is also saturated in the ambient integer lattice since any further index would be $p$ and force log covolume at least $\ln p$.

Use the [two translates and consecutive widths argument](full-binary-coverage-at-the-degree-threshold-for-every-multiplier.md#a-short-interval-for-the-integer-correction). Both translates of a minimizer lie in the next one by determinant submodularity. Both endpoints are active by uniqueness and invertibility of $y$. The codimensions do not increase, so two consecutive widths $w,w+1$ in this interval have equal codimension $f$. The lower minimizer consists of all fitting multiples of a primitive polynomial $G$ of degree $f$, by [growth by one under shifting](the-recurrences-controlling-all-digit-counts-and-coverage-at-one-prime.md#moving-backwards-from-the-original-width) and saturation. It follows that $G(y)=0\bmod p$. Jensen and Parseval give

~~~math
        (w-f)H_G\le h_w(G)\le48\delta N ,
~~~

where the same covolume identity works for primitive polynomials by Gauss's lemma. For sufficiently small $\delta$ both endpoint coefficients are units, since $`H_G\ll\delta`$ and the constant term is nonzero. Normalize the sign to make $G$ monic. When $y$ has order at least $N$, a cyclotomic factor vanishing there would have complex roots of order at least $N$. The minimizer would annihilate the $w$ distinct powers of such a root. The [cycle estimate (2)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle) would force $`h_w(G)>(w-f)(\ln2)/3`$, a contradiction.

Finally $`E_G(w-f)\le48\delta N`$. By the [comparison of widths (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error), as used in the [larger width estimate (6)](a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#choosing-the-recurrence-and-bounding-its-degree),

~~~math
     E_G(v-f)\ll\big(E_G(w-f)+f\big)
                         \frac{\ln((v-f)/f)}{\ln((w-f)/f)} .
~~~

Here $w-f\gg N$ and $\ln((w-f)/f)\gg\ln(1/\delta)$. This gives (7).

## Propagating one marked root through the chain

Use the two parameter choices

~~~math
 \begin{array}{c|c}
       N & \delta\\ \hline
       n&c l^2/L^2
       \\ \lfloor n l/L^2\rfloor & c_\epsilon
 \end{array}
~~~

where both constants are sufficiently small and we will decrease $`c_\epsilon`$ further. Write $Q=q^k$. For large $n$ we have

~~~math
       (\ln n)^5\le Q\le(\ln n)^6,\qquad
       k\ll L/l,\qquad q\le\sqrt L .
~~~

Assume $`S_N(x^{q^i})\le\delta N`$ for every $0\le i\le k$. Put $`y_i=x^{q^i}`$ and take $`G_i`$ from (7) at $`y_i`$. Define

~~~math
     B_0=G_0,\qquad D_i=B_i^{(q)},\qquad
     B_{i+1}=\gcd(D_i,G_{i+1})\qquad(0\le i\lt k).
~~~

We prove that each $`B_i`$ vanishes at $`y_i`$. Since $`B_i\mid G_i`$, the relevant degrees are all $O(\delta N)$ and $`H_{B_i}\ll\delta`$, $`H_{D_i}\ll q\delta`$. Work first at the decreasing auxiliary widths $`v_i=Nq^{k-i}`$, so (6) incurs no repeated change of scale. By (4) and (6),

~~~math
 \begin{aligned}
         R_{v_{i+1}}(D_i)&\le R_{v_i}(B_i)+O(q\delta^2 N),
         \\ R_{v_{i+1}}(B_{i+1})&\le R_{v_{i+1}}(D_i)+R_{v_{i+1}}(G_{i+1})
                                                   +O(q\delta^2 N).
 \end{aligned}
~~~

All dimensions fit because $`v_i\ge N`$. Using (7), each residual on the left is bounded above by a constant times

~~~math
        Z=k\delta N\left(1+\frac{L}{\ln(1/\delta)}\right)
                       +k q\delta^2 N .                             \tag{8}
~~~

At the original width $N$, monotonicity in (3) now gives

~~~math
                h_N(D_i)+h_N(G_{i+1})\ll Z+q\delta N .             \tag{9}
~~~

For the first parameter choice, $\ln(1/\delta)\gg l$ and $Z\ll c n$, with $q\delta=o(1)$. For the second, $`Z\ll c_\epsilon n`$ since $kN\ll n/L$ and $kqN\ll n/\sqrt L$. Also $qN=o(n)$. Thus (9) is less than $\ln p$ in both cases for sufficiently small constants. Applying (5) at width $N$ proves the assertion inductively, since $`D_i(y_{i+1})=0\bmod p`$ whenever $`B_i(y_i)=0\bmod p`$.

Choose a monic irreducible factor of $`B_k`$ vanishing at $`y_k`$ and let $\beta$ be a root. It is of the form $\alpha^Q$ for a root $\alpha$ of $`G_0`$. All the intermediate orders are in fact at least $N$. If an order first fell below $N$, the preceding order $r$ would lie in $[N,qN]$. A marked irreducible factor of the preceding $`G_i`$ then has a nontorsion root $\gamma$ by (7). The norm of $\gamma^r-1$ is nonzero and divisible by $p$. Thus

~~~math
               \ln p\le d_\gamma\ln2+r H_\gamma
                                   \ll q\delta N=o(n),
~~~

which is impossible. Here and below for a unit the subscripts on degree and log measure refer to its minimal polynomial.

In particular $\beta$ is nontorsion since its polynomial is marked at $`y_k`$ and divides $`G_k`$, so $\alpha$ is nontorsion too. Neither claim requires that $\alpha$ reduce to $x$. The [degree bound](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) gives $`1/H_\alpha\ll(\ln n)^3`$ since $`d_\alpha\le d_{G_0}\ll n`$. Invariance of normalized logarithmic height under choice of field gives

~~~math
      \frac{H_\beta}{d_\beta}=Q\frac{H_\alpha}{d_\alpha},
      \qquad
      d_\beta=\frac{d_\alpha H_\beta}{QH_\alpha}
                   \ll\frac{n}{(\ln n)^2} .                          \tag{10}
~~~

This proves the common alternative. The point of keeping the heights in (8) at auxiliary widths was to get this estimate even if the degree of the initial factor is too large to lift all its binary comparisons.

## Finishing with one power

For any positive integer $b$ put $\theta=\beta^b$, which reduces to $x^{Q b}$. If $`H_\theta\le1/100`$, then by (10) every binary comparison through the full length $n$ agrees before and after reduction. Indeed any difference $F$ on these sites with $F(\theta)\ne0$ has

~~~math
          \ln|\mathop{\mathrm{Norm}}(F(\theta))|
               \le nH_\theta+d_\theta\ln n
               \le n/100+o(n)<\ln p .
~~~

Thus its value cannot vanish on reduction, and the converse for a zero value follows by monic division. The [contracting volume count](../2026-12-21/an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) gives, for every $1\le W\le n$,

~~~math
                            S_W(x^{Q b})\ge W H_\theta.               \tag{11}
~~~

First take $b$ to be the least power of two, including one, for which $`H_\theta\ge1/200`$. Along successive powers of a fixed prime $r$ the log measure is nondecreasing, grows by a factor at most $r$ at one step, and tends to infinity. Indeed the degree can drop by a factor at most $r$ at one step, and the degree is always at least one. Since $`H_\beta\ll\delta`$ is less than $1/200$ by choosing the constants small enough, we have $`1/200\le H_\theta\le1/100`$. The stride $Qb$ is dyadic and

~~~math
             Qb=\frac{d_\alpha H_\theta}{d_\theta H_\alpha}
                                      \ll n(\ln n)^3 .
~~~

Together with (11) this gives the claimed constant positive rate in the common alternative.

### Bounding the stride by sharing the degree losses

For each prime $r\le1/(100\delta)$ let $`b_r`$ be the first power of $r$, including one, for which $`H_{\beta^{b_r}}\ge\delta`$. All these log measures are at most $1/100$. This follows from the factor-$`r`$ bound if $`b_r>1`$, and from the bound on $`H_\beta`$ otherwise. Put

~~~math
            e_r=[\mathbb Q(\beta):\mathbb Q(\beta^{b_r})].
~~~

Then

~~~math
                       \prod_r e_r\le d_\beta .                      \tag{12}
~~~

To prove this, start at $\beta$ and run through these primes in a fixed order. At the step for $r$, move from the current conjugate to any conjugate with the same $`b_r`$th power. There are exactly $`e_r`$ choices from every conjugate, by Galois symmetry. The ratio at that step is a root of unity of $r$-power order. Products of these ratios determine all the individual ratios by coprimality of the orders across steps. Consequently distinct walks have distinct endpoints. This proves (12) without a restriction on torsion quotients of conjugates.

The number of primes used is $\gg 1/(\delta\ln(1/\delta))$ by the prime number theorem. Hence some $`e_r\le n^{O(\delta\ln(1/\delta))}`$. By the degree bound at $\beta$,

~~~math
          b_r=e_r H_{\beta^{b_r}}/H_\beta
                                    \ll e_r(\ln n)^3 .
~~~

Combining with $Q\le(\ln n)^6$ yields a stride

~~~math
             Q b_r\ll (\ln n)^9 n^{O(\delta\ln(1/\delta))}
~~~

giving $`S_N\ge\delta N`$ by (11). For $\delta=c l^2/L^2$ this implies (1), absorbing the logarithmic factors. For $`\delta=c_\epsilon`$ choose this constant small enough in terms of $\epsilon$ to get $`Q b_r\le n^\epsilon`$ for all sufficiently large $n$. This proves (2). In either case if the original chain already contained a stride with $`S_N>\delta N`$, the bound on $Q$ alone suffices.

## Separation at every lift in the common alternative

For each of the final powers above, $\theta$ has degree $d\ll n/(\ln n)^2$ and $`H=H_\theta\le1/100`$. Write $z=x^{Qb}$ and $P$ for its source polynomial, the minimal polynomial of $\theta$. There is a split on

~~~math
                         m=\lfloor(\ln p)/H\rfloor+1
~~~

positions at every lift of $z$ modulo $p^2$. Indeed the discriminant of $P$ is nonzero and has log absolute value at most $d\ln d+2(d-1)H=o(n)$ by the Vandermonde estimate, so $z$ is simple. At the root lift there is a split by the [first separation argument (16)](one-small-frequency-and-every-next-digit.md#a-single-prime-multiplier-and-lift-per-bit-length). More explicitly there are at least $e^{mH}>p$ different algebraic readings. Two of these agree modulo $p$, and their nonzero difference has log absolute norm at most $`mH+d\ln m<2\ln p`$, since $1/H\ll(\ln n)^3$. Its norm would be divisible by $p^2$ if the difference vanished at the root lift, by the integral resultant identity.

For every other lift use the [Taylor coefficient count modulo the square](../2026-12-21/an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain). At length $j=\lfloor m/2\rfloor$ there are at least $e^{2jH}$ readings modulo $P^2$ since $2H\le1/50$, and at most $`e^{jH}(8j)^d<e^{2jH}`$ modulo $P$ by norm packing, using $d\ln(8j)=o(n)$. A pair agreeing only modulo $P$ gives a difference $F$ with $F'(\theta)\ne0$. Its derivative has log absolute norm at most $`jH+2d\ln j<\ln p`$, so $F'(z)$ cannot vanish modulo $p$. Thus the pair separates at every competing lift, by the first-order Taylor formula around the root lift. The two pairs used for the root lift and its competitors may differ.

In particular $m=O(n)$ at the dyadic crossing $H\ge1/200$. If a single pair is required, one can make the constants in the initial assumptions sufficiently small that $`H_\beta<10^{-7}`$ and take the first dyadic crossing of $10^{-7}$ instead. Now $10^{-7}\le H\le2\cdot10^{-7}$, and $d\ln(2d)=o(n)$, so [prescribing value and derivative](prescribing-values-and-derivatives-at-the-first-lift.md#a-single-word-that-separates-at-every-lift) even gives one zero-one word of length $O(n)$ with value $p$ modulo $p^2$ simultaneously at all lifts of $z$.

For either length $m$ and stride $Qb$, substitution of $T^{Qb}$ gives a split at every lift of $x$ on $Qb(m-1)+1$ positions, using only $m$ of them, since every lift of $x$ gives a lift of $z$ after powering. This proves the claimed separation at the powered residue. It does not imply separation at the original multiplier in $O(n)$ consecutive positions.
