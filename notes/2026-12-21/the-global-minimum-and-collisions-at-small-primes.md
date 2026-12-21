# The global minimum and collisions at small primes

## A bound at the minimizing width

Use the first $n$ powers of a nontorsion algebraic unit $\alpha$, starting at exponent zero. Let $t(\alpha)$ be the least log covolume per rank of a nonzero sublattice of its integer relations at this width, with value $+\infty$ for a zero kernel. Let $s(\alpha)$ be the log number of ordinary binary readings divided by $n$, and $a(\alpha)$ the negative log collision probability of two independent uniform words divided by $n$. Write

~~~math
       t=\min_\alpha t(\alpha),\qquad s=\min_\alpha s(\alpha),
            \qquad a=\min_\alpha a(\alpha),\qquad L=\ln(1/t).
~~~

These minima exist at all sufficiently large widths. There are only finitely many partitions of the words. For the first slope a bound on covolume leaves finitely many integer lattices in fixed dimension, by bounding the integral exterior product of a basis, which determines the span and the index in the saturation. A fixed unit gives a finite trial eventually.

Take **any** attaining unit for $t$. Write $G$ for the gcd of the rows of its greatest-rank first-slope minimizer, primitive with positive leading coefficient. Use

~~~math
      D=\deg G,\qquad h=\ln M(G),\qquad Y=n(t-h),\qquad
                T=1+\ln(h/h_D),
~~~

where $h_d$ is the least positive log measure among algebraic units through degree $d$. Work as $t\to0$. The [interval theorem](the-first-slope-on-an-arbitrary-set-of-active-positions.md#the-interval-theorem) gives $0<h<t$ and $G$ monic with unit constant term.

**Theorem.** Uniformly over the choices above, with absolute constants,

~~~math
 \boxed{\begin{aligned}
         \frac{LD}{nt}&\ll\frac{\ln(2+T)}L+o(1),
         \\ a&\sim t,\qquad
         \left|\frac{s}{t}-1\right|
               \ll\frac{\ln(2+T)}L+o(1)
               \ll\frac{\ln(2+\ln\ln n)}L+o(1).
 \end{aligned}}                                                       \tag{1}
~~~

The last estimate uses [the degree bound (2)](a-radial-saving-in-the-powered-discriminant-bound.md) giving $h_n\gg(\ln\ln n/\ln n)^3$ for large $n$. Thus $s\sim a\sim t$ whenever $\ln(2+\ln\ln n)=o(L)$, for instance when $t$ decays faster than every negative power of $\ln\ln n$. The comparison allows the minima to occur at different units. It also applies to the two binary minima in a [finite prime experiment](#the-two-binary-minima).

At a general input the [sorted layer estimate](controlling-the-cyclotomic-degree-by-sorted-layers.md#the-entire-first-slope-gcd) requires $T=o(L^2)$ for its small-degree conclusion. At the global minimum we can test a new unit obtained by centering the largest power fibers, even if it is unrelated to the marked unit. This rules out all nontorsion coincidences at the primes needed below.

## What a collision would cost

For monic integer polynomials $P$ with unit constant term let $d_P=\deg P$, $H_P=\ln M(P)$, and let $E_P(v)$ be the log volume of the first $v$ shifts minus $vH_P$. Write $E_P=E_P(n)$. All these quantities vanish for $P=1$. We use the [width estimates (2)](controlling-the-cyclotomic-degree-by-sorted-layers.md#two-operations-on-lists-of-polynomials) and [comparison at varying widths (7)–(8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error). In particular

~~~math
 \begin{aligned}
      DL&\ll Y,\qquad E_G=Y+o(Y),
      \\ E_G(u)&\le E_G+
       O\left(\frac{1+\ln(u/n)}L\,Y\right)\qquad(n\le u\le 8n/t).
 \end{aligned}                                                       \tag{2}
~~~

By the **global** minimum, for every such $P$ having even one nontorsion root and $d_P\le D$,

~~~math
                         E_P\ge n(t-H_P)-Dt .                         \tag{3}
~~~

Indeed all fitting shifts give a trial at this root and $E_P\ge E_P(n-d_P)$. The bound also holds if $t-H_P$ is negative.

Pass to a subsequence on which $LD/(nt)\to\lambda>0$. Then $Y\gg\lambda nt$ and $\lambda$ is bounded above by an absolute constant. We prove that for some absolute $c>0$,

~~~math
 \boxed{\begin{gathered}
       q\text{ prime},\qquad q\to\infty,\qquad \ln q\le c\lambda L
       \\ \Longrightarrow\quad z\mapsto z^q
       \text{ is eventually injective on the distinct nontorsion roots of }G .
 \end{gathered}}                                                     \tag{4}
~~~

Take $c$ sufficiently small that $q\le t^{-1/8}$. Let $G_i$ put at each $y$ the $`i`$th largest multiplicity in $G$ among its $q$ preimages, zeros included. Denote their degrees by $d_i$. By [interleaving (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials),

~~~math
 \begin{aligned}
       \sum_i d_i&=D,\qquad \sum_i H_{G_i}=qh,
       \\ \sum_i E_{G_i}(2qn)&\le E_G(4q^2 n)+Dqh\ll Y .
 \end{aligned}                                                       \tag{5}
~~~

Let $r$ be the largest number of distinct nontorsion roots in one fiber. Then $G_i$ has a nontorsion root for $i\le r$. Applying (3) to these layers yields $rnt\le nqh+O(Y)+qDt$. Since $1-h/t=Y/(nt)\gg\lambda$,

~~~math
                     q-r\gg\lambda q .
~~~

At a root of unity of order prime to $q$ the preimage orders consist of one original order and $q-1$ copies of that order times $q$. If the original order is divisible by $q$ all preimages have order $q$ times that order. Thus the cyclotomic parts of all layers $2,\ldots,q-1$ are identical, and $G_{r+1},\ldots,G_{q-1}$ are identical cyclotomic polynomials, possibly one. In particular

~~~math
                        E_{G_{r+1}}(2qn)\ll_\lambda Y/q .            \tag{6}
~~~

Suppose $r\ge2$. We will construct a monic integer polynomial $B$ with a nontorsion root, $d_B\le D$, $H_B\le h/r$, satisfying, for $w=\lfloor n/q\rfloor$,

~~~math
 \boxed{\displaystyle
         E_B+\sum_{i\ne r} E_{G_i}(w)
          \le E_G+O\left(\frac{1+\ln q}L Y\right)+o_\lambda(Y).}       \tag{7}
~~~

Here the constant in $O$ is absolute and $o_\lambda$ is for fixed $\lambda$ along the selected sequence.

To see why this suffices, $E_B\ge Y-Dt$ by (3). For each nonconstant $G_i$, take $\lfloor t^{-1/2}\rfloor$ disjoint blocks of $d_i$ consecutive powers modulo $G_i$. They fit in width $w$ since $d_i\le D\ll nt/L$ and $q\le t^{-1/8}$. Each block forms an integral basis by the unit constant term. The [disjoint block estimate (6)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#a-bound-for-the-slope-at-the-original-width) bounds the fitting log volume from below by $(d_i/2)\ln\lfloor t^{-1/2}\rfloor$. The linear term at that width is at most $d_i t^{-1/2}qt=o(d_i)$. By monotonicity, $E_{G_i}(w)\gg d_i L$. Since $d_r\le D/r\le D/2$, the sum in (7) is $\gg DL\gg\lambda nt$. This contradicts (2) and (7) for $c$ small enough. It remains to prove (7).

## Centering one multiplicity level

Fix a primitive $`q`$th root $\zeta$ and put $U=G_1(X^q)$. At each distinct root $z$ of $U$ use the label

~~~math
        f(i)=\mathop{\mathrm{mult}}_G(\zeta^i z),\qquad i\in\mathbb Z/q .
~~~

Let $s_i(f)$ be its entries in decreasing order, $1\le i\le q$. Write $m_f=s_1(f)$ and $\delta_f=s_r(f)-s_{r+1}(f)$. If $\delta_f>0$, the set of the top $r$ positions is unique. Denote its mean in $\mathbb Z/q$ by $u_f$, well defined since $1\le r<q$. Define the vector $c_f$ to have value $\delta_f$ at $u_f$ and zero elsewhere, or to be identically zero if $\delta_f=0$.

Give $z$ multiplicity $c_f(0)$ in $B$. Rotation of $z$ by $\zeta^l$ shifts the mean by $-l$, so this selects just one root with multiplicity $\delta_f$ in each fiber with a strict gap. Galois acts on the position indices by multiplication by a unit, hence the selection is invariant and $B$ is integral with unit constant term. A fiber with $r$ distinct nontorsion roots gives a selected root. The $r$ top positions have the same absolute root modulus and multiplicities at least $\delta_f$, giving $d_B\le D/r$ and $H_B\le h/r$.

For two labels $f,g$ use the ordinary real dot product on the $q$ positions. We have

~~~math
  f\cdot g-c_f\cdot c_g
        \le \sum_{i=1}^q s_i(f)s_i(g)-\delta_f\delta_g                 \tag{8}
~~~

with equality for $f=g$. Indeed write $f$ as a sum of indicators of its top $i$ positions with weights $s_i(f)-s_{i+1}(f)$, putting $s_{q+1}=0$. Ties may be broken arbitrarily. Do the same for $g$. Bounding each intersection by the smaller of the two sizes gives the sorted dot product. If both gaps are positive and the means differ, the two top $r$ sets differ, giving an extra saving of at least $\delta_f\delta_g$. In the other cases $c_f\cdot c_g=\delta_f\delta_g$. This proves (8).

## Splitting the density with multiplicities

We use the [density splitting lemma (3)–(7)](../2026-12-19/splitting-a-single-density-to-contract-colliding-powers.md#splitting-the-density-of-a-product). On the circle in turns write $\langle u,v\rangle$ for the pairing with kernel $-\ln|2\sin\pi x|$ and $`\|u\|_V^2=\sum_{l\ge1}|\widehat u(l)|^2/l`$ for its quadratic form. For a polynomial take the Poisson measures of the roots at their arguments with radii $\exp(-|\ln|z||)$, first multiplying all radii by a common contraction less than one. Use excesses of the corresponding smoothed log symbols as in the lemma, removing this contraction at each fixed input at the end.

Write $V_f$ for the monic polynomial on the **distinct** roots with label $f$. These are pairwise coprime polynomials over $\mathbb Q(\zeta)$ with algebraic integer coefficients. We have $U=\prod_f V_f^{m_f}$. Put

~~~math
                 b=q^2 n+D,\qquad k=b-d_U .
~~~

Here $d_U\le qD=o(n)$ and $H_U\le qh$. Apply the splitting lemma at cap $b$ with factors $V_f^{m_f}$. Divide the resulting densities and nonnegative potential errors by $m_f$ and call them $\nu_f,h_f$. With $\bar h_f=\int h_f$, the total satisfies

~~~math
       \sum_f m_f\bar h_f=\bar h+\varepsilon,\qquad
                      \bar h\le(E_U(k)+d_U/2)/k .                     \tag{9}
~~~

The $\varepsilon>0$ in the splitting is taken to zero first. We use the same notation for the smoothed quantities and their limiting bounds. For any product $P=\prod_f V_f^{a_f}$ with $0\le a_f\le m_f$, put $\nu_P=\sum a_f\nu_f$ and $\bar h_P=\sum a_f\bar h_f\le\bar h+\varepsilon$. The lemma gives

~~~math
 \begin{aligned}
  \tfrac12\|\nu_P\|_V^2
       &\le E_P(b-d_P)+d_P\bar h_P+d_P/2,
  \\ E_P(l)&\le\tfrac12\|\nu_P\|_V^2+l\bar h_P \qquad(l\ge1).
 \end{aligned}                                                       \tag{10}
~~~

The first line uses the common cap $b$ at shift count $b-d_P$. We take averages over the cyclotomic embeddings with labels kept on their original factors. In each embedding the products defined by $f(l)$ and $c_f(l)$ are rotations of $G$ and $B$ respectively, with the rotation exponent permuted. The products defined by $s_i(f)$ are $U_i=G_i(X^q)$ in every embedding. All volume estimates for these polynomials are therefore unchanged.

For later use put $\omega_i=\sum_f s_i(f)\nu_f$. At the limit, splitting shifts into orthogonal residue classes gives

~~~math
      E_{U_i}(b-d_{U_i})\le qE_{G_i}(2qn),\qquad
                        E_{U_i}(qw)=qE_{G_i}(w).
~~~

Indeed $\lceil b/q\rceil\le2qn$. By (5), (6), (9), (10) we obtain

~~~math
   n\bar h\ll Y/q,\qquad
   \|\omega_r\|_V^2\ll qY,\qquad
   \|\omega_{r+1}\|_V^2\ll_\lambda Y.                                 \tag{11}
~~~

For the norm bounds this means an upper limit as the contraction is removed. The terms $d_{U_i}\le qD$ in (10) for $i=r+1$ can be estimated more sharply by $d_{U_{r+1}}=q d_{r+1}\ll_\lambda D$, using the repeated layers in (6). The larger cap in (9) makes $n\bar h=o(Y)$ even if $q$ grows faster than $L$.

### Comparing the two quadratic forms

For each rotation take the first line of (10) for the rotated $G$ and subtract the second line at $l=n$ for the rotated $B$, in the form of a lower bound for $E_G(q^2n)-E_B(n)$. On averaging over rotations, the quadratic contribution is

~~~math
          \frac1{2q}\sum_{f,g}
             (f\cdot g-c_f\cdot c_g)\langle\nu_f,\nu_g\rangle .
~~~

The cost of the other terms is at most $(n+D)(\bar h+\varepsilon)+D/2$. Replace the coefficients by the right side of (8). To justify the lower bound despite pairings of either sign, let $e_{fg}$ be the right side minus the left side in (8). Then $0\le e_{fg}\le q m_f m_g$ and $e_{ff}=0$. For $f\ne g$, the [folded resultant inequality (6)–(7)](../2026-12-19/splitting-a-single-density-to-contract-colliding-powers.md#estimates-for-subproducts) bounds $\langle\nu_f,\nu_g\rangle$ from above, in the limit, by

~~~math
     d_{V_f}(H_{V_g}+\bar h_g)+d_{V_g}(H_{V_f}+\bar h_f)
                           -\ln|\mathop{\mathrm{Res}}(V_f,V_g)|.
~~~

The same estimate holds after the division by the multiplicities, since the potential comparison is linear in each measure. The coefficients $e_{fg}$ stay fixed in the embedding average. The resultant is a nonzero algebraic integer, so its average log modulus is nonnegative. Consequently the total subtracted contribution after division by $2q$ is at most

~~~math
                    d_U(H_U+\bar h)\ll q^2Dt+qD\bar h=o(Y).
~~~

Here and in (11) we use the upper bounds from (9) in the limit. This step uses the distinct-root factorization, even when the original $G$ has repetitions.

The replacement leaves

~~~math
 \begin{aligned}
   \frac1{2q}\left(\sum_i\|\omega_i\|_V^2-
                        \|\omega_r-\omega_{r+1}\|_V^2\right)
    &\ge \frac1{2q}\sum_{i\ne r}\|\omega_i\|_V^2
                                        -O_\lambda(Y/\sqrt q)
    \\ &\ge \sum_{i\ne r} E_{G_i}(w)-o_\lambda(Y).
 \end{aligned}
~~~

The first bound uses (11) and Cauchy–Schwarz. For the second use the second line of (10) at $qw$ for each $U_i$, then divide by $q$. The total mean cost is at most $qw(\bar h+\varepsilon)$ before removing the smoothing and auxiliary errors. Thus it is $o(Y)$ in the limit. The bounds hold after averaging over embeddings. Finally (2) at $q^2 n$ gives (7) and proves (4).

## From injectivity to the degree bound

Suppose along the chosen subsequence that $\ln(2+T)/L$ tends to a number less than $c\lambda/16$, reducing the absolute $c$ in (4) if necessary. Set $Q_0=\exp(c\lambda L/2)$ and take a dyadic half $[Q,2Q)$ of $[Q_0,4Q_0)$ containing $m\asymp Q/L$ primes, with constants allowed to depend on $\lambda$, by the [elementary prime bounds](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides). Then $T\le Q^{1/4}$ eventually. By (4) all these primes are injective on the distinct nontorsion roots.

Write $`D_*`$ for the noncyclotomic degree with multiplicities. A nontorsion $y$ occurring in the first layer $G_1$ at $l$ selected primes is a power in its own field of exponent the product of these primes. Indeed each preimage $z$ generates $\mathbb Q(y)$ by injectivity on conjugates, and the assertion follows by Bézout. The root in that field is a unit generating the same field, of degree at most $D$. Consequently

~~~math
             Q^l h_D\le H(y)\le 2Q h,\qquad l\ll 1+T/\ln Q ,          \tag{12}
~~~

where $H(y)$ denotes the log measure of the minimal polynomial. Each first layer has noncyclotomic degree $`D_*`$, with each original multiplicity preserved. Their lcm has degree at least $`mD_*/O(1+T/\ln Q)`$, by summing multiplicities at each output and comparing to the maximum.

Take $N=\lceil Y/t\rceil\le n$. The log volume $Nh+E_G(N)$ is $O(Y)$. The [successive resultant inequality (2)](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#the-degree-of-the-union-of-the-powered-roots) bounds the smaller of $N/Q$ and the lcm degree by

~~~math
                   O(\sqrt m(D+Y/\ln Q))=O_\lambda(\sqrt m\,Y/L).
~~~

Since $Q\le t^{-1/8}$, $N/Q$ exceeds this bound. Thus $`D_*\ll_\lambda (1+T/\ln Q)Y/(L\sqrt m)=o(Y/L)`$.

### The cyclotomic factors

We give the details of passing to the [sorted layer argument](controlling-the-cyclotomic-degree-by-sorted-layers.md#one-common-cyclotomic-polynomial), since the allowed $T$ here can be much larger. For each prime choose $q^{1/3}\le j_q\le q^{2/3}$ such that $j_q(E_{G_{j_q}}+d_{j_q})\ll_\lambda Y/L$, by (5) and harmonic averaging. Take

~~~math
              B_q=G/\gcd(G,G_{j_q}(X^q)).
~~~

The complementary factor is purely cyclotomic by (4). The [one-prime cut (3)](removing-dense-fibers-at-one-prime-without-a-degree-cutoff.md#the-two-divisors-at-one-cut) gives $E_{B_q}\le Y+o(Y)$ and $d_{B_q}=D-o(Y/L)$ by (2), (3) and the disjoint block estimate. All orders in its cyclotomic part are prime to $q$, since a root whose order is divisible by $q$ has at least $q-1$ rotations in its fiber of that same order, counting itself. Its first powered layer has exactly the same cyclotomic part as $B_q$, and its noncyclotomic part is the powered image of the entire noncyclotomic part $S$ of $G$.

Sort the lists of $B_q$ and of their first powered layers separately as in [equations (4) and (8)](controlling-the-cyclotomic-degree-by-sorted-layers.md#one-common-cyclotomic-polynomial). Condition (12) is $o(m)$, so every middle rank of the second sorted list is pure cyclotomic. All errors there remain valid. In detail, $mD=o(n)$, $mQt=o(1)$, the original excess sum at $2n$ is at most $m(Y+o(Y))$ by (2) applied to the divisors as in the width estimates, and the powered excess sum is $O(mY)$ by (5) applied to those divisors. The sorting corrections are at most $mDt$ and $2m^2 DQt$ respectively. Every member of the first sorted list contains $S$ and hence has excess at least $Y-o(Y)$ by (3). Thus a middle rank gives $B=SA$ with $A$ cyclotomic, $E_B=Y+o(Y)$, $E_A\ll Y$ and $d_B=D-o(Y/L)$. The degree statement follows from the sum of degree deficits $o(mY/L)$ and monotonicity of those deficits in the sorted list.

Now $\gcd(B,B_q)=S A'_q$ satisfies

~~~math
                E_{S A'_q}\le Y+o(Y),\qquad
                d_{A'_q}\ge D/2,\qquad A'_q\mid A(X^q).
~~~

The pairwise gcd and lcm inequality gives the first bound since the lcm is a divisor of $G$ containing $S$. The degree bound follows from $`D_*=o(Y/L)`$ and the two degree deficits. The divisibility holds since $A'_q\mid A$ and its orders are prime to $q$.

Apply the [averaged nontorsion test (11)–(15)](controlling-the-cyclotomic-degree-by-sorted-layers.md#averaging-the-nontorsion-tests) with every $S_q=S$. In this case there is only one nonconstant powered layer per $S$ at each prime, so the number of nonconstant sorted layers in (13)–(14) there is $O(1+T/\ln Q)=o(m)$ by (12). The width estimate still uses $4qm n\le8n/t$, and the same correction $2m^2 DQt=o(mY)$ applies. All other uses of the prime size in that estimate are $mDQ/n=o(1)$ and $QDt=o(Y)$. Hence the conclusion there is

~~~math
             m(Y+o(Y))\ge (1-o(1))
                          \left(mE_S+\sum_q E_{A'_q}\right).
~~~

But $E_S\ge Y-o(Y)$ by (3) and $E_{A'_q}\gg LD\gg\lambda Y$ by the disjoint block bound. This contradiction proves that the limit of $\ln(2+T)/L$ is at least $c\lambda/16$ whenever $LD/(nt)\to\lambda>0$ and the former limit exists. Passing to subsequences proves the first line of (1).

## The two binary minima

By the [first-slope and collision comparison (2)–(3)](the-full-mask-transition-at-the-original-width.md#comparing-the-first-slope-with-the-collision-count), $a(\beta)\to0$ if and only if $t(\beta)\to0$, and then $a(\beta)\sim t(\beta)$. Apply this first to an attaining unit for $t$, then to an attaining unit for $a$. This gives $a\sim t$. At the former unit the [projected cube bound (5)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) and the fitting log covolume $nt+o(Y)$ give

~~~math
           a\le s\le t+o(t)+O\left(\frac Dn\ln(en/D)\right).
~~~

For $z=LD/(nt)$ the last term divided by $t$ is $O(z+(\ln L)/L)$ since $z$ is absolutely bounded and $z\ln(1/z)$ is bounded above. This proves (1).

Both binary minima here equal the corresponding minima on the first $n$ powers over all primes of bit length $n^2$ and all multipliers of order at least $n^2$, eventually along the sequences considered. Indeed the [partition comparison (4)](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#why-the-finite-minima-form-a-concave-sequence) applies to both statistics. In detail, either native minimizer has a collision and degree below $n$, and log measure tending to zero by the slope comparison and the echelon bound $H(\beta)\le t(\beta)$. The cited uniform prime estimate supplies a reduction of the required order. A modular minimizer therefore has a collision as well. Take an irreducible factor of its trimmed binary difference vanishing at the multiplier. It gives an algebraic unit. A cyclotomic factor is impossible since an order at least $n^2$ has totient greater than $n$ for large $n$. The measure is at most $\sqrt n$ by Parseval, so nonzero native differences have absolute norm at most $n^n(\sqrt n)^{n-1}<p$. Thus every equality lifts and the labeled partitions agree.

At primes of bit length $n$ itself the [exact lift](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md) still gives a lower bound $(1-o(1))t$ on either normalized binary statistic at every eligible input as $t\to0$. Indeed if the statistic tends to zero the first slope lifts to a native one and the collision comparison applies. We have not proved attainability of the two minima at this smaller prime size. We also have not removed the dependence on $\ln(2+T)/L$ or established a positive absolute lower bound on $t$.
