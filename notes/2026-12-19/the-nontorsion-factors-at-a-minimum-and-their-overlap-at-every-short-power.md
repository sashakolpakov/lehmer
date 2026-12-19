# The nontorsion factors at a minimum and their overlap at every short power

Whenever the ordinary minimum has only a small relative decrease over a fixed number of doublings, we can remove **all** cyclotomic factors from the determinant estimate even when several distinct nontorsion factors occur. At the same width, a single power coincidence between two nontorsion roots of the common polynomial forces a decrease by a fixed proportion within a fixed number of doublings. The power can grow up to the reciprocal of the minimum rate. We also bound the variation in the sizes of the power fibers, including at the adaptive prime stride.

## Setup and results

Use the [finite minimum and its algebraic lift](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths). At $n=2^j$ take the least number of different binary sums in the first $n$ powers, over primes of bit length $n^2$ and multipliers of order at least $n^2$. For all sufficiently large $j$ its logarithm is

~~~math
      S=S_j=ns,\qquad s=s_j,\qquad
      S=\min_{\gamma}\ln Y_n(\gamma),\qquad
      Y_n(\gamma)=\#\left\{\sum_{a=0}^{n-1}\epsilon_a\gamma^a:
                                           \epsilon_a\in\{0,1\}\right\},
~~~

where $\gamma$ runs over nontorsion algebraic units. Assume $s$ sufficiently small throughout. Fix a sufficiently large absolute integer $l$ and put $B=(s_j-s_{j+l})/s_j$.

For any minimizing unit $\alpha$ let $F$ be a monic integral multiple of its minimal polynomial with unit constant term, of degree $D$, such that

~~~math
      H=\ln M(F),\qquad X=S-nH,\qquad
             D+E_F(n)\le C_0 X,\qquad X\le 4 B S.                    \tag{1}
~~~

Here $E_F(w)$ is the log volume of the first $w$ coefficient shifts minus $wH$, and $C_0$ is a fixed absolute constant. The [minimum comparison (5)](long-blocks-and-all-prime-strides-outside-sparse-drop-windows.md#every-factor-is-charged-to-the-short-excess) supplies such an $F$ for every minimizing pair. We allow all choices satisfying (1). Write $P$ for the product of all the nontorsion irreducible factors of $F$ with their multiplicities, and $C=F/P$.

**Theorem 1.** With absolute constants we have

~~~math
       \begin{gathered}
       X/S\ \text{sufficiently small}\ \Longrightarrow\ E_P(n)+E_C(n)\ll X,

         \\ P(X_0)=Q(X_0^m)\quad\Longrightarrow\quad m\ll1
       \end{gathered}                                                 \tag{2}
~~~

for positive integers $m$, using $X_0$ as an indeterminate. The substitution bound holds throughout the small range, without assuming $X/S$ small. If $B$ is sufficiently small then the gcd of the multiplicities in $P$ is one.

Suppose $B$ is sufficiently small and $P_1,P_2$ come from any two choices in (1), including different tied minimizers. For $1\le q\le 1/s$, if a root of $P_1$ raised to power $q$ is a root of $P_2$, then **every** root of $P_2$ arises this way. At $q=1$ an overlap gives equality $P_1=P_2$ including multiplicities. At $q>1$ the least absolute logarithmic height of a root increases by at least the factor $q$ from $P_1$ to $P_2$. In particular

~~~math
       z,w\text{ roots of }P,\qquad 2\le q\le 1/s
                 \quad\Longrightarrow\quad z^q\ne w .                 \tag{3}
~~~

Thus an occurrence of the forbidden overlap at even one tie gives $s_j-s_{j+l}\gg s_j$, uniformly in $q$.

**Theorem 2.** For each $1\le q\le 1/s$ group the roots of $P$ by their $q$-th powers. In each nonempty fiber count the distinct roots, and also count how many attain that fiber's highest multiplicity. Write $r$ for the largest first count and $a$ for the smallest second count, over all those fibers. Then

~~~math
         \boxed{\displaystyle
            \frac{r-a}{q}\ll X/S,\qquad
           P\notin\mathbb Z[X_0^q]\ \Longrightarrow
                    \ \left(\frac rq-\frac12\right)^+\ll X/S .}        \tag{4}
~~~

For $qB$ sufficiently small this forces all fibers to have the same size, with constant multiplicity within each fiber. Unless there is a full substitution, that size is at most $\lfloor q/2\rfloor$. These assertions apply to all factors together, even when a fiber meets multiple distinct irreducible factors.

For example let $W_j$ be the maximum over all choices in (1) and $1\le q\le1/s_j$ of the left sides in (4) where applicable, also including the indicator of any failure of (3). Then

~~~math
                   \sum_{j\ge J}s_j W_j\ll s_J,\qquad
                   \sum_{j_0\le j\le J} W_j\ll 1+\ln J .             \tag{5}
~~~

Here $W_j$ is zero outside the small range. Indeed $W_j\ll B$ by (1), (3) and (4). Sum the $l$-step differences for the first estimate. Sum the log differences for the second using $s_j\gg(\ln j/j)^3$ and eventual monotonicity from the minimum comparison.

## Estimates for taking a quotient

Write $d_U=\deg U$, $h_U=\ln M(U)$ and $Z_U=d_U+E_U(n)$ for any monic integral polynomial with unit constant term. Use zero for all three quantities at $U=1$. We use the [recurrence volume upper bound (8)](the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#an-upper-bound-from-the-recurrence-space). Whenever $U$ has at least one nontorsion root and $d_U\le n$, $h_U\le1$, minimality applied to that root gives

~~~math
                         S\le n h_U+O(Z_U).                            \tag{6}
~~~

The reading is determined by the remainder modulo $U$. In particular if $U$ divides $F$, has a nontorsion root, and $Z_U+Z_{F/U}\ll X$, then either $P\mid U$ or $S\ll X$. Indeed in the latter case apply (6) to both factors to get $2S\le nH+O(X)$.

Here is the estimate used to isolate factors. For degrees bounded by a constant times $n$, put $J=\gcd(U,V)$. Then

~~~math
     Z_J+Z_{U/J}+Z_{V/J}
            \ll Z_U+Z_V+(d_U+d_V)(1+h_U+h_V) .                       \tag{7}
~~~

The implied constant can depend on the degree bound. To see this use [the signed quotient estimate (2)–(4)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials) at a sufficiently large fixed integer multiple of $n$. At this width each variational cost is between the excess and the excess plus half the degree. Monotonicity and subadditivity of the excess permit a fixed enlargement. The centered log modulus of $U/J$ minus that of $V/J$ equals the corresponding difference for $U,V$. The coprime quotient estimate therefore controls both reduced factors by the right hand side of (7). Subtracting the centered log modulus of $U/J$ from that of $U$ controls $J$ by the signed sum estimate there. The same estimate for the reduced factors works if the original numerator and denominator are products of a bounded number of polynomials. Sum their costs and degrees on the right and use the sum of their log measures in the degree term.

## All the layers of a powered polynomial

At stride $q$ let $G_i$ put at $w$ the $i$-th largest multiplicity among the $q$ preimages in $F$ under the power map, including zeros. These polynomials are monic integral with unit constant terms by Galois invariance. Their degrees sum to $D$, their log measures sum to $qH$, and $G_{i+1}\mid G_i$. For every positive integer $q$,

~~~math
   \sum_{i=1}^q Z_{G_i}
       \ll X\left(1+\frac{\ln(2q)}{\ln(n/D)}\right)+D h_{G_1}.        \tag{8}
~~~

Indeed apply [the interleaving inequality (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) with block width $2n$, then use the [comparison of widths (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) on $E_F(2qn)$. The ratio $n/D\ge1/(C_0s)$ is sufficiently large.

First suppose $P(X_0)=Q(X_0^m)$. Take $q=m$. Each $G_i$ has nontorsion part exactly $Q$ and $h_{G_i}=H$. Thus (6) gives $X\ll Z_{G_i}$ for **each** of the $m$ layers, even if $m>1/s$. Summing (8) gives

~~~math
                        mX\ll X(1+\ln(2m)).
~~~

Since $X>0$, this proves the second assertion of (2).

From now on take $q\le 1/s$. We have $h_{G_i}\le qH\le1$ and $\sum_i Z_{G_i}\ll X$. For a second choice $F'$ as in (1), write $X',P'$ for its analogous quantities. If $G_1$ and $F'$ share a nontorsion root, apply (7) to these two polynomials. Their gcd and the remaining factor of $F'$ have total cost $O(X+X')$. Thus $P'$ divides $G_1$ unless $S\ll X+X'$, by the two applications of (6). For sufficiently small $B$ this proves the overlap assertion. At $q=1$ reverse the roles for equality. Absolute logarithmic height is the log measure divided by degree for a unit, and powering multiplies it by $q$ by averaging over embeddings. All roots in question have positive height. This proves (3).

## The cost of a partial fiber

Let $V_i(X_0)=G_i(X_0^q)$ and $U_i=\gcd(F,V_i)$. The residue classes of the shifts modulo $q$ are orthogonal, giving $E_{V_i}(n)\le q E_{G_i}(n)$. Also $d_{V_i}=q d_{G_i}\le qD\ll n$ and $h_{V_i}=h_{G_i}\le1$. Consequently (7) yields

~~~math
                  Z_{U_i}+Z_{F/U_i}+Z_{V_i/U_i}
                           \ll X+q Z_{G_i}.                           \tag{9}
~~~

For $a<i\le r$ the gcd has a nontorsion root and misses some multiplicity of $P$. The first fact follows from a fiber with $r$ distinct roots. For the second take a fiber with just $a$ roots at maximum multiplicity. Apply (6) to $U_i$ and $F/U_i$ to get $S\ll X+q Z_{G_i}$. If $X/S$ exceeds a sufficiently small absolute constant then (4) is immediate. Otherwise absorb the $X$ term and sum over these $r-a$ layers, using (8). This proves the first inequality of (4).

Suppose now $P\notin\mathbb Z[X_0^q]$. If $a\le q/2$ the first inequality suffices. Otherwise for $1\le i\le a$ the nontorsion part of $V_i$ is obtained by filling each fiber with $q$ copies of its maximum multiplicity, one at each preimage. Hence it contains $P$ strictly and its log measure is at most $qH/a$. Indeed the log contributions per preimage in the fiber are the same, and at least $a$ already occur at maximum multiplicity. Equality of polynomials after filling would give a full substitution by Galois invariance.

Choose such an $i$ minimizing $Z_{G_i}$, so $q Z_{G_i}\ll X$ by (8). The quotient $V_i/U_i$ has a nontorsion root, degree at most $q d_{G_i}\ll X\le ns$ and log measure at most $(q/a-1)H$. By (6) and (9),

~~~math
                 S\le (q/a-1)nH+O(X)\le(q/a-1)S+O(X).
~~~

This gives $(a/q-1/2)^+\ll X/S$ and completes (4).

## Removing the cyclotomic factors

To finish (2) assume $X/S$ sufficiently small. Let $m$ be the largest power of three with $P(X_0)=Q(X_0^m)$. We have proved $m$ absolutely bounded. The first layer $U$ at stride $m$ has nontorsion part $Q$, log measure $H$ and $Z_U\ll X$ by (8). Thus all the same estimates at the same $n,S$ apply to $U$ in place of $F$. In fact the proofs only require a nontorsion root, the indicated cost bound, and (6). They do not require that root itself to minimize.

In particular the proof of (3) with $U$ in both roles shows that no cube of a root of $Q$ is a root of $Q$, since the exception would give $S\ll X$. Also the cube map is injective on the roots of $Q$ by (4) at $q=3$. The full substitution is excluded by maximality of $m$.

Apply the [three residue class identity (5)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#three-residue-classes-remove-the-cyclotomic-contribution) to $U$. Writing $L_i$ for its three powered layers and $Q_{[3]}$ for the cubic image retaining multiplicities gives

~~~math
             \frac{L_1(X_0)L_3(X_0)L_2(X_0^3)}
                        {U(X_0)L_2(X_0)^2}
                       =\frac{Q_{[3]}(X_0)}{Q(X_0)}.                 \tag{10}
~~~

Indeed all cyclotomic factors cancel as in the cited identity. For the nontorsion part, injectivity puts all cubic images in the first layer only. The right side is in lowest terms by the absence of cube overlap. Every polynomial on the left has cost $O(X)$ by (8) and the three orthogonal classes. The signed quotient estimate (7) gives $Z_Q\ll X$. Orthogonality again gives $E_P(n)\le m E_Q(n)\ll X$. Applying (7) to $F,P$ proves $E_C(n)\ll X$ as well.

Finally if $P=R^t$ for an integer $t\ge2$ and a monic integral $R$, the signed sum test used in (7), now with the centered log modulus of $P$ divided by $t$, gives $Z_R\ll X$. But $h_R=H/t\le s/2$, so (6) forces $S\ll X$. This proves the multiplicity assertion.

The estimates still permit several nontorsion factors unrelated by short powers. Neither (4) nor (5) bounds the full adaptive support loss when all eligible power maps are injective on their union.

## Summing actual support losses over different primes

Here is a separate estimate which counts **all** degree losses together, including at the exceptional indices. Fix the minimizing pair $(p,x)$ and define the actual losses

~~~math
       d_j(k)=1-\frac{\ln Y_n(x^k)}{k S},\qquad
       b_j(k)=1-\frac{\ln Y_{kn}(x)}{k S}.
~~~

Set

~~~math
           A_j=\frac{j s_j^{1/3}}{\ln(1/s_j)},\qquad
           L_j=\left\lceil\frac{1+A_j}{s_j}\right\rceil,\qquad
           U_j=\min_{L_j\le k\le n} b_j(k).
~~~

Here $L_j=O(j^3)$ by the rate lower bound, so the minimum is defined eventually. Take the maximum over an empty set to be zero. Then

~~~math
 \boxed{\displaystyle
     \sum_{j_0\le j\le J}
        \max_{(p,x)\ {\rm minimizing}}
        \ \sum_{q\ {\rm odd\ prime}}
            \max_{\substack{v\ge1\\ q^v\le 1/(100s_j)}}
                    \big(d_j(q^v)-U_j\big)^+
                         \ll (1+\ln J)^2 .}                            \tag{11}
~~~

As in (5), omit indices outside the small range. The term being subtracted is the same for every prime at the chosen pair and is itself an actual finite count. One may thus subtract any one block loss at a length in the displayed range. There is also a version at the two original adaptive choices $k_j$ and $K_j$ from [the finite tests (10) and (14)](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#choosing-the-prime-by-an-integer-comparison). With a sufficiently large absolute $C_1$, (11) holds on replacing $U_j$ by

~~~math
              \min\{d_j(k_j),b_j(K_j)\}+C_1 s_j A_j B .
~~~

This comparison with the same adaptive readings includes a correction depending on the fixed-step drop. It can be omitted when summing only over indices where $A_j$ stays bounded, with an implied constant depending on that bound.

For the stronger arithmetic assertion, list the nontorsion irreducible factors of $F$ with repetition. From each choose a root $\beta$, and raise it to the exponent gcd of its minimal polynomial to obtain $\delta$. Thus the minimal polynomial of $\delta$ has exponent gcd one, the degree has only decreased and the log measure has stayed the same by substitution. Write

~~~math
     e_q(\delta)=\max_{v\ge1}
            [\mathbb Q(\delta):\mathbb Q(\delta^{q^v})],\qquad
     T(F)=\sum_{\beta}\prod_{q\ {\rm odd\ prime}}e_q(\delta).
~~~

We claim

~~~math
                    \sum_{j_0\le j\le J}\max_F\ln T(F)
                               \ll (1+\ln J)^2 .                       \tag{12}
~~~

In particular this counts the combined log degree losses of a single minimizing unit at every odd prime, with no limit on the exponents. It also charges the multiplicity and number of extra nontorsion factors.

### Removing all prime power losses by one twist

Fix $\delta$ and $K=\mathbb Q(\delta)$. Only finitely many $e_q=e_q(\delta)$ exceed one, since each needs a nontrivial $q$-power root of unity among ratios of conjugates. For each such odd $q$ choose a power $a_q$ of $q$ attaining the maximum. The [cyclotomic containment (1)](../2026-12-18/the-cyclotomic-field-between-a-unit-and-its-powers.md) implies $e_q\mid q-1$ and that $K$ is abelian over both $L_q=\mathbb Q(\delta^{a_q})$ and the common field $\mathbb Q(\delta^{\prod a_q})$. Write $`G_q=\mathop{\mathrm{Gal}}(K/L_q)`$.

There is a unit $\delta \xi_q$ in $L_q$ with $\xi_q^{a_q}=1$. Indeed take integers $u,v$ with $u e_q+v a_q=1$ and use $`\mathop{\mathrm{Norm}}_{K/L_q}(\delta)^u(\delta^{a_q})^v`$, whose $a_q$-th power is $\delta^{a_q}$. For $\sigma\in G_q$ write $c_\sigma=\sigma(\delta)/\delta$. This ratio is a root of unity of $q$-power order. For $\tau\in G_r$ with $r\ne q$, commutation gives

~~~math
                 \sigma(c_\tau)/c_\tau=\tau(c_\sigma)/c_\sigma=1,
~~~

since the two ratios have relatively prime orders. Moreover $\xi_r$ is a product of powers of $c_\tau$ for $\tau\in G_r$ by the norm formula. Therefore $\sigma$ fixes $\xi_r$.

The products taking one automorphism from each $G_q$ send $\delta$ to $\delta$ times the product of their ratios and are all distinct. Indeed the primary components determine each ratio and $\delta$ generates $K$. All these automorphisms fix $\eta=\delta\prod_q\xi_q$. Consequently, with $R=\prod_q e_q$,

~~~math
         \deg\eta\le(\deg\delta)/R,\qquad
                  \ln M(\eta)\le(\ln M(\beta))/R .                    \tag{13}
~~~

The second inequality uses equality of absolute logarithmic heights under a root of unity twist.

### Paying for the whole list

Since $\sum_\beta\ln M(\beta)=H$, one of the units from (13) has log measure at most $H/T(F)$. It has degree at most $D\ll ns B$. The [degree lower bound used for the minima](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths) applies to any nontorsion unit of degree below $n$, so $T(F)\ll j^3$. Set $t_j=\lceil5\log_2(1+j)\rceil$. The [embedding bound (8)](long-blocks-and-all-prime-strides-outside-sparse-drop-windows.md#when-there-is-a-unit-with-half-the-rate) at width $2^{t_j}n$ gives

~~~math
       s_{j+t_j}\le \frac{s_j}{T(F)}
                      +O\left(\frac{s_j B j}{2^{t_j}}\right)
                \le \frac{s_j}{T(F)}(1+O(B/j)).
~~~

Hence $\ln T(F)\le\ln(s_j/s_{j+t_j})+O(B/j)$. Summing through $J$ charges each adjacent log difference at most $O(1+\ln J)$ times. The log differences sum to $O(1+\ln J)$ by the lower bound on the rates. The errors sum to $O(1+\ln J)$ even using $B\le1$. This proves (12).

### Back to a finite sum of deficits

Choose a lift $\alpha$ at the minimizing pair. Its minimal polynomial has exponent gcd one by the [block-boundary argument](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#why-one-fixed-prime-stride-suffices). The [norm comparison and support lower bound](long-blocks-and-all-prime-strides-outside-sparse-drop-windows.md#counting-the-long-words-at-the-same-multiplier) apply through width $n^2$ in the small range, and at each indicated stride $k=q^v$ since $\ln M(\alpha^k)\le ks\le1/100$. Thus for $h=\ln M(\alpha)$ and the indicated odd prime powers,

~~~math
             d_j(q^v)\le 1-\frac{h}{s e_q(\alpha)} .
~~~

For the other direction, the [degree bound (6)](long-blocks-and-all-prime-strides-outside-sparse-drop-windows.md#every-factor-is-charged-to-the-short-excess) gives $\deg\alpha\ll ns B A_j/j$. The embedding upper bound at width $kn$ therefore gives, for every $1\le k\le n$,

~~~math
               d_j(k)\ge b_j(k)\ge1-\frac{h}{s}-C_2 A_j B/k.
~~~

In particular $U_j\ge1-h/s-C_2 s B$. For the two adaptive choices we have $k_j,K_j\gg 1/s$ by Bertrand's postulate and the integer comparisons, taking the small range sufficiently small. Thus the corrected expression is at least $1-h/s$.

Subtract the relevant lower bound from the prime power upper bound and use $h\le s$ and $1-1/e\le\ln e$ for $e\ge1$. Summing the positive parts after taking maxima over exponents costs at most $\ln T(F)+O(B)$ since there are at most $1/s$ active primes. The same error estimate applies without the adaptive correction when $A_j$ is bounded. Finally $\sum_{j\le J} B\ll 1+\ln J$ as in (5), proving (11) and its variants by (12). The common block term in (11) remains necessary in this proof.

## At most a double substitution for the actual gcd

When $F$ is specifically the full gcd of the rows of the greatest-rank minimizing lattice at threshold $\ln\sqrt2$ for the native minimizing unit, the bound in (2) improves to

~~~math
                  P(X_0)=Q(X_0^m)\quad\Longrightarrow\quad m\le2      \tag{14}
~~~

for all sufficiently small $s$, with no additional condition on $X/S$. In the case $m=2$ necessarily $E_F(n)=(1+o(1))X$ as $s\to0$.

Indeed the [projected volume formula (4)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) and the lower bound for the volume modulo the projected relations in the [proof of (16)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#doubling-the-width) give

~~~math
             D=o(X),\qquad E_F(n)\le X+o(X).
~~~

Here the codimension at this threshold is $O(X/\ln(1/s))$, and the angular comparison there permits replacing the shift count $n-D$ by $n$. The argument of (2) bounding $m$ absolutely uses only these estimates and minimality, so $m$ is already bounded.

Now apply the interleaving inequality at stride $m$ with block width $2n$ before using any constant-factor comparison. Each layer again has log measure $H$. By the first, additive inequality of the [angular width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error), the cost of increasing the width by the bounded factor $2m$ is $o(X)$. Consequently

~~~math
           \sum_{i=1}^m E_{G_i}(n)\le E_F(2mn)+DH\le E_F(n)+o(X).
~~~

For each $G_i$ use the sharper [recurrence volume bound (8)](the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#an-upper-bound-from-the-recurrence-space) with coefficient two on the excess. Minimality gives $X\le 2 E_{G_i}(n)+o(X)$. Indeed $d_{G_i}\le D=o(X)$ and $d_{G_i}\ln(1+O(X)/d_{G_i})=o(X)$. Summing yields

~~~math
                        mX\le 2E_F(n)+o(X)\le(2+o(1))X .
~~~

This proves (14) and the necessary equality for a double substitution.

## Overlaps at two different minimizing units

At strides with $qB$ sufficiently small there is a sharper cross-comparison than (3). Suppose $1\le q\le1/s$, with choices $F_1,F_2$ as in (1). If a root of $P_1$ raised to $q$ is a root of $P_2$, then

~~~math
                         P_1(X_0)=P_2(X_0^q).                          \tag{15}
~~~

In particular only $q=1,2$ are possible if $F_1$ is the actual gcd in (14).

Indeed we have proved that $P_2$ divides the first powered layer of $F_1$. In the other direction apply (7) to $F_1,F_2(X_0^q)$. Their degrees are $O(n)$ and their costs sum to $O(q B S)$ by orthogonality. Their gcd has a nontorsion root. As in (6), a proper cut of the nontorsion part of $F_1$ would give $S\ll q B S$, so $P_1\mid P_2(X_0^q)$. These two divisibilities say exactly that $P_2$ is the nontorsion part of the first powered layer of $F_1$. By (4) all the nonempty nontorsion fibers have a common size $r$ with equal multiplicities within each one, since $qB$ is sufficiently small. We obtain

~~~math
                   h_{P_2}=(q/r)h_{P_1},\qquad
                   1\ge r/q=h_{P_1}/h_{P_2}\ge1-4B .
~~~

The integer $q-r$ must vanish. This proves (15).

## The same common factors from any one of their roots

Suppose $B$ sufficiently small. For any nontorsion root $\gamma$ of a choice $F$ in (1), form the actual gcd $F_\gamma$ at threshold $\ln\sqrt2$ for the reading at $\gamma$ in width $n$. Then

~~~math
       \text{the nontorsion part of } F_\gamma\text{ is }P,\qquad
              E_{F_\gamma}(n)+d_{F_\gamma}\ll B S .                  \tag{16}
~~~

In particular this includes all the auxiliary nontorsion roots, with no requirement that they tie at the minimum.

To prove it, write $S_v(\gamma)=\ln Y_v(\gamma)$. Minimality, (6) and (1) give $S\le S_n(\gamma)\le S+O(B S)$. On the other hand $S_{2n}(\gamma)\ge 2n s_{j+1}\ge 2(1-B)S$. The [two-block estimate (1) and gcd comparison (3)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md) at this single unit therefore give

~~~math
          Z_{F_\gamma}\ll S_n(\gamma)-n h_{F_\gamma}
               \ll 2S_n(\gamma)-S_{2n}(\gamma)\ll B S.
~~~

The gcd of $F$ and $F_\gamma$ has $\gamma$ as a root and all the costs in (7) are $O(B S)$. If either of the complementary factors still had a nontorsion root, (6) on that factor and the gcd would give $2S\le S+O(B S)$ since $n h_{F_\gamma}\le S_n(\gamma)$. This is impossible for sufficiently small $B$, proving (16).
