# Exact binary minima and Gram ratio bounds from one arbitrary prime

For a nontorsion algebraic unit $\alpha$ let $Y_n(\alpha)$ be the number of distinct sums of subsets of $1,\alpha,\ldots,\alpha^{n-1}$ and put $b_n=\min_\alpha Y_n(\alpha)$. A partition here records which labeled binary words have equal endpoints. The minimum at the natural width $n=\lceil\log_2 p\rceil$ can be recovered at **every prescribed sufficiently large prime** $p$, using ordinary scalar subset sums in $C_p$, the labels of the colliding words, and a finite arithmetic filter. The weights may satisfy a recurrence of degree greater than one. The essential fact is that reducing a whole minimal polynomial, including all its residual factors and their multiplicities, preserves every binary equality and inequality before scalar projection. [Earlier all-prime exponent for scalar recurrences](the-native-binary-growth-rate-in-scalar-recurrence-words-at-every-prime.md) · [Small-support catalogue at degree-one reductions](../2026-12-12/the-entire-small-support-spectrum-in-one-prime-cycle-at-full-width.md)

## An exact finite test

Choose $q=\lceil n/4\rceil$. Form every monic positive-degree divisor $F\in\mathbb F_p[T]$, with $F(0)\ne0$, of any nonzero signed polynomial of degree less than $q$ with coefficients in $`\{-1,0,1\}`$ reduced modulo $p$. Include reducible divisors and repeated factors. For a single scalar $t\in\mathbb F_p$, common to every divisor, form the $n$ weights

~~~math
              w_j=(T^j\bmod F)(t),\qquad 0\le j\lt n ,
~~~

using remainders of degree below $\deg F$. For each $F$, partition the binary words by equality of their scalar subset sums with these weights.

Take the signed integer difference polynomials of the distinct words in the same parts. Remove the initial power of $T$ from each and normalize its leading coefficient to one. Keep the partition if their polynomial gcd has a noncyclotomic irreducible factor over $\mathbb Q$. The gcd of a nonempty list divides a monic polynomial with constant term $\pm1$, so every factor is a unit polynomial. The filter is a finite operation on the binary labels. For example, cyclotomic factors can be removed by repeated division by $\Phi_j$ for $j\le2n^2$: the elementary bound $\varphi(j)^2\ge j/2$ follows prime by prime from $\varphi(\ell^a)^2/\ell^a=\ell^{a-2}(\ell-1)^2$, with only $\ell^a=2$ giving a factor below one. Supply the discrete partition as a fallback of size $2^n$. Write $B_p(t)$ for the least number of parts in this family.

**Theorem.** For every scalar $B_p(t)\ge b_n$. If $n\ge 2^{16}$, then

~~~math
   B_p(t)=b_n
   \quad\text{for all but at most}\quad
   (q-1)\min\!\left\{\binom{b_n}{2},\,b_n^{\log_2 3}\right\}
   \quad\text{values of } t.                                      \tag{1}
~~~

In particular the minimum over all $t$ and the median over all $t$ are both exactly $b_n$. For the lower bound, a nontorsion root of a retained factor identifies all the scalar collisions. Its native partition coarsens the scalar partition, proving the bound without an exceptional set. The larger real root of $T^2-3T+1$ exceeds two and realizes the discrete partition by largest-term dominance.

## Reduction preserving all equalities and inequalities

Let $P$ be the integral minimal polynomial of a unit with a binary collision, and write $d=\deg P$. The collision, trimmed at both ends, is a signed polynomial with leading coefficient and constant coefficient of magnitude one. All its roots have modulus less than two by largest-term dominance. Reversal proves the same upper bound for their inverses. The logarithms of the moduli of the roots of $P$ therefore sum to zero and have magnitude less than $\ln2$. In particular $H=\ln M(P)\le (d/2)\ln2$.

Write $F=P\bmod p$ and $A=\mathbb F_p[T]/F$. If a signed word difference $E$ of degree less than $n$ vanishes in $A$, multiplication by $E$ on $\mathbb Z[T]/P$ has its entire matrix zero modulo $p$. Hence $p^d$ divides its determinant $\mathrm{Res}(P,E)$. On the other hand,

~~~math
             |\mathrm{Res}(P,E)|\le n^d e^{(n-1)H}
                 \le (n\,2^{(n-1)/2})^d\lt p^d\qquad(n\ge7).
~~~

Indeed $n<2^{(n-1)/2}$ for $n\ge7$ and $p>2^{n-1}$ at an odd prime. Thus $P\mid E$. The converse follows by reduction of monic division over the integers. Every native partition at a colliding unit is consequently unchanged in $A$, even if $p$ divides the discriminant of $P$.

If the native word has $r$ endpoints, the nonzero differences in $A$ have representatives of degree less than $d$. Each representative vanishes at at most $d-1$ choices of $t$. It suffices to consider one difference for every unordered pair, or one for every distinct nonzero signed difference. The binary cube inequality bounds the latter by $r^{\log_2 3}$, since the difference set is a translate of the doubled subset sumset. Thus outside at most $`(d-1)\min\{\binom r2,r^{\log_2 3}\}`$ scalars the entire projected partition still agrees. It then passes the gcd filter because $P$ divides every integer collision. [Binary cube difference-set inequality](../../research/lehmer-mahler-measure/how-many-multipliers-can-have-binary-support-below-the-lehmer-number-threshold.md#how-many-signed-differences-a-binary-support-can-have)

For the minimizing unit choose the degree-ten benchmark of measure $\tau=1.176280818\ldots$ as a competitor. The power-basis zonotope bound gives $b_n\le(2n)^{10}\tau^{n-1}$ for $n\ge10$. Hence $b_n<2^{n/4}$ for $n\ge2^{16}$: use $\ln\tau<1/6$, $10\ln(2n)/n<1/500$ in this range, and $1/6+1/500<(\ln2)/4$. There must already be a collision among the first $q$ positions. Thus $F=P\bmod p$ is in the test with $d<q$. The exceptional bound in (1) is less than $p/2$, proving the theorem. [Power-basis bound](../2026-12-17/discriminants-and-the-length-of-a-score-prefix-certified-by-ordinary-subset-sums.md#volume-in-the-integral-power-basis)

## Simultaneous recovery of the coarsest small partitions

Fix $0<\gamma<1/(2\log_2 3)$ and now use $q=\lfloor\gamma\log_2p\rfloor+1$ in the same construction. Compare the native partitions having at most $p^\gamma$ parts with the retained scalar partitions having at most that many parts. Order them by refinement and call a partition coarsest when no other member strictly coarsens it. At every sufficiently large prime these two families have **identical coarsest members**, simultaneously at all but

~~~math
                  q^2 3^q p^{\gamma\log_2 3}
                       =p^{2\gamma\log_2 3+o(1)}
~~~

scalar parameters. Indeed every eligible native word has a collision in its first $q$ positions. There are at most $q3^q$ possible irreducible integer factors of the nonzero short words. Apply the preceding injectivity bound to each factor with small native support and take the union. All small native partitions occur in the retained family at every other scalar. Each small retained partition also has a small native coarsening by the filter. These two containments under refinement give the claimed equality. The bound is $o(p)$ in the stated interval.

## Deterministic projections and an arithmetic test at the same prime

There is a deterministic reading using just $q$ prescribed scalars for each divisor, for example $0,1,\ldots,q-1$. Intersect their labeled equality relations before filtering. This intersection equals the equality relation in $\mathbb F_p[T]/F$: a difference remainder has degree below $\deg F<q$, and $q$ distinct roots force its vanishing. Taking the minimum of the retained intersection partitions gives $b_n$ in the first prescription. In the second prescription the coarsest small partitions agree at **every** prime with $n\ge7$ and $q<p$, without any exception or restriction $2\gamma\log_2 3<1$ (it suffices that $1\le q\le n$). Every native partition with at most $p^\gamma$ parts again supplies a divisor of a width-$`q`$ word, and the whole reduction preserves it. This variant needs the word labels for all the prescribed readings.

Even the gcd filter has a version that uses only arithmetic modulo a power of the **same** prime $p$. Set $a=\lceil5\log_2(2n)\rceil$. Pick any normalized signed collision $Q$ from a nondiscrete partition. Strip all its cyclotomic factors, with multiplicity, by trial monic division by the $\Phi_j$ above, retaining a quotient whenever the remainder vanishes modulo $p^a$. Call the resulting polynomial $Q_0$. Each successful division is also an actual integral division. Indeed throughout the procedure the integral current factor $H$ divides $Q$ and $M(H)\le M(Q)\le\lVert Q\rVert_2\le\sqrt n$. Therefore $\lVert H\rVert_1\le 2^{\deg H}M(H)<p^2$ for $n\ge7$. If $\Phi_j\mid H$ modulo $p^a$, the multiplication matrix of $H$ modulo $\Phi_j$ is zero modulo $p^a$, so $p^{a\varphi(j)}$ divides the integer $\mathrm{Res}(\Phi_j,H)$. The product over primitive roots of unity bounds its magnitude by $\lVert H\rVert_1^{\varphi(j)}<p^{a\varphi(j)}$. It vanishes, and irreducibility gives divisibility in $\mathbb Z[T]$. The converse is immediate. Induction justifies all divisions and their quotients modulo $p^a$.

Reject if $Q_0=1$. Otherwise form every combination $E=\sum_{i=1}^v c_i E_i$ of $v\le n$ normalized collision differences with $0\le c_i\le n$. Keep the partition exactly when all the determinants $\mathrm{Res}(Q_0,E)$ vanish modulo $p^a$. To see this, the integer magnitudes are bounded by

~~~math
      |\mathrm{Res}(Q_0,E)|
          \le (n^3)^{\deg Q_0}M(Q_0)^{n-1}
          \le n^{7n/2}\lt p^a .
~~~

Here $\lVert E\rVert_1\le n^3$ and $M(Q_0)\le\sqrt n$. Thus the residue detects an actual zero. A common irreducible factor forces vanishing for every combination. In its absence, for each irreducible factor of $Q_0$ choose a collision difference it fails to divide. At most $n$ choices suffice. For each factor, at most $1/(n+1)$ of the coefficient grid produces a combination divisible by it, by fixing all but a coefficient whose word it fails to divide. At most $n$ forbidden sets cannot cover the grid. The resulting combination has nonzero determinant. All determinants can be computed as multiplication determinants in the quotient by monic $Q_0$, including when a leading coefficient of $E$ vanishes after reduction. This gives a bounded-precision arithmetic certificate independent of rational polynomial factorization and of any search for a good second prime.

## What a measured support proves for the scores

Define $G_m=\min_P 2^{\deg P}\lVert P^{[m]}\rVert_1$ over minimal polynomials of nontorsion units, where powering raises every root to $m$ with multiplicity. For fixed $0<s\le\ln2$ retain the odd sizes with $G_m\ge e^{sm}$ in $S_s$. Let $M_s$ be the least missing odd size or infinity. Read $`\beta=(\ln\mathop{\mathrm{med}}_t B_p(t))/n`$ with the first prescription. For any integer $1\le L\le n$ satisfying

~~~math
          \frac{2}{\sqrt e}\sqrt L\,2^{-n/L}\le\beta-s
~~~

one has $M_s>L$. The previous discriminant estimate gives $`\ln G_m/m\ge\beta-(2/\sqrt e)\sqrt m\,2^{-n/m}`$ for $1\le m\le n$, and the error increases with $m$. For the ordinary positive count $Z_k(S)=[z^k]\prod_{m\in S}(1+z^m)^{24k}$ this implies

~~~math
             \lim_{k\to\infty} Z_k(S_s)^{1/k}
                    \ge 64\exp(-25\cdot23^{-L}).
~~~

This follows from the first-omission estimate, including the full selector where the limit is $64$. Proving that the displayed support test succeeds for unbounded $L$ at one fixed $s>0$ would give the full selector at that threshold. No such unbounded lower estimate is established here. [Score-prefix inequality (1)](../2026-12-17/discriminants-and-the-length-of-a-score-prefix-certified-by-ordinary-subset-sums.md) · [Positive partition count and first-omission bound (8)](a-square-root-at-the-level-two-elliptic-point-and-the-growth-of-the-score-coefficients.md#a-positive-count-with-sharp-exponential-benchmark-64)

## A certificate for the determinant ratio in every bounded degree

For any monic minimal polynomial $P$ of a nontorsion unit let $d=\deg P$, $D=\mathrm{disc}(P)$, and let $\Delta_j$ denote the Gram determinant of the integral coefficient vectors of the first $j$ shifts of $P$, with $\Delta_0=1$. Write $r_j=\Delta_j/\Delta_{j-1}$. At the same prescribed prime let $`B=\mathop{\mathrm{med}}_t B_p(t)`$. Whenever $j\ge1$ and $n\ge d$, set $h=\min(n,d+j-1)$. Then

~~~math
       r_j^{\,n-1}\ \ge \frac{B^2 |D|}
              {4^d\binom nd h^d}.                              \tag{2}
~~~

Thus a finite lower certificate $B^2\ge (1+\epsilon)^{n-1}4^d\binom nd\min(n,d^2+d-1)^d$ forces $r_{d^2}\ge1+\epsilon$ for **every** polynomial in that degree, without a separate test at each polynomial. One takes $n\ge\max(2^{16},d)$ and may keep the improvement $|D|$ for an individual polynomial. For example if $B\ge e^{sn}$, one finite measurement gives $r_{d^2}>e^s$ simultaneously in all degrees $1\le d\le n$ with $d\ln(4en^2/d)\le sn$, by $\binom nd\le(en/d)^d$ and $h\le n$. At fixed $s>0$ this covers every $d\le(s-\delta)n/\ln n$ at sufficiently large $n$ for any $0<\delta<s$. A uniform margin over unbounded degrees would still require a uniform estimate for these finite counts.

For the proof, let $C_h$ be the $d$ by $h$ integer matrix of the first $h$ powers modulo $P$ in the power basis, for $h\ge d$. Its first $d$ columns form the identity. If the remaining columns form $V$, an integral basis for its kernel has matrix $(-V;I)$ in vertical block notation. The shifts $P,TP,\ldots,T^{h-d-1}P$ also form an integral kernel basis by monic division. The equality $\det(I+V^{\mathsf T}V)=\det(I+VV^{\mathsf T})$ gives $\det(C_h C_h^{\mathsf T})=\Delta_{h-d}$. The power-basis zonotope estimate now yields

~~~math
               B^2=b_n^2\le 4^d\binom nd \Delta_{n-d}.
~~~

The ratio $r_j$ is the squared minimum of $\lVert P Q\rVert_2$ over monic real $Q$ of degree $j-1$, by Gram–Schmidt. Here the norm is the Euclidean norm of the coefficients. Multiplication of $Q$ by $T$ makes the successive minima nonincreasing. Parseval and Jensen give $\lVert P Q\rVert_2\ge M(PQ)\ge M(P)$, since $Q$ is monic. For $n\ge d+j-1$ one has $h=d+j-1$, and the Vandermonde/Hadamard estimate on the first $h$ powers gives

~~~math
       \Delta_{j-1}\le h^d M(P)^{2(h-1)}/|D|
                       \le h^d r_j^{h-1}/|D|.
~~~

Finally $\Delta_{n-d}\le\Delta_{j-1}r_j^{n-h}$ by monotonicity. Combining gives (2) in this range. If $d\le n<d+j-1$ then $h=n$ and the same Vandermonde/Hadamard inequality directly gives $\Delta_{n-d}\le n^d M(P)^{2(n-1)}/|D|\le n^d r_j^{n-1}/|D|$. This proves (2) for the remaining indices.
