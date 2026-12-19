# Sparse competitors at unchanged affine slopes

Consider the [selected near-minimum and auxiliary primes](many-readings-on-the-same-mask-at-a-near-minimum.md#a-cyclic-quotient-with-a-controlled-size) under failure of uniform growth. Take $n=2^j$, the original $n$-bit prime $p$, the multiplier $y$, and the algebraic unit $\beta$ of degree $f$ and log measure $H$ lifting $y$. Put $L=\ln n$. We use a relative proportion $1-o(1)$ of the primes $q\in[n/4,n]$. Read a binary word $X$ of length $q$ by the forms

~~~math
                 Y_{v,a}(X)=
                    \sum_{i=0}^{q-1}X_i y^{[vi+a]_q}\pmod p,
~~~

where brackets mean the least nonnegative residue. Every permutation in this note is exactly affine. The bits are shared by the readings.

## Two ranges of distances

**Theorem.** Fix $\epsilon>0$. Start with the prescribed slopes $1,\ldots,t$ at offset zero. Suppose $t$ is a positive integer satisfying

~~~math
             D=\exp(2tH),\qquad
                   \ln L=o(D),\qquad D\le L .
~~~

By adding affine readings one can obtain a list with total size at most

~~~math
                 (1+\epsilon)t+C_\epsilon(1+L/D)                       \tag{1}
~~~

with the following properties. Any two words with the same readings differ in more than $10L$ positions, unless identical. With probability at least $1-q^{-2}$ a uniform binary word has **no distinct competitor** at Hamming distance $m$ in either range

~~~math
          \boxed{\displaystyle
             m\le \exp(c_\epsilon D)
                       \qquad\text{or}\qquad
             m\ge q\exp(-c_\epsilon D).}                               \tag{2}
~~~

The same event works for its restriction to every mask, by extending a competitor by the original bits. The list is fixed before the word is sampled. The added slopes can be chosen at most $L^{O_\epsilon(1)}$ and some are used at two offsets.

For instance, if $H\le 1/L$, take $t=\lceil(\ln\ln L)/H\rceil$. Then $D\sim(\ln L)^2$ and one can keep $(1+o(1))t$ readings while excluding distances up to $\exp((\ln L)^{3/2})$ and from $q/\exp((\ln L)^{3/2})$ onwards with the stated probability. This follows first for every fixed $\epsilon$ and then by a diagonal choice. Here $tH$ has order $\ln\ln\ln n$. More generally for any fixed $0<\alpha<1$ one can take $t=\lceil\alpha(\ln L)/(2H)\rceil$ and $D\sim L^\alpha$. Then the second term of (1) is negligible if $H=O(L^{\alpha-1})$.

The [previous Gaussian argument on the cyclic quotient](reading-the-same-bits-at-capacity-by-changing-few-positions-in-each-permutation.md#keeping-the-full-slope-in-the-cyclic-quotient) already excludes the large distances. For sparse errors we count **minimal** signed relations up to translation. We place many independently translated copies on the cycle. A subspace intersection estimate over the number field guarantees that the original copies can be identified from their sum. This enlarges the weight at which the Gaussian bound can be used.

## Estimates for the lifted powers

From the [parameters of the lift](all-short-strides-at-one-near-minimum-in-the-original-prime.md#removing-the-collisions) and the [auxiliary quotient estimates (3)–(6)](many-readings-on-the-same-mask-at-a-near-minimum.md#a-large-family-and-a-prescribed-interval) we use

~~~math
           H\to0,\qquad H\gg(\ln L/L)^3,\qquad
            f\ge n/L^7,\qquad fL=o(nH).
~~~

Indeed the drop $Q$ there satisfies $Q\gg n(\ln j)^3/j^4$ and $f\ln(2n)\ge(1+o(1))Q$. In particular $t\le L^4$ eventually. On each row, a signed binary difference vanishes at $y$ exactly when it vanishes at $\beta$. The norm of a nonzero value has log at most $f\ln n+nH<\ln p$, and the reduction in the other direction is given.

Keep the primes $q$ of the quoted estimates and write $z$ for the image of $\beta$ in $R_q=\mathbb Z[\beta]/(\Phi_q(\beta))$, with $\Phi_q$ the prime cyclotomic polynomial. For any nonempty set $A$ of slopes in $[1,L^{20}]$ put

~~~math
        B_A=\ln\#\{(F(z^v))_{v\in A}:F\in\mathbb Z[T]\}.
~~~

We have $B_A=|A|(qH+o(Q))+O(Q)$ uniformly. Indeed the *whole* prescribed interval $[1,\lfloor n^{1/3}/j\rfloor]$ at the quoted link has total pair cost $o(Q)$ in its estimate (5). Thus $B_A\ge |A|qH/2$ and for $A_0=[1,t]\cap\mathbb Z$,

~~~math
                          B_{A_0}/q=tH+o(1)
~~~

since $Q/q\ll H/L$ and $tH=O(\ln L)$.

Two consequences will be used.

1. A nonzero ternary vector of weight $m<q$, regarded as a polynomial $F$ of degree below $q$, can have $F(z^v)=0$ for at most $O(L^4)$ slopes $v\in[1,L^{20}]$. In fact for their set $A$ the map to the image defining $B_A$ factors through $\mathbb Z[T]/(\Phi_q,F)$. The polynomial $F$ is not a multiple of $\Phi_q$, since it is nonzero with a missing position. Hence $`B_A\le\ln|\mathop{\mathrm{Res}}(\Phi_q,F)|\le q\ln m`$ by multiplication at the primitive roots. Translating the vector cyclically does not change these vanishing tests.
2. In the kernel $\Lambda$ of simultaneous evaluation at $z^v$ for $v\in A_0$ let $M_s$ count the ternary vectors of weight $s$ for $1\le s\le q$. We have

~~~math
                 \ln M_s\le \frac{Cs}D(1+\ln(q/s)),                   \tag{3}
~~~

with log zero taken as minus infinity. Indeed the [stable Gaussian bound (12)](reading-the-same-bits-at-capacity-by-changing-few-positions-in-each-permutation.md#keeping-the-full-slope-in-the-cyclic-quotient) gives $`\sum_{u\in\Lambda}\exp(-\|u\|^2/(2\sigma^2))\le(1-\exp(-c D/\sigma^2))^{-q}`$ for an absolute $c>0$, since $\exp(2B_{A_0}/q)\sim D$. Use $\sigma^2=cD/(2+2\ln(q/s))$ and $`\|u\|^2=s`$ for the vectors counted.

## How often two spaces can meet after a shift

Let $W,V$ be nonzero rational subspaces of $\mathbb Q(\beta)$ of dimensions $r,s$. For $1\le v\le L^{20}$ and a positive integer $J$ with $vJ\le f$, we claim

~~~math
       \boxed{\displaystyle
       \mathbb E_{0\le h\lt J}\dim_{\mathbb Q}(W\cap\beta^{vh}V)
                \ll \frac{rs\,v^2 (\ln(2f))^3}{J}.}                   \tag{4}
~~~

The choice of $h$ is uniform over the integers. We prove this without any condition on coincidences among powers of conjugates.

### Choosing embeddings

There are $\gg f/\ln(2f)$ conjugates $\beta_i$ with $|\ln|\beta_i||\le10/f$ whose arguments in turns have pairwise circular distances at least $1/f$. To prove this, put $w_i=\beta_i/\max(1,|\beta_i|^2)$. For distinct conjugates,

~~~math
      \frac{|\beta_i-\beta_k|}
           {\max(1,|\beta_i|)\max(1,|\beta_k|)}
                       \le |1-w_i\overline{w_k}|.
~~~

For two points in the closed disk this follows by squaring. Invert both if both are outside, and for a mixed pair there is equality. The discriminant is a nonzero integer, so the sum of $\ln|1-w_i\overline{w_k}|$ over ordered pairs $i\ne k$ is at least $-2(f-1)H$. With $a=1-1/f$ use $`|1-az|\ge\sqrt a\,|1-z|`$ for $|z|\le1$, include the diagonal at cost $f\ln f$, and expand the logarithm. This gives

~~~math
                \sum_{k=1}^f\frac1k\left|\sum_i w_i^k\right|^2
                       \ll f\ln(2f).
~~~

The harmonic extension of the Fejér kernel

~~~math
          K_M(z)=1+2\mathop{\mathrm{Re}}
                      \sum_{k=1}^{M}(1-k/(M+1))z^k
~~~

is nonnegative on the disk by its boundary values. At $M=\lfloor f/100\rfloor$ we obtain $\sum_{i,l} K_M(w_i\overline{w_l})\ll f^2\ln(2f)$. For two conjugates satisfying the radial condition and at angular distance at most $1/f$, each of the first $\lfloor M/2\rfloor$ real parts before weighting is bounded below by a positive constant, with the others nonnegative. Thus there are $O(f\ln(2f))$ such close pairs. Since $\sum_i|\ln|\beta_i||=2H$, at least half the conjugates satisfy the radial condition. Retaining vertices earlier in a random ordering than all their neighbors in the close-pair graph gives the claimed separated set, by Cauchy–Schwarz applied to the sum of reciprocal closed degrees.

Keep a subset $U$ of $\gg f/(v\ln(2f))$ of these embeddings with arguments in one interval of length $1/(2v)$. The arguments after powering by $v$ are separated by at least $1/f$ on the circle.

### Balancing rows and averaging

Evaluate a rational basis of $W$ on $U$. For $\lambda=2r/|U|$, we can keep at least half of these rows so that deleting any further $b$ of them lowers the complex matrix rank by at most $\lambda b$. Indeed whenever this fails, delete a violating set. The total rank loss cannot exceed $r$, so fewer than half the original rows can be deleted. On the remaining set $U'$ retain a maximal independent set of columns to obtain a full column rank matrix $A$.

There are positive row scalings such that the orthogonal projection $P$ onto the resulting column space has every diagonal entry at most $2\lambda$. For nonnegative weights $x_i$ the greedy row basis $B$ selected in order of increasing weight satisfies

~~~math
           \sum_{i\in B}x_i
             =\int_0^\infty
                (\mathop{\mathrm{rank}} A-
                  \mathop{\mathrm{rank}} A_{\{i:x_i\le t\}})\,dt
             \le \lambda\sum_i x_i.
~~~

Here the subscript restricts the rows. Thus by Cauchy–Binet,

~~~math
              g(x)=\ln\det(A^*\mathop{\mathrm{diag}}(e^{-x_i})A)
                         +\lambda\sum_i x_i
~~~

is bounded below on the nonnegative orthant by the smallest log squared absolute determinant of a row basis. At a minimizer there of $`g(x)+\delta\|x\|^2`$ for $\delta>0$ we have $`2\delta\|x\|\to0`$ as $\delta\downarrow0$ by comparison with zero. The partial derivatives are $\lambda-P_{ii}+2\delta x_i$ with scaling $e^{-x_i/2}$. They are nonnegative even on the boundary. Choose $\delta$ small enough.

Use the same row scalings on $V$ and let $P'$ project onto its resulting column space. Its rank is at most $s$. Write $`T_h=\mathop{\mathrm{diag}}(\beta_i^{vh})_{i\in U'}`$. For $d_h=\dim_{\mathbb Q}(W\cap\beta^{vh}V)$ the ranges of $T_hP'$ and $P$ have intersection of complex dimension at least $d_h |U'|/f$. Indeed evaluate a rational basis of the intersection in the field at all embeddings. This matrix has rank $d_h$ by extending to a basis of the field and using the nonsingular power-basis Vandermonde matrix. The Galois group of the normal closure acts transitively on rows and preserves their independence, as seen from the minors. A random Galois translate of an independent set of $d_h$ rows meets $U'$ in $d_h |U'|/f$ rows on average. Hence restriction to $U'$ retains at least this rank. Positive row scalings preserve it. Since all singular values of $T_h$ are at least $e^{-10}$ by $vh\le f$, we obtain

~~~math
             \mathop{\mathrm{tr}}(P T_h P'T_h^*)
                           \ge e^{-20}d_h |U'|/f .
~~~

Indeed $`T_hP'T_h^*`$ dominates $e^{-20}$ times the orthogonal projection onto the range of $T_hP'$.

For any unit vector $u$ in the range of $P'$ we have

~~~math
       \frac1J\sum_{h=0}^{J-1}\|P T_h u\|^2
         \ll \lambda(1+f\ln(2f)/J).
~~~

Indeed every entry of $P$ has absolute value at most $2\lambda$. The geometric average $J^{-1}\sum_h(\beta_i^v\overline{\beta_l^v})^h$ is bounded on the diagonal and off the diagonal has modulus $O(1/(J\theta_{il}))$ for the positive angular distance $\theta_{il}$ in turns of the powered conjugates. This uses the uniform upper bound $e^{20}$ on the modulus at exponent $J$ and $`|1-r'e^{2\pi i\theta}|\gg\|\theta\|_{\mathbb R/\mathbb Z}`$ for all $r'\ge0$. By separation, $\sum_{l\ne i}1/\theta_{il}\ll f\ln(2f)$ for each $i$. Expand the squared norm and use $2|u_i u_l|\le |u_i|^2+|u_l|^2$ to prove the estimate. Sum over an orthonormal basis of the range of $P'$ and use $|U'|\ge|U|/2\gg f/(v\ln(2f))$ and $J\le f$. This proves (4).

## Minimal relations up to translation

Fix a positive integer $B$ and a set $A_0\subseteq A\subseteq[1,L^{20}]\cap\mathbb Z$. Define

~~~math
       \Delta=\lceil n/L^{100B}\rceil,\qquad
       J=\lfloor n/L^{100B+25}\rfloor,\qquad
       E_A=\{i\in[0,q)\cap\mathbb Z:
                         [vi]_q\lt q-\Delta\text{ for all }v\in A\}.
~~~

Consider signed words $`u_i\in\{0,1,-1\}`$ supported on $E_A$ with

~~~math
                  \sum_i u_i\beta^{[vi]_q}=0
                              \qquad(v\in A).                          \tag{5}
~~~

Call a nonzero such word minimal if no nonempty proper subset of its support, retaining the specified signs, satisfies all of (5). Count the translation orbits containing at least one such minimal word of weight $m$ by $R_m$. Translations are cyclic on the input sites. A translated word need not satisfy (5) or have support in $E_A$. The following estimate is uniform in $A$:

~~~math
              \boxed{\displaystyle
        \ln R_m \le C_B\, \frac{m\ln(Lm)}D
                      \qquad (1\le m\le q^{1/3}).}                    \tag{6}
~~~

Choose one representative as above from each orbit counted. A shift by $0\le h<J$ of a representative has the effect of multiplying its readings at each $v\in A$ by $\beta^{vh}$, also on any restriction of the word. Indeed $vJ\le\Delta$ and the support is in $E_A$. Therefore the shifted word is a minimal solution of the equations, now without requiring the support condition.

Set $K=\lfloor J/(m^2L^{100})\rfloor$, which tends to infinity uniformly on this range. Take any ordered $K$ representatives, repetitions allowed. There are at least $(J/2)^K$ choices of individual shifts such that, for **each** $v\in A$, the spaces

~~~math
         \mathop{\mathrm{span}}_{\mathbb Q}
                  \{\beta^{[vi]_q}:i\text{ in the shifted support}\}
~~~

of the $K$ shifted words are in direct sum. Choose the shifts successively. In (4) take $V$ to be the new space before shifting and $W$ the sum of the previous spaces. Their dimensions are at most $m$ and $Km$, respectively. Also $vJ\le f$. Summing the failure bound over $v\in A$, the excluded fraction is at most $C K m^2 L^{63}/J<1/2$ for large $n$. The empty previous sum needs no test.

The supports of these shifted words are disjoint by directness at slope one. Their sum is a ternary word of weight $Km$ in $\Lambda$. It determines the shifted words up to ordering. Indeed for any subset of the total support satisfying all the equations (5), the part of the subset in each constituent support satisfies them too, by directness at each $v$. Hence the inclusion-minimal nonempty subsets satisfying the equations are exactly the constituent supports. Their signs are read off from the sum. Each shifted word in turn identifies its orbit representative and its shift, since a vector on a prime cycle of weight strictly between zero and $q$ has trivial translation stabilizer. Consequently

~~~math
              R_m^K (J/2)^K\le K!\,M_{Km}.
~~~

By (3) and $2K/J\le1$ this gives (6), since $\ln(q/(Km))\ll_B \ln(Lm)$. The comparison with a large weight $Km$ is the reason $\ln(Lm)$ appears in place of $\ln q$.

## Excluding the shortest relations

Starting with $A=A_0$ we enlarge $A$ inside $[1,L^{20}]$ until **all** nonzero signed solutions of (5) supported on $E_A$ have weight greater than $10L$. For a step of the construction suppose all have weight at least $d$. Every solution of weight $m<2d$ is minimal, since otherwise both a proper subword and its complement are nonzero solutions supported on $E_A$. For $d\le 10L$, the number of orbits at these weights is by (6) at most

~~~math
              2d\exp(C_B d\ln L/D).
~~~

For each such orbit the chance to satisfy the additional vanishing in $R_q$ at a uniform new slope $v\in[1,L^{20}]\cap\mathbb Z$ is at most $L^{-15}$ for large $n$, by the first consequence before (3). Any translate satisfying (5) at the new slope must pass this test. Independent choices, discarding repeats afterwards, show that at most $`C'_B(1+d/D)`$ added slopes suffice to remove every one of these orbits. The new allowed support is a subset of the previous one. Double $d$ and continue.

In fact the total number added is $O_B(1+L/D)$. To see the constant term, a nonzero ternary word in $\Lambda$ has weight at least $\exp(2 B_{A_0}/q)\ge D/2$ by the rank-one determinant bound used for (3). So start at $d=\max(1,\lfloor D/2\rfloor)$, and sum the geometric progression through $10L$.

### Enforcing the allowed support with actual readings

Use offset zero at the final set $A$. Split it arbitrarily into groups of at most $B$ slopes. For each group take its product $w$ and add two readings at slope $w$, with offsets zero and $a=\lceil n/L^{10}\rceil$. These slopes are at most $L^{20B}<q$, and $a\le f$. For a common signed relation, subtract $\beta^a$ times the zero-offset equation from the other one after lifting. This leaves a nonzero scalar times the sum on the sites where $[wi]_q\ge q-a$, with exponents shifted to $[0,a)$. All coefficients there vanish by degree.

If $[vi]_q\ge q-\Delta$ at any slope in the group, then $[wi]_q\ge q-a$ since $(w/v)\Delta\le a$. Thus the support of every common signed return lies in $E_A$. The total number of rows is at most $|A|+2\lceil |A|/B\rceil$, giving (1) on taking $B\ge 2/\epsilon$. All nonzero returns have weight greater than $10L$.

## Recovering the two ranges

Each solution of (5) on $E_A$ splits into disjoint minimal solutions by successively extracting a minimal nonempty signed subword. Every part has weight greater than $10L$. For each part of size $h\le \exp(c_B D)$ the number of choices is at most

~~~math
                    q R_h
              \le\exp\left(h/10+C_B h
                                  \frac{\ln L+\ln h}D\right)
              \le\exp(h/5)
~~~

by (6), taking $c_B$ sufficiently small and using $\ln L=o(D)$. We take $c_B<1/20$ throughout so (6) applies. The possible ordered compositions of $m$ into sizes greater than $10L$ number at most $\sum_{k\le m/(10L)}\binom{m}k=\exp(o(m))$ uniformly for $m>10L$ by the binomial entropy bound. Thus through weight $\exp(c_B D)$ there are at most $\exp(m/4)$ signed returns at each weight. For $m\ge q\exp(-c_B D)$ this same bound follows directly from (3), decreasing $c_B$ if necessary.

Each particular signed return of weight $m$ is a difference from a uniform word with probability $2^{-m}$, since it prescribes exactly $m$ bits. The sum of $\exp(-(\ln2-1/4)m)$ over $m>10L$ is less than $q^{-2}$ for large $n$. This proves (2).

At $D=o(\ln n)$ there is still a middle range of distances between the two bounds in (2). The argument counts a minimal word of weight $m$ by shifting copies until their total weight is of order $J/(m L^{100})$. This leaves the $\ln m$ term in (6). It does not prove full recovery at these shorter lists or an absolute lower bound on $H$.
