# The overlap and every other block in one prime cycle

## A necessary configuration for failure

For an $N$-bit prime $p$ and $x$ of order at least $N$, use

~~~math
       A_l=\sum_{j=0}^{l-1}\{0,x^j\}\subset\mathbb F_p,
       \qquad S_l=\ln|A_l| .
~~~

Uniform growth means $`S_N\ge cN`$ for some absolute $c>0$ at every sufficiently large bit length and every such input. We show what **any failure** forces, without assuming a speed of decay or the leading constant in a degree bound.

**Theorem.** If uniform growth fails, there are arbitrarily large $m$, with $N=m\lceil\ln m\rceil$, at each of which at least $2^{(1-o(1))N}$ different $N$-bit primes admit inputs as above with the following properties. Write

~~~math
 \begin{gathered}
        A=A_m,\qquad W=x^m,\qquad S=S_m,\qquad s=S/m,
        \\ D=(A-A)\cap W^{-1}(A-A),\qquad B=\ln|D|.
 \end{gathered}
~~~

Along the sequence $s\to0$, $B\to\infty$, and

~~~math
 \boxed{\begin{aligned}
       &S_N/N\sim s/2,\qquad B\sim S/2,
       \\ & S_l=\frac{1+l/m}{2}S+o(S)
                      \qquad (m\le l\le C m)
 \end{aligned}}                                                        \tag{1}
~~~

uniformly for each fixed $C>1$. We may require that each fixed positive integer divides $m$ eventually.

There is an absolute $\gamma>0$ with the following property. Take $K=\lfloor s^{-\gamma}\rfloor$ and any integer $1\le r\le\exp(s^{-\gamma})$. For any $1\le k\le K$, each of the two maps

~~~math
 \begin{aligned}
      (r(A-A))^k&\longrightarrow\mathbb F_p,
          & (y_j)&\longmapsto\sum_{j=0}^{k-1} W^{2j} y_j,
      \\ (rD)^k&\longrightarrow\mathbb F_p,
          & (y_j)&\longmapsto\sum_{j=0}^{k-1} W^j y_j
 \end{aligned}                                                         \tag{2}
~~~

has **at most $\exp(s^\gamma S)$ tuples over any value**. Here $rD$ denotes an iterated sumset. The total error in (2) is independent of $k$ in the indicated range. In particular

~~~math
 \boxed{\begin{aligned}
     &\ln |A+WA|=(3/2+o(1))S,\qquad
       2S-s^\gamma S\le\ln|A+W^2 A|\le2S,
     \\ &\ln \left|\sum_{j=0}^{k-1}W^{2j} A\right|\ge kS-s^\gamma S,\qquad
       \ln\left|\sum_{j=0}^{k-1}W^j D\right|\ge kB-s^\gamma S .
 \end{aligned}}                                                        \tag{3}
~~~

Thus adjacent binary blocks lose half a block in logarithmic size. With one intervening block omitted, a growing list of blocks loses a vanishing fraction of **one** block. The overlap itself has this latter property at consecutive shifts. This leads to a [rank formula for matrices of shifts](a-linear-rank-formula-for-subset-sums-on-a-grid.md).

In particular a sufficient positive result is to exclude the simultaneous behavior (1)–(3) for sequences in prime cycles. The argument establishes the necessary configuration. It does not exclude it.

## Selecting a degree and a length

Assume failure. Let $h(L)$ be the least positive log Mahler measure of an algebraic unit of degree at most $L$. By the [unit criterion and degree bound](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#the-minimum-over-units),

~~~math
                   h(L)\downarrow0,\qquad
                   h(L)\gg(\ln\ln L/\ln L)^3 .
~~~

There are arbitrarily large $L$ with

~~~math
        H=h(L),\qquad h(L(\ln L)^6)\ge (1-H^{1/8})H .                  \tag{4}
~~~

Indeed take $`L_j=2^{j^2}`$. In $`J\le j<2J`$ the log decreases sum to $O(\ln J)$. Some one is $`O(\ln J/J)=o(h(L_j)^{1/8})`$, and $`L_{j+1}>L_j(\ln L_j)^6`$ eventually.

Choose a unit $\alpha$ realizing $H$, with minimal polynomial $P$ and degree $d\le L$. Until reduction to a prime, use the same notation for sets and counts in $\mathbb Z[\alpha]$, replacing $x$ by $\alpha$. For a polynomial $F$ put $`H_F=\ln M(F)`$, with $M(F)$ its Mahler measure. Write $`B_u(P,v)`$ for the minimum of log covolume plus $u$ times codimension over sublattices of the fitting multiples of $P$ at length $v$, and use the greatest-rank optimizer with codimension $`k_u(P,v)`$. Put $u=\ln\sqrt2$.

We need the following consequence of the [power comparison (2), (9) and (10)](../2026-12-22/a-power-comparison-of-ordinary-and-collision-counts.md#comparing-the-two-counts-at-the-original-reading). At a width $v$ with $`S_v/v\le 3H`$ and for an absolute $c>0$,

~~~math
 \begin{aligned}
        &k_u(P,j)\ll H^c vH\qquad (v/2\le j\le v),
        \\ &B_u(P,v)=S_v+O(H^c vH).
 \end{aligned}                                                         \tag{5}
~~~

Indeed the fair collision log rate $t$ is at most $3H$. The least log measure along powers in $\mathbb Q(\alpha)$ is $H$ by (4) and minimality through degree $d$. Thus the cited hypothesis $H\ge\exp(-t^{-c})$ holds. Its codimension estimate at $\sqrt t$ implies the first assertion by nesting, and its two comparisons with the collision log give the second.

Fix $b>0$ with $`200b<\min(c,1/48,1/8)`$. Let $`m_0`$ be the **first** positive length at which

~~~math
                         S_{m_0}\le(2-H^{20b})m_0 H .
~~~

It exists and $`m_0\le L(\ln L)^6/2`$ for large $L$, by the norm packing estimate $`S_v\le vH+d\ln(6v)`$ and the degree bound. This estimate follows by covering the embedding box of side lengths at most $`2v\max(1,|\sigma\alpha|)^v`$ by cells of side $1/2$, using both coordinates at one embedding in each complex pair. Distinct readings differ somewhere by at least one in modulus, by the integer norm. Also $`m_0>d`$ since the first $d$ positions are independent. In particular $`m_0H\to\infty`$, and (5) gives $`d\ll H^c m_0H`$.

Put $`K_0=\lceil H^{-2b}\rceil`$, $g=(\lfloor\sqrt{\ln(1/H)}\rfloor)!$ and take the first $`M=\lceil 10 d K_0\rceil`$ multiples of $g$ at or above $`m_0`$. At every one of these lengths $m$,

~~~math
 \begin{gathered}
     E=mH,\qquad m-m_0\ll H^{150b}E,\qquad
     S_m=(2-H^{20b})E+O(H^{150b}E),
     \\ d\ll H^{200b}E,\qquad m\le L(\ln L)^6 .
 \end{gathered}                                                         \tag{6}
~~~

Here $g=H^{-o(1)}$, and the first crossing has error at most $2H$ by monotonicity of the unnormalized counts. Each additional position costs at most $\ln2$.

## Many integer evaluations at one length

We can choose one of the lengths in (6) such that for **every** $`2\le a\le K_0+1`$,

~~~math
           \ln|\mathrm{Res}(P,T^{2m}-a^2)|
                               \ge 2E-O(H^{120b}E).                   \tag{7}
~~~

The resultants are nonzero since $\alpha$ is a unit. At each exterior root $z$ and each $a$, discard the candidate $m$ nearest to $`\ln a/\ln|z|`$, choosing one at ties. This removes at most $`dK_0`$ candidates. At an interior or unit root the factor $`|z^{2m}-a^2|`$ is at least three. At an exterior root the normalized factor is at least

~~~math
     \frac{|z^{2m}-a^2|}{|z|^{2m}}
                  \ge |1-\exp(2\ln a-2m\ln|z|)|.
~~~

If $`m_0\ln|z|<(\ln2)/4`$ there is no negative log loss. Otherwise, for a candidate $j$ steps from the omitted one the last expression is at least $`c_0\min(1,jg/m_0)`$ for some absolute $`c_0>0`$, because the distance to the target is at least $jg/2$. The total negative log loss for this root and $a$, averaged over survivors, is therefore $`O(1+\ln(m_0/(Mg)))`$ by summing $\ln j$. Averaging the sum over all roots and all $a$ and choosing a candidate bounds that sum by

~~~math
        O\big(K_0d\ln(e m_0/d)\big)\ll H^{120b} E ,
~~~

using (6) and monotonicity of $`y\ln(e m_0/y)`$ for $`y\le m_0`$. This proves (7).

## Why an evaluation almost separates the whole binary block

Retain this $m$ and put $W=\alpha^m$. Write $\mathcal O=\mathbb Z[\alpha]$ and $`J_a=(W^2-a^2)\mathcal O`$. We claim that at every $a$ in (7),

~~~math
             \ln |A\bmod J_a|\ge S-O(H^{100b} E).                    \tag{8}
~~~

Let $I=(P,T^{2m}-a^2)$ in $\mathbb Z[T]$ and write $`I_v`$ for its elements fitting in $v$ positions. Use the same lattice cost and greatest-rank convention. The optimizer at $P,v$ lies inside the optimizer at $`I_v`$ by [nesting](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). Thus throughout the second half of the word both codimensions are $O(H^{200b}E)$ by (5). For $I$ they are nonincreasing there by the two shift inclusions. Choose the last $`j<m`$ at which the codimensions at $j,j+1$ coincide. Then $m-j\ll H^{200b}E$, by the strict decreases thereafter.

At this pair of widths the rational span of the optimizer at $`I_j`$ is the space of fitting multiples of a primitive polynomial $F$, possibly $1$, and the actual lattice is the intersection of that span with $`I_j`$. This is the [consecutive-width argument for ideals with torsion](one-recurrence-for-linear-readings-over-every-field.md#a-comparison-for-an-ideal-with-torsion). The variable is invertible modulo $I$ because $P$ has unit constant term. In particular $F$ divides the polynomial gcd $G$ of the optimizer at $P,j$.

By Jensen on leading coefficients of the optimizer at $P,j$ and monotonicity of cost,

~~~math
         (j-k_u(P,j)) H_G
             \le B_u(P,m)\le (2-H^{20b}/2)E .
~~~

Thus $G$ has unit endpoints, contains $P$, and $`H_G<(2-H^{20b}/3)H`$. Every other nontorsion factor would contribute at least $(1-H^{1/8})H$ by (4) and (6). Therefore $G/P$ is cyclotomic, including the possibility of the empty product. The same proof works at every width $j=m-O(H^{200b}E)$.

If $P\mid F$, the optimizer at $`I_j`$ is a trial at $P,j$. Hence $`B_u(I_m)\ge B_u(P,j)\ge B_u(P,m)-u(m-j)`$ by padding. Otherwise $F$ is cyclotomic of degree $O(H^{200b}E)$. The index of the optimizer in the full shift lattice of $F$ is the size of the image of $F$ in $`\mathcal O/J_a`$ since $j-\deg F\ge d$. Its log is at least

~~~math
       \ln[\mathcal O:J_a]-\ln|\mathrm{Res}(F,T^{2m}-a^2)|
           \ge 2E-O(H^{120b}E)-(\deg F)\ln(1+a^2).
~~~

Indeed quotienting further by $F$ leaves an image of the ring defined by $F,T^{2m}-a^2$. The full shift lattice has covolume at least one. Thus in both cases $`B_u(I_m)\ge S-O(H^{120b}E)`$, using (5). Here monotonicity in width follows by intersecting with the last-coordinate hyperplane, since an active rank-one quotient has length at least one.

Apply the [one-metric formula (1)](one-metric-for-all-alphabets-and-all-images.md#a-minimum-of-affine-functions) at $P,m$ to $`I_m`$. Every trial contains the optimizer at $P,m$ and thus has codimension at most $`k_u(P,m)`$. Its absolute minor sum is at least its covolume by Cauchy–Binet. The error in that formula is $`O(k_u(P,m)+s^{1/48}S)`$, so (8) follows.

A uniform version for fibers will be useful. For $1\le R\le\exp(H^{-5b})$, each coset of $`J_a`$ contains at most $\exp(O(H^{100b}E))$ distinct elements of $R(A-A)$. Add a representative from $A$ for each occupied residue to the points in a single fiber. The translates are disjoint, and the sum lies in a translate of $(2R+1)A$. The [single cube bound (2)](one-volume-formula-for-all-images-of-an-ordinary-binary-word.md#a-single-projected-cube) and (5) give $`\ln|(2R+1)A|\le S+O(H^{100b}E)`$. Now divide by the count in (8).

## Interpolating the block and the overlap

Fix $`k\le K_0`$ and $1\le r\le\exp(H^{-2b})$. For the first map in (2), a fixed output determines the residue of

~~~math
                 \sum_{j\lt k}a^{2j}y_j\pmod{J_a}
                      \qquad(2\le a\le k+1).
~~~

These evaluated sums all lie in $R(A-A)$ with $R\le\exp(H^{-5b})$, since $`\ln r+O(K_0\ln K_0)\le H^{-5b}`$. Thus each has at most $\exp(O(H^{100b}E))$ possibilities. Interpolation at the distinct integers $a^2$ determines the input over $\mathbb Q(\alpha)$ once these sums are known.

For the second map, a fixed output determines $`\sum_{j<k} a^j y_j`$ modulo $(W-a)\mathcal O$. Multiply by $W+a$ to determine

~~~math
                         (W+a)\sum_{j\lt k} a^j y_j\pmod{J_a}.
~~~

Since **both** $`y_j`$ and $`Wy_j`$ belong to $r(A-A)$, the same fiber bound applies. Multiplication by the nonzero $W+a$ is injective in the field. Interpolation at the integers $a$ determines the input. Both log fiber bounds are $`O(K_0 H^{100b} E)`$. By (6), (2) follows over the field with $\gamma=b$.

## Lengths from one block to any fixed multiple

Use the last equal codimensions in the second half of the word for the original kernel of $P$ at $u$. At the earlier width $j$ of this pair its optimizer is the full lattice of fitting shifts of a polynomial $G$ of degree $`d_G`$ by saturation. By (5) we have $`m-j,d_G\ll H^{200b}E`$. As in the proof of (8), $P\mid G$ and $`H_G=H`$. With $`f_G(v)`$ the log volume of the first $v$ shifts, let $`E_G(v)=f_G(v)-vH`$. Then

~~~math
       f_G(j-d_G)\le B_u(P,m),\qquad
                 f_G(m)\le S+O(H^{150b}E).
~~~

The second bound uses (5) and concavity from zero. For fixed $C$ and $m\le l\le C m$, the [angular comparison (5)](the-width-of-every-threshold-for-binary-and-determinant-counts.md) gives

~~~math
             E_G(l)\le E_G(m)+O_C(d_G+E_G(m)/\ln(m/d_G)).
~~~

Indeed the same capped maximum argument applies to any polynomial and iteration uses only a bounded number of doublings. For every integer $1\le R\le\exp(H^{-5b})$, packing the integral remainder points against the first $`d_G`$ coordinate columns, and applying Cauchy–Binet as in [the projection upper bound (9)](../2026-12-22/a-power-comparison-of-ordinary-and-collision-counts.md#comparing-the-two-counts-at-the-original-reading), yields

~~~math
 \begin{aligned}
    \ln|R A_l|
      &\le f_G(l-d_G)+d_G\ln(R+1)+\tfrac12\ln\binom l{d_G}
      \\ &\le S+(l-m)H+O_C(E/\ln(1/H)).
 \end{aligned}
~~~

Indeed counting modulo $G$ suffices for an upper bound, and $`d_G\ln(e l/d_G)\ll_C H^{150b}E`$. Conversely the [earlier count inequality (3)](the-exact-scale-of-the-excess-for-every-integral-recurrence.md#earlier-distinct-remainders-persist) gives $`S_l\ge S+(l-m)H-d\ln64`$. Consequently

~~~math
       \boxed{\ln|R A_l|=(1+l/m)E+O_C(E/\ln(1/H))}
                     \qquad(m\le l\le C m).                          \tag{9}
~~~

Subtracting one pair from a largest fiber of $(a,b)\mapsto a+Wb$ on $A^2$ shows $`B\ge2S-S_{2m}=E+o(E)`$. For the upper bound, if $U\subseteq R(A-A)$ and $WU\subseteq R(A-A)$ then

~~~math
              |U|\,|A_{2m}|\le |(2R+1)A|^2 .
~~~

Indeed choose one representation $a+Wb'$ for each element of $`A_{2m}`$, and map it and $y\in U$ to $(a-Wy,b'+y)$. The total recovers the chosen representation and then $y$. For $U=RD$ use the estimate for the alphabet $2R+1$ following (8), which also holds up to $R=\exp(H^{-5b})$. This gives $`\ln|RD|=E+O(E/\ln(1/H))`$ in the same alphabet range. This proves the overlap estimate.

## Transfer to the prime cycle

At $N=m\lceil\ln m\rceil$ we have $d\ln(2d)=o(N)$ by (6). The [degree-one prime estimate](the-original-prime-size-and-the-same-minimizing-partitions.md#when-the-minimizing-partitions-coincide) using [Thorner and Zaman, Theorem 1.1 and (1.4)](https://arxiv.org/pdf/1803.02823#page=2) supplies $2^{(1-o(1))N}$ distinct $N$-bit primes admitting a root $x$ of $P$. Indeed the log field discriminant is $O(d\ln(2d))$, the relative errors in that estimate tend to zero and the possible exceptional-zero loss in the log count is $O(d\ln(2d))$. The order at each such root is at least $N$, since the log absolute norm of $\alpha^i-1$ for $`1\le i<N`$ is bounded by $NH+d\ln2=o(N)$.

For any nonzero polynomial value at $\alpha$ of a polynomial of degree $l$ and coefficient one-norm $U$, the log absolute norm is at most

~~~math
                           lH+d\ln U .
~~~

Thus reduction preserves all the binary equalities and inequalities up to $N$, since $NH+d\ln(2N)=o(N)$. The same holds for polynomials of degree $`O(mK_0)`$ and log coefficient one-norm $O(\ln m+H^{-5b})$ since $`m K_0 H=o(m)`$ and $dH^{-5b}=o(m)$. This includes the two descriptions of the overlap, all input and output comparisons in (2), and (9). In particular the modular intersection defining $D$ has no additional points. No interpolation is required over the prime field.

Finally $`NH\le S_N\le NH+d\ln(6N)`$. For the lower bound one may use the earlier count inequality at $m,N$ and (6) for large $m$. The upper bound is norm packing. Here $d\ln(6N)=o(NH)$ by (6). This proves (1), and (3) follows by restriction of (2) and counting tuples.
