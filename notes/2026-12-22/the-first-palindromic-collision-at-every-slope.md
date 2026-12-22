# The first palindromic collision at every slope

## The profile in the prime cycle

Let $p$ be a prime and suppose a reciprocal nontorsion algebraic unit $\alpha$ of degree $d$ reduces to $`x\in\mathbb F_p^\times`$ at a prime of $F=\mathbb Q(\alpha)$ over $p$. Use the notation

~~~math
   \lambda=\ln p,\qquad H=\ln M(\alpha)\le 1/1000,\qquad
   \nu=\#\{\sigma:F\hookrightarrow\mathbb C:|\sigma\alpha|=1\},
   \qquad D=d\ln(2d).
~~~

Assume $\lambda\ge C D$ for a sufficiently large absolute $C$. This includes all sufficiently large inputs of the [palindromic prefix test](../2026-12-21/a-tauberian-test-from-one-count-of-palindromic-sums.md#the-short-prefix-and-the-lift). For $m\ge1$ use either one of the following sets, choosing the sign once,

~~~math
       A_m=\sum_{i=1}^m\{0,x^i\pm x^{-i}\},\qquad
       V_m=m H+\tfrac12\nu\ln m,\qquad T_m=\min(V_m,\lambda).
~~~

At $`z\in\mathbb F_p^\times`$ write $`N_m(z)`$ for the largest number of **distinct pairs of residues** in $`A_m^2`$ with the same value of $a+zb$. Write $R(z)$ for the first radius with $`N_m(z)>1`$ and $R'$ for the first with $`|A_m|^2>p`$.

**Theorem.** Every slope has a number $h(z)\in[0,\lambda/2]$. Simultaneously for all slopes and all radii, with absolute implied constants,

~~~math
 \boxed{\begin{aligned}
      \ln|A_m|&= T_m+O(D),
      \\ \ln |A_m+z A_m|&=\min(2T_m,T_m+h(z),\lambda)+O(D),
      \\ \ln N_m(z)&=2T_m-\min(2T_m,T_m+h(z),\lambda)+O(D),
      \\ V_{R(z)}&=h(z)+O(D),\qquad V_{R'}=\lambda/2+O(D).
 \end{aligned}}                                                       \tag{1}
~~~

The same $h(z)$ works for both signs. In particular the first collision determines the log count and log largest fiber at every other radius to within $O(D)$. At the original slope $x$ one has

~~~math
      \boxed{\displaystyle
        2R(x)H+\nu\ln R(x)=\ln p+O(D),\qquad
                    0\le R'-R(x)\ll D/H.}                           \tag{2}
~~~

The error is independent of the bit length at fixed degree. The earlier [bound (7)](../2026-12-21/a-tauberian-test-from-one-count-of-palindromic-sums.md#why-both-integer-thresholds-agree-exactly) had error $O(d\ln\ln p)$ in the first equation without the neutral term.

The number of slopes that have already had a collision satisfies

~~~math
 \boxed{\displaystyle
        \ln\#\{z:R(z)\le m\}=\min(2V_m,\lambda)+O(D).}                \tag{3}
~~~

Moreover, intersecting this set with **any multiplicative subgroup of index $I$** decreases the lower bound by at most $2\ln I$ in addition to the $O(D)$ error. In particular this applies to the powers of $x$. These estimates concern the actual incidence of a repeated value. A log size estimate with an error term would not by itself imply injectivity or its failure.

## The size of the two sets over the number field

Put $E=\mathbb Q(\alpha+\alpha^{-1})$. The involution $\iota$ sending $\alpha$ to $\alpha^{-1}$ has fixed field $E$, with $[F:E]=2$. Write $`B_m`$ for the set obtained by replacing $x$ with $\alpha$ in $`A_m`$. It lies in $E$ for the plus sign and the line $`\{b:\iota b=-b\}`$ over $E$ for the minus sign. In either case $\iota b=\pm b$. In particular ratios of two nonzero members lie in $E$.

For each embedding $\sigma$ of $E$ take an extension to $F$ with $\gamma$ the image of $\alpha$, put $`r_\sigma=|\ln|\gamma||`$, and choose the bound

~~~math
       L_\sigma=
       \begin{cases}
          2m & r_\sigma=0,
          \\ 2e^{mr_\sigma}/(1-e^{-r_\sigma}) & r_\sigma>0 .
       \end{cases}
~~~

At either extension all $`b\in B_m`$ have magnitude at most $`L_\sigma`$. Counting nonreal conjugate embeddings separately, we have

~~~math
                     \sum_\sigma \ln L_\sigma=V_m+O(D).              \tag{4}
~~~

Indeed $`\sum r_\sigma=H`$, exactly $\nu/2$ of the $`r_\sigma`$ vanish and $`\sum_{r_\sigma>0}\ln^+(1/r_\sigma)\ll D`$ by the [bound on close pairs (4)](../2026-12-21/a-uniform-count-at-all-degrees-for-binary-sums-with-neutral-conjugates.md#the-cost-of-close-pairs).

Here is the packing estimate we use on either line. If the coordinate bounds are $`M_\sigma>0`$, equal at conjugate embeddings, and every nonzero difference $b$ between the points satisfies $`\prod_\sigma |\sigma b|\ge e^a`$ using one extension per embedding, then the number of points is at most

~~~math
                      3^{d}\max(1,e^{-a}\prod_\sigma M_\sigma).      \tag{5}
~~~

Divide each coordinate by its bound. The sup distance is at least $`(e^a/\prod M_\sigma)^{2/d}`$. The scaled space has real dimension $d/2$, since each line has dimension one over $E$. Compare the volumes of disjoint open balls of half the separation to the enclosing ball. The argument uses complex absolute values in the sup norm. For an integral difference the product squared equals the absolute norm in $F$ and hence (5) applies with $a=0$.

In fact

~~~math
                              \ln|B_m|=V_m+O(D).                     \tag{6}
~~~

Only the lower bound remains. Map the ordinary binary readings $`y=\sum_{i=1}^m b_i\alpha^i`$ to $y\pm\iota y$. Differences within a fiber lie on the opposite line. At a contracting place they are bounded by $`(1-e^{-r_\sigma})^{-1}`$, and at the other extension by the same number since the two magnitudes agree. At a neutral embedding use $m$. Subtract a fixed member of the fiber. Equations (4)–(5) give at most $\exp((\nu/2)\ln m+O(D))$ possible differences. The [uniform ordinary support theorem (1)](../2026-12-21/a-uniform-count-at-all-degrees-for-binary-sums-with-neutral-conjugates.md#the-number-of-distinct-sums) gives $\exp(mH+\nu\ln m+O(D))$ distinct ordinary readings, proving (6).

Let $\mathfrak p$ denote the chosen prime of $F$. It is distinct from $\iota\mathfrak p$, since $x^2\ne1$ by the bound $`|N_{F/\mathbb Q}(\alpha^2-1)|\le2^d e^{2H}<p`$. Two elements of $`B_m`$ identified on reduction have difference divisible by both primes. Thus (5) applies with $a=\lambda$ inside each residue, proving the first line of (1) by (6). In particular there is exact injectivity if $`V_m<\lambda-C_1D`$ with $`C_1`$ sufficiently large, by comparing the product of the $`2L_\sigma`$ with $p$.
## Why a slope has only one parameter

For $u\in E^\times$ write $\mathfrak b(u)$ for the denominator ideal in $`\mathcal O_E`$ and use the log height relative to $E$,

~~~math
       H_E(u)=\ln N\mathfrak b(u)+
                     \sum_\sigma\ln\max(1,|\sigma u|).
~~~

Let $h(z)$ be the minimum of $\lambda/2$ and the least $`H_E(u)`$ for a lift of $z$ at $\mathfrak p$. Rational lifts exist. The following estimate also proves finiteness at bounded height,

~~~math
                 \#\{u\in E^\times:H_E(u)\le t\}
                                    \le \exp(2t+O(D))\qquad(t\ge0).  \tag{7}
~~~

Indeed the absolute discriminant of $E$ has log size $O(D)$ by the tower formula and $`|\mathrm{disc}(F)|\le d^d e^{2(d-1)H}`$ from the power basis Vandermonde. Put $f=d/2$. By Minkowski's convex body theorem there is a nonzero $b\in\mathfrak b(u)$ with

~~~math
          |\sigma b|\le \frac{C_2|\mathrm{disc}(E)|^{1/(2f)}e^{t/f}}
                                     {\max(1,|\sigma u|)} .
~~~

Indeed the product of the bounds is at least $`C_2^f|\mathrm{disc}(E)|^{1/2}N\mathfrak b(u)`$, sufficient by the usual covolume formula for ideals. Both $b$ and $bu$ are integral with all embeddings bounded by the numerator. Applying (5) to each counts at most $\exp(2t+O(D))$ possible pairs. This proves (7).

Write $`V=V_m`$, $h=h(z)$. Take one representative in $`B_m`$ of each member of $`A_m`$. Any collision on distinct residue pairs gives a ratio of two nonzero differences lifting $z$, of height at most $V+O(D)$. Indeed the two differences belong to the same line, and the height in $F$ of their projective pair is at most $`2\sum_\sigma\ln(2L_\sigma)`$ by integrality. It equals twice the height in $E$ of the ratio. Thus

~~~math
                      N_m(z)>1\quad\Longrightarrow\quad h\le V+O(D). \tag{8}
~~~

To handle **all** slopes with one argument, a lift $u$ can be chosen with $`H_E(u)=h+O(D)`$. This is automatic for $`h<\lambda/2`$. Otherwise use the first radius with $`|A_m|>\sqrt p`$, which exists by the first line of (1). At that radius $V=\lambda/2+O(D)$ since $`V_1=H`$, the increments of $`V_m`$ are $O(d)$ and $\lambda\ge CD$. For every $z$ there is a collision there by counting pairs. Its ratio gives the required lift.

Fix this $u$ and write $\mathfrak b=\mathfrak b(u)$. Count the native outputs $a+u b$ on the representatives. Their embedding bounds are $`2L_\sigma\max(1,|\sigma u|)`$. Every nonzero output difference has principal fractional ideal contained in $`\mathfrak b^{-1}\mathcal O_F`$, so (5) applies with packing parameter $-\ln N\mathfrak b$. For outputs with the same reduction both primes $\mathfrak p,\iota\mathfrak p$ divide the numerator, since $u$ is fixed and integral there. This increases the packing parameter by $\lambda$. Thus

~~~math
 \begin{aligned}
  \ln\#\{\text{native outputs}\}&\le V+h+O(D),
  \\ \ln\#\{\text{native outputs in one residue}\}
                              &\le (V+h-\lambda)_++O(D).
 \end{aligned}                                                       \tag{9}
~~~

Inside one native output any two pairs differ by $(-u c,c)$. The second-coordinate differences $c$ belong to $`\mathfrak b\mathcal O_F`$ by integrality of both coordinates. At each embedding they are bounded by $`2L_\sigma/\max(1,|\sigma u|)`$. Apply (5) to the second coordinates using these differences and packing parameter $\ln N\mathfrak b$. More explicitly, subtract a fixed pair in this fiber before packing. Its log size is at most $`(V-h)_++O(D)`$.

If $V\le\lambda$, combining these two counts gives

~~~math
   \ln N_m(z)\le (V-h)_++(V+h-\lambda)_++O(D)
                       =2V-\min(2V,V+h,\lambda)+O(D).
~~~

The matching upper bound for the log size of the sumset follows from (9), the number of pairs and the field size. Their product must account for all $`|A_m|^2`$ pairs, so both estimates are equalities up to the indicated errors. For $V>\lambda$, use $`|A_m|\le |A_m+zA_m|\le p`$ and $`|A_m|^2/p\le N_m(z)\le |A_m|`$. This proves the two middle lines of (1).

By (8) there is no collision at $`V<h-C_3 D`$. The fiber estimate forces a collision as soon as $`V>h+C_3 D`$, taking $`C_3`$ sufficiently large. The bounded increments of $`V_m`$ prove the assertion about $R(z)$. At $z=x$ every lift $u\in E$ differs from $\alpha$, so the numerator ideal of $u-\alpha$ has norm at least $p$. Hence

~~~math
                  \lambda\le 2H_E(u)+H+d\ln 2 .
~~~

This gives $h(x)=\lambda/2+O(d)$, proving (2) since $`V_m`$ grows by at least $H$ per step.

## Counting the slopes that have collided

Write $`G\le\mathbb F_p^\times`$ for a subgroup of index $I$, and $`W=\min(V_m,\lambda/2)`$. By (7) and (8) the number of slopes with a collision is at most $\exp(2W+O(D))$, using the field size if $`V_m`$ is large.

For the lower bound reduce $m$ if necessary to the largest $j\le m$ with $`V_j\le\lambda/2`$. Then $`V_j=W+O(d)`$. We have $`|A_j|\ge2`$ since $x\ne\pm1$ and $x^2\ne-1$, the latter by $`|N_{F/\mathbb Q}(\alpha^2+1)|<p`$. Among nonzero members of $`A_j`$ count ordered pairs $(a,b)$ in the same coset of $G$. Cauchy–Schwarz gives at least

~~~math
                     (|A_j|-1)^2/I\ge \exp(2W-O(D))/I
~~~

such pairs. Each gives $z=a/b\in G$ with $R(z)\le j$ by comparing $(a,0)$ and $(0,b)$. For each $z$ the number of these pairs is bounded by $`N_j(-z)`$ and $h(-z)=h(z)$. From (1), since $`V_j\le\lambda/2`$, this bound is at most $`\exp((W-h(z))_++O(D))`$.

The slope $1$ already gives the lower bound if $`W\le\ln I+C_4 D`$, with $`C_4`$ a large absolute constant. Otherwise put $`t=W-\ln I-C_4D>0`$. By (7), summing in unit height intervals, the number of pairs from slopes of height less than $t$ is at most

~~~math
                 \sum_{0\le i\le\lfloor t\rfloor}
                             \exp(2i+W-i+O(D))
                      \le\exp(W+t+O(D)).
~~~

Take $`C_4`$ large enough that this is at most half the pairs. Each remaining slope accounts for at most $I\exp(O(D))$ pairs. Consequently

~~~math
          2W-2\ln I-O(D)\le
                   \ln\#\{z\in G:R(z)\le m\}\le 2W+O(D).
~~~

This proves (3) and the subgroup assertion. In particular if $`V_m\le\lambda/2`$, the number of slopes divided by $`|A_m|^2`$ lies between $\exp(-O(D))$ and $\exp(O(D))$ in the full group.
