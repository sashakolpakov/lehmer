# The excess in binary palindromes and the first overflow

The [palindromic test](a-tauberian-test-from-one-count-of-palindromic-sums.md) gives an integer from a single log count. Here we compare the **excess above the linear term** to the ordinary binary excess. This determines how far the first overflow precedes the linear prediction. It also forces a long interval of large discrepancies between counts at two much shorter radii after each sufficiently late jump of the integer.

## Two signs and the ordinary excess

Let $\alpha$ be a reciprocal nontorsion algebraic unit of degree $d$ and log Mahler measure $H$. Write $\iota$ for the involution sending $\alpha$ to $\alpha^{-1}$. Use the following sets and log counts, with the middle site omitted from both paired sets.

~~~math
 \begin{aligned}
 Y_N&=\sum_{i=0}^{N-1}\{0,\alpha^i\},&
 S_N&=\ln|Y_N|, & X_N&=S_N-NH,
 \\ P_m^\pm&=\sum_{i=1}^m\{0,\alpha^i\pm\alpha^{-i}\},&
 B_m^\pm&=\ln|P_m^\pm|, & D_m^\pm&=2(2B_m^\pm-B_{2m}^\pm).
 \end{aligned}
~~~

Take $`s=S_{2m}/(2m)`$ sufficiently small, $T=\ln(1/s)$ and $\eta=(\ln T)/T$. For either sign we have

~~~math
      \boxed{\displaystyle
        2B_m^\pm-2mH=X_{2m}+O(\eta X_{2m}+1).}                       \tag{1}
~~~

At every $m\ge d\ln^4(2d)$ as $H\to0$,

~~~math
       \boxed{\begin{aligned}
          D_m^\pm&=(1+o(1))X_{2m},
          \\ X_{2m}&\ge c_* d H^{-1/3}
                (L+\tfrac32\ln L+C_0-o(1)),\qquad L=\ln(1/H),
          \\ c_*&=12^{-1/3}/2,\qquad
          C_0=\tfrac32\ln(12^{1/3}/3)-\tfrac{25}{12}.
       \end{aligned}}                                               \tag{2}
~~~

The two-radius statistic $`D_m^\pm`$ does not use $H$. At the longer radii $\ln m\ge d\ln d$ as $H\to0$ we also have

~~~math
            2B_m^\pm=S_{2m}+O(d).                                   \tag{3}
~~~

Thus the full lower bound in (2), including $`C_0`$, applies to $`2B_m^\pm-2mH`$ in this last range.

### Comparing the paired and ordinary counts

Write $kA$ for the sum of $k$ copies of a set $A$. Put $`G_N=\ln(|3Y_N|/|Y_N|)`$ and $`Q_N=2S_N-S_{2N}`$. We first show

~~~math
              |2B_m^\pm-S_{2m}|\ll 1+G_m+G_{2m}.                   \tag{4}
~~~

For the upper bound, the map $(a,b)\mapsto a+\alpha b$ is injective on either paired square. Apply $\iota$ to a collision and cancel the common sign to obtain a second equation with coefficient $\alpha^{-1}$. These coefficients are distinct. After shifting by $\alpha^m$ the outputs are contained in a translate of $`2Y_{2m+2}`$. For the minus sign use that the negatives of the inverse-power bits can be complemented. The two extra sites cost at most a factor of nine, giving $`2B_m^\pm\le S_{2m}+G_{2m}+2\ln3`$.

For the reverse bound put $`A=\alpha Y_m`$ and $U=A+\iota A$. Restoring the missing middle bit shows $`e^{S_{2m}}\le 2|U|`$. For $y,z\in A$,

~~~math
 2(y+\iota z)=(1+\iota)y+(1+\iota)z+(1-\iota)y-(1-\iota)z.
~~~

Since doubling is injective and $`-P_m^-`$ is a translate of $`P_m^-`$, we have $`|U|\le |2P_m^+|\,|2P_m^-|`$. For either additive map $\pi=1\pm\iota$ the largest fiber on $A$ has size at least $`|A|/|\pi A|`$. Add that fiber to one representative in $2A$ of every value in $2\pi A$. The translates are disjoint in $3A$, proving

~~~math
                \frac{|2\pi A|}{|\pi A|}\le\frac{|3A|}{|A|}.
~~~

Consequently $`S_{2m}\le B_m^++B_m^-+2G_m+\ln 2`$. Using the upper bound on the opposite sign gives (4).

For a small rate $`S_N/N`$, the [native triple sum bound (13)](../2026-12-19/common-signed-returns-after-splitting-every-group-of-sites.md#shared-returns-at-a-cut) and [its estimates (3)](../2026-12-19/common-signed-returns-after-splitting-every-group-of-sites.md#notation-and-the-two-widths) give $`G_N\ll Q_N\ln(T_N)/T_N`$ for $`T_N=\ln(N/S_N)`$. In particular the excess used in that estimate is bounded by a constant times $`Q_N`$, even if the minimizing gcd has extra factors. At $N=m,2m$ we have $`T_N=T+O(1)`$ by inclusion and concatenation.

To compare the two losses directly, $`(Y_m-Y_m)\cap\alpha^{-m}(Y_m-Y_m)`$ is contained in the corresponding set at $2m$, by the sites on either side of zero. The [two injections (5)–(6)](the-adjacent-drops-of-ordinary-subset-sums-at-one-prime.md#the-increasing-intersections) therefore give

~~~math
       Q_m\le Q_{2m}+2G_{2m},\qquad
       G_m+G_{2m}\ll\eta Q_{2m},\qquad Q_{2m}\le 2X_{2m}.
~~~

For the last inequality, $`S_{4m}\ge4mH`$ by the [contracting volume argument](an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain), since $H\le s$ for small $s$ by the small-count converse there. This proves (1).

For (3) let $`Z_N`$ be the volume of the zonotope on the first $N$ powers with coefficient intervals $[0,1]$, measured in the power basis. At $N=m,2m$ the [long-width comparison (11)](keeping-both-ends-in-the-fourier-rounding-estimate.md#removing-the-degree-condition) gives $`\ln Z_N=S_N+O(d)`$. Adjoining disjoint half-open unit cells on the first $d$ powers to $`3Y_N`$ bounds its cardinality by $`4^d Z_N`$. Thus both triple gains in (4) are $O(d)$.

For example, at arbitrary radii with $m/d\to\infty$ the [ordinary fourth-root estimate (1)](the-second-term-in-the-fourth-root-bound.md) and (1) imply

~~~math
       B_m^\pm\ge (192^{-1/4}-o(1))d\,(m/d)^{1/4}
                                                   (\ln(m/d))^{3/4}.
~~~

It suffices to treat sequences with $`B_m^\pm/m\to0`$. Writing $`c_i=\alpha^i\pm\alpha^{-i}`$, the identity $`\alpha c_i-c_{i-1}=(\alpha-\alpha^{-1})\alpha^i`$ for $2\le i\le m$ gives $`S_{m-1}\le2B_m^\pm`$. Thus $s\to0$. The coefficient is $2^{1/4}24^{-1/4}/2$.

### The excess measured by two radii

For $H\to0$ the degree $d$ tends to infinity. For every $N\ge d\ln^4(2d)$ the ordinary norm packing estimate gives

~~~math
       NH\le S_N\le NH+d\ln(8N),\qquad S_N/N=o(1).
~~~

For the upper bound at the conjugate $\beta$ use the radius $`N\max(1,|\beta|)^N`$ and pack using the nonzero integral norm of differences. By the [degree and support estimates (2)–(3)](the-second-term-in-the-fourth-root-bound.md),

~~~math
    H\gg(\ln\ln d/\ln d)^3,\qquad
           \frac{NH}{dH^{-1/3}\ln(1/H)}\longrightarrow\infty.
~~~

Indeed the ratio is $\gg(\ln\ln d)^3$. This proves the second line of (2) at $N=2m$.

We use the [two-block result (21)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width). Its excess uses the measure of the minimizing gcd $F$, so we check this point. By [the same result (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept), $F$ is a monic polynomial with unit constant term, divisible by the minimal polynomial of $\alpha$, and $`\ln M(F)\le S_N/N`$. Thus

~~~math
      0\le\ln M(F)-H\le d\ln(8N)/N
                  =o\big((\ln\ln N/\ln N)^3\big).
~~~

For the last step $d\ln^4 N/N$ is bounded uniformly in this range, by monotonicity in $N$ for large $N$. Any nontorsion extra factor, including a repeated copy of the minimal polynomial, would cost at least a constant times $(\ln\ln N/\ln N)^3$ by the degree bound, since $`\deg F<N`$. Hence $\ln M(F)=H$.

It follows that $`Q_N\ge(1-o(1))X_N`$. The [earlier support inequality (2)](../2026-12-19/an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md#preserving-the-earlier-support) gives $`X_{2N}\ge X_N-d\ln64`$, so $`Q_N\le X_N+d\ln64`$. We have $`d=o(X_N)`$ by the support estimate at this width. Thus

~~~math
          Q_N=(1+o(1))X_N,\qquad X_{2N}=(1+o(1))X_N.                \tag{5}
~~~

The same comparison $`X_{N'}=(1+o(1))X_N`$ holds uniformly for $N\le N'\le 2N$ by applying the earlier support inequality on both sides of $N'$. Using (1) at both $m$ and $2m$ now gives $`D_m^\pm=Q_{2m}+o(X_{2m})`$, completing (2).

## How early the pairs overflow

Use a kept input of the [palindromic test](a-tauberian-test-from-one-count-of-palindromic-sums.md#the-finite-statistic), with $p$ of bit length $n$, and its lift $\alpha$ of degree $`d\le\lfloor\log_2\log_2 n\rfloor`$. Let $R'$ be the first $m$ with $`|P_m^+(x)|^2>p`$, and $R$ the first $m$ where $a+xb$ on this square fails to be injective. Assume $H\to0$. Then

~~~math
  \boxed{\begin{aligned}
   \ln p-2RH&\ge\ln p-2R'H
     \\ &\ge c_* d H^{-1/3}(L+\tfrac32\ln L+C_0-o(1)).
  \end{aligned}}                                                     \tag{6}
~~~

Thus even with no conjugates on the unit circle, overflow precedes $(\ln p)/(2H)$ by at least $`(c_*/2-o(1))dH^{-4/3}\ln(1/H)`$ sites.

Indeed the [first failure estimate (7)](a-tauberian-test-from-one-count-of-palindromic-sums.md#why-both-integer-thresholds-agree-exactly) gives $2R'H=\ln p+O(d\ln n)$, and the same note's (4) preserves the native palindromic count at $R'$. One additional bit at most doubles the count. Hence

~~~math
        0<2B_{R'}^+-\ln p\le2\ln2,\qquad
        \ln p-2R'H=X_{2R'}+O(d)
~~~

by (3), since $\ln R'\ge d\ln d$ for large $n$. Use (2), with $d=o(dH^{-1/3})$, to obtain (6).

This deficit can be measured before overflow. Put $`k=\lfloor\ln p/\ln |P_n^+(x)|\rfloor`$ and $m=\lfloor kn/4\rfloor$. Then

~~~math
           \ln p-2R'H=(1+o(1))\,2\ln
                         \frac{|P_m^+(x)|^2}{|P_{2m}^+(x)|}.          \tag{7}
~~~

In fact $k=\lfloor(\ln2)/H\rfloor$, so $R'/m\to2$. Both counts on the right are preserved by the same reduction bound since $2mH\le n(\ln2)/2$. Apply (5) at most twice to compare $`X_{2m}`$ to $`X_{2R'}`$, and then use (2). The estimates do not require lifting ordinary binary words of length $2R'$ at this prime.

## Large discrepancies on an interval following each jump

At each positive integer $j$ take bit length $n=2^{2^j}$ and write $a(j)$ for the [maximum integer from the palindromic test](a-tauberian-test-from-one-count-of-palindromic-sums.md#the-jump-sequence-and-its-abel-average) at that length. Among inputs attaining it, take the minimum

~~~math
     b_j=\min_{p,x}2\ln\frac{|P_{m_j}^+(x)|^2}{|P_{2m_j}^+(x)|},
                  \qquad m_j=\lceil j\ln^4(2j)\rceil ,
~~~

using zero when there are no kept inputs. Only the short radii used in $`b_j`$ are needed in addition to the test selecting these inputs.

If uniform exponential growth holds, then $`b_j\le C\ln(2j)`$ for some constant $C$ for all $j$. Indeed if the maximum stabilizes above zero, a fixed unit attaining that maximum eventually supplies a maximizing reduction at every length under consideration. By the [paired count (3)](a-tauberian-test-from-one-count-of-palindromic-sums.md#counting-after-pairing-the-powers) the two linear terms for this fixed unit cancel and the errors are $O(\ln(2j))$.

If uniform growth fails, there are infinitely many indices $j$ with $a(j)>a(j-1)$. As $j$ runs through them,

~~~math
             \boxed{\displaystyle
                    b_l\ge (1-o(1))\frac{j}{4000}
                                     \qquad\text{for every }l\ge j .}   \tag{8}
~~~

To see this, take **any** maximizing input at $l\ge j$. The lifted unit has $d\le l$ and $H\le(\ln 2)/a(l)\to0$ uniformly. If $d\le j-1$, it must fail the native prefix test at $j-1$. Otherwise it would give an integer at least $a(j)$ in the native maximum for $j-1$, which equals $a(j-1)$ at all large indices. If $d>j-1$, the first $j-1$ positive powers are independent over the rationals and $`S_{j-1}=(j-1)\ln2`$. Thus in all cases

~~~math
                  S_{j-1}\ge(j-1)/4000 ,
~~~

using $`B_{j-1}^+\le S_{j-1}`$ when $d\le j-1$. The earlier support inequality gives

~~~math
           X_{2m_l}\ge (j-1)(1/4000-H)-d\ln64 .
~~~

As $`m_l\ge d\ln^4(2d)`$ the last loss is $`o(X_{2m_l})`$ by (2). Both short counts transfer because $`m_l`$ is polynomial in $l$ while the bit length is $2^{2^l}$. Equation (2) now proves (8).

For example consider the bounded coefficients $`c_l=\mathbf 1_{\{b_l\ge l/8000\}}`$. Under failure their Abel averages satisfy

~~~math
        \limsup_{r\uparrow1}(1-r)\sum_{l\ge1}c_l r^l\ge1/4 .
~~~

Indeed use $r=2^{-1/j}$ and sum from $j$ to $\lfloor(2-\epsilon)j\rfloor$, where (8) forces every coefficient to equal one for large jumps. Then let $\epsilon\downarrow0$. If the threshold $l/8000$ is replaced by **any** positive $`w_l=o(l)`$ with $`w_l/\ln(2l)\to\infty`$, the upper Abel limit under failure is one. For any fixed $A>1$ use the whole interval from $j$ through $\lfloor Aj\rfloor$ with $`r=\exp(-1/(\sqrt A\,j))`$, then let $A\to\infty$. Under growth the limit is zero in both cases. Thus an upper bound strictly below $1/4$ on the first limsup, or strictly below one on the second, would imply uniform growth. Neither bound is proved here.
