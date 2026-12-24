# The delay from restricting a coset collision to binary words

## A series of finite comparisons

Choose a prime $`r=r_n`$ in $[\sqrt n/(2\ln n),\sqrt n/\ln n]$ and use the [one-collision experiment](one-binary-collision-that-changes-across-a-coset.md#a-test-with-two-ordinary-words). At each $n$-bit prime take cosets $x^r=b$ of size $r$ consisting of squares, with $`\mathrm{ord}_p b>p^{1/2-(\ln n)^2/\sqrt n}`$. One may discard up to $2^n\exp(-\sqrt n(\ln n)^2)$ primes in advance.

For digits $0,\ldots,B$ let $`W_B`$ be the maximum over these cosets of the **first width** at which two words agree at one member and disagree at another. Use the same choices of cosets for all alphabets at a given length. Set

~~~math
           U(n,B)=\max(150,W_B/n).
~~~

The floor 150 restricts the comparison to long delays. Fix any $\delta>0$, start at a sufficiently large integer $`n_1`$, and set

~~~math
      n_{j+1}=\lceil n_j(\ln n_j)^\delta\rceil,\qquad
      B_j=\left\lceil \exp((\ln n_j)^{1+\delta})\right\rceil .
~~~

**Theorem.** Uniform exponential growth of ordinary binary subset sums is equivalent to

~~~math
       \boxed{\displaystyle
          \sum_j\ln\frac{U(n_j,1)}{U(n_j,B_j)}<\infty .}               \tag{1}
~~~

Unconditionally the partial sums through $J$ are $`O_\delta(\ln(2J))`$. Thus it suffices, for example, to bound the relative extra delay by $O(1/(j(\ln j)^2))$. The test compares different alphabets at the same bit length. A second version below uses just one maximizing coset at each dyadic length.

## An envelope for every alphabet

Write $D=n/r$ and define the nondecreasing function

~~~math
    P(y)=\max\left(150,\sup_{\alpha}
                   \frac{\ln 2-d/y}{H}\right),\qquad
       d=\deg\alpha,\quad H=\ln M(\alpha),
~~~

over nontorsion algebraic units. A score above 150 requires $`d<y\ln 2`$ and $`H<(\ln 2)/150`$, so only finitely many polynomials qualify by expansion in the roots. The [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) gives $P(y)\ll(\ln(2+y))^3$. Boundedness of $P$ is equivalent to [uniform growth](one-binary-collision-that-changes-across-a-coset.md#a-coset-whose-partitions-agree-up-to-the-bound).

For an absolute constant $C\ge10$, all large $n$ and every integer $1\le B\le\lceil e^{\sqrt n}\rceil$ we have

~~~math
 \boxed{\displaystyle
   P\left(\frac{D}{\ln B+C\ln n}\right)\le U(n,B)
       \le P\left(\frac{D}{h_B}\right)+\frac1D,\qquad
     h_B=\ln(1+B/2)-(\ln 2)/150 .}                                    \tag{2}
~~~

In particular $`h_1>0.4`$. For $\ln B\ge\ln n$ this gives $U(n,B)=P(D/\ln B)+O((\ln n)^4/\ln B+1/D)$. Indeed at a winning unit on the right, $d\ll D/\ln B$ and $1/H\ll(\ln n)^3$, so changing the penalty costs at most the stated error.

### Upper bound by splitting the overlap

Suppose a coset has no changing collision through width $mr$, with $`150D<m\ll D(\ln n)^3`$. Put $`A_{m,B}(b)=\sum_{i<m}\{0,\ldots,B\}b^i`$ starting at $i=0$. Then

~~~math
                    \ln |A_{m,B}(b)|\le (\ln p)/r\lt D\ln 2 .
~~~

Indeed the $r$ residue classes of positions supply arbitrary coefficients from this set for a polynomial of degree below $r$. Two distinct vectors agreeing at one root cannot agree at all $r$.

Take $q=\min(B,\lfloor\exp(n^{1/4})\rfloor)$. A difference of two distinct words with digits through $q$ vanishes at $b$ in width $l=1+\lfloor D\ln 2/\ln(q+1)\rfloor$. Take a primitive irreducible factor $Q$ vanishing there. The content is below $p$, and $Q$ is neither the variable nor cyclotomic by the order condition and $\varphi(a)\ge\sqrt{a/2}$. Put $`d=\deg Q<l`$, $H=\ln M(Q)\le\ln(lq)$. Every collision at $b$ through width $m$ with digits through $B$ lifts to a root $\alpha$ of $Q$, since for the word difference $F$ the log modulus of a nonzero resultant is at most

~~~math
                  mH+d\ln(mB)=o(n).
~~~

Indeed $d\le D$ and if $B>q$ then $d\ll D/n^{1/4}$. Conversely divisibility implies a collision at $b$. In particular a nonzero binary relation exists by the count at $m$. After removing initial zero coefficients it has unit endpoints, so $\alpha$ is a unit.

Write $`Y_v=|A_{v,B}(\alpha)|`$. The [binary volume bound and converse](../2026-12-21/an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) apply since $`\ln Y_m/m<(\ln 2)/150`$. Thus $`H\le\ln Y_m/m`$ and $`\ln Y_v\ge vH`$ for every $v$. We claim

~~~math
      \left(\frac{B+2}{2}\right)^d Y_{i+j-d}\le Y_iY_j
                              \qquad(i,j\ge d).                      \tag{3}
~~~

Overlap the two windows on $d$ positions, adapting the [binary overlap proof](../2026-12-19/bounded-expansion-or-exponential-growth-at-the-original-bit-length.md#recovering-more-than-the-projection-error-by-overlap). Fix one representative of each joined reading. At a shared position with digit $u$, choose an auxiliary digit $v$ and split $u+v$ into two legal digits. The total number of choices is

~~~math
    \sum_{v=0}^B(1+\min(u+v,2B-u-v))\ge (B+1)(B+2)/2
~~~

by concavity in $u$ and equality at either endpoint. A pair of readings and the auxiliary vector recover the joined reading by subtraction and hence its representative. The split is then unique by independence of the $d$ consecutive powers. Dividing by $(B+1)^d$ gives (3).

Iterating with copies of the $m$-window and using the lower bound at the joined width gives

~~~math
            D\ln 2>\ln Y_m\ge mH+d(\ln(1+B/2)-H)\ge mH+d h_B .       \tag{4}
~~~

Taking $`m=1+\lfloor D P(D/h_B)\rfloor`$ contradicts (4), proving the upper side of (2).

### Lower bound by one source

If the left side of (2) exceeds 150, choose an attaining unit. Its polynomial $Q$ has $Q(Z^r)$ irreducible by the [prime-degree norm argument](one-binary-collision-that-changes-across-a-coset.md#a-coset-whose-partitions-agree-up-to-the-bound). Otherwise an $r$-th root in the same field would have the same degree and log measure $H/r$, improving the score.

We need the [prime supply estimate (1)](a-smaller-conductor-for-the-prime-coset-count.md#degree-one-primes-for-a-cyclotomic-extension-and-a-radical) for $`K_0=\mathbb Q(\sqrt\alpha)`$, $\beta=\sqrt\alpha$. Its conductor parameter $`B_0`$ is $O(d\ln n)$ by the power basis discriminant bound. Here $rd\ln n\le n(\ln 2)/C$. The estimate still holds for sufficiently large absolute $C$. Indeed in [Thorner and Zaman, Theorem 1.4](https://arxiv.org/pdf/1803.02823#page=3), the log conductor parameter upstairs is $`O(rB_0)=O(n/C)`$ and the base degree upstairs is $O(rd)=O(n/(C\ln n))$. At $2^n$ and $2^{n-1}$ the relative errors are therefore at most $1/10$ on increasing $C$. This suffices in the dyadic subtraction since the smaller main term is at most $2^{-1/2}$ of the larger one. The exceptional-zero estimate and removal of higher residue degrees are unchanged.

This gives $2^n\exp(-O(\sqrt n\ln n))$ primes or more, since $d=O(\sqrt n)$. The order restriction costs $O(2^n\exp(-2(\ln 2)\sqrt n(\ln n)^2)+d2^{n/2})$ primes by summing the log norms of $\alpha^i-1$ through $2^{n/2}\exp(-(\ln 2)\sqrt n(\ln n)^2)$. At any remaining prime the squares of the $r$ roots of the reduction of $\beta$ give the desired coset above the reduction of $\alpha$.

Let $w$ be the integer part of $n$ times the left side of (2), so $`w<n^2`$. For any word difference of width at most $w$, a nonzero resultant with $Q(Z^r)$ has log modulus at most

~~~math
         wH+rd\ln(wB)\le n\ln 2-(C-2)rd\ln n<\ln p.
~~~

Vanishing at one member therefore forces divisibility and vanishing throughout this coset. This proves (2).

## Summing the delays

Write $`U_j=U(n_j,1)`$, $`R_j=U(n_j,B_j)`$ and $`D_j=n_j/r_{n_j}`$. For any fixed integer $k>2(1+\delta)/\delta$, (2) gives eventually

~~~math
            R_{j+1}-1/D_{j+1}\le U_j\le R_{j+k}+1/D_j .             \tag{5}
~~~

Indeed $`D_{j+t}/D_j\asymp(\ln n_j)^{t\delta/2}`$ for fixed $t$. Thus $`D_{j+1}/h_{B_{j+1}}<D_j/(C\ln n_j)`$, while $`D_{j+k}/(\ln B_{j+k}+C\ln n_{j+k})>D_j/h_1`$.

Taking logs and summing (5) after subtracting $`\ln R_j`$ telescopes, with summable errors. The partial sum in (1) is between $`\ln R_{J+1}-O(1)`$ and $`\sum_{i=1}^k\ln R_{J+i}+O(1)`$, and its terms are nonnegative. By (2), $`R_j`$ tends to infinity if $P$ is unbounded. Otherwise the upper sum stays bounded. This proves (1). The unconditional bound follows from $`R_j\ll(\ln n_j)^3`$ and $`\ln n_j=O_\delta(j^2)`$ by the defining recursion.

There is also a variant with two polynomial alphabets. For $`n_j=2^j`$ and fixed integer $A\ge C$, take $`U_j=U(n_j,n_j^A)`$ and $`R_j=U(n_j,n_j^{8A})`$. Then (5) holds with $k=10$ by (2) and $\sqrt n\ln n\le D\le2\sqrt n\ln n$. Indeed $`2\sqrt2(A+C)<8A`$ and $`2(8A+C)<32 A`$. The same proof gives (1) with these ratios and the same logarithmic bound on partial sums.

## One maximizing coset at each dyadic length

Take $`n_j=2^j`$ and either $`A_j=j`$ or $`A_j=A`$ for any fixed integer $A\ge C$. Set $`B=n_j^{A_j}`$, $`U_j=U(n_j,B)`$. When $`W_B\le151 n_j`$, put $`t_j=0`$. Otherwise choose **any** maximizing coset and let $`t_j`$ be the least $t$ for which two distinct words on $1,b,\ldots,b^t$ with digits through $`\lceil e^{\sqrt{n_j}}\rceil`$ agree modulo $p$.

~~~math
      \boxed{\displaystyle
          \text{Uniform exponential growth}\quad\Longleftrightarrow\quad
                      \sum_j A_j t_j/\sqrt{n_j}<\infty .}                 \tag{6}
~~~

In the active case use $`n=n_j`$, $`m=\lfloor(W_B-1)/r\rfloor`$. By (2) this is in the range of (4). The lift there has $`d\le D\ln 2/h_B\le2\sqrt n/A_j`$. Thus $`t_j=d`$. Indeed $Q$ fits the larger digits since its coefficients have modulus at most $2^d e^H$. Every shorter collision would give a nonzero resultant with log modulus at most $`d(\sqrt n+O(\ln n))<\ln p`$.

Write $`a_j=h_B/D_j`$ and $`c_j=(A_j+C)\ln n_j/D_j`$. Then $`a_j,c_j\asymp A_j/\sqrt{n_j}`$ and $`c_{j+8}\le a_j/2`$ eventually. Equations (2) and (4) give

~~~math
    U_j\le (\ln 2-a_jd)/H+1/D_j,\qquad
    U_{j+8}\ge (\ln 2-c_{j+8}d)/H .
~~~

Consequently $`\ln U_{j+8}-\ln U_j\ge c A_j t_j/\sqrt{n_j}-O(1/D_j)`$ for some absolute $c>0$, by integrating $1/x$ between the two numerators. In the inactive case the same inequality follows from (2) by monotonicity of $P$. Summation bounds the partial sums in (6) by $O(\ln(2J))$ unconditionally and by $O(1)$ under uniform growth.

Conversely if $P$ is unbounded then $`U_j\to\infty`$, so every late index is active. If the series converges, then $`c_{j-1}d=o(1)`$. Using $`U_{j-1}\ge(\ln 2-c_{j-1}d)/H`$ for the same trial unit gives $`\ln U_j-\ln U_{j-1}\ll A_j t_j/\sqrt{n_j}+1/D_j`$. Summation contradicts divergence of $`U_j`$. This proves (6).

### What the support estimates give

For every fixed $\eta>0$ one does have

~~~math
        \sum_j\frac{A_j t_j}{\sqrt{n_j}(\ln U_j)^{1+\eta}}<\infty.
~~~

Indeed $`z_j=A_j t_j/\sqrt{n_j}\le2`$ eventually. With $`v_j=\ln U_j`$, the lower bound $`v_{j+8}\ge v_j+c z_j-O(1/D_j)`$ gives $`v_j^{-\eta}-v_{j+8}^{-\eta}\ge c_\eta z_j/v_j^{1+\eta}-O_\eta(1/D_j)`$ by integration through an interval of bounded length. Sum as before.

The [two-stride degree bound (1)](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients) charges $d s^{-1/3}\ln(1/s)$ at a small binary log rate $s$. Here for the active coset at width $m$, $s\ge H$ by exact lifting. Thus $s^{-1/3}\ln(1/s)\ll\ln n$ by the degree bound in terms of $H$ and $d\le n$. This charge is already $`O(d h_B)`$ in (4) for the dyadic test. It gives no larger order of saving there. Convergence of the unweighted series in (6) and hence of (1) remains open.
