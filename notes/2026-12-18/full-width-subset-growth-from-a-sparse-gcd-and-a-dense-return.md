# Full-width subset growth from a sparse gcd and a dense return

Take an odd prime $p$, $n=\lceil\log_2p\rceil$ and a multiplier $x$ of order at least $n$. Write $Y$ for the number of sums of subsets of its first $n$ powers. At Gaussian width $B$ give independent integer digits $Z_i$ probabilities proportional to $\exp(-\pi k^2/B^2)$, and put

~~~math
 A(B)=\Pr\left(\sum_{i\lt n} Z_i=0\text{ in }\mathbb Z,
                     \ \sum_{i\lt n} Z_ix^i=0\text{ in }\mathbb F_p\right).
~~~

Choose any nonempty collection of nonzero integer polynomials of degree below $n$ that vanish at $x$ modulo $p$ and have Euclidean coefficient norm at most $e^{12}$. In particular the collection can consist of differences of ordinary binary words with at most $\lfloor e^{24}\rfloor$ differing sites. Let $D$ be the degree of their gcd over $\mathbb Q$, after stripping off initial monomials. Suppose

~~~math
                        D\le \frac{\ln p}{5\ln n}.                         \tag{1}
~~~

**At every sufficiently large prime**, any of the following observations proves $Y>\exp(n/55)$.

* The single size-matched probability at width $B=n$ satisfies $A(n)\le p^{-1/3}$.
* Some equal pair of binary words of length at most $29n$ becomes unequal after reversing the positions of both words.
* Among the nonzero returns of width at most $14n$ with integer coefficients of magnitude at most $n^2$, there is no single common irreducible reciprocal nontorsion unit factor that divides the chosen gcd and vanishes at $x$ modulo $p$.

Thus the distinguishing collision in the second test can differ at all $29n$ positions while the conclusion concerns only the original $n$ powers. The sparse witnesses in (1) can lie at arbitrary positions and any single such witness of width at most $1+(\ln p)/(5\ln n)$ suffices. One can also obtain (1) from many longer witnesses having a small common gcd. The earlier full-width reversal criterion admits all witnesses on a density-one set of primes. [Full-width reversal theorem](the-self-dual-theta-ratio-at-the-full-binary-width.md#a-finite-field-consequence-for-arbitrary-word-reversals)

## The ordinary inverse estimate

Suppose $Y\le\exp(n/55)$. The all-prime ordinary inverse theorem supplies a monic irreducible nontorsion unit polynomial $P$ with $P(x)=0\bmod p$, $d=\deg P\le(\ln p)/12$ and $H=\ln M(P)<3/160$. It is reciprocal by Smyth's theorem. The same inverse theorem proves that this marked factor divides every modular return of Euclidean norm at most $e^{12}$. Hence $d\le D$. For a word of width $w$ and coefficient magnitudes at most $K$, the log of a nonzero resultant is now at most $d\ln(wK)+(w-1)H$. At $(w,K)=(29n,1)$ this divided by $\ln p$ is at most $1/5+29(3/160)/\ln2+o(1)<0.985$. At $(w,K)=(14n,n^2)$ it is at most $3/5+14(3/160)/\ln2+o(1)<0.98$. Throughout either box the polynomial therefore vanishes at $x$ exactly when it is a multiple of $P$. This excludes the third observation and gives reversal invariance for every binary word through width $29n$ by reciprocity. [Euclidean norm and common divisibility](../2026-12-15/a-short-relation-test-for-exponential-subset-growth-at-every-prime.md#a-common-integer-factor-for-short-modular-relations) · [All-prime inverse with constants](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word)

Put $r=d+1$ and $Q=(T-1)P$. The lattice of integer multiples of $Q$ of degree below $n$ satisfies both Gaussian return conditions. Its covolume is at most $n^{r/2}e^{(n-1)H}$. The zero term of its dual theta sum gives $A(n)\ge(1-o(1))n^{-3r/2}e^{-(n-1)H}$. Under (1) its negative logarithm divided by $\ln p$ is at most $3/10+(3/160)/\ln 2+o(1)<1/3$. This excludes the first observation. [Poisson lower bound and determinant estimate](a-full-width-gaussian-count-that-selects-reciprocal-units-at-every-prime.md#which-multipliers-pass-a-fixed-threshold)

## The Gaussian inverse at polynomial digit widths

Fix $0<a\le1/3$ and $\beta>0$ satisfying $a(2+3/(2\beta))<1$. Take $n^\beta\le B\le p^{1/24}$. If $A(B)\ge p^{-a}$, a monic reciprocal irreducible nontorsion unit polynomial $P$ of degree $d\le a(\ln p)/\ln B+1$ and $M(P)\le2^a+o(1)$ accounts for every return in the coefficient box of radius $\lceil B\sqrt n\rceil$ and width $n$. A polynomial in this box vanishes at $x$ exactly when $P$ divides it. In particular $B=n^2$ works at $a=1/3$, while $B=n$ works at every fixed $a<2/7$. At these polynomial widths the degree cutoff is of order $n/\ln n$. With $r=d+1$ we obtain

~~~math
 \frac{r\ln B}{\ln p}+\frac{\ln M(P)}{\ln2}-O(r/n)
 \ \le -\log_p A(B)\ \le
 \ \frac{r\ln B}{\ln p}+\frac{\ln M(P)}{\ln2}
        +\frac{r\ln n}{2\ln p}+O(1/n).
 \tag{2}
~~~

Hence the exponent error is $o(1)$ whenever $\ln B/\ln n\to\infty$. The two one-sided bounds avoid requiring a convolution operator norm to be small compared with the digit width. [Earlier Gaussian bootstrap and lattice slices](a-full-width-gaussian-count-that-selects-reciprocal-units-at-every-prime.md#a-large-full-width-probability-forces-an-algebraic-source)

First consider $L=(\ln p)/\ln B\ge\ln n$. Write $\ell=\ln B$ and $m=\lfloor aL\rfloor+2$. Independent digits through width $n$ leave the Euclidean ball of radius $R=B\sqrt n$ with probability $O(e^{-n})$. Indeed the moment at parameter $\pi/(2B^2)$ of one squared digit is $\vartheta_{\sqrt2 B}/\vartheta_B=\sqrt2(1+O(e^{-c B^2}))$, with $\vartheta_s=\sum_{k\in\mathbb Z}e^{-\pi k^2/s^2}$. Apply Markov's inequality to the product. Unbalanced modular return probabilities decrease with prefix length by Fourier positivity. Some nonzero width-$`m`$ polynomial in the ball therefore vanishes at $x$, since the zero polynomial alone costs at most $B^{-m}=o(p^{-a})$. Take an irreducible marked factor $P$ with positive leading coefficient. Its degree is at most $m-1$ and its log measure $H$ is at most $\ln R=\ell+\tfrac12\ln n$ by Jensen and Parseval. The content is below $p$ and $P(0)\ne0$.

This factor cannot be cyclotomic. For $k$ distinct prime divisors of an integer $v$, the prime of rank $i$ is at least $2i-1$ after the first. Thus $v/\varphi(v)\le2\prod_{i=2}^k(1+1/(2i-2))\ll\sqrt{k+1}\ll\sqrt{\ln(2v)}$. For $v\ge n$ this gives $\varphi(v)\gg n/\sqrt{\ln n}$, larger than $m-1$. A marked cyclotomic polynomial has index at least the order of $x$, hence at least $n$.

At width $w$, the one-norm of a vector in the ball is at most $Bn$. All such modular returns are therefore divisible by $P$ whenever $d\ln(Bn)+(w-1)H<\ln p$, by the integral resultant bound. At $m$ the left side is at most $(a(2+3/(2\beta))+o(1))\ln p$. Here additive $O(1)$ in the degree costs $O(\ell+\ln n)=o(\ln p)$ since $L\ge\ln n$.

Suppose the inequality first fails at $w+1\le n$. At width $w$ the algebraic unbalanced return probability is at least $p^{-a}-O(e^{-n})$. Gaussian slicing bounds its negative logarithm below by

~~~math
                 d\ell+(w-d)\min(H,\ell)-o(n).                             \tag{3}
~~~

After the first $d$ sites the slice ratio is at most $\vartheta_{B/M(P)}/\vartheta_B$. For $M(P)\le B/\ln n$ this loses $o(1)$ per site from $H$, by one-dimensional Poisson summation. Otherwise the successful inequality at $w$ gives $w-1<(\ln p)/(\ell-\ln\ln n)=o(n)$. The estimate $\vartheta_s\le1+s$ now loses at most $\ln2$ per site from $\min(H,\ell)$, proving (3).

Put $h=H/\ell$, $t=d\ell/\ln p\le a+o(1)$ and $c=1+(\ln n)/\ell$. The first failure means $wH/\ln p\ge1-ct$. If $h\le1$, (3) divided by $\ln p$ is at least $1-t(c+h-1)-o(1)\ge1-ac-o(1)$. If $h>1$, it is at least $(1-ct)/h-o(1)$. Both lower bounds exceed $a$ by a fixed margin: $c\le1+1/\beta$ and $h\le1+1/(2\beta)$, so $a(c+\max(1,h))<1$ with uniform slack. This contradiction extends the divisibility conclusion to the full ball.

At $n$ the slice gives $p^{-a}-O(e^{-n})\le B^{-d}(B^{-1}+M(P)^{-1})^{n-d}$. Since $d=o(n)$, $M(P)\le2^a+o(1)$. Both end coefficients now have magnitude one, and Smyth gives reciprocity. Repeat the resultant bound with this sharper $H$: throughout the coefficient box of radius $\lceil B\sqrt n\rceil$ its logarithm is at most $d\ln(2Bn^{3/2})+nH\le(a(2+3/(2\beta))+o(1))\ln p$. This proves the asserted larger box. For the joint event the divisor is $Q=(T-1)P$. Its first $r$ slice ratios are $1/\vartheta_B$ and later ratios are at most $M(P)^{-1}(1+O(e^{-cB^2}))$. The ball tail costs $O(e^{-n})$, negligible relative to the threshold. This proves the lower side of (2). The upper side is the zero Poisson term and covolume upper bound used in the ordinary theorem above.

In the range $24\le L\le\ln n$ the earlier theorem already supplies a marked $P$ and the box conclusion. The improved degree bound for the threshold $p^{-a}$ follows by repeating the width-$`m`$ ball argument: $B^{-m}=o(p^{-a})$ and any nonzero return in the ball is divisible by the earlier $P$. The unbalanced slice at $n$ gives $M(P)\le2^a+o(1)$ as above and the earlier determinant comparison gives (2). Thus the asserted bounds hold throughout the range, uniformly for fixed $a,\beta$. The general positive exponential bound for ordinary subsets remains open.

## What an arbitrary reversal failure proves on its own

One can dispense with the sparse gcd in exchange for a weight-dependent exponent. Let $F$ be the signed difference of two binary words that agree at $x$ and disagree at $x^{-1}$. After removing any initial monomial write $s=\deg F$ and $`m=\|F\|_1`$, the number of differing bits. Put $g=(\ln Y)/n$. Along any sequence with $g\to0$, simultaneously for every such witness of any width,

~~~math
    (g+O(g^3))
      \max\!\left(\frac{s}{n},
      \frac{\ln m}{\ln(1/g)-\ln\ln(1/g)-C}\right)
                      \ \ge\ \frac{\ln p}{n}.                           \tag{4}
~~~

In particular, for $s=O(n)$ and $m\to\infty$ this yields at every eligible prime

~~~math
          \frac{\ln Y}{n}\ \ge
          \ (\ln2-o(1))\,\frac{\ln\ln m}{\ln m}.                           \tag{5}
~~~

Any fixed bound on $m$ and $s/n$ gives a positive exponential rate. Even when all $n$ bits can differ, a failure anywhere within the original width gives $\ln Y\ge(\ln2-o(1))n\ln\ln n/\ln n$. These conclusions have no hypothesis on another collision or a character.

Indeed at small $g$ the simultaneous ordinary inverse gives one reciprocal unit polynomial $P$ marking $x$. Its log measure $H$ and degree $d$ satisfy $H+(d/n)(\ln(1/g)-\ln\ln(1/g)-C)\le g+O(g^3)$. If $P$ divided $F$, reciprocity would give $F(x^{-1})=0$. Thus the resultant is nonzero and divisible by $p$. Its upper bound $m^d\exp(sH)$ proves (4). For $s=O(n)$ the first term in the maximum cannot account for the inequality at $g\to0$. A bounded $m$ would make the other term vanish as well. At $m\to\infty$ it gives $g\ln m\ge(\ln2-o(1))\ln(1/g)$. If $g\le\ln\ln m/\ln m$, then $\ln(1/g)\ge\ln\ln m-\ln\ln\ln m$; above that range (5) already holds. For $m\le n$ use eventual decrease of $\ln\ln m/\ln m$, treating bounded $m$ by the positive-rate conclusion. [Simultaneous degree and measure estimate, equation (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

## A single missing residue gives the nonreciprocal growth exponent

There is an absolute constant $C_2$ with this stronger implication. Let $S$ be the ordinary subset-sum set at width $n$, and suppose some pair of equal binary words at that width fails reversal. If the sum of $k=\lceil C_2 n\sqrt{\ln(2n)}\rceil$ copies of $S$ misses even one residue, then, at every sufficiently large eligible prime,

~~~math
 |S|\ge 2^{n s_{\rm nr}}\ge p^{s_{\rm nr}},\qquad
 \Pr(U(x)=V(x))^{-1}\ge p^{0.40361289}
~~~

for independent fair binary words $U,V$. Here $s_{\rm nr}\ge0.40361289$ is the infimum of the limiting base-two binary support exponents over nonreciprocal nontorsion units. The witness can use the entire word. The condition on $kS$ involves only addition of ordinary endpoints at the same mark.

To prove this let $b$ be the covering cap, so $b>k$. Put $w=\ln b-\tfrac12\ln\ln(2n)-C_0$ as in the scalar failed-cap theorem and choose $C_2$ so that $w>\ln n+2\ln2$. Since $\lfloor(\ln p)/w\rfloor=o(n)$, its hypotheses hold. It gives a primitive marked polynomial $F$ and $j\ge\deg F$ with $\ln p>(n-2j)\ln M(F)+wj$ and $j\le(\ln p)/w$. Here $M(F)<\exp((\ln p)/n)<2$ since $w>2(\ln p)/n$. Choose a primitive irreducible factor $P$ marking $x$, of degree $d$ and log measure $H$. It has nonzero end coefficients of magnitude one, and

~~~math
               \ln p>nH+(w-2H)j>nH+d\ln n .
~~~

Every signed binary difference at width $n$ therefore vanishes at $x$ exactly when $P$ divides it, by its resultant. A reciprocal factor, including a cyclotomic one up to sign, would preserve reversal. Hence $P$ is nonreciprocal. All fiber sizes equal the native ones. Native support is submultiplicative in the width, so its finite exponent is at least its limiting exponent. The finite native collision bound gives the second inequality. [Scalar failed-cap estimate, equation (3)](../2026-12-17/reading-the-infimum-from-two-covering-caps-with-one-prime-size-threshold.md#a-failed-digit-cap-in-one-and-two-dimensions) · [Nonreciprocal support and collision exponents](../2026-12-17/short-failures-of-digit-reversal-force-growth-at-every-prime.md)
