# The low degree lift for a long binomial comparison

The constant term in the match series places a bound on the degree of a polynomial that recovers the **whole** binary partition. The key is to use a block of length about $k(1+\ln(pb))$. Its log support is $O(1+\ln(pb))$. The relations on this block suffice to recover every equality at the original bit length.

## The finite hypothesis and the inverse theorem

Let $p$ be an odd prime of bit length $n$ and $y$ a multiplier of order at least $n$. Set $N=n+1$. Use the [integer match fractions and targets](an-integer-test-against-one-row-of-pascals-triangle.md#standalone-question) with $T_k(j)=0$ beyond $2k^3$. Write $D=1-L(1)/L(0)$ and $b=\sum_a L(a)/(pL(0))$. For $k\to\infty$ assume

~~~math
   n\ge k^8,\qquad M=\left\lfloor\frac{p}{n^{\lceil\log_2 n\rceil}}\right\rfloor,
       \qquad \mathcal E_k(p,y)=\sum_{j=1}^M |J(j)-T_k(j)|=o(k).       \tag{1}
~~~

**Theorem.** There is a reciprocal nontorsion algebraic unit $\alpha$ reducing to $y$ whose degree $d$ and log Mahler measure $H$ satisfy

~~~math
 \boxed{\begin{aligned}
    d\, k^{1/3}\ln k&\ll 1+\ln(pb)\ll (\ln n)^2 ,
    \\ 1-o(1)&\le kH\le\sqrt5/2+o(1).
 \end{aligned}}                                                       \tag{2}
~~~

Every polynomial of degree at most $n$ with integer coefficients of magnitude at most four vanishes at $y$ modulo $p$ exactly when it vanishes at $\alpha$. Writing $B_N(y)$ for the distinct binary sums on $N$ powers and $R_N=N_N(0)/4^N$ for the probability of equality of two independent binary sums,

~~~math
          \frac{\ln|B_N(y)|}{N}=H+O(k^{-4}),\qquad
                   -\frac{\ln R_N}{N}=H+O(k^{-4}).                   \tag{3}
~~~

The hypothesis is a necessary possibility under failure of uniform exponential subset growth. In that case the [whole series theorem (2)](the-entire-match-series-in-one-prime-field.md#a-finite-test-for-the-infinite-sum) gives bounded $\mathcal E_k$ at arbitrarily large primes for every sufficiently large $k$, since $M b\to0$ there at fixed $k$. The theorem gives restrictions on any such example. It leaves its existence open.

## A short block controls the degree

Write $U=1+\ln(pb)\ge1$, $S_i=\ln|B_i(y)|$ and $R_i=N_i(0)/4^i$. The [positive Fourier expansion](a-large-constant-character-forced-by-agreement-with-the-binomial-tails.md#high-moments-of-a-positive-character-product) shows

~~~math
                        b\le J(i)\le pb R_i .
~~~

Indeed the zero character has weight $b$, all weights are at most $b$, and the uniform average of the nonnegative character product is $R_i$. Thus $(M-2k^3)b\le\mathcal E_k$ and $U\ll(\ln n)^2$. By the [support comparison (2)](recovering-the-subset-count-from-the-constant-character.md#the-estimate) and the loss bounds in its proof we get $S_N\asymp N/k$ and $D^2\asymp1/k$. The [ordinary match bound (1)](a-sharp-order-lower-bound-for-matches-of-ordinary-binary-subsets.md) and [support estimate](the-exact-price-of-one-more-bit-at-every-cut-of-an-ordinary-return.md#the-finite-inequality) now yield

~~~math
               S_i\le96(-\ln R_i)\ll U+i/k\qquad(1\le i\le N/8).     \tag{4}
~~~

Take $L=\lceil kU\rceil\le N/8$. For each $i\le L$ let $\Lambda_i$ consist of the coefficients of polynomials of degree below $i$ vanishing at $y$ modulo $p$. Take the greatest-rank minimizer $M_i$ over sublattices, with covolumes in their spans, in

~~~math
  B_t(i)=\min_{V\subseteq\Lambda_i}
            (\ln\det V+t(i-\mathop{\mathrm{rank}}V)),\qquad t=\ln\sqrt2 .
~~~

The [binary atom bound (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives $B_t(i)\le48 S_i\ll U=o(L)$. Apply the [inclusion and endpoint argument](a-square-root-bound-for-matches-at-ordinary-binary-cuts.md#projecting-the-prefixes). We spell out the extraction since the width $L$ can be much shorter than the bit length.

* Throughout $L/2\le i\le4L/5$ the codimension is $O(U)$ and $M_i$ is nonzero. Each $M_i$ is primitive in $\Lambda_i$ by optimality, hence saturated in $\mathbb Z^i$ since a nontrivial index in its saturation would be $p>\det M_i$.
* Padding with zero on either side preserves inclusion of these minimizers. The supports reach both ends, since otherwise shifting the minimizer toward an unused end stays in the minimizer by inclusion, contradicting the extreme active position. For either endpoint the image in $\mathbb Z$ is all of $\mathbb Z$, since by optimality the orthogonal quotient by its kernel has length at most $e^t<2$.
* Thus codimension is nonincreasing in this interval. Choose successive widths $w,w+1$ of equal codimension $a$. The [consecutive shifts argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) gives a monic polynomial $P$ of degree $a$ with constant coefficient $\pm1$ whose fitting integral multiples form $M_w$. In particular $P(y)=0$ modulo $p$.

Orthogonalize its shifts starting with $P$ in order of increasing degree. Each residual is a monic multiple of $P$ and has Euclidean norm at least the Mahler measure of $P$ by Jensen's inequality and Parseval. Their product is the covolume. We obtain

~~~math
           \deg P\ll U,\qquad
           \ln M(P)\le\frac{\ln\det M_w}{w-a}\ll U/L\ll 1/k.         \tag{5}
~~~

## Reading the scale back from the profile

Choose an irreducible factor of $P$ vanishing at $y$ and let $\alpha$ be one of its roots. Its degree $d$ is $O(U)$. In particular

~~~math
        \frac{d\ln(10N)}{N}\ll
          \frac{(\ln n)^3}{N}=o(k^{-7})                              \tag{6}
~~~

by $n\ge k^8$. A cyclotomic factor vanishing at $y$ would have conductor $v\ge n$ and degree $\varphi(v)\ge v/(1+\log_2 v)$, as in the [conductor argument](a-large-constant-character-forced-by-agreement-with-the-binomial-tails.md#from-shortfalls-to-a-lifting-unit-of-restricted-degree). This contradicts (6). Thus $\alpha$ is a nontorsion unit of positive log measure $H\le\ln M(P)\ll1/k$, [reciprocal for large k](asymmetric-widths-for-a-signed-ratio.md#the-entire-original-prime-width).

For every polynomial in the stated range, the absolute norm of its value at $\alpha$ is at most $\exp(NH)(4N)^d<p$ by (6). Reduction to zero forces the integer norm to vanish. This identifies all the signed returns. The [embedding box count](a-power-saving-test-using-only-matches-between-binary-subsets.md#choosing-the-primes-after-the-block-length) gives

~~~math
         -N^{-1}\ln R_N\le S_N/N\le H+d\ln(10N)/N .
~~~

The first inequality uses Cauchy–Schwarz. By $S_N\asymp N/k$ and (6) now $H\asymp1/k$. Apply the [entropy lower bound (1)](the-cubic-correction-to-the-transition-bias.md#the-stationary-process-and-the-estimates) to the [stationary process of concatenated returns](ordinary-binary-continuations-at-a-random-cut-in-the-original-word.md#a-stationary-process-from-finite-words). Its cost is $-N^{-1}\ln R_N\ge H-O(H^4)$. This proves (3).

We can now return to the short block of length $L$. Its log support is $O(U)$ by (4), and this is also the log support on the order $\mathbb Z[\alpha]$ by the norm test. Put $R=L/d\gg k$ by (5). The [degree-uniform fourth root bound (1)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) applied to the largest binary atom on the order gives

~~~math
                U\gg S_L\gg d R^{1/4}(\ln R)^{3/4}
                       \gg d^{3/4}(kU)^{1/4}(\ln k)^{3/4}.
~~~

Rearranging proves the first line of (2).

Take a subsequence with $kH\to\lambda>0$. Fix $u>0$ and put $j=\lfloor uk\rfloor$. By (1), the [binomial approximation (2)](an-integer-test-against-one-row-of-pascals-triangle.md#from-the-binomial-row-to-the-normal-tail) and monotonicity,

~~~math
                           J(j)\longrightarrow G(u)=2\Phi(-\sqrt u)
~~~

for the standard normal distribution function $\Phi$. Indeed average over the preceding and following $\lfloor\eta k\rfloor$ lengths and then take $\eta\downarrow0$. The [exact profile (1)–(2)](the-exact-match-profile-through-logarithmically-many-decay-times.md#statement-for-the-finite-counts) applies by (6) and the return cost just proved. In its notation

~~~math
 \begin{aligned}
      J(j)&=\frac2\pi\int_0^{\pi/2}
                     \det(I+K/(4\sin^2\theta))^{-1/2}d\theta+o(1)
             =\mathbb E G(X)+o(1),
      \\ X&=Z^*K Z/4,\qquad Z\sim\mathcal N(0,I).
 \end{aligned}                                                       \tag{7}
~~~

The second equality follows by the Gaussian integral, using $`G(x)=(2/\pi)\int_0^{\pi/2}\exp(-x/(2\sin^2\theta))\,d\theta`$ from polar coordinates in the plane. The [two complementary matrices](an-abel-variance-bounded-below-for-ordinary-subset-sums.md#the-determinant-and-two-complementary-matrices) forming $K$ have eigenvalues $e^{2r_i}-1$ and $1-e^{-2r_i}$ up to zeros, with $r_i\ge0$ and $\sum_i r_i=jH$. Thus

~~~math
      \mathbb E X=\tfrac12\sum_i\sinh(2r_i)\le\tfrac12\sinh(2jH),
          \qquad \ln\det(I+K/4)\ge 2jH/\sqrt5
~~~

by the determinant comparison in the same proof. Since $G$ is convex and decreasing, (7) and Jensen's inequality give the first bound below. The integral and $\sin^2\theta\le1$ give the second.

~~~math
              G\left(\tfrac12\sinh(2\lambda u)\right)
                         \le G(u)\le e^{-\lambda u/\sqrt5}.
~~~

Letting $u\downarrow0$ gives $\lambda\ge1$ by strict decrease. Letting $u\to\infty$ gives $\lambda\le\sqrt5/2$ since $\ln G(u)\sim-u/2$. This proves (2) on every subsequence.

The [two multiplier argument](recovering-a-power-substitution-from-two-match-series.md) narrows this interval to $kH=1+o(1)$ under a second finite comparison.
