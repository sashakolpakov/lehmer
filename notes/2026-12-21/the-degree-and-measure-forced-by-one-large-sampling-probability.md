# The degree and measure forced by one large sampling probability

## The probabilities and the two directions

Use an odd $n$-bit prime $p$, a multiplier $x$ of order greater than $p^{1/3}$, and $k$ independent uniform draws $i_1,\ldots,i_k$ from $0,\ldots,n-1$, with $k\le n\le k^2$. Write

~~~math
       W_j(U)=\left\{\sum_{h\in V}x^{j i_h}\bmod p:
                                     V\subseteq U\right\},
           \qquad U\subseteq[k]=\{1,\ldots,k\}.
~~~

Fix $\beta=9/10$ and put $a=2\beta\ln2$. All three tests below require **different positions** and $|W_1([k])|\le 2^{\beta k}$. Let their respective maximum probabilities over $n,p,x$ be

* $c_k$, with $|W_2([k])|=2^k$, the [exact test](the-zeros-of-a-polynomial-counting-exact-subset-sums-at-the-square.md#a-single-series-from-independent-draws),
* $s_k$, with $|W_2(U)|=2^{|U|}$ on some $U$ of size at least $0.99k$,
* $b_k$, with no further restriction.

The distinct positions requirement is automatic for $c_k$. Put $\delta_k(v)=-k^{-1}\ln v_k$, with value $+\infty$ at zero. Then $\delta_k(c)\ge\delta_k(s)\ge\delta_k(b)$. Let $h(D)$ be the least positive log Mahler measure of an algebraic unit of degree at most $D$. We round degree cutoffs down and set the empty minimum to infinity.

We prove the following estimates.

1. If **any one input** has probability $e^{-k\delta}$ for the test defining $b_k$, along a sequence $k\to\infty$ with $\delta\to0$, then for an absolute constant $C$,
   ~~~math
       \boxed{\displaystyle
         h\left(C k\,\frac{\delta^{1/3}}{(\ln(1/\delta))^{2/3}}\right)
                             \le (a+o(1))\delta .}                     \tag{1}
   ~~~
   This applies also to either stronger test by decreasing the exponent to the one for the weaker test. In particular the degree is $o(k)$. We first obtain a unit reducing to the given multiplier. The final reduction of degree may change the multiplier.
2. If $\inf_D h(D)=0$, the reverse estimate at **each** sufficiently large $k$ is
   ~~~math
         \boxed{\displaystyle
             \delta_k(b)\le\delta_k(s)\le
                 \frac{1+o(1)}{a}\,h\big(k/(\ln k)^2\big).}            \tag{2}
   ~~~
   Any fixed retained fraction strictly below one works. For $c_k$ the proof gives an additional $o(1)$ error in the exponent. Absorbing it into the relative error in (2) remains open.

Consequently, writing $w_k=(\ln\ln k/\ln k)^3$ for large $k$, we obtain the unconditional estimate

~~~math
          \boxed{\displaystyle
                  c_k\le s_k\le b_k
                    \le\exp\left[-\left(\frac9{4a}-o(1)\right)
                                                     k w_k\right].}  \tag{3}
~~~

Indeed, otherwise (1) gives $h(k)\le (a+o(1))\delta$ along the offending sequence. Use the [Dobrowolski lower bound with Louboutin's constant](https://arxiv.org/pdf/1211.3110#page=2), so $h(k)\ge(9/4-o(1))w_k$. Eventual monotonicity of the scale and finiteness at bounded degree suffice to pass to the minimum. The factor $9/(4a)$ equals $5/(4\ln2)$.

## The inverse estimate

We use only distinctness of the positions and compression at $x$. Write $q=k/n$ and let $m$ be the largest number of the first $n$ powers of $x$ with distinct subset sums. The probability of no repeat yields

~~~math
              \delta\ge\frac{k-1}{2n},
                   \qquad q\le(2+o(1))\delta .                        \tag{4}
~~~

Conditioning on no repeat gives a uniform $k$-set. By the [entropy loss estimate (4)](the-zeros-of-a-polynomial-counting-exact-subset-sums-at-the-square.md#counting-sets-by-the-loss-of-entropy-at-each-new-position),

~~~math
                   e^{-\delta}\le 2(4k/m)^{1-\beta}.
~~~

Thus $m=O(k)=o(n)$. By the [binary shattering estimate](when-one-power-becomes-hard-to-detect-in-random-order.md#the-late-tail) the log number of binary sums on the entire interval is at most $m(1+\ln(n/m))=o(n)$. Indeed on $l\ge m$ sites weight the sum of the first $m+1$ binomial coefficients by $t^j$ at index $j$ with $t=m/l$. The unweighted count is at most $t^{-m}(1+t)^l\le(el/m)^m$.

For $y$ in a field write $S_y(I)$ for the **natural log** number of binary sums on the sites $I$. Apply the [common lift theorem (1)](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#statement) to the full interval. It gives a nontorsion unit $\theta$ of log measure $H$ with $P_\theta(x)=0\bmod p$ for its minimal polynomial, and $\epsilon=o(1)$ such that simultaneously on all subsets,

~~~math
       S_x(I)\le S_\theta(I)\le S_x(I)+\epsilon |I| .
~~~

Also $H\to0$ by (2) of that theorem. If $I$ is a maximum dissociated set at $\theta$, then

~~~math
       (\ln2-\epsilon)|I|
          \le S_x(I)\le m(1+\ln(|I|/m)).
~~~

Here $|I|\ge m$ by reduction. This proves $m_\theta(n)=O(m)=O(k)$ for **this same lift**.

We claim the sharp restriction

~~~math
                         nH\le(\beta\ln2+o(1))k .                     \tag{5}
~~~

First $nH=O(k)$ by the [native dimension bound (7)](../2026-12-20/linear-additive-dimension-in-an-ordinary-power-window.md#a-stride-and-its-independent-residue-classes). If (5) fails, take a subsequence on which $nH/k$ converges to a number greater than $\beta\ln2$. On a uniform $k$-set the [largest fiber estimate (2)](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#the-largest-mass) at the algebraic unit with $\sigma=H$ gives

~~~math
           S_\theta(I)\ge\min(k\ln2,nH)-\eta k
~~~

except with probability $e^{-\Omega_\eta(k)}$ for any fixed $\eta>0$. The log support is at least minus the log largest atom. Choose $\eta$ smaller than half the limiting gap above $\beta\ln2$ in this minimum divided by $k$. This contradicts the common lift estimate on the compressed sets, which have probability at least $e^{-o(k)}$ conditional on no repeat. This proves (5).

Put $m'=m_\theta(n)$ and $B=n/m'$. The [average powered degree estimate](a-degree-estimate-for-power-stable-lifts-from-the-additive-dimension.md#the-degree-bound) for arbitrary units gives a prime $l$ such that

~~~math
       \deg(\theta^l)\ll\frac{m'}{B^{1/3}(\ln B)^{2/3}}
                \ll \frac{k q^{1/3}}{(\ln(1/q))^{2/3}} .
~~~

Taking $\theta^l$ directly could increase the log measure. Instead group the conjugates of $\theta$ by their $l$-th powers and multiply the members of each group. The products form a single Galois orbit with possible repetitions. The members of each group have equal moduli, so the sum over groups of the positive log moduli of these products is exactly $H$. Hence any product is a nontorsion unit of degree at most $\deg(\theta^l)$ and log measure at most $H$. It need not reduce to $x$. Combining this with (4) and (5) proves (1).

## Reductions with growing degree

We need a uniform rather than a fixed-field assertion. Let $\theta$ be a nontorsion algebraic unit of degree $d$ and log measure $H\le1$. For $d\ln(2d)=o(n)$, there are

~~~math
                  2^{n-o(n)}
~~~

different $n$-bit rational primes admitting a reduction of $\theta$ of order greater than $p^{1/3}$.

Indeed put $F=\mathbb Q(\theta)$ and write $D_F$ for its absolute discriminant. By Hadamard on the Vandermonde determinant,

~~~math
               D_F\le|\mathop{\mathrm{disc}}P_\theta|
                         \le d^d e^{2(d-1)H}.
~~~

Take the **trivial extension** $F/F$ in [Thorner and Zaman, Theorem 1.1 and (1.4)](https://arxiv.org/pdf/1803.02823#page=2). Here $F\ne\mathbb Q$ since a rational unit is torsion. At $X=2^n$ and $X/2$, $\ln(D_F d^d)=o(\ln X)$, so the prime ideal counts have relative error $o(1)$ about the stated main term, even with an exceptional zero. With the subtractive exceptional term the derivative of that main term at $u$ is

~~~math
                 \frac{1-u^{\xi-1}}{\ln u}
~~~

for the real zero $\xi<1$. The difference of main terms over $[X/2,X]$ is comparable to $X(1-X^{\xi-1})/\ln X$. This also dominates a constant times the main term at $X$, by integrating from $2$ and noting $1-u^{\xi-1}\le1-X^{\xi-1}$. The logarithmic integral conventions can give an additive $O(1)$ for an exceptional zero near one. By (1.4) of that paper $1-\xi\ge\exp(-O(d\ln(2d)))$ in the present discriminant range, so this difference is $X^{1-o(1)}$. With no subtractive term the same conclusion is immediate. The relative errors therefore permit differencing.

Prime ideals of residue degree at least two contribute at most $d\sqrt X$. Each rational prime supports at most $d$ prime ideals of degree one. The primes with a small-order reduction divide the nonzero integer

~~~math
           \prod_{j\le X^{1/3}}
                  N_{F/\mathbb Q}(\theta^j-1)
~~~

whose log absolute value is $O(dX^{1/3}+H X^{2/3})$. This excludes only $X^{2/3+o(1)}$ primes, proving the assertion.

## Constructing the reverse comparison

Assume $\inf_D h(D)=0$. At each $k$ take a unit $\theta$ attaining $H=h(k/(\ln k)^2)$, of least possible degree $d$ in a tie. Bounded measure and degree bound all coefficients, so the minimum exists at large $k$. The group product argument after (5) shows that every positive power retains degree $d$. In particular $\theta^2$ has log measure $2H$. Choose

~~~math
      n=\left\lfloor
          \frac{(\beta\ln2-(\ln k)^{-1/2})k}{H}\right\rfloor .
~~~

Since $H\to0$ and $H\gg w_k$, we have $k\le n\le k^2$, $\ln n\sim\ln k$, $d\ln(6n)=O(k/\ln k)$ and $k/n\sim H/(\beta\ln2)$. Take a reduction as above. By the [embedding bound](distinct-sums-after-deletions-up-to-the-logarithm-of-the-difference-alphabet.md#one-sample-with-opposite-behavior-at-the-square) every set of positions has

~~~math
              S_x(I)\le nH+d\ln(5n)\le\beta k\ln2 .
~~~

At the square, the [deletion theorem (4)](distinct-sums-after-deletions-up-to-the-logarithm-of-the-difference-alphabet.md#enlarge-before-counting-relations) applies since

~~~math
                    k/(2nH)\to 1/(2\beta\ln2)<1/\ln3 .
~~~

Extend the uniform $k$-set to the size in that theorem, then restrict back. With probability tending to one, deleting at most $0.01 k$ sites suffices. All binary equalities at the square transfer because the log absolute norm of a nonzero signed difference is at most $2nH+d\ln(2n)<\ln p$.

The probability of different positions is

~~~math
        \prod_{j=0}^{k-1}(1-j/n)
               =\exp\left(-\frac{k(k-1)}{2n}+O(k^3/n^2)\right).
~~~

Since $kH\to\infty$, the conditional factor tending to one costs $o(kH)$ in log probability. This proves (2). Requiring every site at the square uses the [enlargement and thinning argument](the-zeros-of-a-polynomial-counting-exact-subset-sums-at-the-square.md#removing-deletions-at-subexponential-cost), valid since there is strict slack in the last size comparison. It costs only $o(k)$ in log probability. We have no $o(kH)$ bound on that cost.

## Exact scale of the boundary derivatives

For $v=b,s,c$ put

~~~math
      G_v(z)=\sum_{k\ge2} v_k z^k,\qquad
      D_j(v)=\left(G_v^{(j)}(1)/j!\right)^{1/j}.
~~~

These boundary derivatives exist by (3). Under $\inf_D h(D)=0$, for $v=b,s$ we have

~~~math
 \boxed{\displaystyle
   \frac{a-o(1)}{h(j/(\ln j)^2)}
         \ \le\ D_j(v)\ \le
               \ \frac{a+o(1)}{h(j(\ln j)^5)} .}                         \tag{6}
~~~

The right inequality also holds for $v=c$. In particular the original exact test now satisfies the unconditional bound

~~~math
                        D_j(c)\le
                      (4\ln2/5+o(1))\, w_j^{-1} .                     \tag{7}
~~~

To see this, put $J=\lfloor j(\ln j)^5\rfloor$. The tail of $\sum_{k\ge j}\binom kj v_k$ above $J$ is $o(1)$. In fact $j\ln(ek/j)=o(kw_k)$ uniformly for $k>J$. This follows at $J$ by substitution and then by monotonicity of $\ln(ek/j)(\ln k)^3/k$ on the rest of the range for large $j$. Use (3) and the summability of $e^{-c k w_k}$ for every $c>0$.

Under the zero infimum hypothesis, (2) gives $\delta_k(b)\to0$. Thus (1) gives $\delta_k(b)\ge (1-o(1))h(k)/a$. For $j\le k\le J$, we may replace $h(k)$ by $h(J)$ and take the error uniform. With $u=\exp(-(1-o(1))h(J)/a)$ the truncated sum is at most $u^j/(1-u)^{j+1}$ by the binomial series. For the lower bound take $u=\exp(-(1+o(1))h(j/(\ln j)^2)/a)$ instead. Estimate (2) and monotonicity give $v_k\ge u^k$ for all $k\ge j$ when $v=b,s$. Take $j$-th roots and use $h(J)\gg w_j$ to get (6). For (7) apply the upper argument directly with (3), observing $w_J\sim w_j$.

In particular for $v=b,s$ we have, without any hypothesis,

~~~math
 \begin{aligned}
      \limsup_{j\to\infty} w_j D_j(v)
          &=\frac{a}{\liminf_{d\to\infty}h(d)/w_d},
      \\ \liminf_{j\to\infty} w_j D_j(v)
          &=\frac{a}{\limsup_{d\to\infty}h(d)/w_d}.
 \end{aligned}                                                        \tag{8}
~~~

Use division by infinity equal to zero. When $\inf h>0$, (1) gives $\liminf_k\delta_k(b)>0$, so both sides vanish. Otherwise both degree cutoffs in (6) go to infinity, their consecutive ratios tend to one, and their $w$ values are asymptotic to $w_j$. Squeezing an arbitrary degree between successive cutoffs of either sequence and using monotonicity of $h$ proves (8).

The two limits in (8) alone cannot distinguish a positive gap from a minimum tending to zero much more slowly than $w_d$. The required bound is $\liminf_j D_j(v)<\infty$, without the factor $w_j$. For $v=b,s$ this follows as an equivalence from (1) and (6). For $c$ it is the [exact derivative criterion](the-zeros-of-a-polynomial-counting-exact-subset-sums-at-the-square.md#the-boundary-is-smooth-unconditionally).
