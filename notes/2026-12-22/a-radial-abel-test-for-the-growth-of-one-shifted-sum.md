# A radial Abel test for the growth of one shifted sum

## What the coefficients count

For each monic irreducible integer polynomial $P$ of a nontorsion algebraic unit, write $`z_i`$ for its roots, $d$ for its degree and $`h_P`$ for its log Mahler measure. For integers $m\ge8$ let

~~~math
 V_m(P)=\prod_{i=1}^d(1+|z_i|^m),\qquad
 a_m=\frac1m\ln\min_P V_m(P).
~~~

Choose **one** minimizing polynomial $`P_m`$, breaking ties arbitrarily. This is a finite calculation in real algebraic numbers. Indeed $`\ln V_m(P)\ge\max(d\ln2,mh_P)`$ by the unit norm and convexity. The trial $T^2-T-1$ gives $`\ln V_m\le m\ln((1+\sqrt5)/2)+2\ln2<m\ln2`$. It suffices to test $d\le m$ and coefficients of magnitude at most $2^{d+1}$, by expanding the elementary symmetric functions with $`e^{h_P}\le2`$.

For $j\ge16$ put

~~~math
  q=\lceil\log_2(j+1)\rceil,\qquad B=q^3,\qquad L=(j+1)^4,\qquad
  m_k=\lfloor 2^{j+k/B}\rfloor\quad(0\le k\le B).
~~~

At each $`m=m_k`$ with $`k<B`$, use the roots of $`P_m`$. In a separate set of $L$ positions for each root, choose a subset of size

~~~math
         b_i=\left\lfloor\frac{L}{1+\max(|z_i|,|z_i|^{-1})^m}
                                        \right\rfloor .
~~~

Define a rational number from the resulting counts and scores,

~~~math
       C_j=\frac1B\sum_{k=0}^{B-1}
          \frac{\left\lfloor\log_2\prod_i\binom L{b_i}\right\rfloor}
               {\left\lceil\log_2 V_{m_k}(P_{m_k})^L\right\rceil}.     \tag{1}
~~~

The floors and ceilings are exact comparisons to integer powers of two. Only roots in the closed annulus

~~~math
          (L-1)^{-1/m}\le |z_i|\le (L-1)^{1/m}                         \tag{2}
~~~

can contribute to the numerator. Its logarithmic half-width is $O((\ln\ln m)/m)$. A root on the circle contributes the central binomial coefficient. These counts use separate labelled positions, with no field arithmetic needed once the sizes have been found.

**Theorem.** Uniformly over the tie choices,

~~~math
 \boxed{\displaystyle
      \sum_{j\ge16}\left| C_j-\log_2\frac{a_{2^j}}{a_{2^{j+1}}}\right|
           <\infty .}                                                  \tag{3}
~~~

Consequently the following are equivalent.

* There is an absolute $c>0$ such that for all sufficiently large primes $p$ of bit length $N$ and all $x$ of order at least $N$, the subset sums of $1,x,\ldots,x^{N-1}$ number at least $2^{cN}$.
* For the same primes and multipliers, at $n=\lfloor\sqrt N\rfloor$, writing $W$ for the subset sums of the first $n$ powers, $`M=|W|`$ and $`m=\lceil\log_2 M\rceil`$, one has $`|W+x^m W|\ge M^{1+\epsilon}`$ for an absolute $\epsilon>0$.
* The positive series satisfies $`\sup_{0<r<1}\sum_{j\ge16} C_j r^j<\infty`$.

The remaining estimate is **boundedness**. We prove the unconditional upper bound $`3\log_2(1/(1-r))+O(1)`$ as $r\uparrow1$.

## Why this score controls the finite sum

Write $`u_i=|\ln|z_i||`$ and extend the normalized log score to $t>0$,

~~~math
      f_P(t)=\frac1t\ln V_t(P)
            =h_P+\frac1t\sum_i\ln(1+e^{-tu_i}).
~~~

It decreases to $`h_P`$. Thus $`a_m`$ decreases to $`\inf_P h_P`$, by first testing each fixed $P$ and then taking the infimum. The [unit and prime cycle comparison](a-summable-comparison-on-a-single-prime-cycle.md#identifying-the-minima) and the [shifted sum equivalence](a-single-sum-of-two-dilates-at-the-bit-length-of-the-count.md#one-fixed-shift-rule) identify positivity of this limit with the first two assertions. Once (3) is proved, telescoping and monotone convergence give the third assertion in both directions.

There is also a direct lower bound with this score at every hypothetical sequence of small exponents. In the second assertion, allow **any** $1\le m\le n$, let $`K=|W+x^m W|/M`$, and suppose $\lambda=(\ln K)/m\to0$ as $p\to\infty$. Then

~~~math
                  \boxed{\lambda\ \ge\ (1-o(1))a_m .}                 \tag{4}
~~~

To verify the lift, $`|W+W|\le K^2 M<3^n`$ by the [translate bound](a-uniform-exponent-for-one-shifted-sum.md#a-path-using-a-sparse-list-of-blocks). Thus a nonzero ternary difference with coefficients of magnitude at most two vanishes at $x$. Choose a primitive irreducible factor $P$ vanishing there, since the content is too small to vanish. It has degree $`d<n`$ and Mahler measure at most $2\sqrt n$ by Jensen and Parseval. For any nonzero polynomial difference $R$ of two readings in $W$ or in $W+x^m W$,

~~~math
           |\mathrm{Res}(P,R)|
              \le(2\sqrt n)^{2n}(4n)^d < p
~~~

eventually. Hence $R(x)=0$ forces $P\mid R$. The converse follows by Gauss's lemma. The counts lift exactly to a root $\alpha$ of $P$. The [path bound (4)](a-uniform-exponent-for-one-shifted-sum.md#a-path-using-a-sparse-list-of-blocks) gives limiting upper log growth per position at most $4\lambda$ in this field. A binary collision therefore occurs, so $\alpha$ is a unit after trimming the zero ends of that relation. Its order cannot be finite since then its order $l$ would be at least $N$ and $`\varphi(l)\ge l/(1+\log_2 l)>n`$ for large $N$. Now the [uniform rounding theorem (1)](rounding-a-shifted-sum-at-every-relative-width.md#the-full-volume-factor) gives $`\ln K\ge(1-o(1))\ln V_m(P)`$. In particular $m\to\infty$ since $`\ln V_m(P)\ge d\ln2`$. This proves (4).

## The entropy of a single winner

For the proof of (3) use

~~~math
  b(v)=\ln(1+e^{-v})+\frac{v}{1+e^v},\qquad
  R_P(t)=-\frac{d\ln f_P(t)}{d\ln t}
       =\frac{\sum_i b(tu_i)}{\ln V_t(P)},\qquad R_m=R_{P_m}(m).
~~~

The identity follows by differentiation. The function $b(v)$ is the binary entropy in nats of $1/(1+e^v)$. It is decreasing for $v\ge0$, and $`0\le R_P(t)\le1`$ since $b\le\ln2$ and $`\ln V_t(P)\ge d\ln2`$. The denominator is nondecreasing by the unit identity

~~~math
              \ln V_t(P)=\sum_i \ln(2\cosh(tu_i/2)).
~~~

Consequently $`R_P(t)`$ is nonincreasing for fixed $P$. We assume no monotonicity of $`R_m`$ across changes of polynomial.

Uniformly in $m$ in the block and its degree, the summand of (1) equals $`R_m+O(\ln L/L)`$. Indeed for $0\le k\le L$ the entropy $H$ of the binary proportions $k/L,1-k/L$ satisfies

~~~math
             LH-\ln(L+1)\le\ln\binom Lk\le LH .
~~~

Use the probability of $k$ successes in $L$ trials with success probability $k/L$, which is a mode, including the endpoints. Rounding the probability down to a multiple of $1/L$ changes its entropy by $O(\ln L/L)$ by concavity and the entropy at $1/L$. The total error before division is $O(d\ln L)$, and rounding both logarithms costs at most a further constant in nats. The denominator before rounding is at least $Ld\ln2$ in nats.

## Sampling the logarithmic derivative through switches

Put $`\delta_k=\log_2(m_{k+1}/m_k)`$ and $`\ell_j=\log_2(a_{2^j}/a_{2^{j+1}})`$. Then $`\delta_k=1/B+O(2^{-j})`$. For a fixed $P$, any adjacent $`m=m_k,\ m'=m_{k+1}`$ and $m\le t\le m'$ we have

~~~math
        R_P(m)\ \ge\ R_P(t)
        \ \ge\ (1-O(q/B))R_P(m)-O((j+1)^{-3}).                         \tag{5}
~~~

Indeed $b'(v)=-ve^v/(1+e^v)^2$ and $`|b'(v)|\le b(v)`$. For $`mu_i\le 6\ln(j+1)`$ the argument changes by $O(q/B)$, so the loss is at most this fraction. For larger arguments $`b(mu_i)\ll(j+1)^{-3}`$, using $b(v)\le(1+v)e^{-v}$. Also $`\ln V_t/\ln V_m\le t/m`$ by the decrease of $`f_P`$. In particular (5) gives $`R_P(t)\le (1+O(q/B))R_P(m')+O((j+1)^{-3})`$ for all large $j$.

At an adjacent pair the winner on the left gives a **lower** bound for the log drop, and the winner on the right gives an **upper** bound. For example $`a_{m'}\le f_{P_m}(m')`$ with equality of the two functions at $m$. Integrate (5) in $`\log_2 t`$ for each of these two fixed polynomials. For $`D_j=B^{-1}\sum_{k<B} R_{m_k}`$ and $`e_j=(j+1)^{-3}+B2^{-j}`$ this gives

~~~math
 \begin{aligned}
 (1-O(q/B))D_j-O(e_j) &\le\ell_j,

 \\ \ell_j &\le (1+O(q/B))
           \left(D_j+\frac{R_{2^{j+1}}-R_{2^j}}B\right)+O(e_j).
 \end{aligned}                                                        \tag{6}
~~~

It remains to charge the right endpoint. At $m=2^j$ test $`P_m`$ again at $2m$. With $`A=\ln V_m(P_m)`$ and $`E=\sum_i\ln(1+e^{-mu_i})`$, the normalized score of that polynomial drops by at least $E/(2m)$. Therefore $`\ell_j\ge E/(2A\ln2)`$. Since $b(v)\le(1+v)\ln(1+e^{-v})$ for $v\ge0$, the same cutoff at $6\ln(j+1)$ gives

~~~math
             R_{2^j}\ll q\ell_j+(j+1)^{-3}.
~~~

Use this also at $j+1$ in (6), and use the lower bound of (6) to estimate $`D_j`$. Including the error for the binomial counts proves

~~~math
       |C_j-\ell_j|\ll\frac{\ell_j+\ell_{j+1}}{q^2}
                                 + e_j+\frac{\ln L}{L}.              \tag{7}
~~~

## Why the remaining errors sum

The [degree bound (1)](the-next-term-in-the-prime-cycle-growth-bound.md#the-bound-at-every-prime) gives $`a_m\gg(\ln\ln m/\ln m)^3`$ for large $m$. Indeed the winner has degree at most $m$, and bounded degrees have a positive lower bound by finiteness at bounded measure. Hence

~~~math
        \sum_{16\le j\le J}\ell_j
        =\log_2\frac{a_{2^{16}}}{a_{2^{J+1}}}
        \le 3\log_2 J-3\log_2\ln J+O(1).
~~~

Partial summation now gives $`\sum_j\ell_j/(\ln j)^2<\infty`$, since $`\sum_{j\ge16}1/(j(\ln j)^2)<\infty`$. This proves (3) by (7). In particular

~~~math
 \sum_{j\ge16} C_j r^j
   =(1-r)\sum_{J\ge16} r^J
              \log_2\frac{a_{2^{16}}}{a_{2^{J+1}}}+c_0+o(1)
                             \qquad(r\uparrow1)
~~~

with $`c_0=\sum_{j\ge16}(C_j-\ell_j)`$. The stated upper bound follows by Jensen for $`\log_2(J+1)`$ with the geometric distribution $(1-r)r^J$ on $J\ge0$. The contribution of every discarded root and every switch error has been accounted for in (3). Proving uniform boundedness of the series of counts is still necessary.
