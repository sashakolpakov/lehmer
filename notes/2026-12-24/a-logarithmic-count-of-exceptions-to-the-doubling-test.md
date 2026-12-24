# A logarithmic count of exceptions to the doubling test

## A single binary word and its double

At each integer $k\ge16$ take $n=k^2$. At an $n$-bit prime $p$ and $x$ of order at least $n$ in the prime field form

~~~math
        A=\sum_{i=0}^{n-1}\{0,x^i\},\qquad
        S=\ln|A|,\qquad K=\ln\frac{|A+A|}{|A|}.
~~~

Choose an input minimizing

~~~math
          \boxed{\displaystyle
                |A|\left(\frac{|A+A|}{|A|}\right)^k .}               \tag{1}
~~~

Write $`K_k`$ for its $K$ and allow arbitrary choices in ties. Put

~~~math
        \lambda(x)=\frac{(\ln\ln x)^3}{(\ln x)^4},\qquad
        L(x)=\lambda(x)\ln x .
~~~

For a fixed $`0<C<27/4`$, call $k$ exceptional if $`K_k>Ck\lambda(k)`$ and define

~~~math
                M(X)=\sum_{\substack{16\le k\le X
                            \\ K_k>C k\lambda(k)}}\frac1k .
~~~

Uniform exponential growth means $`|A|\ge e^{\epsilon n}`$ for some $\epsilon>0$ at all sufficiently large bit lengths $n$ and every input of order at least $n$.

**Theorem.** If uniform exponential growth fails, then

~~~math
    \boxed{\displaystyle
       \limsup_{X\to\infty}
        \big(M(X)-4\ln\ln X+3\ln\ln\ln X\big)=+\infty .}            \tag{2}
~~~

There is also a local version. For every fixed $`0<\delta<1`$,

~~~math
 \boxed{\displaystyle
     \limsup_{X\to\infty}
        \left(M\left(X\exp((\ln X)^\delta)\right)-M(X)
                         -\delta\ln\ln X\right)
                      \ge \ln\left(\frac{27}{4C}-1\right).}        \tag{3}
~~~

Thus a bound $M(X)\le4\ln\ln X-3\ln\ln\ln X+O(1)$ would suffice for uniform exponential growth. So would an upper bound strictly smaller than the right side of (3) on just one of the indicated upper limits. These tests still allow exceptions with divergent reciprocal sum. For instance at $C=3$, $\delta=1/2$ it would suffice to bound the reciprocal sum in each sufficiently late interval $(X,X e^{\sqrt{\ln X}}]$ by $\frac12\ln\ln X$. None of these sufficient upper bounds is proved here.

Both conclusions allow more freedom at each $k$.

* The width $n$ can be **any integer at least $k^2$**, with exponent $n/k$ in (1). Comparisons use only integers after raising to the power $k$ and clearing denominators.
* At each prime keep its best score, and let $`q=2^{n-k\lceil\log_2 k\rceil^2-2\lceil\log_2 n\rceil}`$. For all sufficiently large $k$ one can choose **any** input whose score is at most the $q$-th smallest prime score, counting ties with multiplicity.
* Alternatively any indices may be omitted in advance. Charge each omitted index as exceptional with weight $1/k$.

This uses the ordinary double at one prescribed width. Compare the [five-copy dyadic test](../2026-12-23/a-dyadic-summability-test-using-five-and-ten-copies.md#the-two-sets) and the [moving-width test](../2026-12-23/when-binary-doubling-forces-a-second-decrease.md#two-tests-on-restricted-indices).

## Moving to a monotone degree

Assume failure throughout. For nontorsion algebraic units write $d$ for the degree and $H$ for log Mahler measure. The [fixed-unit criterion](../2026-12-23/counting-zeros-of-a-polynomial-of-two-row-ratios.md#a-zero-count-with-an-integer-limit) gives $\inf H=0$. At real $x>0$ put

~~~math
       G(x)=\min_\alpha\left(H+\frac{d\ln2}{x}\right),
       \qquad D(x)=d(x)\ln2 ,
~~~

where $d(x)$ is the degree of any minimizer. On compact intervals of positive $x$ the minima use finitely many polynomials by the degree penalty and the coefficient bound $2^d e^H$. Comparing two winners gives $D(x)$ nondecreasing, independently of ties. Also $G(x)\to0$ by testing fixed units. In particular $d(x)\to\infty$ and $d(x)=O(x)$. The [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) and integration on the intervals with constant degree give

~~~math
       \left(\frac94-o(1)\right)L(e^t)\le G(e^t)
         =\int_t^\infty a(v)\,dv,\qquad
                    a(v)=e^{-v}D(e^v).                              \tag{4}
~~~

We claim that for any fixed $`0<\eta<1`$ and $y/k\to1-\eta$,

~~~math
                          D(y)\le(1+o(1)) K_k .                      \tag{5}
~~~

Use the normalized log score $`V_k=S/n+K_k/k`$ at the selected input. First, each unit with $d=O(k)$ and $H\le 2^{-20}\ln2$ has reductions at $q$ or more primes with both counts preserved. Indeed the [prime realization proof](../2026-12-23/one-prescribed-width-for-the-tauberian-rank-test.md#realizing-a-competitor-at-many-primes) applies with $\ln(2^n)\gg k^2$, log field cost $O(k\ln k)$ and at least $2^n\exp(-O(k\ln k+\ln n))$ primes before excluding orders below $n$. Orders below $n$ cost at most $O(dn+Hn^2)$ primes by the nonzero norms of $\alpha^j-1$ with $`1\le j<n`$. The remaining count exceeds $q$ since $`k\lceil\log_2 k\rceil^2`$ dominates the field cost and $`2\lceil\log_2 n\rceil`$ pays for the prime density. More explicitly the prime realization lower bound before the order exclusion is $\gg 2^n\exp(-O(k\ln k))/n$, using $\min(1-\beta,1/\ln(2^n))$ in the possible exceptional-zero term as there. Both counts transfer because $`nH+d\ln(2n)<\ln p`$ eventually.

At these units as $H\to0$, the [binary lower bound (1)](../2026-12-19/an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md) and [norm packing (4)](../2026-12-22/from-the-first-covering-alphabet-to-a-summable-expansion-bound.md#interpolation-up-to-the-first-norm-obstruction) give

~~~math
               H\le S/n\le H+O(d\ln n/n)=H+o(d/k).
~~~

Moreover the [two-sided rounding estimate (1)](../2026-12-23/rounding-from-both-ends-and-binary-doubling-at-every-decay-rate.md#the-estimate) gives $K=(\ln2+o(1))d$. Its width condition holds since $d=O(k)$ and $n\ge k^2$. This step works even when $H$ tends to zero arbitrarily slowly. Applying these estimates to a winner of $G(k)$ gives $`V_k\le G(k)+o(D(k)/k)\to0`$.

Conversely, the selected input lifts to a nontorsion unit with data $d',H'$ satisfying

~~~math
          H'\le S/n,\qquad d'\ll K_k\le k V_k,\qquad
                       K_k=(\ln2+o(1))d'.
~~~

For details use the [lift in the moving-width proof](../2026-12-23/a-pole-test-with-one-binary-set-and-its-double.md#moving-the-word-length). Now $`r=\lfloor n/(100(1+K_k))\rfloor\gg n/k\gg\ln n`$, and $`S+4rK_k<(\ln p)/2`$ eventually. The same digit argument and shifted gcd proof lift both binary and doubled counts, with degree $`O(1+K_k)=O(K_k)`$ since Cauchy–Davenport gives $`K_k\ge\ln(3/2)`$ eventually. This degree is $o(n/\ln n)$, excluding torsion because a root of unity of order at least $n$ has degree $\gg n/\ln n$. The [small-count inequality (10)](../2026-12-19/ordinary-binary-growth-at-powers-of-every-multiplier-below-the-cutoff.md#a-small-count-at-another-power) gives $H'\le S/n\to0$. This again permits two-sided rounding.

Write $D'=d'\ln2$. Testing the lifted input in $G(y)$ and a winner of $G(y)$ in the finite comparison gives

~~~math
 G(y)-D'\big(1/y-1/k+o(1/k)\big)
         \le V_k\le
 G(y)-D(y)\big(1/y-1/k-o(1/k)\big).
~~~

Here the upper comparison holds for every permitted selection because the competitor occurs at $q$ or more primes. Since $1/y-1/k\sim\eta/((1-\eta)k)$, this proves (5).

## The cost of skipping the exceptional indices

Choose $`C<C'<27/4`$ and $\eta>0$ so small that $(1-\eta)C'>C$. For large fixed $`t_0`$ define

~~~math
       f(t)=\lambda(e^t)=\frac{(\ln t)^3}{t^4},\qquad
       E=\{t\ge t_0:a(t)>C'f(t)\},\qquad
       m(t)=|E\cap[t_0,t]|
~~~

using Lebesgue measure. By (5) with $y=e^t$, each $t\in E$ gives an exceptional integer $k=\lceil e^t/(1-\eta)\rceil$ once $`t_0`$ is large enough. Omitted indices are already charged. The preimage of this integer has length $\ln(k/(k-1))=1/k+O(k^{-2})$. Consequently for $`v\ge u\ge t_0`$,

~~~math
     m(v)-m(u)\le M(e^v/(1-\eta))-M(e^u/(1-\eta))+O(e^{-u}).
                                                                         \tag{6}
~~~

Suppose (2) fails. Then $m(t)\le\ln(1/f(t))+O(1)$, so there are arbitrarily late times outside $E$. For $t\in E$ take $v\ge t$ to be the infimum of the times outside $E$ at or after $t$. Monotonicity of $D$ gives, by approaching $v$ from outside $E$,

~~~math
          a(t)\le C' e^{v-t}f(v)
                    = C'e^{-m(t)}e^{m(v)} f(v) .                     \tag{7}
~~~

Indeed $m(v)-m(t)=v-t$. This holds also if $v=t$.

If for some $b\ge0$ we have $e^{m(t)}f(t)\ll t^{-b}$, (7) gives

~~~math
          \int_{[t,\infty)\cap E} a(w)\,dw
              \ll t^{-b}\int_t^\infty e^{-m(w)}m'(w)\,dw
              \le t^{-b}e^{-m(t)} .
~~~

On the complement the integral is at most

~~~math
             C'\int_t^\infty f(w)\,dw
                   = (C'/3+o(1)) t f(t).
~~~

Since $L(e^t)=t f(t)$ and $`C'/3<9/4`$, equation (4) forces the exceptional integral to be $\gg t f(t)$. Hence **the exponent $b$ improves by one**,

~~~math
                         e^{m(t)} f(t)\ll t^{-b-1}.
~~~

Our supposition starts this induction at $b=0$. Four steps contradict $e^{m(t)}\ge1$ since $t^4 f(t)=(\ln t)^3$. This proves (2).

## Shorter intervals

Suppose (3) fails for some $\delta$. Choose $B$ strictly above the upper limit there and still below $\ln(27/(4C)-1)$. Choose $C'$ close enough to $C$ that $`C'(1+e^B)<27/4`$, and choose $\eta$ as before. For $u\to\infty$ put $w=u^\delta$. Equation (6) and the assumed bound at $X=e^u/(1-\eta)$ give

~~~math
              m(u+w)-m(u)\le\ln w+B+o(1).                            \tag{8}
~~~

The window at this $X$ has log length at least $w$ and its log length is asymptotic to $w$.

Set $w'=w-2\ln w$. For $t\in E\cap[u,u+w']$ there is a time outside $E$ between $t$ and $u+w$ by (8). Equation (7) and the decrease of $f$ give

~~~math
       a(t)\le C'f(u)\exp(m(u+w)-m(t)).
~~~

Integrating this bound against $`m'(t)\,dt`$ over $[u,u+w']$ costs at most

~~~math
       C'f(u)\left(\exp(m(u+w)-m(u))-1\right)
                        \le (C'e^B+o(1))w f(u).
~~~

Including the complement, we obtain

~~~math
       \int_u^{u+w'} a(t)\,dt
         \le \left(C'(1+e^B)+o(1)\right)\int_u^{u+w'} f(t)\,dt
~~~

since $w'/w\to1$ and $w=o(u)$. Starting at any sufficiently large $u$, repeat with the right endpoint as the next left endpoint. These intervals cover the tail. Their summed upper bound contradicts (4) by $`C'(1+e^B)/3<9/4`$, proving (3).

## Only dyadic indices

Take $k=2^j$ for $j\ge4$ and use the same minimization or any of the extra choices above. Now call $j$ exceptional when

~~~math
             K_{2^j}>C\,2^j\lambda(2^j),\qquad
                         0\lt C<\frac{27}4\ln2 .
~~~

Let $`m_J`$ be the **number** of exceptional indices $j\le J$. Under failure,

~~~math
      \boxed{\displaystyle
          \limsup_{J\to\infty}\left(
             m_J-4\log_2 J+3\log_2\ln J\right)=+\infty .}            \tag{8}
~~~

For instance, $C=9/2$ is allowed. Thus even with just one test per dyadic index, a bound of $`4\log_2 J-3\log_2\ln J+O(1)`$ on the total number of exceptions through $J$ would suffice.

To prove this choose $`C<C'<(27/4)\ln2`$ and $\eta>0$ so small that $`C/(1-\eta)<C'`$. Put $`y_j=(1-\eta)2^j`$, $`a_j=D(y_j)/y_j`$ and $`f_j=\lambda(2^j)`$. Testing a winner at $`y_j`$ in the earlier minimum and using (5) give

~~~math
     G(y_{j-1})-G(y_j)\le D(y_j)(1/y_{j-1}-1/y_j)=a_j,\qquad
            a_j\le C'f_j\quad\text{at late nonexceptional indices}.
~~~

Since $G$ tends to zero, the sum of the $`a_j`$ over $j\ge J$ is at least $`G(y_{J-1})\ge(9/4-o(1))L(2^J)`$ by (4). The sum over nonexceptional indices is at most

~~~math
          C'\sum_{j\ge J} f_j
             =\left(\frac{C'}{3\ln2}+o(1)\right)L(2^J).
~~~

Here the step in the variable $\ln k$ is $\ln2$. Thus exceptional indices must contribute $\gg L(2^J)$.

If (8) fails then $`2^{m_j} f_j=O(1)`$ and there are arbitrarily late nonexceptional indices. Suppose $`2^{m_j} f_j\ll j^{-b}`$ with $b\ge0$. For exceptional $j$ let $h$ be the next nonexceptional index. Since $`h-j=m_h-m_{j-1}`$, monotonicity of $D$ gives

~~~math
            a_j\le 2^{h-j}a_h\ll 2^{-m_{j-1}} j^{-b}.
~~~

Over the exceptional $j\ge J$ the values $`m_{j-1}`$ are distinct integers at least $`m_{J-1}`$. Summation gives an upper bound $`O(2^{-m_{J-1}}J^{-b})`$ on the exceptional contribution. Since $`L(2^J)=J(\ln2)f_J`$ and $`m_J\le m_{J-1}+1`$, comparison gives $`2^{m_J} f_J\ll J^{-b-1}`$. Four iterations again give a contradiction.

## A test on any increasing sequence

Without allowing exceptions the sample can be even sparser. Suppose there is **any** strictly increasing infinite sequence of integer indices $`k_j`$, and an absolute $`0<c<9/4`$, such that for successive indices $`u=k_{j-1}`$ and $`v=k_j`$ sufficiently far out one can select a permitted input at $v$ with

~~~math
               \boxed{\displaystyle
                K_v\le c\,\frac{L(u)-L(v)}{1/u-1/v}.}                \tag{9}
~~~

Then uniform exponential growth holds. The sequence may be chosen after seeing the scores. There is no restriction on $v/u$.

Indeed under failure choose fixed $\eta>0$ with $`c/(1-\eta)<9/4`$. By testing the later minimizer at the earlier parameter and using (5),

~~~math
   G((1-\eta)u)-G((1-\eta)v)
       \le \frac{D((1-\eta)v)}{1-\eta}(1/u-1/v)
       \le \left(\frac{c}{1-\eta}+o(1)\right)(L(u)-L(v)).
~~~

Telescoping to infinity contradicts (4), since $L((1-\eta)u)\sim L(u)$. For $v=2u$ the quotient in (9) is asymptotic to $3(\ln2)v\lambda(v)$, giving the same limiting threshold as (8) when no indices are skipped. Proving (9) or the sufficient upper bound following (8) requires further control on the doubling costs.
