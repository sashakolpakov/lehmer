# The Bessel contribution to the drop at the factorial crossing

## The return ratio and its correction

Take a prime $p$ of bit length $n$, a multiplier $x$ of order at least $n$ and $m=\lfloor n/2\rfloor$. Write $A_j$ for the number of ordered pairs of lists of $j$ indices in $[0,m)$ with equal sums of the corresponding powers of $x$ modulo $p$. Repetitions are allowed. Put

~~~math
   M_j=A_j/m^{2j},\qquad M_0=1,\qquad
      q=\min\{j\ge1:(2j)^{2j}M_j\ge (2j)!\},\qquad r=q/m .
~~~

Retain the inputs passing the [single large-time test](an-integer-in-two-consecutive-return-counts-at-square-root-log-time.md#numerical-rigidity-at-every-prime)

~~~math
                M_{m4^{\lfloor\sqrt m\rfloor}}\ge 2^{-m/2}.           \tag{1}
~~~

We study the drop $1-M_q/M_{q-1}$. Define

~~~math
    \lambda=\ln(M_{q-1}/M_q),\qquad z=r^2e^\lambda,\qquad
    W(z)=\sum_{j\ge0}\frac{z^j}{(j!)^2}=I_0(2\sqrt z).
~~~

The generating function of balanced returns and its normalized version are

~~~math
      F(z)=\sum_{j\ge0}\frac{A_j z^j}{(j!)^2},\qquad
                          R(z)=F(z)/W(z)^m .
~~~

For $z\ge0$, $R(z)\ge1$. In fact it is a positive weighted count of disjoint returns, including the empty one.

**Theorem.** At every retained input with $n$ sufficiently large and $r$ sufficiently small, for each fixed positive integer $B$,

~~~math
   \boxed{\displaystyle
      \lambda=\frac{\ln W(r^2e^\lambda)}{r}
                     +\frac{\ln R(r^2e^\lambda)}q+O_B(r^B).}          \tag{2}
~~~

In particular

~~~math
   \boxed{\displaystyle
       1-\frac{M_q}{M_{q-1}}
                  \ge r+\tfrac12r^2+\tfrac5{12}r^3-O(r^4).}          \tag{3}
~~~

There is a one-sided test with the full conjectural strength. Uniform exponential growth of the ordinary binary sums is equivalent to the existence of $\epsilon,\delta>0$ such that for all sufficiently large retained inputs with $r\le\delta$,

~~~math
                   \boxed{\ln R(z)\ge\epsilon q.}                    \tag{4}
~~~

The proved lower bound (3) comes from just the first term in (2). The positive proportion in (4) is open.

## Removing all opposite pairs

For a vector $v\in\mathbb Z^m$ write $|v|_1=\sum_i |v_i|$. Then

~~~math
        R(z)=
     \sum_{\substack{\sum_i v_i=0\\ \sum_i v_i x^i=0\bmod p}}
         \prod_{i=0}^{m-1}\frac{I_{|v_i|}(2\sqrt z)}{I_0(2\sqrt z)},
        \qquad I_c(2\sqrt z)=
             \sum_{l\ge0}\frac{z^{l+c/2}}{l!(l+c)!}.                 \tag{5}
~~~

Indeed the multiplicities at site $i$ are $`l_i+(v_i)_+`$ and $`l_i+(-v_i)_+`$. Each pair of multiplicity tables contributes the reciprocal product of all factorials in $F$, times $z$ to the common list length. Summing independently in each $l_i$ proves (5). Absolute convergence follows from $A_j\le m^{2j}$. In (5) the positive and negative parts of $v$ have disjoint supports. The term $v=0$ accounts for all pairs with identical multiplicities at each site, allowing arbitrary reorderings.

## The Tauberian step at a specified coefficient

Set $a_j=A_j/(j!)^2$. Our choice of $z$ is the rational number $q^2A_{q-1}/A_q$, so $a_q z^q=a_{q-1} z^{q-1}$. Equality of two neighboring terms need not locate the dominant terms of a general positive series. Here we have

~~~math
     \boxed{\displaystyle
       0\le\ln F(z)-\ln(a_q z^q)
                    \ll m\sqrt{d\ln(4m)/q}+\ln m,}                  \tag{6}
~~~

where $d$ is the degree supplied by (1).

To begin with $M_j$ is the $`j`$th moment of the random variable $|m^{-1}\sum_{i<m}\exp(2\pi\mathrm i a x^i/p)|^2$ for uniform $a$ modulo $p$. Hence $0\le\lambda\le2$ by log convexity and $M_q\ge e^{-2q}$. Also $q\gg m/\ln^4 m$ by the [all-prime crossing estimate](the-second-order-cost-of-disjoint-lists-at-one-integer.md#bounds-in-the-direction-of-the-proposed-inequality). The test (1) supplies a nontorsion unit $\alpha$ reducing to $x$ with

~~~math
             d\le3\sqrt m/4,\qquad H=\ln M(\alpha)
                              \le(\ln 2)/2+O(\ln m/m).
~~~

For every $j\le m$ all returns lift, since a nonzero algebraic difference would have log absolute norm at most $d\ln(2m)+mH<\ln p$.

Use the [finite smooth rate (3)–(4)](halving-a-cayley-return-by-exchanging-two-prefixes.md#recovering-a-smooth-rate-with-a-finite-error) at this unit. There is a differentiable concave function $f(s)=\Phi(s)-2s(\ln s-1)$ on $s>0$ such that, with $E=d\ln(4m)$,

~~~math
 \begin{aligned}
      \ln a_j&=m f(j/m)+O(E) &&(1\le j\le m),
      \\ f'(r)&=-\lambda-2\ln r+O(\sqrt{E/q})
                         =-\ln z+O(\sqrt{E/q}).
 \end{aligned}
~~~

The first line uses Stirling's formula. For the second use the moment ratio at $q-1$ and change the argument from $(q-1)/m$ to $q/m$ at cost $O(1/q)$ by the derivative bound. The function $f$ extends to $f(0)=0$ by $\binom mj\le a_j\le m^{2j}/(j!)^2$ for $j\le m$ and passage to the limiting rate at small fixed $j/m$, giving the first estimate also at zero.

The tangent line at $r$ now gives, simultaneously through $m$,

~~~math
         \ln(a_j z^j)\le \ln(a_q z^q)+O(E+|j-q|\sqrt{E/q}).
~~~

For $j>m$ the ratio of successive terms is at most $m^2 z/j^2\le e^2r^2<1/2$, using the moment representation. Summing proves (6).

By the crossing and its minimality, $-2q\le\ln M_q\le-2q+O(\ln m)$, using $M_q\le M_{q-1}$ and Stirling. Hence

~~~math
                     \ln(a_q z^q)=q\lambda+O(\ln m).
~~~

The error in (6) divided by $q$ is $O(m^{-1/4}(\ln m)^{13/2})$, smaller than any fixed power of $r$ by the lower bound on $q$. This proves (2).

## The explicit part of the drop

For small $r>0$ let $\lambda_0(r)$ be the solution in $[0,2]$ of

~~~math
                   \lambda_0=r^{-1}\ln W(r^2 e^{\lambda_0}).
~~~

The right side has derivative between zero and $e^2r$ on this interval since $W'\le W$ coefficientwise. It maps the interval to itself and is a contraction. Thus (2), the mean value theorem and (5) show

~~~math
          \lambda-\lambda_0=(1+O(r))\frac{\ln R(z)}q+O_B(r^B).
~~~

Using $\ln W(t)=t-t^2/4+O(t^3)$ gives

~~~math
          \lambda_0=r+r^2+\tfrac54r^3+O(r^4),\qquad
          1-e^{-\lambda_0}=r+\tfrac12r^2+\tfrac5{12}r^3+O(r^4).
~~~

This proves (3). In particular if the actual drop is asymptotic to $r$ along a sequence with $r\to0$, the contribution $\ln R(z)$ is $o(q^2/m)$ even at the specified argument.

## Why the size of the correction matters

If ordinary binary growth is uniform, $q/m$ is bounded below by an absolute positive constant by the [Fourier tail argument](the-second-order-cost-of-disjoint-lists-at-one-integer.md#a-test-using-integer-counts). Thus one can choose $\delta$ in (4) below this bound.

If uniform growth fails, take the [short-prefix sequence](a-dimension-bound-for-the-drop-between-consecutive-ordinary-returns.md#the-single-comparison-at-time-equal-to-the-width) with lifting units of degree at most $\ln n$ and log measure $H\to0$, $1/H=o(\ln m)$. This sequence passes (1). Indeed for lists of length $j=m4^{\lfloor\sqrt m\rfloor}$, box the algebraic readings in the conjugate coordinates. In a real coordinate their modulus is at most $j\max(1,|z_i|^m)$ for the corresponding conjugate $z_i$, with the same bound in complex coordinates. Subdivide into intervals of length $1/3$ on each real axis, using two axes per complex pair. Distinct readings cannot share a box since their difference would have absolute norm below one. Thus the log number of readings is at most $mH+(\ln n)\ln(10j)=o(m)$. Cauchy–Schwarz and reduction give (1).

The [crossing and ratio argument](the-least-overlap-and-the-upper-tail-for-two-lists-with-equal-sums.md#finding-the-minimizing-length) gives $q\sim mH/2$ and $M_q/M_{q-1}\to1$ on this sequence. Indeed the [smooth-rate limit (6)](halving-a-cayley-return-by-exchanging-two-prefixes.md#the-first-crossing-at-all-lengths) applies since $d\ln(2m)=o(mH)$, with exact transfer here through $m$ by the norm bound. Explicitly, for $2j/(mH)\to v>0$, $\ln M_j/(mH)\to v\ln u-u$ with $u=\min(v,1)$. It crosses $-v$ at $v=1$. Below that point log convexity excludes every earlier factorial crossing, and above it Stirling gives a crossing. The derivative there is zero, so the adjacent log ratio tends to zero by secants.

Consequently (2) gives $\ln R(z)=o(q)$ along these retained inputs. This contradicts (4) and proves the equivalence.
