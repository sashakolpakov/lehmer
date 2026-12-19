# One early binary collision and one prime stride at every degree

Consider two lists in a prime cycle. The first is an ordinary geometric progression. The second consists of powers at **one** prescribed stride and their successive doubles. If the first list has a subset collision, how many doublings can we use in the second list while keeping every subset sum distinct?

We give a uniform lower bound at every eligible input in terms of the minimum through degree $D$, and a matching upper bound within $O(1/D)$ after normalization. There is no search over the stride, and no exceptional set of primes for the lower bound. At dyadic degrees the series of positive log decreases agrees with the corresponding series for the degree minima up to a function analytic past the unit circle.

## Two lists in a prime cycle

For each sufficiently large integer $D$ put

~~~math
 L=\lceil\log_2(2D)\rceil,\qquad w=8DL,\qquad
 q=\text{the first prime greater than }D^2,\qquad N=32qDL .
~~~

Use an $N$-bit prime $p$ and $x\in\mathbb F_p^\times$ of order at least $N$. Require a collision between different subsets of

~~~math
                          1,x,\ldots,x^{w-1}.                         \tag{1}
~~~

For $m\ge1$ use the indexed list

~~~math
            \left(2^j x^{qi}\right)_{0\le i\le D,\ 0\le j\lt m}.          \tag{2}
~~~

Let $m_D$ be the least $m$ for which there exist such $p,x$ with collisions in both (1) and (2). The colliding subsets can be chosen independently. Work entirely in the additive group of the prime field when comparing sums. Put $t_D=m_D(\ln2)/q$.

**Theorem.** Write $h_D$ for the least log Mahler measure of a nontorsion algebraic unit of degree at most $D$. For all sufficiently large $D$,

~~~math
 \boxed{\displaystyle
 h_D-\frac{\ln(D+1)}{2q} < t_D
       \le h_D+\frac{(D+1)\ln2}{q}.}                                 \tag{3}
~~~

In particular uniform exponential growth is equivalent to the following standalone assertion.

> There is a constant $c>0$ such that for every sufficiently large $D$, every $N$-bit prime $p$ and every $x$ of order at least $N$ satisfying (1), the list (2) with $m=\lfloor cq\rfloor$ has exactly $2^{m(D+1)}$ subset sums.

The [earlier two-stride construction](../2026-12-16/a-single-short-polynomial-on-two-prescribed-readings-of-the-prime-word.md#two-scalar-lists-of-binary-subset-sums) gives a threshold on a density-one set of primes. Here the first, ordinary collision keeps the common polynomial small enough to use a direct resultant bound. The larger ambient prime size allows the degree cutoff to be retained exactly. The equivalence uses the [comparison of ordinary growth with degree minima](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths).

## The lower estimate at each prime

The collision in (1) gives a nonzero signed polynomial $F$, of degree less than $w$, vanishing at $x$ modulo $p$. Remove its initial power of $T$ and change sign if necessary. It is monic with constant term $\pm1$. There is a monic irreducible factor $P$ with $P(x)=0\bmod p$. Write $d=\deg P$, take a root $\beta$ and set $H=\ln M(P)$. By Jensen and Parseval,

~~~math
                   d\lt w,\qquad H\le\tfrac12\ln w .
~~~

The unit $\beta$ is nontorsion. Otherwise its order $s$ is a multiple of the order of $x$ since $P$ divides $T^s-1$. Then $d=\varphi(s)\ge\sqrt{s/2}\ge\sqrt{N/2}>w$ eventually. The totient inequality follows by multiplying the prime power estimates, with a factor $1/2$ allowed at two.

The collision in (2) is equivalent to a nonzero integer polynomial $B$ of degree at most $D$ with coefficient maximum at most $2^m-1$ and $B(x^q)=0\bmod p$. Indeed the bits over a fixed $i$ encode each integer from zero through $2^m-1$ once. Differences of two such integers fill the signed interval.


It suffices to consider $m\le q$ since $h_D\le\ln((1+\sqrt5)/2)<\ln2$ by the quadratic unit. If $B(\beta^q)\ne0$, its absolute norm is a nonzero integer divisible by $p$, by the resultant with $P$. But its log is at most

~~~math
 \begin{aligned}
    d\ln((D+1)2^m)+qD H
      &\le 8DL q+\tfrac12 qD\ln w
      \\ &< (N-1)\ln2 .
 \end{aligned}                                                       \tag{4}
~~~

Thus $B(\beta^q)=0$. This applies to **every** $B$ within the indicated bounds.

Since $q>d+1$ is prime, $\mathbb Q(\beta^q)=\mathbb Q(\beta)$. Indeed let $e$ be the relative degree. The relative norm $v$ satisfies $v^q=(\beta^q)^e$. As $e\le d<q$, Bézout gives a $q$-th root of $\beta^q$ in the smaller field. If $\beta$ were outside, their quotient would give a primitive $q$-th root of unity in degree $d<q-1$, impossible.

Consequently $d\le D$, and the minimal polynomial of $\beta^q$ has log measure $qH$ and divides $B$. Hence

~~~math
               qh_D\le qH\le \ln M(B)
                    < m\ln2+\tfrac12\ln(D+1).
~~~

This proves the lower bound of (3). In particular if the factor selected from the early collision has degree greater than $D$, the entire list (2) through $m=q$ is injective. Once (1) holds, testing (2) through that height has exactly the same equality partition as at the algebraic reading, by (4) and reduction.

## Realizing the bound

Choose $\beta$ attaining $h_D$ with degree $d\le D$. At $\beta$ the log number of ordinary binary sums of length $w$ is at most

~~~math
            wh_D + d\ln(1+2w)\lt w\ln2 .
~~~

The first inequality follows from the [embedding ball bound (5)](the-height-for-splitting-a-binary-return-by-residue-classes.md#the-common-lift-and-the-cost-of-a-list-of-classes) with a single reading. For the strict inequality, $d\ln(1+2w)/w\le(\ln2)/8+o(1)$ and $h_D\le\ln((1+\sqrt5)/2)$. Thus (1) holds after every reduction.

There is a degree-one reduction at an $N$-bit prime at which the image $x$ of $\beta$ has order at least $N$. Indeed the [degree-one prime estimate](one-near-minimum-with-all-root-degrees-and-a-moving-cutoff.md#the-prime-count-with-changing-field-and-modulus) with trivial extension gives $2^{N-o(N)}$ available primes, using $\ln|\Delta|\le d\ln d+2dh_D$ for the field discriminant and $N\gg D^3\ln D$. The norms of $\beta^j-1$ through $1\le j<N$ cost only polynomially many primes since their logs are at most $d\ln2+jh_D$.

The monic polynomial on the $q$-th powers of all conjugates of $\beta$ has integer coefficients of magnitude at most $2^d e^{q h_D}$ by the elementary symmetric functions. This polynomial vanishes at $x^q$ after reduction. Taking $m=\lfloor qh_D/\ln2+D\rfloor+1$ proves the upper estimate in (3). This works at all the primes just obtained.


## The Abel limit and a sufficient rate of approach

Set $h=\inf_D h_D$ and fix a sufficiently large starting index $D_0$. For $0<z<1$ put

~~~math
                 R(z)=(1-z)\sum_{D\ge D_0}t_D z^D .
~~~

Equation (3) gives $t_D\to h$. Abel summation, or splitting off finitely many coefficients, gives $R(z)\to h$. More precisely,

~~~math
 \left|R(z)-(1-z)\sum_{D\ge D_0}h_D z^D\right|
             \ll (1-z)\ln\frac{2}{1-z}.                              \tag{5}
~~~

This follows by summing the $O(1/D)$ errors. The [degree lower bound](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#the-exact-series-and-its-error) gives $h_D\gg(\ln D)^{-3}$. Put $X=(1-z)^{-1}$. The terms with $X\le D\le 2X$ alone give $R(z)\gg(\ln X)^{-3}$ as $z\uparrow1$. In particular either of the following regularity estimates for this **finite-group series** would prove a positive gap.

* Its convergence to its limit has error $o((\ln X)^{-3})$ along even one sequence $X\to\infty$.
* It has a finite radial limit and differs from it by $O((1-z)^\delta)$ for some $\delta>0$, as would happen for a convergent expansion in fractional powers of $1-z$.

The second implies the first. These are sufficient estimates. The $O((\ln X)/X)$ in (5) only bounds the difference between two averages.

## A series with exponentially accurate coefficients

At dyadic degrees put $T_j=t_{2^j}$, $H_j=h_{2^j}$ and choose a sufficiently large starting index $j_0$. Define

~~~math
          b_j=\max(0,\ln(T_j/T_{j+1})),\qquad
          a_j=\ln(H_j/H_{j+1}).
~~~

The $b_j$ can be determined by two finite collision tests. Since $H_j\gg j^{-3}$, (3) yields $|\ln(T_j/H_j)|\ll j^3 2^{-j}$. The positive part is 1-Lipschitz and $a_j\ge0$. Consequently

~~~math
 \begin{aligned}
    |b_j-a_j|&\ll j^3 2^{-j},
    \\ E(z)&=\sum_{j\ge j_0}(b_j-a_j)z^j
                        \quad\text{is analytic for }|z|<2,
    \\ \sum_{j=j_0}^J b_j
       &=\ln(H_{j_0}/H_{J+1})+E(1)+O(J^3 2^{-J}).
 \end{aligned}                                                       \tag{6}
~~~

In particular $\sum b_j<\infty$ is equivalent to $h>0$. For real $z\uparrow1$, the same constant occurs in

~~~math
 \sum_{j\ge j_0} b_j z^j =
       (1-z)\sum_{j\ge j_0}
              \ln(H_{j_0}/H_{j+1})z^j +E(1)+O(1-z).
~~~

The identity follows by telescoping the $a_j$ and expanding $E$ at one. Nonnegativity makes boundedness on this radius equivalent to convergence of the series of decreases. Analyticity of the **difference** in (6) gives no such boundedness by itself. The missing assertion is an absolute lower bound for $m_D/q$, or equivalently a finite total for the $b_j$.

## A Tauberian conclusion for actual intervals of degrees

There is a test without an unknown limit in the inequality. Put

~~~math
 f(X)=\frac{(\ln\ln X)^3}{(\ln X)^4},\qquad
 g(X)=\left(\frac{\ln\ln X}{\ln X}\right)^3,\qquad
 F(X)=\sum_{D\ge D_0}\frac{D}{X}e^{-D/X}(t_D-t_{D+1}).
~~~

Then

~~~math
       \boxed{\displaystyle
       h=0\quad\Longrightarrow\quad
       \limsup_{X\to\infty} F(X)/f(X)\ \ge\ 27/4 .}                  \tag{7}
~~~

Moreover if $F(X)/f(X)$ has any finite limit $\nu$, then for every fixed $\lambda>1$,

~~~math
 \boxed{\displaystyle
    \frac{t_D-t_{\lfloor\lambda D\rfloor}}{f(D)}\longrightarrow\nu\ln\lambda,
       \qquad \frac{t_D-h}{g(D)}\longrightarrow\frac{\nu}{3}.}        \tag{8}
~~~

These conclusions apply to the original integer thresholds even if they oscillate after normalization.

Write $a_D=h_D-h_{D+1}\ge0$ in this section, and let $F_0$ use $a_D$ instead of the observed differences. For $K_X(v)=(v/X)e^{-v/X}$, summing by parts against $t_D-h_D=O(1/D)$ gives

~~~math
 |F(X)-F_0(X)|\ll
 \frac1X+\sum_{D>D_0}\frac{|K_X(D)-K_X(D-1)|}{D}
                   \ll\frac{\ln(2X)}X=o(f(X)).
~~~

Indeed on each unit interval the derivative is bounded by $O((1+D/X)e^{-D/X}/X)$. This step is necessary since the observed decreases can be negative.

Suppose first that $F(X)/f(X)\to\nu$. On $[0,1]$ place mass $K_X(D)a_D/f(X)$ at $e^{-D/X}$. These are positive measures with bounded total mass. For each integer $j\ge0$ the $j$-th moment is

~~~math
              \frac{F_0(X/(j+1))}{(j+1)f(X)}
                         \longrightarrow\frac{\nu}{j+1}.
~~~

Polynomial approximation thus gives weak convergence to $\nu$ times Lebesgue measure on $[0,1]$. On $[e^{-\lambda},e^{-1}]$ divide out the weight $-v\ln v$. Both endpoints have limiting mass zero. The integral of the reciprocal weight over this interval is $\ln\lambda$, giving the first limit in (8) by telescoping and (3). Moving either endpoint by $O(1/X)$ does not change the limit, by the same zero-mass observation.

Sum the first limit for $\lambda=2$ along $D,2D,4D,\ldots$. The errors are uniform from $D$ onward in the definition of convergence. Since $f$ eventually decreases, integral comparison gives

~~~math
    \ln2\sum_{j\ge0} f(2^jD)
        \sim\int_D^\infty f(X)\frac{dX}{X}\sim \tfrac13 g(D).
~~~

This proves the second limit, including when $\nu=0$.

For (7) there is **no** assumption of convergence. If the limsup is finite, denote it by $C\ge0$. Positivity and direct integration give

~~~math
 \sum_{D\ge D_0}(1-e^{-D/X})a_D
       =\int_X^\infty F_0(Y)\frac{dY}{Y}
       \le (C/3+o(1))g(X).
~~~

Keep the terms $D\ge\lceil X\ln X\rceil$. Their weights are at least $1-1/X$ and their unweighted sum is $h_{\lceil X\ln X\rceil}-h$. If $h=0$, the [degree bound with leading constant in (7)](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#the-exact-series-and-its-error) bounds this sum below by $(9/4-o(1))g(X)$ since $g(X\ln X)\sim g(X)$. Thus $C\ge27/4$.

The same sufficient strict upper bound can be tested with a **finite sum**, keeping only $D\le\lceil X(\ln X)^2\rceil$. The omitted weighted absolute sum is $O(X(1+(\ln X)^2)e^{-(\ln X)^2})=o(f(X))$ by boundedness of the $t_D$. Proving the strict upper bound on these finite sums remains open.
