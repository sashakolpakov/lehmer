# The mean of one randomly enlarged digit box

For an $n$-bit prime $p$ let $A$ be the ordinary subset sums of the first $n$ powers of $x$ with $`\mathop{\mathrm{ord}}_p(x)\ge n`$. Choose a subset $I$ of the positions and denote the corresponding binary sums by $A_I$. Let $b=b(n)\to\infty$, $L=\ln b=o(n)$ and put

~~~math
                    R_I=\frac{|bA+bA_I|}{|bA|}.
~~~

Thus each position has digits from $0$ through $b$, with the upper digit doubled on $I$. One statistic uses only the mean of this count. Another uses the probability of a low count.

## A sharp mean and a lower-tail criterion

Fix $0<u<1$. Use either independent inclusion with probability $u$ or a uniform set of exactly $\lfloor un\rfloor$ positions. Let $h$ be the infimum of log Mahler measures of nontorsion algebraic units. Then

~~~math
       \boxed{\displaystyle
        \lim_{n\to\infty}\max_{p,x}
              \frac L n \ln\mathbb E R_I=(\ln2-h)\ln(1+u).}           \tag{1}
~~~

In particular take $b=n$, $u=1/2$ and a uniform balanced mask. Uniform exponential growth of the ordinary binary sums is equivalent to the following finite-set assertion.

**There exist $\delta>0$ and $C>0$ such that for infinitely many $n$ and every eligible $p,x$ of that bit length,**

~~~math
  \boxed{\displaystyle
      \Pr\left\{|nA+nA_I|
           \le (3/2)^{(\ln2-\delta)n/\ln n}|nA|\right\}
                                    \ge \exp(-C n/\ln n).}            \tag{2}
~~~

In particular (2) compares only two whole sets at one prescribed cap. It requires no search for a subset witnessing small expansion. The [matching criterion](a-matching-test-on-a-balanced-half-of-the-powers.md#a-sufficient-inequality-with-an-exact-converse) instead uses an added binary list and a variable starting subset.

## Upper bound by concavity in each digit cap

For a finite set $S$ and a group element $z$, the sequence $f(k)=|S+[0,k]_{\mathbb Z}z|$ is concave in the nonnegative integer $k$. The new points at step $k+1$, translated by $-z$, are among the new points at step $k$ for $k\ge1$. This holds for every choice of the other digit caps. For independent sampling, successive Jensen inequalities on the piecewise linear interpolation in each coordinate give

~~~math
                   \mathbb E R_I
                      \le\frac{|\lceil(1+u)b\rceil A|}{|bA|}.         \tag{3}
~~~

For uniform sampling of $\lfloor un\rfloor$ positions, first sample independently with probability $u'=u+n^{-1/4}$ for large $n$. The number sampled is at least $\lfloor un\rfloor$ with probability $1-o(1)$ by Chebyshev. Conditional on its size the sample is uniform. Coupling by a random ordering shows the means are nondecreasing in the size. Thus the uniform mean is at most $(1+o(1))$ times the independent mean at $u'$. This comparison avoids a factor polynomial in $n$ when $n/L$ grows very slowly.

By the [projection bounds (5)–(9)](the-largest-doubling-of-repeated-ordinary-subset-sums.md#comparing-the-two-caps-and-all-earlier-ones), for $b'\ge b$ with $b'/b$ bounded,

~~~math
   \ln\frac{|b'A|}{|bA|}
        \le r\ln\frac{b'+1}{b(1-1/L)}+O(n/L^3),
             \qquad r\le\frac{(\ln2-h)n}{L-2\ln L-2h}.
~~~

Indeed use the same lattice at $L-2\ln L$ in the unit-cell upper bound for $b'$ and the fiber lower bound for $b$, followed by the torus volume inequality and the degree bound. Applying this to (3) proves the upper limit in (1).

## A matching construction for the mean

Fix a nontorsion algebraic unit $\beta$ of degree $d_0$ with minimal polynomial $P$ and $H=\ln M(P)<\ln2$. Fix $0<\eta<\ln2-H$. The [growing-degree construction (10)](the-largest-doubling-of-repeated-ordinary-subset-sums.md#attaining-the-bound-with-growing-degree) gives, for every sufficiently large $n$, a root of $P(X^q)$ of degree

~~~math
           r=d_0 q\sim(\ln2-H-\eta)n/L
~~~

and an eligible prime reduction preserving **all** equalities of digit words through cap $2b$. In particular it preserves every count used in $R_I$. Over the algebraic unit, the relation lattice $M$ has as an integer basis the first $n-r$ shifts of $P(X^q)$, by monic division. Write $E$ for its span and $\pi$ for projection to $E^\perp$.

Each point of $E$ has sup distance at most $C_P=\tfrac12\sum_j|P_j|$ from $M$, where $P_j$ are the coefficients of $P$. Round its coefficients in the indicated basis to the nearest integers. In each coordinate the total absolute contribution of the basis vectors is at most $\sum_j|P_j|$, independent of $n$ and $q$.

Let $K_w=\pi\prod_i[-w_i/2,w_i/2]$ and $K=K_{\mathbf1}$. The number of algebraic readings of a box of integer caps is the volume modulo $M$ of the box with each side length equal to the corresponding cap plus one, by the unit-cell identity. The starting count is at most $`\det M\,(b+1)^r\mathop{\mathrm{vol}}K`$. With $w=\mathbf1+\mathbf1_I$, the enlarged count is at least

~~~math
                     \det M\,(b-2C_P)^r\mathop{\mathrm{vol}}K_w .
~~~

Indeed take any point of $(b-2C_P)K_w$ and a lift in the corresponding centered box. Adding representatives of $E/M$ of sup norm at most $C_P$ stays in the enlarged box with side lengths $bw_i+1$. Thus the entire fiber is present. This proves

~~~math
          R_I\ge\left(\frac{b-2C_P}{b+1}\right)^r
                            \frac{\mathop{\mathrm{vol}}K_w}{\mathop{\mathrm{vol}}K}.
~~~

The last ratio is a weighted mean of $\prod_{i\in T}(1+\mathbf1_{i\in I})$ over $r$-element bases $T$, by the [absolute determinant formula (2)](directional-boundaries-from-the-bases-of-a-projected-cube.md#the-distribution-of-directions). For independent inclusion each product has mean $(1+u)^r$. For sampling exactly $k=\lfloor un\rfloor$ positions its mean equals

~~~math
            \sum_{j=0}^r\binom rj\frac{(k)_j}{(n)_j}
                         \ge\left(1+\frac{k-r}{n}\right)^r ,
~~~

where $(k)_j$ is a falling factorial. This follows by expansion over the subsets of $T$, using $r=o(n)$ so that $r<k$ eventually. The log mean in either case is at least $r(\ln(1+u)-o(1))$ after the fiber correction. Send $\eta$ to zero and take $H$ down to $h$ to obtain (1).

## Why a small fraction of low counts suffices

If $h>0$, choose $0<\delta<h$. By (1) and Markov's inequality the probability in (2) tends to one uniformly, with complement at most $\exp(-c n/\ln n)$ for some fixed $c>0$.

If $h=0$, choose inputs maximizing the [Abel average (1)](a-sharp-abel-average-for-repeated-ordinary-sums.md#one-value-and-a-converse-at-the-same-prime) at $m=n$. Its value is $(1+o(1))D$, where $D=\ln p/\ln n$. By the [random mask expansion theorem (2)](sharp-expansion-on-random-blocks-down-to-ordinary-subset-sums.md#the-expansion-theorem) at independent inclusion probability $1/2$, starting with $Y=nA$ and adding $nA_I$, we have

~~~math
       \ln R_I\ge(1-\rho)D\ln\left(1+\frac{n}{2(n+\gamma)}\right)
~~~

except with probability at most $\exp(-c_\rho D/\gamma)$, for every fixed $0<\rho<1$. Here $\gamma=o(1)$ is the largest column length in Lewis coordinates. Conditioning on a balanced mask costs a factor at most $n+1$. Given $\delta>0$, take $\rho$ so small that $(1-\rho)\ln2>\ln2-\delta$. The probability in (2) is then smaller than $\exp(-C n/\ln n)$ for every fixed $C$ eventually. The [binary growth criterion](one-coefficient-of-the-cayley-distance-polynomial-at-linear-radius.md#the-exact-limiting-exponent) proves the equivalence.

The ordinary mean upper bound alone cannot give the last implication by Markov's inequality. It is the lower-tail estimate from near-maximal Abel growth that permits the tiny fraction in (2). Establishing that fraction is still open.

## One return probability

There is a version with one rational statistic and no cutoff on $R_I$. Keep $b=n$ and the uniform balanced mask. Choose $y$ uniformly from the **distinct** elements of $nA+nA_I$, after choosing $I$. Then the return probability to the starting set is

~~~math
         P(p,x)=\Pr(y\in nA)=
             \frac{1}{\binom n{\lfloor n/2\rfloor}}
                          \sum_{|I|=\lfloor n/2\rfloor}
                                  \frac{|nA|}{|nA+nA_I|}.
~~~

Uniform exponential growth is equivalent to the existence of a $\delta>0$ such that, for infinitely many $n$ and all eligible inputs,

~~~math
                \boxed{\displaystyle
                    P(p,x)\ge(2/3)^{(\ln2-\delta)n/\ln n}.}           \tag{4}
~~~

In fact with $a>0$ fixed, put $M_a=(\mathbb E R_I^{-a})^{-1/a}$, so $M_1=1/P$. If $h>0$, Jensen gives $M_a\le\mathbb E R_I$ and (1) gives (4) for any $0<\delta<h$. If $h=0$, the same sequence of Abel maximizers works for every fixed $a>0$. For each $0<\varepsilon<\ln2$ and every fixed $C>0$, the preceding lower-tail estimate and $R_I\ge1$ give eventually on that sequence

~~~math
     \mathbb E R_I^{-a}\le (3/2)^{-a(\ln2-\varepsilon)n/\ln n}
                                       +\exp(-C n/\ln n).
~~~

Take $C$ larger than $a(\ln2)\ln(3/2)$ and then let $\varepsilon$ decrease to zero. Together with (1) this proves that when $h=0$,

~~~math
               \lim_{n\to\infty}\max_{p,x}
                          \frac{\ln n}n\ln M_a=(\ln2)\ln(3/2).
~~~

Thus (4) is both necessary and sufficient. It concerns uniform sampling of distinct residues. Sampling the digits independently would weight a residue by its number of representations and would give a different probability.

## A positive bound at every sufficiently large input

At $b=n$ one has unconditionally, with some absolute $c>0$,

~~~math
       \boxed{\displaystyle P(p,x)\ge
           (2/3)^{\left(\ln2-c\left(\frac{\ln\ln n}{\ln n}\right)^{3/4}
                  \right)n/\ln n}.}                                  \tag{5}
~~~

Indeed use the [strict rank saving (3)](a-strict-saving-before-the-matching-threshold.md#the-dimension-that-can-survive-to-a-large-scale) at $t=L-2\ln L$, $L=\ln n$. It gives
$rL/n\le \ln2-c_1(\ln L/L)^{3/4}$ since $(\ln L)/L=o((\ln L/L)^{3/4})$. In (3) of the present note take $u=1/2$ independently and condition on the balanced size, at cost at most $n+1$. For $b'=\lceil3n/2\rceil$ the logarithm in the projected upper bound is $\ln(3/2)+O(1/L)$. Thus

~~~math
    \frac L n \ln\mathbb E R_I
            \le \big(\ln2-c_1(\ln L/L)^{3/4}\big)\ln(3/2)
                   +O(1/L+L^2/n).
~~~

Use $P(p,x)\ge1/\mathbb E R_I$ and absorb the errors to get (5). The missing step in (4) is to replace the vanishing saving by any fixed positive constant.
