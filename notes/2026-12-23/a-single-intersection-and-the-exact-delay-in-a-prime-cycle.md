# A single intersection and the exact delay in a prime cycle

## One common nonzero difference

Take any sufficiently large integer $d$. Set $q=2^d$. Use primes $p$ of $d^3$ bits and elements $x$ of order at least $d^3$ in $`\mathbb F_p^\times`$. For every length $m$ form the ordinary binary subset sums and their differences

~~~math
        A_m=\sum_{j=0}^{m-1}\{0,x^j\},\qquad D_m=A_m-A_m .
~~~

Write $a\cdot B$ for scalar multiplication and $aB$ for the sum of $a$ copies of $B$. Keep the inputs passing these two tests,

~~~math
 \boxed{\displaystyle
      |(q-1)A_{d+1}|\lt q^{d+1},\qquad |A_{d^2}|^2\le2^{d^2}.}             \tag{1}
~~~

The first just asks for two different words on digits $0,\ldots,q-1$ with equal value on the first $d+1$ powers. The second uses only bits.

**Remaining problem.** Is there a fixed integer $K\ge36$ such that, for arbitrarily large $d$, every input in (1) satisfies

~~~math
 \boxed{\displaystyle
              D_m\cap(q\cdot D_m)\ne\{0\},
                           \qquad m=K d^2 ?}                         \tag{2}
~~~

One nonzero element suffices. Equivalently, two different ordered pairs in $`A_m^2`$ must have the same value of $a+qb$. Two words giving the same $a$ do not by themselves count.

**Theorem.** The problem is equivalent to uniform exponential growth of the binary subset sums at the original prime bit length. In that growth statement there must be an absolute $c>0$ such that $`|A_N|\ge e^{cN}`$ at every sufficiently large $N$-bit prime and every multiplier of order at least $N$.

Write $`H_*`$ for the infimum of log Mahler measures over all nontorsion algebraic units. The conclusion for a fixed $K$ is quantitative.

* If (2) holds along any unbounded sequence of sizes, then $`H_*\ge(\ln2)/K`$.
* If $`H_*>(\ln2)/K`$, then (2) holds for every sufficiently large $d$.
* With the slightly later deadline $`m=K(d^2+4d\lceil\log_2 d\rceil)`$, success along any unbounded sequence is **equivalent** to $`H_*\ge(\ln2)/K`$, including equality. In that case there is success at every sufficiently large size.

There is also a [version with a choice of fractions](#choosing-just-one-fraction-among-exponentially-many). It gives an unconditional lower bound on the heights attained by the differences at the single length $d^2$.

The [unit criterion](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#the-minimum-over-units) identifies the growth statement with $`H_*>0`$. The new issue in (2) is to get one intersection uniformly over the inputs. The test is finite at each size. No specific finite size is proved to suffice.

## A common algebraic reading from the two tests

Fix an input in (1). There is a collision on the first $\lfloor d^2/2\rfloor+1$ binary positions, since their word count exceeds $`|A_{d^2}|`$. Strip initial zeros from the nonzero difference polynomial and change its sign if necessary to make it monic. Take a monic irreducible factor $P$ vanishing at $x$ modulo $p$, and let $\alpha$ be a root. Its degree $r$ is at most $\lfloor d^2/2\rfloor$, it is a unit, and $H=\ln M(P)\le\ln d$ by Jensen and Parseval on the difference polynomial.

For any integral polynomial $g$ with $g(\alpha)\ne0$,

~~~math
             \ln|N(g(\alpha))|\le(\deg g)H+r\ln\|g\|_1                 \tag{3}
~~~

by bounding at the embeddings of $\mathbb Q(\alpha)$. If $g(x)=0$, the norm is divisible by $p$. For the nonzero difference in the first test of (1) the bound in (3) is at most

~~~math
          d\ln d+\tfrac12d^2\big(d\ln2+\ln(d+1)\big)<\ln p .
~~~

This proves $P\mid g$, so **$`r\le d`$**. A cyclotomic factor of order $b$ would have $b\ge d^3$, so $\varphi(b)\ge\sqrt{b/2}>d$ by the prime power formula. Thus $\alpha$ is nontorsion.

For each fixed $L>0$, every equality test between two values of

~~~math
                   a+qb,\qquad a,b\in J A_m,\qquad
                      J\in\{1,64\},\qquad m\le Ld^2
~~~

agrees with the equality test at $\alpha$, for sufficiently large $d$. Indeed (3) costs at most $m\ln d+r\ln(Jm(1+q))=o(d^3)$, and equality at $\alpha$ reduces to equality at $x$. This includes the individual sets by taking $b=0$.

The [first sign estimate](how-many-powers-of-an-entropy-minimizer-can-still-be-slow.md#counting-the-powers-and-their-entropies) gives $`2\ln|A_m|\ge m(1-e^{-2H})`$ on this range. By (1),

~~~math
                   0\lt H\le-\tfrac12\ln(1-\ln2)<0.60 .                \tag{4}
~~~

## The two bounds for one intersection

For $J=1,64$ put $`C_m=J A_m`$. Estimate the size of $`C_m+q\cdot C_m`$ by [packing at the embeddings](one-residue-class-of-binary-sums-and-an-alphabet-for-every-number-of-blocks.md#an-alphabet-that-concatenates-without-collisions), now with digits at most $J(1+q)$. This gives

~~~math
       \ln|C_m+q\cdot C_m|\le mH+r\ln(1+2Jm(1+q)).
~~~

Suppose $`2\ln|C_m|\ge m(H+\gamma)`$ with $\gamma>0$. Then throughout the preceding range,

~~~math
 \begin{aligned}
    m\gamma>r\ln(1+2Jm(1+q))
       &\quad\Longrightarrow\quad
           (C_m-C_m)\cap q\cdot(C_m-C_m)\ne\{0\}
       \\ &\quad\Longrightarrow\quad
            mH\ge r\ln q-r\ln(Jm).
 \end{aligned}                                                       \tag{5}
~~~

The first implication counts pairs. For the second, lift a common nonzero difference to $u=qv$ in $\mathbb Z[\alpha]$. Now $`|N(u)|\ge q^r`$ while (3) gives $`|N(u)|\le (Jm)^r e^{mH}`$. It is important that the collision is between different pairs of values. This ensures $v\ne0$ after lifting.

By [triangular rounding for repeated columns](equal-steps-in-the-ordinary-counts-at-one-prime.md#a-fixed-number-of-copies), $`\ln|C_m|\ge mH`$ for $(e^{2H}-1)/J\le97/2304$. Thus for $J=64$ one can take $\gamma=H$ throughout (4). For ordinary bits $J=1$ we can take

~~~math
                   \gamma=\min(H,\ln2/36).                           \tag{6}
~~~

Indeed up to $H=\ln(49/48)$ the same rounding bound applies. Above that, $1-e^{-2H}-H>\ln2/36$ on $[\ln(49/48),0.60]$ by concavity and evaluation at both ends. This uses only the first sign estimate.

For $K\ge36$ and $`H_*\ge(\ln2)/K`$, (6) gives $\gamma\ge(\ln2)/K$. At the later deadline the left side of the sufficient inequality in (5) is at least $d^2\ln2+4d\ln d$, whereas the right side is at most $`d^2\ln2+2d\ln d+O_K(d)`$. If $`H_*>(\ln2)/K`$ we can take $\gamma$ uniformly strictly above $(\ln2)/K$, even for $K=36$ by the strict endpoint estimates just used and $\ln(49/48)>\ln2/36$. Thus $m=Kd^2$ already works in that case.

## Realizing large delays at every size

Fix a nontorsion algebraic unit $\beta$ of degree $a$ with log measure $`H<(\ln2)/2`$. For **every** sufficiently large $d$ we can take $\alpha=\beta^{1/t}$ of degree

~~~math
                    r=at\le d,\qquad d-r=O_\beta(1).
~~~

Here and in this construction any one choice of the root suffices. To see this put $F=\mathbb Q(\beta)$ and choose a positive integer $B$ so large that no nontorsion unit in $F$ has sum of positive logs over the embeddings of $F$ at most $H/B$. Such a $B$ exists by bounded coefficients at bounded degree and bounded measure. Take $t$ the largest integer at most $d/a$ congruent to one modulo $B!$. If $`b=[F(\alpha):F]<t`$, then the relative norm $u$ satisfies $u^t=\beta^b$. Writing $g=\gcd(t,b)$, Bézout gives a unit $v\in F$ with $v^t=\beta^g$. But $t/g>1$ divides $t$, so it exceeds $B$, and the positive log sum of $v$ is $`gH/t<H/B`$. This is impossible. Consequently the minimal polynomial is $`P_\beta(X^t)`$, with unchanged log measure $H$ and coefficients bounded independently of $d$.

Use the [degree-one prime argument](one-prescribed-width-for-the-tauberian-rank-test.md#realizing-a-competitor-at-many-primes) at $X=2^{d^3}$ in $\mathbb Q(\sqrt\alpha)$. The degree is at most $2d$ and log discriminant is $O(d\ln d)$ by the coefficient-shift or Vandermonde bound. As in the [first crossing construction](one-residue-class-of-binary-sums-and-an-alphabet-for-every-number-of-blocks.md#a-first-crossing-at-any-prescribed-positive-rate), after discarding the prime divisors of the norms of $\alpha^i-1$ for $`1\le i<d^3`$, at least $2^{d^3-O(d\ln d)}$ primes of $d^3$ bits realize such a reduction $x$ with the required order.

The polynomial $`P_\beta(X^t)`$ itself supplies the first collision in (1), by splitting its coefficients into positive and negative parts. At the binary screening length, packing gives

~~~math
               \ln|A_{d^2}|\le d^2 H+r\ln(1+2d^2)\lt d^2(\ln2)/2.
~~~

All mixed comparisons transfer directly for this $\alpha$ by (3). For any $m=K d^2+o(d^2)$ an intersection at that width would imply, by (5),

~~~math
                          K H\ge \ln 2-o(1).                          \tag{7}
~~~

Thus if $`H_*<(\ln2)/K`$ we can fix a unit strictly below this threshold and obtain failure at **every sufficiently large** $d$. This proves all the quantitative statements about (2). The family also shows that the input conditions are nonvacuous, by taking the real root of $X^3-X-1$, whose log measure is below $(\ln2)/2$.

## What the generating functions determine

For a fixed $K\ge36$ let $`e_d(K)`$ be the indicator that (2) holds for every input in (1), using the **later** deadline. This is an integer defined by a finite calculation. Put $`F_K(z)=\sum_{d\ge2} e_d(K)z^d`$. The two directions above give a sharp dichotomy,

~~~math
 \boxed{\displaystyle
   F_K(z)=P_K(z)+\frac{\epsilon_K}{1-z},\qquad
          \epsilon_K=\mathbf 1_{\{K H_*\ge\ln 2\}},
          \qquad P_K\in\mathbb Z[z].}                               \tag{8}
~~~

Indeed the coefficients eventually equal $`\epsilon_K`$. In particular **rationality holds unconditionally for every fixed deadline parameter**. The outstanding assertion is that at least one of these series has a pole. It would suffice to bound the Abel average $`(1-z)F_K(z)`$ from below by any positive constant along any sequence of real $z\uparrow1$, for one fixed $K$. There is no bound here for the degree of $`P_K`$.

There is also a single delay measuring the full value of the infimum. For $J=1,64$ let $`T_d(J)`$ be the maximum over the inputs (1) of the **first** $m\ge1$ giving a nonzero intersection in (5), or zero if there are no inputs. This is finite. At a prime, adding a new two-point summand increases the support size by at least one until the whole group is reached, since translation by a nonzero element has a single orbit. Also intersections persist as $m$ increases.

With $\ln2/0=+\infty$ we have

~~~math
 \boxed{\begin{aligned}
  \lim_{d\to\infty}\frac{T_d(64)}{d^2}&=\frac{\ln2}{H_*},
  \\ \lim_{d\to\infty}\max\left(36,\frac{T_d(1)}{d^2}\right)
                          &=\max\left(36,\frac{\ln2}{H_*}\right).
 \end{aligned}}                                                      \tag{9}
~~~

For the lower bound take any real $L>0$ with $`LH_*<\ln2`$. Since $`H_*<(\ln2)/2`$ by the cubic example, choose a fixed $\beta$ of log measure below both $(\ln2)/2$ and $(\ln2)/L$. The construction for (7) rules out an intersection through $\lfloor Ld^2\rfloor$ for either alphabet, eventually at every size. For the upper bound with $J=64$, take any $L$ with $`LH_*>\ln2`$ and use the first implication of (5) at $m=\lceil Ld^2\rceil$ with $\gamma=H$. For bits take also $L>36$ and use (6). This proves (9).

In particular, for any fixed $\lambda>0$, using $`z_d=\exp(-\lambda/d^2)`$,

~~~math
       (1-z_d)\sum_{m\ge1} z_d^m\,\mathbf 1_{\{T_d(64)\le m\}}
             \longrightarrow \exp(-\lambda\ln2/H_*).                \tag{10}
~~~

The right side is zero at $`H_*=0`$. The sum on the left, including its prefactor, is exactly $`z_d^{T_d(64)}`$ for large $d$. Thus an Abel average bounded below along a subsequence would give a bounded normalized delay $`T_d(64)/d^2`$ on that subsequence and hence the positive gap. Proving such a bound remains open.

## Choosing just one fraction among exponentially many

The single witness may be chosen from a much larger list, even at the **fixed** length $m=d^2$. Use the same inputs (1). Write

~~~math
        B_d=2^{\lfloor d^2/2\rfloor},\qquad
        C=J A_{d^2},\qquad E=C-C,\qquad J=1\ \text{or}\ 64 .
~~~

For coprime positive integers $a,b$ write $R=\max(a,b)$. Say that their fraction occurs if

~~~math
                        (a\cdot E)\cap(b\cdot E)\ne\{0\}.
~~~

This tests whether $a/b$ is the ratio of two nonzero differences. For each input let $l$ be the largest integer such that **every** fraction of height at most $l$ occurs. Let $u$ be the largest height of **any one** occurring fraction. Truncate both searches at $`B_d`$. Height one always occurs. Let $`l_d(J),u_d(J)`$ be the respective minima over the inputs. They exist for large $d$ by the cubic construction.

There is an unconditional lower bound using only bits,

~~~math
        \boxed{\displaystyle
          \ln l_d(1)\ge (9/4-o(1))d
                                 \left(\frac{\ln\ln d}{\ln d}\right)^3 .} \tag{11}
~~~

Also

~~~math
 \boxed{\begin{aligned}
       \frac{\ln l_d(64)}d,\quad\frac{\ln u_d(64)}d
                                     &\longrightarrow H_* ,
       \\ \min\left(\frac{\ln l_d(1)}d,\frac{\ln 2}{36}\right),\quad
          \min\left(\frac{\ln u_d(1)}d,\frac{\ln 2}{36}\right)
                           &\longrightarrow\min(H_*,\ln 2/36).
 \end{aligned}}                                                       \tag{12}
~~~

In particular, for bits, it suffices to find **one** occurring reduced fraction with $`e^{c d}\le R\le B_d`$ at each input for some fixed $c>0$, along any unbounded sequence of sizes. That would imply every fraction with $R\le e^{c'd}$ occurs for all sufficiently large sizes and all inputs, for each $`0<c'<\min(c,\ln2/36)`$. If growth fails then for each $c>0$, at every sufficiently large size there is an input missing **all** fractions in the indicated interval.

### Uniform bounds for each fraction

Let $V(a,b)$ be the maximum number of representations of an element as $ay+bz$ with $(y,z)\in C^2$. Occurrence is equivalent to $V(a,b)>1$. All comparisons lift simultaneously by (3), since

~~~math
                 mH+r\ln(2JmB_d)\le(\tfrac12+o(1))d^3\ln 2<\ln p .
~~~

Use $\gamma$ from (6) for bits, or $\gamma=H$ for $J=64$. Then

~~~math
 \begin{aligned}
   \ln V(a,b)&\ge\big(m\gamma-r\ln(1+4JmR)\big)_+ ,
   \\ V(a,b)&\le\left(1+\frac{2Jm\exp(mH/r)}{R}\right)^r ,
   \\ R>Jm\exp(mH/r)&\quad\Longrightarrow\quad V(a,b)=1 .
 \end{aligned}                                                       \tag{13}
~~~

For the first line bound the output count by packing, as in (5), with digits through $(a+b)J$. For the other lines suppose $a=R$ by symmetry. In a given fiber the second coordinates are all congruent modulo $R\mathbb Z[\alpha]$ by coprimality. Thus two different second coordinates have difference with norm of absolute value at least $R^r$, giving the last line by (3). The second coordinate uniquely determines the first.

For the middle line scale each real or complex embedding by the positive factor $`\exp(mH/r)/\max(1,|\sigma\alpha|^m)`$. This leaves absolute norms unchanged because the product of the factors over all embeddings is one. The scaled second entries lie in a product of intervals and disks of radius $Jm\exp(mH/r)$, and open products of radius $R/2$ around them are disjoint by the norm comparison. Taking volumes proves the estimate. Thus for $J=64$, and also for bits when $H\le\ln(49/48)$, uniformly over all the fractions,

~~~math
             \ln V(a,b)=(mH-r\ln R)_++O(r\ln(2m)).
~~~

In particular $\ln l\ge d\gamma-O(\ln d)$ since $r\le d$ and $m=d^2$. For (11) use the [degree lower bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) for $H$ at degree $r$. Its coefficient is at least $9/4-o(1)$ and $\ln\ln r/\ln r$ decreases eventually. Bounded degrees have a fixed positive lower bound. This gives (11) by (6).

For the lower limits in (12) use $`H\ge H_*`$, and for the upper limits take the examples for (7) with any fixed $`H<(\ln2)/2`$ approaching $`H_*`$. There $`r=d-O_\beta(1)`$ and (13) gives $`\ln u\le dH+O_\beta(\ln d)`$. This proves (12). The open task in this formulation is to remove the factor tending to zero in (11), even for $`u_d(1)`$ in place of $`l_d(1)`$.
