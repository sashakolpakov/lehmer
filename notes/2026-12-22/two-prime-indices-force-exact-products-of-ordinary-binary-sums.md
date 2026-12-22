# Two prime indices force exact products of ordinary binary sums

For $x$ in a prime field or an algebraic number field set

~~~math
       A_j(x)=\sum_{i=0}^{j-1}\{0,x^i\},\qquad
       S_j(x)=\ln |A_j(x)|,\qquad S_0(x)=0 .
~~~

Use linear interpolation between consecutive integers to define $`S_t`$ for real $t\ge0$. Take an $n$-bit prime $p$, put $u=(\ln2)/68$, and let $`0<h\le u`$.

## An exact product from two indices

At $`x\in\mathbb F_p^\times`$ mark a prime index $k$ if

~~~math
      (\ln n)^3\le k\le n,\qquad
      y^k=x,\qquad \mathop{\rm ord}_p y\ge n,\qquad S_n(y)\lt nh          \tag{1}
~~~

for some $y$. No requirement is imposed on $`S_n(x)`$. The test at the root uses just ordinary subset sums.

**Theorem.** Outside at most $2^{n/34+o(n)}$ exceptional primes, simultaneously at every $x$ and $h$, if two distinct indices are marked then **every** marked $k$ and **every** witness $y$ have

~~~math
          \boxed{\displaystyle S_n(y)=k S_{n/k}(x).}                 \tag{2}
~~~

In detail, writing $n=ak+b$ with $`0\le b<k`$, the addition map

~~~math
   \prod_{i=0}^{k-1} A_{a+\mathbf1_{i\lt b}}(x)
        \longrightarrow A_n(y),\qquad
   (v_i)_i\longmapsto\sum_{i=0}^{k-1} y^i v_i
~~~

is a bijection. All choices within one row have already been identified by their sum. There are no further collisions between rows. In particular if two indices are marked, the entire marked set consists precisely of the primes in range admitting a root of order at least $n$ for which $`S_{n/k}(x)<h n/k`$. The sufficient direction always holds by the row decomposition.

For each marked pair $k,l$, $x$ is the reduction of a nontorsion unit $\alpha$ satisfying

~~~math
       0\lt H(\alpha)\lt h,\qquad
       [\mathbb Q(\alpha):\mathbb Q]\le \frac{n}{40\max(k,l)},
                 \qquad H(\alpha)=\ln M(\alpha).                     \tag{3}
~~~

The counts in (2) agree with the corresponding characteristic zero counts. In particular, two indices at least $\eta n$ for fixed $\eta>0$ force a finite list independent of the bit length.

## One list for all primes

Here is a counting argument for the finite problem. Fix $`0<h_0<(\ln2)/68`$, set $`B=\lfloor e^{h_0n}\rfloor`$, and require $`h\le h_0`$. We prove the sharper exceptional bound $`\exp(2h_0n+o(n))`$. Taking $`h_0=\ln(3/2)/68`$ suffices for the first drop and costs at most $2^{n/58+o(n)}$ exceptions.

Let $W$ be the polynomial difference of two independent uniform binary words of length $n$. If $`|A_n(y)|\le B`$, Cauchy–Schwarz on the probabilities of the readings gives

~~~math
           \Pr(W(y)=0,\ W\ne0)\ge 1/B-2^{-n}\ge 1/(2B).
~~~

Here $W\ne0$ refers to the integer polynomial. Take $\lceil4nB\rceil$ independent samples. The chance of missing a fixed eligible pair $(p,y)$ is at most $e^{-2n}$ and there are fewer than $4^n$ pairs. Thus a single list hits them all. Factor every nonzero member over the integers, ignoring powers of $X$. There are at most $O(n^2B)$ irreducible factors, each monic up to sign, of degree below $n$, with unit constant coefficient. Each eligible $y\ne0$ is the reduction of a root $\beta$ of one of them. Also $H(\beta)\le\ln n$ by the coefficient sum bound on the original difference and multiplicativity of Mahler measure.

### Removing large native sets

For each such polynomial with more than $2B$ distinct native readings at length $n$, choose $2B$ distinct readings. If some reduction has at most $B$ values, at least $B$ unordered pairs of the chosen readings collide, by summing the class sizes minus one. Each collision charges the prime to the nonzero norm of a difference. Each such norm has log absolute value at most $nH(\beta)+(\deg\beta)\ln n=O(n\ln n)$. Thus the total number of primes to discard per polynomial is $O(Bn\ln n)$ by counting incidences and dividing by $B$. The list costs only $`\exp(2h_0n+o(n))`$ primes altogether.

For every remaining lift of a witness we have

~~~math
                 |A_n(\beta)|\le 2B<2^{n/68}.
~~~

Moreover $\beta^i\ne1$ for $`1\le i<n`$ by the order of $y$. Thus $\beta$ is nontorsion, has degree at most $n/40$ and $`H(\beta)\le S_n(\beta)/n`$. Indeed reduce it at arbitrarily large split primes omitting divisors of the nonzero norms of these differences from one. The [ordinary inverse theorem (1)](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) gives a nontorsion polynomial with these bounds at each such prime. At fixed $n$ only finitely many polynomials satisfy the bounds, by expanding the product of their linear factors. A recurring polynomial has resultant with the polynomial of $\beta$ divisible by infinitely many primes. The two monic irreducibles must coincide.

### Matching the two powered values

For each pair of retained polynomials and each pair $k,l\le n$, form the minimal polynomials of $\beta^k,\gamma^l$ for their chosen roots. Discard prime divisors of all **nonzero** resultants between them. The degrees are at most $n$ and the log measures at most $nu$, so each resultant has log absolute value $O(n^2)$ by bounding the product of root differences. This costs $`\exp(2h_0n+o(n))`$ primes. At a remaining prime, $y^k=z^l$ implies that the two powered minimal polynomials coincide. Conjugating the lifts if necessary gives

~~~math
                 \beta^k=\alpha=\gamma^l
~~~

in characteristic zero. Each conjugated lift still admits its original reduction, by composing the reduction map with the inverse conjugation. A simultaneous choice of prime of the compositum is unnecessary.

## Why both field degrees multiply

Write $K=\mathbb Q(\alpha)$ and $f=[\mathbb Q(\beta):K]$. If $`f<k`$, the relative norm $v$ of $\beta$ satisfies $v^k=\alpha^f$. Since $k$ is prime, Bézout gives a $`k`$th root $b\in K$ of $\alpha$. This root is a unit, $\mathbb Q(b)=K$, and

~~~math
             H(b)=H(\alpha)/k,\qquad H(\alpha)=kH(\beta)/f .
~~~

The second equality follows by summing positive log radii with multiplicities.

Suppose $`f<k`$. If $[\mathbb Q(\gamma):K]=l$, then $H(\alpha)=H(\gamma)$, so $H(b)\le u/k$. Otherwise there is also an $`l`$th root of $\alpha$ inside $K$. The two roots give a $`kl`$th root in $K$ by Bézout. It generates $K$ and its log measure is $H(\alpha)/(kl)\le u/l$. Both alternatives give a nontorsion unit of degree at most $n$ and log measure at most $u/(\ln n)^3$. This contradicts the [degree bound (3)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md) for large $n$, since its lower bound through degree $n$ is $\gg(\ln\ln n/\ln n)^3$. Bounded degrees are covered by finiteness at bounded measure.

Thus $f=k$ and symmetrically the other degree is $l$. The powers $1,\beta,\ldots,\beta^{k-1}$ are linearly independent over $K$. They separate the rows in characteristic zero.

## Recovering every row without loss

We still need exact injectivity in place of the bound $2B$. The full relative degrees make this inexpensive. Indeed the minimal polynomial of $\beta$ is now $`P_\alpha(X^k)`$ where $`P_\alpha`$ is the minimal polynomial of $\alpha$. Since $\beta$ kills a nonzero ternary word of length $n$, splitting that word into rows gives at least one nonzero ternary polynomial of length at most $\lceil n/k\rceil$ vanishing at $\alpha$. This follows by the row independence just proved. Consequently the number of possible polynomials of $\beta$ in a pair is at most

~~~math
            \sum_{(\ln n)^3\le k\le n} n\,3^{\lceil n/k\rceil}
                                  =\exp(o(n)).
~~~

For these polynomials with at most $2B$ native readings, discard prime divisors of the nonzero norms of **all** pairwise differences. The total cost is $`\exp(2h_0n+o(n))`$. Now reduction preserves the full count and each individual row count by fixing all other rows to zero. This proves (2). Also $`H(\alpha)=H(\beta)\le S_n(y)/n<h`$, proving (3). Any additional witness can be paired with a different marked index.

### Including the endpoint

To include $h=u=(\ln2)/68$ one can use the [bounded measure count (1)](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md) instead of the sampling argument. Apply the ordinary inverse theorem at the original prime to choose a nontorsion lift $\beta$ of degree at most $n/40$ and $`H(\beta)\le S_n(y)/n`$. The count gives $\exp(o(n))$ possible polynomials. For each choose up to $\lfloor e^{un}\rfloor+1$ distinct native readings, taking all when fewer exist. Discard prime divisors of nonzero norms of differences in this list. This costs $\exp(2un+o(n))$ primes in total. At any remaining prime a witness has at most $e^{un}$ readings, so its entire native set was selected and reduces injectively. The powered resultant argument and field degree proof apply unchanged. This proves the stated simultaneous bound $2^{n/34+o(n)}$ including the endpoint.

## Locating the first drop exactly

Fix an integer $L\ge68$ and take $h=\ln(3/2)/L$. The fraction avoids ties at every positive rational length. For an integer $j\ge1$, a strict drop means

~~~math
                  |A_j(\alpha)|^L<(3/2)^j
~~~

for some nontorsion algebraic unit $\alpha$. Let $`t_*`$ be the infimum of real $t>0$ at which $`S_t(\alpha)<ht`$ for some such unit, with $`t_*=\infty`$ if there is no drop. For each $n$ form the following integer solely in prime fields.

1. For each $n$-bit prime and each $x$ take the second largest distinct prime index in (1), using zero when there are fewer than two.
2. At each prime take the maximum over $x$.
3. Take the $`\lceil 2^{n/2}\rceil`$th largest of these numbers across the primes, counting ties, with zero if the list is too short. Call the result $`J_n`$.

**Exact formula.** For every sufficiently large $n$,

~~~math
   \boxed{\displaystyle
       J_n=
       \begin{cases}
       0,&t_*=\infty,
       \\ \text{second largest prime below } n/t_*,&t_*<\infty .
       \end{cases}}                                                  \tag{4}
~~~

In particular there is no intermediate growth and no sporadic subsequence of positive values in the first case. The threshold in step 3 merely removes outliers. Any rank between $2^{n/10}$ and $2^{9n/10}$ works eventually.

To identify the constant, let $j$ be the first integer with a drop. If none exists, interpolation precludes a real drop. Otherwise $j\ge2$ and

~~~math
          t_*=\min_{\alpha:\ S_j(\alpha)\lt hj}
          \left(j-1+\frac{S_{j-1}(\alpha)-(j-1)h}
                    {h+S_{j-1}(\alpha)-S_j(\alpha)}\right)
                         \in(j-1,j).                                  \tag{5}
~~~

Indeed $`S_1=\ln2`$ and equality at a positive rational $t$ is impossible. On clearing denominators it would equate an integer to a positive integral power of $3/2$. Each drop at $j$ entails a collision, hence the minimal polynomial divides a nonzero ternary polynomial of degree below $j$. Only finitely many such polynomials occur at that step and they can be found exactly. Formula (5) follows from the affine interpolation. In particular $`t_*`$ is irrational whenever finite.

For the upper bound in (4), outside the exceptional primes every marked pair has exact native counts in (2). Thus both indices satisfy $`n/k>t_*`$. The exceptional set is smaller than the chosen rank.

For the other bound take a unit attaining (5). At a positive proportion of $n$-bit primes it has a reduction $x$ of order at least $n$. For instance count degree-one primes in its fixed number field by the prime ideal theorem, as in the [reduction argument](../2026-12-21/the-degree-and-measure-forced-by-one-large-sampling-probability.md#reductions-with-growing-degree). The log absolute norm of the product of $\alpha^i-1$ for $`1\le i<n`$ is $`O_\alpha(n^2)`$, so the order restriction costs a negligible number of primes.

Take the two largest primes $k,l$ below $`n/t_*`$. Both are asymptotic to $`n/t_*`$ by the prime number theorem. Hence $n/k,n/l$ are in $`(t_*,j)`$ eventually. For either index, only $o(2^n/n)$ primes $p$ of this bit length satisfy $k\mid p-1$. To see this, fix a product $W$ of small distinct primes. Among the integers $1+ak$ up to $2^n$ at most

~~~math
              \frac{2^n}{k}\frac{\varphi(W)}W+O(W)
~~~

are coprime to $W$ once $k\nmid W$. Divide by $2^n/n$, let $n$ increase and then let $\varphi(W)/W$ tend to zero. The same argument applies at $l$.

At every retained prime both roots exist by invertibility of the exponents on the multiplicative group and have order at least $n$. The row bound gives

~~~math
                   S_n(y)\le k S_{n/k}(x)
                         \le k S_{n/k}(\alpha)\lt nh ,
~~~

and likewise for the other index. Thus both indices are marked simultaneously at a positive proportion of the primes. This proves (4).

## The Abel limit and an exact series

Write $`a_n=0`$ if $`J_n=0`$, otherwise $`a_n=\pi(J_n)+1`$, where $\pi$ counts rational primes. Define $`A(z)=\sum_{n\ge1}a_n z^n`$ for $`|z|<1`$. When $`t_*<\infty`$, (4) gives a polynomial $E$ with integer coefficients such that

~~~math
       \boxed{\displaystyle
              (1-z)A(z)= E(z)+\sum_{k\ {\rm prime}}
                                  z^{\lceil t_* k\rceil}.}             \tag{6}
~~~

Indeed $`a_n`$ eventually counts the primes $k$ with $`t_* k<n`$. If $`t_*=\infty`$ the series $A$ is a polynomial and the prime sum is empty. In either case

~~~math
 \boxed{\displaystyle
    \lim_{z\uparrow1}(1-z)^2\ln\frac1{1-z}\ A(z)
        =\lim_{n\to\infty}\frac{J_n}{n}
        =\frac1{t_*},\qquad 1/\infty=0 .}                             \tag{7}
~~~

For finite $`t_*`$, the prime number theorem gives $`a_n\sim n/(t_*\ln n)`$. At $z=e^{-1/R}$ the middle range $\epsilon R\le n\le B R$ in the normalized sum tends to $`t_*^{-1}\int_\epsilon^B v e^{-v}\,dv`$ by Riemann sums. Below $\sqrt R$ the trivial bound $`a_n=O(n)`$ suffices. On the other two tails above $\sqrt R$ use $`a_n\ll n/\ln R`$ to let $\epsilon$ decrease to zero and $B$ increase to infinity. This proves the Abelian limit.

For the converse, $`a_n`$ is eventually nondecreasing by (4). Keeping just the terms $N$ through $2N$ at $z=e^{-1/N}$ shows that vanishing of the normalized Abel limit forces $`a_N=o(N/\ln N)`$. Equation (4) then forces eventual zero. Even a zero lower limit suffices by the same block estimate on a subsequence and (4).

## What remains to prove

A strict drop exists exactly when some nontorsion unit has $`H<h`$. Indeed a fixed unit with $`H<h`$ has $`S_j\le jH+O_\alpha(\ln(2j))`$ by geometric summation at its embeddings and separation by the integer norm. Conversely reduce a unit giving a drop at a fixed integer $j$ at arbitrarily large primes where its reduction has order at least $j$. The [ordinary inverse theorem](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) produces a nontorsion polynomial of degree at most $j/40$ with log measure below $h$. One could also identify the original polynomial by the resultant argument.

Thus the desired uniform exponential growth of ordinary binary sums is equivalent to a zero lower limit in (7) for **one** fixed $L$. Indeed, the same inverse theorem converts a positive measure gap into uniform growth. Conversely a fixed unit below any proposed growth exponent refutes that exponent at arbitrarily large bit lengths by the fixed-field reductions above and the embedding bound. The missing step is a sublinear upper bound for $`J_n`$ even on a subsequence for some $L$. The exact prime series does not establish that bound.

## A test on any arc

The same constant controls the mean square away from the real axis. Write $D(z)=(1-z)A(z)$ and $`b=1/t_*`$. For **every** fixed arc $I$ of positive angular length,

~~~math
  \boxed{\displaystyle
   \lim_{r\uparrow1}(1-r)\ln\frac1{1-r}
        \int_I |D(re^{i\theta})|^2\,\frac{d\theta}{2\pi}
                  =\frac{|I|}{2\pi}\frac b2 .}                       \tag{8}
~~~

Thus an improvement by any factor tending to zero on just one arc, along any sequence of radii tending to one, suffices for this $L$. If there is a drop, $A$ has the entire unit circle as a natural boundary, since a continuation through any point would bound $D$ on a smaller arc for radii near one.

To prove (8), the polynomial case is immediate. Otherwise write $`D(z)=\sum c_j z^j`$. Apart from finitely many coefficients this is the indicator of $`\lceil t_* k\rceil`$ for prime $k$, by (6) and $`t_*>1`$. Thus $`c_j^2=c_j`$ for all large $j$. Parseval and (7) at $r^2$ give the total mass $b/2$ in the limit.

For any fixed nonzero shift $v$, a pair of indices differing by $v$ in this support entails two primes at bounded nonzero distance. For each fixed integer $a>0$ the primes $k\le X$ with $k+a$ prime have count $o(X/\ln X)$. Indeed for any fixed finite set of odd primes $q$ not dividing $a$, omit the class $-a$ at each $q$ apart from finitely many exceptions. By the [prime number theorem for arithmetic progressions](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/15.0_pp_358_396_Primes_in_arithmetic_progressions_II.pdf#page=1) at the product modulus, the upper relative density is at most $`\prod_q(1-1/(q-1))`$, arbitrarily small.

Consequently $`\sum_{j\le X}|c_j c_{j+v}|=o(X/\ln X)`$, taking negative indices as zero. Partial summation with $r^{2j+v}$ shows that every nonconstant Fourier coefficient of the normalized measures in (8) tends to zero. Explicitly, sum from $\max(0,-v)$ and use the preceding bound on partial sums times $(1-r^2)r^{2j+v}$, splitting off a finite prefix and using the estimate for $j/\ln j$ in (7). Trigonometric approximation gives convergence against continuous functions, and sandwiching the arc indicator gives (8).

There is also arithmetic rigidity. The number $b$ is either zero or transcendental. For a minimizing pair in (5) write $`C=|A_{j-1}(\alpha)|`$, $`R=|A_j(\alpha)|/C`$. The crossing equation gives

~~~math
                      \left(\frac{3/2}{R^L}\right)^{t_*}
                            =\left(\frac C{R^{j-1}}\right)^L .
~~~

The rational base exceeds one by the strict crossing. Since $`t_*`$ is irrational, the [Gelfond–Schneider theorem](https://mathworld.wolfram.com/GelfondsTheorem.html) excludes algebraic $`t_*`$. In particular it would suffice to establish algebraicity of the Abel limit in (7) for a single $L$. Neither that algebraicity nor the required saving in (8) follows from the description of the coefficients.
