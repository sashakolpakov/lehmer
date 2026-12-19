# The minimum of an inverse square sum over all multipliers

Weight the log count of ordinary binary subset sums at exponent $q$ by $1/q^2$, including $q=1$. Minimize this sum over **all** eligible pairs. We compute its leading term relative to the minimum for the first exponent alone in the regime where uniform growth fails.

The same answer holds for the series stopped at the natural scale and for its Abel sum there. Conversely, near equality for any of these tests forces near equality for all the others, even at different moment exponents. The criterion uses only counts at prime powers and at the first exponent.

## A finite test

Let $n=2^j$. Use all primes $p$ of $n$ bits and $y$ in the multiplicative group modulo $p$ of order at least $n$. With natural logarithms put

~~~math
 \begin{aligned}
     S_n(y)&=\ln\#\left\{\sum_{i=0}^{n-1} c_i y^i:
                                         c_i\in\{0,1\}\right\},
      & S&=\min_{p,y} S_n(y),
     \\ \rho&=S/n, & k&=\lceil(\ln 2)/\rho\rceil-1 .
 \end{aligned}
~~~

For $k\ge1$ set $u=\ln k/\ln j$. Define the nondecreasing function for $v\ge0$

~~~math
       F(v)=1+\ln\max(1,v)
             +\frac12\iint_{\substack{x,z\ge1\\x+z\le v}}
                          \frac{dx\,dz}{xz}.
~~~

**Theorem.** Suppose uniform exponential growth fails. Outside a set of indices $j$ with finite sum of $1/j$, we have $k\to\infty$, $u\le3+o(1)$ and

~~~math
 \boxed{\displaystyle
       \min_{p,y}\frac1S\sum_{q=1}^{k}\frac{S_n(y^q)}{q^2}
                  =\zeta(2) F(u)+o(1).}                               \tag{1}
~~~

More generally for every fixed $s>0$, write $A_q(y)=S_n(y^q)/(q S)$ and use one of the three weights

~~~math
          w(q)=\mathbf 1_{q\le k},\qquad
          w(q)=e^{-q/k},\qquad w(q)=1.
~~~

Then

~~~math
 \boxed{\displaystyle
        \min_{p,y}\sum_{q\ge1}\frac{w(q)}q A_q(y)^s
                      =\zeta(1+s) F(u)+o(1).}                         \tag{2}
~~~

Both infinite sums converge since $S_n(y^q)\le n\ln 2$. The first weight at $s=1$ uses only a finite product comparison after clearing denominators in the log coefficients.

In particular, $\zeta(2) F(3)<4$. Indeed the double integral at three is at most $(\ln 2)^2$. Consequently it suffices to show that, at sufficiently small $\rho$ and all sufficiently large $j$ in **any** set with divergent sum of $1/j$,

~~~math
                \sum_{q=1}^{k}\frac{S_n(y^q)}{q^2}\ge4S
                       \qquad\text{for every eligible pair}.          \tag{3}
~~~

One can replace four by any fixed constant strictly above $\zeta(2)F(3)$. Proving such a bound in this regime remains open.

## Equality and the individual summands

Call a sequence of eligible pairs asymptotically minimizing if its objective in (2) differs from the minimum by $o(1)$. For **any** one of the choices of $s,w$ this holds if and only if, with $B=\min(j,k)$,

~~~math
    \boxed{\displaystyle
         S_n(y)\sim S,\qquad
        \sum_{\substack{l^a\le B,\ l\ {\rm prime},\ a\ge1
                          \\ S_n(y^{l^a})>3S/2}}\frac1{l^a}=o(1).}       \tag{4}
~~~

In particular the same pairs are asymptotically minimizing for every fixed $s>0$ and every weight in (2).

For an integer $q\ge1$ let $b_j(q)$ be the largest divisor of $q$ with all prime factors at most $j$. Write $D_q=\mathbf 1_{q\le k}/b_j(q)$ and $x_+=\max(x,0)$. Uniformly for each fixed $C\ge1$ and $s>0$,

~~~math
  \boxed{\displaystyle
      \sup_{p,y:\ S_n(y)\le CS}
           \sum_{q\ge1}\frac{(D_q^s-A_q(y)^s)_+}{q}=o(1).}            \tag{5}
~~~

At every sequence satisfying (4),

~~~math
  \boxed{\displaystyle
          \sum_{q\ge1}\frac{|D_q^s-A_q(y)^s|}{q}=o(1).}              \tag{6}
~~~

Thus in the range $S_n(y)\le CS$ with $C>1$, the minimum for **any** weights between zero and one is $\sum_q w(q)D_q^s/q+o(1)$, uniformly even if the weights are selected after the counts are known.

## The harmonic sum over large prime factors

We use the [regular bands and height comparison (3)](the-exact-price-of-small-ordinary-counts-at-prescribed-powers.md#regularity-at-two-lengths), including $k\ll j^3$ and $`h_n^*\ge(1-o(1))\rho`$, where $`h_n^*`$ denotes the least positive log Mahler measure through degree $n$ among algebraic units. Work outside the exceptional sets there and in part 3 of that theorem.

Say that $t$ is rough at $j$ if all of its prime factors exceed $j$, including $t=1$ by convention. For every fixed $c>0$ we have

~~~math
                 \sum_{\substack{t\le ck\\t\ {\rm rough\ at}\ j}}
                         \frac1t=F(u)+o(1).                          \tag{7}
~~~

Indeed there are at most three factors counted with multiplicity. The sum of the reciprocals of the available primes is bounded. Repetitions cost $O(\sum_{l>j}l^{-2})=o(1)$. Along any subsequence with $u\to v\in[0,3]$, give a prime $l>j$ mass $1/l$ at $\ln l/\ln j$. On bounded intervals starting at one these measures converge to $dx/x$ by the [elementary prime sum](abel-and-cesaro-averages-of-all-strides-at-the-full-bit-length.md#the-two-averages-of-divisors). For a product of $h$ distinct primes, take the $h$-fold product measure up to coordinate sum $\ln(ck)/\ln j$ and divide by $h!$. The limiting boundary has zero measure, so the result follows by approximation with boxes. Three factors contribute zero in the limit and the first two give the integrals in $F$. This proves (7) by continuity.

For each fixed positive integer $b$, (7) applies with cutoff $k/b$. Summing first over finitely many $b=b_j(q)$ and then bounding the remainder by a constant times the tail of $\sum_b b^{-1-s}$ gives

~~~math
                    \sum_q D_q^s/q=\zeta(1+s)F(u)+o(1).              \tag{8}
~~~

Replacing $k$ by any positive constant times $k$ in the cutoff gives the same answer. In particular the exponential damping changes (8) by $o(1)$, by first restricting to $q\le\epsilon k$ and then sending $\epsilon$ to zero.

## Lower estimate by taking a norm

Take any eligible pair with $S_n(y)\le CS$. For $k'=\lceil n(\ln2)/S_n(y)\rceil-1\gg_C k$, the [weighted lift (1)](lifting-every-mask-through-the-full-width-by-weighted-recurrence-projections.md#statement) gives one nontorsion unit $\beta$ of degree $d\le n$ with

~~~math
                S_n(y^q)\ge S_n(\beta^q)-O_C(n k^{-4})
                                         \qquad(1\le q\le k').
~~~

Here one takes the sites $0,q,\ldots,(n-1)q$. We claim that whenever $q=bt$ and $\gcd(t,d)=1$,

~~~math
                        H(\beta^{bt})\ge t h_n^*,                    \tag{9}
~~~

where $H$ is log Mahler measure. Put $K=\mathbb Q(\beta^b)$ and $L=\mathbb Q(\beta^{bt})$. The degree $e=[K:L]$ divides $d$. For the norm $z=N_{K/L}(\beta^b)$ we have $z^t=(\beta^{bt})^e$. Write $me+rt=1$ with integers $m,r$. The unit $\delta=z^m(\beta^{bt})^r$ in $L$ satisfies $\delta^t=\beta^{bt}$, hence generates $L$. Thus $H(\beta^{bt})=tH(\delta)$, proving (9).

For a sufficiently small constant $c=c(C)>0$ and $q\le ck$, apply the [native binary lower bound (10)](ordinary-binary-growth-at-powers-of-every-multiplier-below-the-cutoff.md#a-small-count-at-another-power). It gives

~~~math
          S_n(y^q)\ge n\min(H(\beta^{bt}),(\ln2)/68)-O_C(nk^{-4})
                        \ge (1-o(1))t S                             \tag{10}
~~~

under the coprimality hypothesis, since $t\rho\le c\ln 2$ and $`h_n^*\ge(1-o(1))\rho`$.

Use $b=b_j(q)$ in (10). For $q\le k$, all terms with $\gcd(t,d)>1$ have total weight $D_q^s/q$ bounded by

~~~math
      \zeta(1+s)\left(\sum_{\substack{l\mid d,\ l>j\\ l\ {\rm prime}}}
                           \frac1l\right)
                         \sum_{\substack{t\le k\\t\ {\rm rough\ at}\ j}}\frac1t
               \ll_s \frac{\ln d}{j\ln j}=o(1).
~~~

Indeed remove one offending prime factor from $t$ and use (7). The terms with $ck<q\le k$ also cost $o(1)$ by (8) with the two cutoffs. This proves (5).

## Attainment and the reverse implication

Suppose (4) holds. By the [divisor classification (1) and descent (7)](the-exact-price-of-small-ordinary-counts-at-prescribed-powers.md#the-exponents-giving-a-smaller-count), there is an integer $a_0<n$ such that among the powers in (4) the sum counts precisely those failing to divide $a_0$. Also $S_n(y^b)\le S_n(y)$ at **every** divisor $b$ of $a_0$. Taking every $(q/b)$-th site at $y^b$ and concatenating $q/b$ blocks, with $b=\gcd(q,a_0)$, gives

~~~math
                A_q(y)\le \frac{1+o(1)}{\gcd(q,a_0)} .               \tag{11}
~~~

Every fixed prime power eventually divides $a_0$, and the sum of $1/l$ over primes $l\le j$ missing from $a_0$ is $o(1)$ if $j\le k$. For the argument with $j>k$ we use only primes through $ck$ for fixed $c\ge1$. In either case the missing primes through $J=\min(j,ck)$ cost $o(1)$, since $\sum_{k<l\le ck,\ l\ {\rm prime}}1/l=o(1)$.

To sum (11) up to $ck$, write $q=bt$ with $b=b_j(q)$. Ignoring the contribution of $t$ to the gcd, we get

~~~math
 \begin{aligned}
  \sum_{q\le ck}\frac{A_q(y)^s}{q}
      &\le (1+o(1))
            \sum_{\substack{t\le ck\\t\ {\rm rough\ at}\ j}}\frac1t
           \prod_{\substack{l\le J\\ l\ {\rm prime}}}
              \left(\sum_{i\ge0}l^{-i-s\min(i,v_l(a_0))}\right)
      \\ &\le \zeta(1+s)F(u)+o(1).
 \end{aligned} \tag{12}
~~~

Indeed the product tends to $\zeta(1+s)$. Each local sum tends to $(1-l^{-1-s})^{-1}$. At $i=1$ the total excess over the corresponding terms of this Euler product is bounded by the missing prime sum. The excess at $i\ge2$ tends to zero by summable domination by $\sum_l\sum_{i\ge2}l^{-i}$. The tail $q>ck$ of the objective is $O_s(c^{-s})$ since $A_q\le(k+1)/q$. Take $c$ arbitrarily large after the limit. Together with (5) and (8) this proves (6).

Such pairs exist. Take any pair minimizing $S_n(y)$ subject to $S_n(y^q)\le3S/2$ for $2\le q\le Y=\min(k,\lfloor j/(\ln j)^2\rfloor)$. The [exact price theorem, part 3](the-exact-price-of-small-ordinary-counts-at-prescribed-powers.md#two-finite-minima) gives $S_n(y)\sim S$. The primes in $(Y,B]$ have reciprocal sum $o(1)$ by partial summation since $\ln B/\ln Y\to1$, and the prime powers of higher exponent there cost $o(1)$ by convergence. This proves (4) for those pairs.

For any of the weights in (2), the term at $q=1$ bounds $S_n(y)/S$ by a constant on every sequence of bounded objective. Thus (5), (6) and (8) give (2) over the full domain. Now assume asymptotic equality in (2) for one $s,w$. By (5), (8) and the lower bound $w(q)\ge e^{-1}$ through $k$, we have

~~~math
                   \sum_{q\le k}\frac{|A_q(y)^s-D_q^s|}{q}=o(1).
~~~

At every fixed $q$ this forces $S_n(y^q)\sim S$, in particular $S_n(y)\sim S$. Hence every fixed power eventually divides $a_0$ from the classification. The cost in (4) for prime powers of exponent at least two tends to zero by summable domination.

For a missing prime $l\le B$ the [degree divisibility at a stride](../2026-12-18/a-divisor-list-for-all-powers-of-small-log-measure.md#when-the-original-log-measure-is-less-than-twice-the-minimum) gives $H(\beta^l)=lH(\beta)$ for the lift used in that classification. Indeed $`H(\beta)<2h_d^*`$, the degree loss divides $l$, and equality of heights would imply $l\mid a_0$. Thus the proof of (10) gives $A_l(y)\ge1-o(1)$ for missing primes $l\le ck$ with a small fixed $c>0$. Since $D_l=1/l$, the absolute error sum forces their reciprocal sum to be $o(1)$. The remaining primes up to $B$ cost $o(1)$ by the prime sum on $(ck,k]$. This proves necessity in (4) and completes the reverse implication.

## A test with primes alone

In the same setting,

~~~math
 \boxed{\displaystyle
       \min_{p,y}\frac1S
          \left(S_n(y)+\sum_{\substack{l\le k\\ l\ {\rm prime}}}
                               \frac{S_n(y^l)}{l^2}\right)
          =1+\sum_{l\ {\rm prime}}\frac1{l^2}
                 +\ln\max(1,u)+o(1).}                                \tag{13}
~~~

Indeed restrict (5) and (6) at $s=1$ to the exponent one and the primes through $k$. The term at one still bounds the original log count on sequences of bounded objective. The primes through $\min(j,k)$ contribute the convergent sum and the primes from $j$ to $k$ contribute the logarithm by the prime harmonic sum.

The right side is eventually strictly below $13/5$. For example the sum over primes is bounded by $1/4+\sum_{m\ge1}(2m+1)^{-2}=\pi^2/8-3/4$, and $\ln3<1.1$. Thus another sufficient finite inequality, with the same quantifiers as (3), is

~~~math
                5S_n(y)+5\sum_{\substack{l\le k\\l\ {\rm prime}}}
                                \frac{S_n(y^l)}{l^2}\ge 13 S.          \tag{14}
~~~

The bound (14) remains open. Its term at exponent one restricts the task to pairs with $S_n(y)<13S/5$.

## Where the mass occurs

Here is the limiting distribution implicit in the proof. Take any asymptotically minimizing sequence from (4) along which $u\to v$. Place mass $A_q(y)^s/q$ at $z=\ln q/\ln j$ for all $q\ge1$. These finite measures converge weakly to

~~~math
 \boxed{\displaystyle
    \zeta(1+s)\left(
       \delta_0+\mathbf 1_{1\lt z\le v}\frac{dz}z
             +\mathbf 1_{2\lt z\le v}\frac{\ln(z-1)}z\,dz
              \right).}                                              \tag{15}
~~~

The densities are defined only on their indicated intervals and are zero elsewhere. By (6) we can replace $A_q$ by $D_q$. For fixed $b=b_j(q)$ the shift $\ln b/\ln j$ tends to zero and the weight is multiplied by $b^{-1-s}$. In (7), the term $t=1$ gives the atom. One prime gives the first density. Products of two primes give the convolution density

~~~math
           \frac12\int_1^{z-1}\frac{dx}{x(z-x)}
                         =\frac{\ln(z-1)}z\qquad(z>2).
~~~

Three primes contribute vanishing mass. The summable tails in (8) justify summing over $b$. The limit is unchanged under either cutoff in (2), since they remove $o(1)$ mass. Thus the reverse implication recovers the distribution on all logarithmic scales from near equality in just one damped sum.
