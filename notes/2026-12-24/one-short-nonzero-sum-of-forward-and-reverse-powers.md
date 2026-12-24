# One short nonzero sum of forward and reverse powers

## A problem on a prime cycle

Write $`n=\lceil\log_2 p\rceil`$ and let $`|u|_p`$ denote the distance of a residue to zero in the cycle of length $p$. Here is a single inequality to prove, with no minimization over input sizes and no tuples of denominators.

**Question.** Is there an absolute $\eta>0$ such that for infinitely many bit lengths $n$, at a proportion tending to one of the $n$-bit primes, **every** $`x\in\mathbb F_p^\times`$ with

~~~math
                     \sqrt p<\mathop{\mathrm{ord}}_p(x)\le(p-1)/2
~~~

admits $`\epsilon_i\in\{-1,0,1\}`$ with

~~~math
         \boxed{\displaystyle
            0<\left|\sum_{i=1}^{n}\epsilon_i(x^i-x^{-i})\right|_p
                                     \le p^{1-\eta}\ ?}               \tag{1}
~~~

An affirmative answer is equivalent to uniform exponential growth of the ordinary binary set

~~~math
             A_n(x)=\sum_{i=0}^{n-1}\{0,x^i\}
~~~

at every sufficiently large prime and every $x$ of order at least $n$. Even requiring $`\sum_i\epsilon_i=0`$ in (1) gives an equivalent question. It is the strict lower inequality that excludes exact collisions. The affirmative answer remains open.

More precisely, if growth fails, then for **each** $\eta>0$ there is a constant $`c_\eta>0`$ such that at **every** sufficiently large bit length, at least a fraction $`c_\eta`$ of its primes have a multiplier in the displayed order interval violating (1), even with unrestricted signs in $`\{-1,0,1\}`$. One can also replace $\sqrt p$ by $C\sqrt p$ for any fixed $C\ge1$, with the positive fraction then depending also on $C$.

## Two adjacent evaluations give the forward implication

Put

~~~math
             E_n(x)=\sum_{i=1}^n\{0,x^i-x^{-i}\}.
~~~

For each binary polynomial $f$ of length $n$, both $f(x)-f(x^{-1})$ and $xf(x)-x^{-1}f(x^{-1})$ lie in $`E_n(x)`$. Together they determine $f(x)$ since $x\ne x^{-1}$. Thus

~~~math
                          |E_n(x)|\ge |A_n(x)|^{1/2}.
~~~

For each distinct residue of $`E_n(x)`$ choose one representing subset. Some cardinality class contains at least $`|E_n(x)|/(n+1)`$ distinct residues. Provided this is greater than one, two of them have circular distance at most $`p(n+1)/|E_n(x)|`$. Subtracting gives a balanced signing with nonzero output. Hence exponential growth implies (1) even at all sufficiently large primes for every $x$ of order at least $n$.

## Why the reverse powers are useful

Assume now that uniform growth fails. There are nontorsion algebraic units $\alpha$ of arbitrarily small positive log Mahler measure $H$. This follows directly from the [retained binary lift](../2026-12-23/retained-ordinary-minima-at-arbitrarily-slow-rates.md#which-minima-satisfy-the-test), since [arbitrarily late retained minima have vanishing rate along a sequence](../2026-12-23/doubling-near-the-smallest-ordinary-binary-count.md#lifting-a-choice-near-the-minimum).

Such units are reciprocal for small enough $H$. Here is a short sufficient argument. Write $P$ for the monic minimal polynomial, $d=\deg P$, and $`P^*(Z)=Z^d P(1/Z)`$. If $`P/P^*`$ is nonconstant the two polynomials have no common root. Neither has a root on the unit circle since conjugation there takes a root to its inverse. Multiply $`P/P^*`$ by a finite Blaschke product $B$ canceling its poles inside the unit disc, using one factor $(Z-a)/(1-\bar a Z)$ per pole $a$. Then $B$ and $`F=BP/P^*`$ have boundary modulus one and both constant terms have modulus $e^{-H}$. The power series of $`P/P^*`$ at zero has integer coefficients and constant term $u=\pm1$. At the first nonconstant nonzero coefficient, the coefficient of $F-uB$ therefore has modulus at least $e^{-H}$. By Parseval the nonconstant coefficients of $F$ and of $B$ separately have squared sum $1-e^{-2H}$. This would force $e^{-H}\le2\sqrt{1-e^{-2H}}$, impossible as $H\to0$.

Fix one such reciprocal unit and write $K=\mathbb Q(\alpha)$. The map $\iota:\alpha\mapsto\alpha^{-1}$ is an automorphism of $K$ of order two. In particular, for every $m$ and every signed polynomial $`f(Z)=\sum_{i=1}^m\epsilon_i Z^i`$, the algebraic integer

~~~math
                    v=f(\alpha)-f(\alpha^{-1})
~~~

satisfies $\iota v=-v$. **It can never equal a nonzero rational number.** In particular $v-h$ has nonzero norm for every integer $h\ne0$. This removes all exact exceptions in the prime count.

## The shortest distance at a fixed unit

Write $`\Delta_m(p,x)`$ for the least nonzero distance divided by $p$ among all signed outputs at width $m$, before imposing any upper threshold, taking value one if no nonzero output exists. Define $`\Delta_m^0`$ with the extra balancing condition. Put $X=2^n$. For a fixed $\alpha$ with $H$ sufficiently small, at reductions of $\alpha$ at all but $`O_\alpha(X/n^4)`$ rational primes in $(X/2,X)$ we have, simultaneously for every $1\le m\le n$,

~~~math
       \boxed{\displaystyle
         n^{-d-5}e^{-mH}\le\Delta_m(p,x)
                  \le\Delta_m^0(p,x)\le n^{O_\alpha(1)}e^{-mH}.}     \tag{2}
~~~

The statement is for every reduction into the prime field at each remaining prime. The lower bound is the part needed to answer the question conditionally on failure of growth.

For the lower bound there are at most

~~~math
                     (1+2m)^d e^{mH}
~~~

possible values of $f(\alpha)$ and hence of $v$. Indeed divide each embedding coordinate by $`\max(1,|\sigma\alpha|)^m`$. In the real $d$-dimensional embedding space the resulting points have maximum norm at most $m$ and pairwise distance at least $e^{-mH/d}$ by the absolute norm of a nonzero difference. Volume packing gives the displayed count.

At width $m$ take all nonzero integers $h$ with $`|h|\le Xn^{-d-5}e^{-mH}`$. Each nonzero norm of $v-h$ has log magnitude at most

~~~math
                       d\ln(2m+X)+2mH=O_\alpha(n),
~~~

using the log measure of both $\alpha$ and $\alpha^{-1}$. It therefore has $`O_\alpha(1)`$ prime divisors larger than $X/2$. The number of pairs $(v,h)$ is $`O_\alpha(X/n^5)`$ at each width. Removing all these primes over all $m$ proves the lower bound.

For the upper bound take the binary readings $`w=\sum_{i=1}^m b_i\alpha^i`$ with $`b_i\in\{0,1\}`$. There are at least $e^{mH}$ different readings for all large enough $m$ by the [binary lower bound (1)](../2026-12-19/an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md). The fibers of $w\mapsto w-\iota w$ have size at most $(1+2m)^d$. Indeed a difference in one fiber is fixed by $\iota$, so at every embedding it can be read at whichever of $\sigma\alpha$ and $1/(\sigma\alpha)$ has modulus at most one. Its modulus is at most $m$. Relative to one reading these differences form a set of integral elements in the radius $m$ ball separated by at least one.

The different projected readings stay distinct at every reduction under consideration. The log norm of any nonzero difference is at most $`d\ln(2m)+2mH<\ln p`$ for all large $n$ since $`2H<\ln2`$. Apply the cardinality-class argument to the resulting set of at least $e^{mH}/(1+2m)^d$ residues. This gives the upper bound, using the trivial bound one if the cardinality class estimate is too small or $m$ is bounded.

## Keeping the prescribed orders in every bit interval

Fix $C\ge1$ for the lower order cutoff $C\sqrt p$. Choose the preceding unit with $`H<\eta\ln2`$, $`C^2H<1/8`$ and sufficiently small for (2). Use the fixed field $F=\mathbb Q(\sqrt\alpha)$, so $[F:K]\le2$.

By the prime ideal theorem, for example [the asymptotic after (1.1) in Thorner and Zaman](https://arxiv.org/pdf/1803.02823#page=1) applied to the identity extension $F/F$, the number of prime ideals of $F$ of norm in $(X/2,X)$ is $(1/2+o(1))X/\ln X$. All but $`O_F(\sqrt X)`$ have residue degree one. At each of those degree-one primes the reduction $x$ of $\alpha$ is a nonzero square and its order is at most $(p-1)/2$.

Count the small orders as **prime ideals of this same field**. Each prime ideal of degree one in the interval where the order is at most $C\sqrt p$ divides

~~~math
              \prod_{1\le j\le C\sqrt X}(\alpha^j-1)\ne0 .
~~~

The log absolute norm of this product in $F$ is at most

~~~math
 [F:K]\sum_{1\le j\le C\sqrt X}(d\ln2+jH)
                     \le (C^2H+o(1))X .
~~~

Dividing by $\ln(X/2)$ leaves at most $(1/8+o(1))X/\ln X$ bad prime ideals. This comparison has no factor $d$ on the leading term. Discard also the exceptional primes of (2), costing at most $`O_\alpha([F:\mathbb Q] X/n^4)`$ prime ideals. Only now divide by $[F:\mathbb Q]$ to count distinct rational primes. A positive fraction of all primes in this interval remain.

At $m=n$, for each such prime the selected reduction has

~~~math
                  \Delta_n(p,x)\ge n^{-d-5} e^{-nH}>p^{-\eta}
~~~

eventually. This proves the asserted failure in every sufficiently late bit interval.

## The same measurement at a retained minimum

There is a more precise interpretation at the original minimizing primes, without changing to a fixed unit. At [retained near-minima of vanishing rate](three-factors-inside-the-ordinary-binary-sums.md#a-fourier-bound-at-every-retained-input), write $`S=\ln |A_n(x)|`$. Outside a set of primes negligible even among primes realizing an exact minimizer,

~~~math
                        -\ln\Delta_n(p,x)
             = S+o(S) = -\ln\Delta_n^0(p,x)+o(S).                   \tag{3}
~~~

In particular the same rate can be measured by the shortest nonzero distance alone.

Indeed the lift is reciprocal by the preceding argument, $nH\sim S$, $d\ln n=o(S)$ and $S=o(n)$. The fiber argument now uses the actual $e^S$ readings, after multiplying by $\alpha$ to start at exponent one. Projection loses a factor at most $(1+2n)^d=\exp(o(S))$, and reduction stays injective on the image since $`2nH+d\ln(2n)<\ln p`$. This gives the upper bound on the distances at every retained input.

For the lower bound use the [polynomial and prime counts](covering-the-prime-cycle-by-reciprocals-alone.md#averaging-at-the-original-prime-size) with $`S_*`$ the minimum log binary count at the length. There are at most $`\exp(o(S_*))`$ possible lift polynomials and at least $`X\exp(-o(S_*))`$ primes admitting a minimizer. For each polynomial the set of signed values has size at most $`\exp(S+o(S_*))`$ by packing, with $`S\sim S_*`$. Each nonzero norm above has $O(d+1)$ prime divisors in the interval. Test $`0<|h|\le X\exp(-S-E)`$ for that polynomial, where $`E=o(S_*)`$ tends to infinity large enough to dominate all the indicated log losses, including $\ln n$. The number of discarded primes is at most $X\exp(-E+o(E))$. This proves (3).

## Allowing larger digits, more positions and exceptions

One can weaken (1) in all of the following ways simultaneously. Fix any $L\ge1$, any positive integer $J$ and any sequence of integer bounds $`R_n\ge1`$ with $`\ln R_n=o(n)`$. Allow **every** polynomial $f\in\mathbb Z[Z]$ of degree at most $\lfloor Ln\rfloor$ with coefficients of modulus at most $`R_n`$. Ask for just

~~~math
                  0<|f(x)-f(x^{-1})|_p\le p^{1-\eta}.                \tag{4}
~~~

One may allow up to $J-1$ exceptional multipliers per prime in the prescribed order interval. One can even ask that **among any** $x,x^2,\ldots,x^J$ all lying in that interval, at least one satisfies (4). This last test uses the same quantifiers on bit lengths and proportions of primes as (1).

For necessity under growth, (1) is enough. In the reverse direction choose the fixed reciprocal unit still smaller, with

~~~math
              JL H<\eta\ln2,\qquad (JC)^2 H<1/8 .
~~~

Use the preceding prime-ideal count with $JC$ in place of $C$. The resulting square $x$ has order greater than $JC\sqrt p$, so all $J$ powers are distinct squares of order greater than $C\sqrt p$.

A witness for any of these powers gives one for $x$ with degree at most $JLn$ by substitution. The same packing proof bounds the number of signed differences upstairs by

~~~math
                  (1+2(JLn+1)R_n)^d e^{JLnH}
                            =\exp(JLnH+o(n)).
~~~

For $`0<\eta<1`$ take every nonzero integer target of modulus at most $X^{1-\eta}$. Every norm of a difference from such a target is nonzero by the involution and has log magnitude $`O_\alpha(n)`$ with $J,L$ fixed. Thus only $X^{1-\eta}\exp(JLnH+o(n))=o(X/\ln X)$ rational primes can admit any witness. This leaves a positive fraction of the primes at every large bit length with an entire failing progression of $J$ powers. Taking $`\eta<1`$ suffices since an affirmative estimate persists on decreasing it.

For example the test still suffices with $`R_n=\lfloor\exp(\sqrt n)\rfloor`$. The proof counts values in the field, which avoids a factor exponential in the number of allowed coefficient vectors.
