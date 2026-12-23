# The first slow progressions at almost every auxiliary prime

The [rational formula for the first lengths](the-exact-first-slow-steps-on-a-prime-cycle.md) for a fixed algebraic unit extends to **every finite input** through a growing range, by allowing a choice of the auxiliary prime. The periods in this version are ordinary subset counts at powers of the original multiplier. No prior description of its binary collisions is needed.

## Statement

Let $p$ be prime, $`n=\lceil\log_2 p\rceil`$, $`x\in\mathbb F_p^\times`$ of order at least $n$, and $`0<w<w_0`$ for a sufficiently small absolute constant $`w_0`$. Write

~~~math
       S_y(I)=\ln\left|\left\{\sum_{i\in I}\epsilon_i y^i\bmod p:
                                     \epsilon_i\in\{0,1\}\right\}\right|.
~~~

For a prime $`n<q<2n`$ and nonzero $a\bmod q$ let $`J_a`$ be the first length $j$ such that a nonempty $I\subseteq[0,n)$ lies modulo $q$ in a translate of $a[0,j)$ and satisfies $`S_x(I)\le w|I|`$. All intervals here denote integer points.

For $`1\le r<n`$ define $`L_r`$ to be the least span $\max I-\min I$ of a finite nonempty set of nonnegative positions with $`S_{x^r}(I)\le w|I|`$. In both definitions missing values are infinite. Put $t=\lfloor n^{1/1000}\rfloor$.

**Theorem.** For every sufficiently large $n$ and every such $p,x,w$, except for $O(n/t^5)$ choices of $q$, the complete list of steps with $`J_a\le t`$ is

~~~math
  \boxed{\begin{aligned}
       a&=\pm r/s\bmod q,\qquad J_a=1+sL_r,
       \\ &1\le r\lt n,\quad s\ge1,\quad (r,s)=1,\quad
                     rL_r\le n-1,\quad sL_r\le t-1 .
  \end{aligned}}                                                     \tag{1}
~~~

All the signed fractions listed are distinct. In particular all these primes give the same coefficients through degree $t-1$ in

~~~math
  \boxed{\displaystyle
       \sum_{a:J_a<\infty} z^{J_a-1}
          \equiv 2\sum_{\substack{1\le r\lt n\\rL_r\le n-1}}
             \sum_{h\mid r}\mu(h)\frac{z^{hL_r}}{1-z^{hL_r}}
                          \pmod {z^t} .}                             \tag{2}
~~~

Here $\mu$ is the Möbius function. The proportion of excluded primes tends to zero since the number of primes in the interval is asymptotic to $n/\ln n$. The theorem holds also for minus the log of the largest probability using independent fair bits. One exceptional set works simultaneously for all rates below the cutoff and for both counts at the given $p,x$.

We prove the result by first excluding short polynomial relations at $x^q$. Next we show that, for a fixed $j$, a short relation between $x^j$ and $x^q$ usually forces a short relation at $x^j$ alone. A single measure on $j$ allows this estimate to work simultaneously for every step and mask.

## Polynomial size conventions

Call a nonzero integer polynomial in at most three variables of size at most $B$ if each variable degree and the log of the sum of the absolute coefficients are at most $B$. Call a nonzero residue $B$-simple if it is a root modulo $p$ of a univariate polynomial of size at most $B$. In applications the log bounds are less than $\ln p$. We freely remove monomial factors at nonzero arguments.

An integral factor of a polynomial of size $B$ has size $O(B)$, by additivity and nonnegativity of log Mahler measure and the bound

~~~math
            \ln\|P\|_1\le m(P)+(\ln2)\sum_i\deg_i P .
~~~

Indeed for each coefficient successively apply the univariate binomial coefficient bound on the circle in the other variables and integrate the logs. This bounds a coefficient by $e^{m(P)}$ times the product of the corresponding binomial coefficients. Sum over the indices.

For polynomials of sizes $B,C\ge2$ a nonzero resultant in one variable has size $O(BC)$. To see the log bound, in each Sylvester row sum the coefficient norms of the entries. Their product bounds the norm of the determinant, and at most $C$ rows come from the first polynomial and $B$ from the second. The same reasoning gives size $`O(m'C_1+m C_2)`$ when the eliminated degrees are $m,m'$ and the respective sizes are $`C_1,C_2`$.

If $`y_1,y_2`$ are $B$-simple then $`y_2/y_1`$ is $O(B^2)$-simple. Take the resultant of $`P_1(Y)`$ and $`P_2(YZ)`$ in $Y$ after removing powers of $Y$. It is nonzero since $Z$ is indeterminate. We will also use this construction with polynomial coefficients.

## How often a power has a small polynomial

For $K=t^{32}$ the number of integers $`n<q<2n`$ with $x^q$ $K$-simple is $O(K^{12})$.

Indeed for two such integers with positive difference $h$, $x^h$ is $D$-simple with $D=C K^2$ for some absolute $C$. Split the interval into $O(D^3)$ blocks of length at most $n/(100D^3)$. Within any block having at least three selected points, let $`h_1`$ be the shortest distance and $`h_2`$ the diameter. Choose polynomials $`P_i`$ of size at most $D$ vanishing at $`x^{h_i}`$ modulo $p$. An irreducible integral factor $R$ of $`P_1(X^{h_1})`$ vanishing at $x$ modulo $p$ divides $`P_2(X^{h_2})`$ over the rationals. Otherwise the nonzero integer resultant is divisible by $p$, while its log absolute value is at most

~~~math
       \deg(P_2(X^{h_2}))\,m(R)+\deg R\,\ln\|P_2\|_1
                           \le 2D^2 h_2<\ln p .
~~~

Here $`m(R)\le\ln\|P_1\|_1`$ and we estimated at the complex roots of $R$, including the leading coefficient. The positive integer contents are smaller than $p$.

Let $\gamma$ be a root of $R$. Both $`\gamma^{h_i}`$ have degree at most $D$ and log measure at most $D$. They are nontorsion, since a root of unity of degree at most $D$ has order at most $2D^2$ by $\varphi(m)\ge\sqrt{m/2}$, while $`x^{h_i}`$ has order at least $`n/h_i`$. Reduction is defined at $\gamma$ by $R(x)=0$ and its leading coefficient is prime to $p$. The [one-variable measure bound (1)](a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md) gives log measure at least $(\ln2)/(18D)$ for each power. Dividing log measure by degree gives the absolute logarithmic height, which scales exactly with powers. Thus $`h_2/h_1=O(D^3)`$. Each block has $O(D^3)$ selected points, proving the claim.

Exclude the $O(t^{384})$ such primes $q$ for the rest of the argument. Write $`Y_q=x^q`$. In particular $`Y_q`$ is never $t^{32}$-simple below.

## A fixed position difference

**Claim.** For fixed $`1\le j<n`$ with $`X_0=x^j`$ not $t^{27}$-simple, at most $O(n/t^6)$ remaining primes $q$ admit a nonzero polynomial of size $`\le C_0 t^2`$ vanishing at $`(X_0,Y_q)`$ modulo $p$. Here $`C_0`$ is any fixed absolute constant.

For each such prime take an irreducible integral factor $`P_q(X,Y)`$ vanishing there. Both variable degrees are positive by the simplicity exclusions. Divide $(n,2n)$ into intervals of length at most $t^{18}$. In an interval with at least three selected primes take a prime $`q_0`$ in a closest pair, with $`q_1`$ the other prime in the pair. Take a farthest selected prime $`q_2`$ from $`q_0`$, distinct from $`q_0,q_1`$ in case of ties. Put $`h_i=|q_i-q_0|`$.

For each $i=1,2$ write $`q_-,q_+`$ for the two primes in the pair $`q_0,q_i`$ in increasing order. Form

~~~math
        \mathop{\mathrm{Res}}_Y\big(P_{q_-}(X,Y),P_{q_+}(X,YZ)\big).
~~~

It is nonzero by the quotient argument over $\mathbb Q(X)$ and vanishes at $`(X_0,x^{h_i})`$ modulo $p$. Take an irreducible factor $`G_i(X,Z)`$ vanishing there. Its size is at most $`B=C_1 t^4`$. It cannot depend on $X$ alone. Dependence on $Z$ alone is possible.

Consider the resultant in $Z$ of $`G_1(X,Z^{h_1})`$ and $`G_2(X,Z^{h_2})`$. It vanishes modulo $p$ at $`X_0`$ and has size $O(B^2t^{18})=O(t^{26})$ if nonzero. Indeed substitution increases the eliminated degree alone, leaving the degree in $X$ and the log norm bounded by $B$. Thus it vanishes identically by the assumption on $`X_0`$. In an algebraic closure of $\mathbb Q(X)$ there is a common root $\gamma$, necessarily nonzero since neither $`G_i`$ is divisible by $Z$.

* If $\gamma$ is algebraic over $\mathbb Q$, both $`G_i`$ depend only on $Z$. Indeed the minimal polynomial of $`\gamma^{h_i}`$ divides every coefficient in the expansion in $X$. As in the preceding section, torsion is impossible by the order of $`x^{h_i}`$, and comparison of the two heights gives $`h_2/h_1=O(B^3)`$.
* Otherwise let $E=\mathbb Q(X,\gamma)$. Irreducibility, applied in each variable separately, and the tower law give

~~~math
      \frac{\deg_X G_i}{\deg_Z G_i}
          =\frac{[E:\mathbb Q(\gamma^{h_i})]}{[E:\mathbb Q(X)]}
          =h_i\frac{[E:\mathbb Q(\gamma)]}{[E:\mathbb Q(X)]}.
~~~

Both degrees are between one and $B$, so $`h_2/h_1\le B^2`$ in this case.

The interval contains at most $`1+2h_2/h_1=O(t^{12})`$ selected primes. Summing over the intervals proves the claim.

## One choice of prime for all steps

Apply this step just once, with minus log peak at the fixed upper rate $`w_0`$. Its slow sets include all the masks under consideration since log support dominates minus log peak. If there is any such slow set in the word, the [common weights and pivot estimate (3)–(5)](the-sharp-abel-constant-for-progressions-after-arbitrary-erasures.md#a-single-sequence-of-weights-for-all-the-masks) give nonnegative weights $\nu(j)$ on $`1\le j<n`$, of total mass at most one, independent of $q$. Every slow mask $I$ satisfies, at some $i\in I$,

~~~math
         \sum_{j\ge1:\ i+j\in I}\nu(j)\ge\delta,\qquad
                       \delta\gg(\ln n)^{-3}.                        \tag{3}
~~~

Indeed one may take the slope bound $`2w_0`$ for small $`w_0`$ there. The numerator in the pivot bound is at least twice the least positive log measure of a unit through degree $n$, so the [one-variable lower bound](a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md) suffices. This use of the common lift only produces weights. We do not require the lift to preserve binary partitions.

For each $q$ not yet excluded, add the weights of all $j$ with $x^j$ not $t^{27}$-simple for which the relation in the claim holds. The sum of these totals over $q$ is $O(n/t^6)$ by the claim. Excluding the primes where the total reaches $\delta$ costs $O(n(\ln n)^3/t^6)=O(n/t^5)$ primes, including the earlier exclusions. We specify a sufficiently large absolute $`C_0`$ by the next calculation.

Suppose $`J_a\le t`$ at a remaining prime. Represent the positions of a witness as $i=u+ea+qk$, using $`0\le e<J_a`$ and representatives $`0\le u,a<q`$. Then $`|k|\le t+1`$. A nontrivial signed binary collision exists since $`w<\ln2`$. It gives a nonzero Laurent polynomial $R(Y,Z)$ vanishing modulo $p$ at $(x^q,x^a)$ by encoding positions as $Y^k Z^e$. The indices $e$ are distinct, so after clearing monomials the size is $O(t)$.

For every positive difference $j$ of positions in the mask write $j=b a-\ell q$ with $`0<|b|<t`$, $`|\ell|\le t+1`$. Eliminate $Z$ between $R$ and $Z^b=X Y^\ell$ after clearing monomials. The resultant is nonzero over $\mathbb Q(X,Y)$ since the nonzero roots of $R$ are algebraic over $\mathbb Q(Y)$ and $X$ is indeterminate. Its size is $O(t^2)$ with an absolute constant, which fixes $`C_0`$. It vanishes modulo $p$ at $(x^j,x^q)$. By (3) and the choice of prime, some such $j$ has $x^j$ $t^{27}$-simple.

## Splitting the original binary sums

Reverse the progression if needed to take $b>0$ for this difference. Reversal preserves the length and the set of positions. Put $g=(j,b)$ and divide $j=b a-\ell q$ by $g$ to get

~~~math
          r=s a-lq,\qquad r=j/g,\quad s=b/g,\quad
                     (s,r)=(s,l)=1 .
~~~

Here $g$ divides $\ell$ since $q>b$. Substituting the $`g`$th power into a polynomial for $x^j$ and factoring gives an irreducible polynomial $P$ of size $O(t^{28})$ vanishing modulo $p$ at $x^r$. Its constant term is nonzero. Form

~~~math
                        F(Y,Z)=P(Y^{-l} Z^s).
~~~

It is irreducible in $\mathbb Q(Y)[Z]$ by the primitive Laurent coordinate change using $(s,l)=1$. Its size after clearing the Laurent monomial is $O(t^{29})$.

**Every** signed binary collision in this progression, encoded using its present orientation, is divisible by $F$ in $\mathbb Q(Y)[Z]$. Otherwise its resultant with $F$ in $Z$ is nonzero of size $O(t^{30})$ after clearing monomials and vanishes modulo $p$ at $`Y_q`$, contrary to the exclusion of $t^{32}$-simple values.

To see what this divisibility says, write $e=c+sm$ with $`0\le c<s`$ and put $W=Y^{-l}Z^s$. Each term becomes

~~~math
                   Y^k Z^e= Z^c Y^{k+lm} W^m .
~~~

The polynomial ring is free over $\mathbb Q(Y)[W]$ on $1,Z,\ldots,Z^{s-1}$. Reduce the coefficient of each $Z^c$ modulo $P(W)$. The individual powers of $Y$ are independent over $\mathbb Q$, so the polynomial of each fixed pair $(c,k+lm)$ is divisible by $P$ in $\mathbb Q[W]$. By primitivity the divisibility holds over the integers. Thus the original collision holds separately for every such pair modulo $p$.

The binary equality partition is therefore the product of the partitions on the individual pairs. Log support and negative log peak both add. Some nonempty pair has rate at most $w$. In this pair the physical positions are

~~~math
                        u+ca+q(k+lm)+rm .
~~~

They advance by $r$ per increment of $s$ in progression time. This proves $`rL_r\le n-1`$ and $`sL_r\le J_a-1`$. Conversely the positions $rk$ from a minimizing set for $`L_r`$, translated to start at zero in the $k$ coordinate, fit the original word and occur at progression times $sk$ for the step $r/s$. Negating the step is allowed by reversal.

## Distinct fractions

For every listed numerator $r$, $x^r$ is $O(t)$-simple by a nontrivial signed binary collision through span $`L_r<t`$. If two signed fractions agree modulo $q$ then

~~~math
                     \pm r_1 s_2\mp r_2 s_1=hq,\qquad |h|\le2t .
~~~

If $h\ne0$ this would make $`Y_q`$ $O(t^5)$-simple. Indeed a power of exponent of magnitude at most $t$ of an $O(t)$-simple residue is $O(t^2)$-simple by the resultant with a power equation, reversing the polynomial for a negative exponent. The quotient bound gives size $O(t^4)$ for $x^{hq}$. Substitute the power $`|h|`$, reversing if necessary. This contradicts our exclusion. Thus $h=0$ and the reduced signed fractions agree over the rationals. Applying this also to a shortest witness proves equality of the first lengths in (1). Summing over denominators coprime to $r$ gives (2).

The exponent $1/1000$ only keeps the polynomial sizes separated. The theorem makes no assertion about the first prime above $n$ in particular or about the later coefficients for a moving input. Neither the classification nor the cancellation of a pole gives a uniform positive rate on its own.
