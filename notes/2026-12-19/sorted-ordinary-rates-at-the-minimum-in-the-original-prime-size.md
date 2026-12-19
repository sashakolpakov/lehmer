# Sorted ordinary rates at the minimum in the original prime size

The [sorted rate and Abel estimates at first crossings](an-abel-bound-for-the-reciprocal-rates-at-all-powers-of-a-first-crossing.md) have an unconditional counterpart at the original prime size. It applies whether the minimum rate tends to zero or stays positive. We use the observed rate to choose the number of powers.

## Ordinary subsets in prime fields

At word length $n$ and bit length $b\ge n$ take any minimizing pair $p,y$ for

~~~math
 \rho=\min_{\substack{2^{b-1}\lt p<2^b,\ p\ {\rm prime}
                           \\ y\in\mathbb F_p^\times,\ \mathop{\mathrm{ord}}(y)\ge b}}
     \frac{S_n(y)}{n},\qquad
 S_n(z)=\ln\left|\left\{\sum_{i=0}^{n-1}c_i z^i:c_i\in\{0,1\}\right\}\right| .
~~~

In particular $b=n$ is allowed. Put

~~~math
       k=\max\{1,\lceil(\ln2)/\rho\rceil-1\},\qquad
       r_q=S_n(y^q)/n .
~~~

For $1\le M\le k$ write $r_{(1)},\ldots,r_{(M)}$ for the rates of the first $M$ positive integer powers in nondecreasing order, with multiplicities.

**Theorem.** There is a set $\mathcal E$ of positive integers with $\sum_{j\in\mathcal E}1/j<\infty$ such that for every $j\notin\mathcal E$, every $2^j\le n<2^{j+1}$, every $b\ge n$ and **every** minimizing pair,

~~~math
            \boxed{\displaystyle
                c\,\frac{i}{k}\le r_{(i)}\le(\ln 2)\frac{i}{k}
                               \qquad(1\le i\le M\le k)}              \tag{1}
~~~

for some absolute $c>0$. Thus at least half the exponents through $k$ give at least $\exp(c n/2)$ ordinary sums. If $k$ is sufficiently large, **every prime** $q\in[k/2,k]$ gives at least $\exp(n/100)$.

For $s>0$ write $B_s(V)=\sum_{1\le i\le V} i^{-s}$. In the same range,

~~~math
 \boxed{\begin{aligned}
     \frac1M\sum_{q\le M} r_q^{-s}
                 &\asymp_s (k^s/M)B_s(M) &&(1\le M\le k),
     \\ (1-e^{-t})\sum_{q\ge1} e^{-(q-1)t}r_q^{-s}
                 &\asymp_s tk^s B_s(1/t) &&(1/k\le t\le 1).
 \end{aligned}}                                                       \tag{2}
~~~

At $t=1/k$ the second line has order one, $\ln(2k)$ or $k^{s-1}$ according as $s<1$, $s=1$ or $s>1$. No restriction on the orders of the powers is needed.

## A sufficient test inside one prime field

Suppose $y$ minimizes at the given prime alone among elements of order at least $b$. Put $S=S_n(y)$ and $Q=2S-S_{2n}(y)$. Conclusions (1)–(2) and the prime assertion hold whenever $\rho=S/n$ and

~~~math
            A=\frac{\ln(2n)\rho^{1/3}}{\ln(1/\rho)}\,\frac{Q}{S}       \tag{3}
~~~

are sufficiently small. We include a second sufficient condition below that uses the degree of a lift.

Take the [weighted lift through all sites up to the full length](lifting-every-mask-through-the-full-width-by-weighted-recurrence-projections.md#statement) at $k$, using $\rho<(\ln2)/k$. Write $\beta$ for the unit, $d$ for its degree, $H$ for its log Mahler measure and $X$ for the excess in that theorem. We have

~~~math
 \begin{aligned}
       S_n(\beta)&=S+o(X),&
       X&\ll Q,\qquad X\le S,
       \\ H&\le \rho,&
       d&\ll X\rho^{1/3}/\ln(1/\rho).
 \end{aligned}                                                        \tag{4}
~~~

Indeed the lift has the same greatest-rank minimizing lattice at $\ln\sqrt2$ as the modular kernel at $n$. Its excess is $X+o(X)$. Apply the [two-block bound (1)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md) and use $S_{2n}(\beta)\ge S_{2n}(y)$, absorbing $o(X)$. Also the minimal polynomial divides the common gcd of log measure $\rho-X/n$.

It therefore suffices to treat

~~~math
                          d\ln(4n)\le S/10 ,                          \tag{5}
~~~

since (3) with small $A$ implies (5). We need only minimization inside this one prime and small $\rho$ for the next argument.


### The field comparison

The given reduction of $\beta$ extends to the integers of $K=\mathbb Q(\beta)$ with image in $\mathbb F_p$. In fact the discriminant of its minimal polynomial has log absolute value at most $d\ln d+2(d-1)H<\ln p$ by Hadamard on the Vandermonde matrix and (5). The index of $\mathbb Z[\beta]$ in the integers of $K$ is prime to $p$, so denominators can be cleared. For any nontorsion unit $z$ of $K$ of log measure $H(z)\le\rho$, the image has order at least $b$. Indeed for $1\le i<b$ the nonzero integer norm over $\mathbb Q(z)$ of $z^i-1$ has log magnitude at most $d\ln2+b\rho<\ln p$.

By minimality and the [embedding boxes (5)](a-local-descent-and-a-summable-bound-for-all-marked-classes.md#a-common-unit-and-its-powers),

~~~math
            S\le S_n(\bar z)\le S_n(z)
                        \le nH(z)+d\ln(4n)\le nH(z)+S/10.
~~~

In particular $H\ge0.9\rho$ and $H<2h(K)$, where $h(K)$ is the least positive log measure of a unit in $K$. This is why no comparison with units outside the field is required.

The exponent gcd of the minimal polynomial of $\beta$ is one. Otherwise some $a>1$ gives $[K:\mathbb Q(\beta^a)]=a$ and $H(\beta^a)=H$. At width $n$ all binary comparisons at $y$ lift to $\beta$ since $d\ln n+nH<\ln p$. Thus the word splits as a direct product over the classes modulo $a$. Concatenating these classes at $y^a$ gives a strict drop $S_n(y^a)<S$ by the [strict concatenation argument (6)](a-local-descent-and-a-summable-bound-for-all-marked-classes.md#large-relative-degree-gives-a-smaller-multiplier). The image of $\beta^a$ is eligible, contradicting minimality.

Now the [linear count of exponents](a-linear-count-of-powers-of-small-measure-at-one-unit.md) applies. We have $H\ge0.9\rho\ge0.9(\ln2)/(k+1)>(\ln2)/(2k)$. These are all the inputs needed in the [proof from the relative degrees onward](an-abel-bound-for-the-reciprocal-rates-at-all-powers-of-a-first-crossing.md#from-the-relative-degrees-to-the-sorted-rates). Thus (1)–(2) hold. For prime $q$ we have $e_q\mid q$ and $e_q<q$ by exponent gcd one. Hence $H(\beta^q)=qH$. For $k/2\le q\le k$ this exceeds $(\ln2)/68$, giving the claimed $n/100$ lower bound on the log count by the same mask estimate.

For use below, if $\rho$ exceeds a fixed small absolute threshold, (1)–(2) follow with absolute constants without (5). Indeed $k$ is then bounded. Splitting the first $n$ positions into classes modulo $q$ gives $S_n(y)\le q S_n(y^q)$ for **all** $q$, while $r_q\le q\rho$ by concatenation. These bounds give (1), and $r_q^{-s}\le(q/\rho)^s$ controls the entire Abel series uniformly for $t\ge1/k$. This also covers $k=1$.

## Passing to every width in almost every band

Write $s(w)$ for the minimum of $S_w(\alpha)/w$ over nontorsion algebraic units and $s_j=s(2^j)$. A minimum exists since the possible integer counts are finite in number. The $s_j$ are nonincreasing by concatenation, and $s_j\gg j^{-3}$ for large $j$ by the [ordinary lower bound](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths). We do not assume that $s_j$ tends to zero.

Take a fixed sufficiently large integer $h$ as in the [comparison of nearby widths (4)–(8)](the-original-prime-width-at-almost-every-dyadic-scale.md#comparing-nearby-widths-before-choosing-the-prime). Put $\Delta_j=s_j-s_{j+h}$, $V_j=\ln(1/s_j)$. Discard finitely many small indices and all bands with

~~~math
             s_{j+h}\lt s_j/2\quad\text{or}\quad
             j\Delta_j>\eta s_j^{2/3}V_j                              \tag{6}
~~~

for a sufficiently small absolute constant $\eta>0$. The first set has at most $O_h(\ln J)$ indices through $J$, by summing $\ln(s_j/s_{j+h})$ and using the lower bound. Its harmonic sum is finite by partial summation. The second set has finite harmonic sum because

~~~math
        \sum_j\frac{\Delta_j}{s_j^{2/3}V_j}
            \ll\sum_j(s_j^{1/3}-s_{j+h}^{1/3})<\infty .
~~~

Here $V_j\ge\ln(1/\ln2)>0$ and the comparison follows by factoring the difference of cubes.


Fix a remaining band and a minimizing pair as in the theorem. It suffices to consider $\rho$ sufficiently small. The lift in (4) has $S_n(\beta)/n\le2\rho$. Concatenation to $2^{j+1}$ and monotonicity of the count in the length give $s_{j+1}\le4\rho$ and $s_j\le 2s_{j+1}$. Thus all rates in the following uses of the native width estimates are sufficiently small.

At width $2^{j+1}$ a native minimizer $\alpha$ has excess $X_0\ll 2^{j+1}\Delta_j$ by (4) of the cited width comparison applied there, using $h\ge2$. Hence by (8) there its degree $d_0$ satisfies

~~~math
                 d_0\ln(2n)
                        \ll n j\Delta_j\,s_j^{1/3}/V_j
                        \ll \eta n s_j .
~~~

By the [prime estimate with small absolute constant](the-original-prime-width-at-almost-every-dyadic-scale.md#exact-comparison-and-the-exceptional-set), there is a prime of the given bit length $b\ge n$ at which $\alpha$ reduces to a residue of order at least $b$. Indeed the needed bound $d_0\ln d_0\ll\eta b$ holds, as does the small log measure bound. The argument only needs a reduction, and it is harmless if reduction decreases the count. By (5) of the width comparison at this shorter length and minimality over all such primes,

~~~math
                    \rho\le S_n(\alpha)/n\le s_{j+1}+C\Delta_j .       \tag{7}
~~~

On the other hand (7) of the width comparison applied to $\beta$ at $n$ gives

~~~math
              s_{j+h}\le S_n(\beta)/n-c_1(X+o(X))/n
                         \le \rho-c_2 X/n .
~~~

Here the error in (4) is uniformly small compared with $X$ when $\rho$ is sufficiently small. Therefore $X/n\ll\Delta_j$ and $\rho\asymp s_j$ by (6)–(7). By (4) again,

~~~math
              d\ln(4n)\ll n j\Delta_j\,s_j^{1/3}/V_j
                             \ll\eta n s_j\ll\eta S .
~~~

This gives (5) upon fixing $\eta$ small enough. The theorem follows simultaneously for every $n,b$ in the stated range.

## What the bounds leave open

At the original prime size $b=n$, the length of the list is of order $1/\rho$. The ranks in its upper half therefore have a uniform positive rate, while rank one is still allowed to have rate comparable to $1/k$. The theorem does not bound $k$ independently of $n$.

One sufficient test now uses only the ordinary arithmetic mean of the reciprocals. For each original length $n$ choose a minimizing pair and compute $k$ from its ordinary count. A bounded value of

~~~math
                   \frac1k\sum_{q=1}^k\frac{n}{S_n(y^q)}
~~~

along an unbounded sequence of lengths would imply a positive gap. Indeed even the upper comparison $r_q\le q\rho$ forces this mean to be at least $(\ln k)/\ln2$ for $k\ge2$. If the gap vanished, for every $\epsilon>0$ a fixed nontorsion unit with log measure less than $\epsilon/2$ would reduce at some prime of every sufficiently large bit length with order at least that length, by the same prime estimate. The embedding boxes would give $\rho<\epsilon$ at all sufficiently large lengths. The upper bound in (2) shows the logarithmic scale of the reciprocal mean is attained on the stated bands. A bound independent of $k$ remains open.
