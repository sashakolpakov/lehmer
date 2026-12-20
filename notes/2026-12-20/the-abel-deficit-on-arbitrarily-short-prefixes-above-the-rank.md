# The Abel deficit on arbitrarily short prefixes above the rank

For $n$-bit primes $p$ and multipliers $x$ of order at least $n$, use the subset sums $A_s$ of just $1,x,\ldots,x^{s-1}$, $s\le n$. Set

~~~math
     L=\ln n,\qquad D=\frac{n\ln2}{L},\qquad
     W=n\ln L,\qquad T=s/D .
~~~

For any set of binary readings $A$ define its Abel deficit at this bit length by

~~~math
     E(A)=\ln p-(\ln W)\sum_{j\ge1}\frac jn e^{-j/n}
                               \ln\frac{|(j+1)A|}{|jA|}.
~~~

The cap scale remains $n$ as the list shortens. Write $h$ for the infimum of log Mahler measures of nontorsion algebraic units.

## The sharp limit and a positive estimate

For **every** sequence of lengths with $T\to\infty$, however slowly,

~~~math
               \boxed{\displaystyle
                 \lim_{n\to\infty}\min_{p,x}\frac{E(A_s)}s=h .}        \tag{1}
~~~

Moreover, for all sufficiently large $n$ and $T$,

~~~math
              \boxed{\displaystyle
                    E(A_s)\gg s\left(\frac{\ln T}{T}\right)^{3/4}.}   \tag{2}
~~~

Thus one may seek a fixed positive bound for $E(A_s)/s$ with just $s=\lceil D\ln\ln\ln\ln n\rceil$ positions, for example. In this range the leading terms of the subtraction are both asymptotic to $n\ln2$ on the minimizing inputs. An error of order $D\ln L$ would swamp the entire quantity to be estimated. At a [fixed number of positions per dimension](the-exact-abel-threshold-at-a-fixed-number-of-positions-per-dimension.md#the-formula), a different scale yields a threshold in terms of integer determinants.

## The upper bound on growth from one unbroken row

For an arbitrary list of at most $n$ nonzero residues let $M$ be the greatest-rank minimizing lattice at $t=L-10\ln L$, of codimension $r$. By the [support cost (9)](charging-the-original-binary-support-to-an-abel-average-without-logarithmic-loss.md#the-support-cost), $r\le 2D$ and

~~~math
                       E(A)\ge\ln\det M-o(D) .                       \tag{3}
~~~

Suppose a sublist of $w$ positions is a scalar multiple of $1,x,\ldots,x^{w-1}$ by a nonzero scalar. The intersection of $M$ with those coordinates has rank at least $w-r$. Its determinant is at most $\det M$ because the orthogonal projection onto the other coordinate positions is an integer lattice of determinant at least one in its span. More explicitly, extend a basis of the intersection to one of $M$. Project the remaining vectors off the intersection, then onto the other coordinate positions. The latter contraction preserves their independence.

Pad the intersection by zeros to a relation lattice of width $n$ on the powers. The [least slope inequality (4)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#an-ordinary-prime-field-estimate-with-no-totient-condition) gives

~~~math
                         E(A)\ge (w-r)_+h-o(D).                      \tag{4}
~~~

Here $h<(\ln2)/3$ by the [degree-ten example](../2026-12-18/one-reversible-pair-for-the-exact-binary-growth-threshold.md). Taking $w=s$ proves the lower limit in (1).

## The fourth-root bound on the short prefix

Suppose (2) fails, so we can take a sequence with $n,T\to\infty$ and

~~~math
                 E(A_s)=o(D T^{1/4}(\ln T)^{3/4}).
~~~

The negative part is $o(D)$ by (3). As $T\le L/\ln2$, this gives $E(A_s)=o(n)$. The [Abel upper estimate (3)](charging-the-original-binary-support-to-an-abel-average-without-logarithmic-loss.md#the-lattice-used-for-all-the-counts) and $rt\le\ln p$ imply $r\sim D$. In particular $M$ has positive codimension, and its cost is strictly below $\ln p$ by the tie convention.

Apply the [last equal widths construction (6)](one-coefficient-of-the-cayley-distance-polynomial-at-linear-radius.md#charging-the-degree-at-the-same-prime) through width $s$. It applies because $s>2\ln p/t$. We obtain a primitive integer polynomial $F$ of degree $J$, nonzero constant term, and $F(x)=0$ modulo $p$. At some width $w$ its first $N=w-J$ shifts generate the optimizer. Using $T_F(N)$ for their volume,

~~~math
       r\le J\le (\ln p)/t,\qquad s-w\le J,\qquad
             \ln T_F(N)+Jt\le\ln\det M+rt .
~~~

The degree and constant term follow as in the [dimension estimate (4)](a-strict-saving-before-the-matching-threshold.md#the-dimension-that-can-survive-to-a-large-scale). Thus $J\sim D$, $N\sim s$ and $\ln T_F(N)\le\ln\det M=o(s)$. Jensen and Parseval give $\ln M(F)=o(1)$, so $F$ is monic up to sign with unit constant term. An irreducible factor $P$ vanishing at $x$ must be nontorsion by the cycle bound in the same construction, since a cyclotomic factor there costs at least $N(\ln2)/3$.

Write $d=\deg P$, $H=\ln M(P)$. Testing the shifts of $P$ at width $w$ as in [estimate (5)](a-strict-saving-before-the-matching-threshold.md#the-dimension-that-can-survive-to-a-large-scale) gives $d\ge J(t-H)/(t+\tfrac12\ln w)\gg D$ since $w\le n$. The [degree-uniform determinant bound (2)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) at this actual width now gives

~~~math
           J+\ln\det M\ge J+\ln T_F(N)
                      \gg D T^{1/4}(\ln T)^{3/4},
~~~

contradicting (3). This proves (2).

## Realizing the deficit with a fixed unit

We allow a slightly more general list to handle broken transitions at the same time. Let it be a concatenation of $b$ rows, each the initial powers of the same multiplier, starting with $1$, with longest row $s$. Assume

~~~math
                     s/D\to\infty,\qquad \ln b=o(s/D).
~~~

For the prefix alone take $b=1$. We claim that for any sufficiently small $\varepsilon>0$ there are inputs at every sufficiently large bit length with

~~~math
                     E(A)\le (h+4\varepsilon)s.                       \tag{5}
~~~

Fix a nontorsion unit $\beta$ of degree $d$ and log measure $H<h+\varepsilon$ for which all radical degrees are available, as in the [primitive unit argument](many-multipliers-attaining-the-doubling-bound.md#a-unit-with-all-radical-degrees). Thus for every positive integer $q$, $\alpha^q=\beta$ gives degree $dq$. Put

~~~math
      B=\lceil n(\ln L+3\ln\ln L)\rceil .
~~~

Use all positive integers $q$ in the interval

~~~math
      n\ln2-(H+2\varepsilon)s
                   \le dq\ln B\le n\ln2-(H+\varepsilon)s .            \tag{6}
~~~

Its length is $Y=\varepsilon s/(d\ln B)\gg_{\beta,\varepsilon} n/L^2$ and $q\asymp_{\beta,\varepsilon}D$. The differences of digit readings at caps through $B$ are ordinary length-$`s`$ signed words of cap $bB$. Separating the exponents modulo $q$, the [embedding count in (10)](the-largest-doubling-of-repeated-ordinary-subset-sums.md#attaining-the-bound-with-growing-degree) bounds the logarithm of their number by

~~~math
       sH+dq\ln B+O_\beta(q(\ln b+\ln(2+s/q)))
                           \le n\ln2-\varepsilon s/2 .
~~~

Indeed $q\ln(2+s/q)=o(s)$ and $q\ln b=o(s)$. Any nonzero such word at $\alpha$ has integral norm of log absolute value at most $sH+dq\ln(bBs)=O_\beta(n)$. Excluding prime divisors of these norms for every $q$ in (6) removes $o(2^n/n)$ primes since $s\gg n/L$.

We explain how to select a radical degree even though (6) may have vanishing relative width. As in the [splitting-prime argument before (3)](many-multipliers-attaining-the-doubling-bound.md#a-supply-of-odd-factors-independent-of-the-number-of-layers) use a fixed splitting field there, say with parameter one. For a sufficiently large fixed $Z$, a positive proportion of primes in the bit interval admit a reduction $y$ of $\beta$ of order greater than $p^{1/3}$ and satisfy

~~~math
             \sum_{\ell>Z,\ \ell\mid p-1,\ \ell\ {\rm prime}}1/\ell
                         \le 3/Z,\qquad
             \rho_Z=\prod_{\ell\le Z,\ \ell\ {\rm prime}}(1-1/\ell)>6/Z.
~~~

We may impose also that $p-1$ has at most $\sqrt n$ distinct prime factors. Indeed with $\omega(l)$ the number of distinct prime factors, $\sum_{l\le 2^n}2^{\omega(l)}\le 2^n(1+n\ln2)$ by counting divisors, so the exceptions cost $o(2^n/n)$. The number of candidates avoiding the small primes is $\rho_ZY+O_Z(1)$ by inclusion and exclusion. Divisors $\ell>Z$ of $p-1$ that are prime exclude at most $3Y/Z+\sqrt n$ candidates, by counting multiples **in the interval**. Since $\sqrt n=o(Y)$, there is a $q$ coprime to $p-1$. Take $x^q=y$. This has order greater than $p^{1/3}$, and by the norm exclusions all digit counts agree through cap $B$.

The additive group of algebraic readings of the concatenated list has free rank $dq$ since the longest row alone contains a power basis eventually. The [free rank dilation bound (11)](the-largest-doubling-of-repeated-ordinary-subset-sums.md#attaining-the-bound-with-growing-degree) gives $g_j\ge dq/(j+2)$ for $1\le j<B$. Hence the Abel average is at least

~~~math
        dq\left(1-O\left(e^{-B/n}+\frac{\ln B}{n}\right)\right)
                                       =dq-o(D/L).
~~~

Now $\ln B-\ln W=o(1)$, so (6) proves (5). With (4) this proves (1).

## An exact cost for breaking the recurrence

Allow $n$ nonzero entries whose successive ratios equal $x$ except at at most $b-1$ sites. Thus there are at most $b$ consecutive rows, each an arbitrary nonzero scalar times an initial list of powers of $x$. Repetitions are permitted. If $b\ge1$ is an integer with $b\ln(2b)=o(\ln n)$, then

~~~math
             \boxed{\displaystyle
                  \lim_{n\to\infty}\frac b n
                                \min_{p,x,\ {\rm lists}} E(A)=h .}    \tag{7}
~~~

Indeed one row has length at least $s=\lceil n/b\rceil$, so (4) gives the lower limit since $bD=o(n)$. Use rows of lengths differing by at most one in (5) for the other direction. This identifies the factor $1/b$ even when the number of allowed breaks tends to infinity within the stated range.

For a **fixed** $b$ we can also settle which lower bound on the [random return probability](the-mean-of-one-randomly-enlarged-digit-box.md#one-return-probability) follows from uniform growth. Let $I$ be a uniform mask of size $\lfloor n/2\rfloor$. Put $R_I=|nA+nA_I|/|nA|$. Uniformly on all such lists,

~~~math
       \frac L n\ln\mathbb E R_I\le
                  \left(\ln2-\frac h b\right)\ln(3/2)+o(1).          \tag{8}
~~~

To check this, the slicing argument for (4) gives $\ln\det M\ge h(n/b-r)$, whence $r(t-h)\le\ln p-hn/b$. Apply the [concavity and projection argument (3)](the-mean-of-one-randomly-enlarged-digit-box.md#upper-bound-by-concavity-in-each-digit-cap) with this $r$, using the sharper count comparison (3) from the support cost note at $n$ and $\lceil3n/2\rceil$. Conditioning costs at most a factor $n+1$. This proves (8). Thus if $h>0$, Jensen gives a fixed saving in the lower bound on $\mathbb E(1/R_I)$ for each bounded number of breaks. Conversely the original powers belong to this class, so a fixed saving implies $h>0$. For any diverging allowance of breaks, [a construction with distinct entries](a-return-obstruction-with-few-broken-transitions.md#statement) rules out a fixed saving, even with extra conditions on short relations.

The unsolved step in (1) and (7) is to bound the indicated normalized deficit away from zero along even one admissible sequence of lengths or break counts.
