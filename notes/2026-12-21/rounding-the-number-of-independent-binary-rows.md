# Rounding the number of independent binary rows

## An integer from two ordinary counts

Let $Q$ be **prime**, $2\le Q\le \exp(\sqrt m)$, let $p$ be a prime of bit length $2Qm$ and let $`\mathop{\mathrm{ord}}_p(x)>\sqrt p`$. Define

~~~math
  B_j=\left\{\sum_{a=0}^{j-1} b_a x^{Qa}:b_a\in\{0,1\}\right\},
  \qquad A_j(I)=\sum_{i\in I}x^i B_j,
  \qquad I\subseteq\{0,\ldots,Q-1\}.
~~~

Write $`A_j`$ for the sum using all rows and $`A_j(\varnothing)=\{0\}`$. The sole count hypothesis is

~~~math
                 t=\lfloor\sqrt m\rfloor,\qquad |B_t|\le2^{t/150}.    \tag{1}
~~~

Call rows independent at length $j$ when the map from the product of their copies of $`B_j`$ to $`A_j(I)`$ is injective. This is equality $`|A_j(I)|=|B_j|^{|I|}`$.

**Theorem.** For all sufficiently large $m$ put

~~~math
                    e=\mathop{\mathrm{round}}
                     \left(\frac{\ln|A_m|}{\ln|B_m|}\right).
~~~

Then $e=Q$ or $e$ is a positive divisor of $Q-1$. Simultaneously for **all** subsets $I$ and $\lceil m^{3/4}\rceil\le j\le m$ we have

~~~math
 \boxed{\begin{aligned}
  0&\le\frac{\ln|A_j(I)|}{\ln|B_j|}-\min(e,|I|)
                    \ll m^{-1/4}(\ln m)^7,
  \\ |A_j(I)|=|B_j|^{|I|}
                      &\quad\Longleftrightarrow\quad |I|\le e.
 \end{aligned}}                                                      \tag{2}
~~~

If $e=Q$ the equality holds even at every $1\le j\le m$. Also

~~~math
       \boxed{\displaystyle
       e\lt Q\quad\Longrightarrow\quad
       Q\le\left(\frac{2\ln2}{675}+o(1)\right)
                          \left(\frac{\ln t}{\ln\ln t}\right)^3.}     \tag{3}
~~~

Thus above this threshold the log count on all rows is **exactly** the sum of the separate log counts. Below the threshold the first collision could require many rows. The [two-row subgroup](the-subgroup-of-colliding-binary-rows-and-an-abel-test.md#the-exact-subgroup) alone detects only $e=1$ at a prime stride.

The remaining question has an exact formulation. **Is there one fixed prime $Q$ for which $e=Q$ for every sufficiently large $m$ and every input satisfying (1)?** Equivalently one can ask for the strict lower bound

~~~math
                 |A_m|>|B_m|^{Q-1/2}.                               \tag{4}
~~~

Either assertion is equivalent to uniform exponential growth of ordinary binary subset sums. The proof below also allows the upper order restriction $`\mathop{\mathrm{ord}}_p(x)\le(p-1)/2`$ and removal of a vanishing proportion of primes at every bit length.

## A common field and exact reduction for the full word

By [the prefix argument (5)–(6)](the-subgroup-of-colliding-binary-rows-and-an-abel-test.md#a-small-measure-from-the-prefix) there is a nontorsion unit $\beta$ of degree $`d<t`$, reducing to $x^Q$ at a chosen prime of $F=\mathbb Q(\beta)$, such that with $H=\ln M(\beta)$,

~~~math
        (\ln\ln t/\ln t)^3\ll H\le(\ln2)/150,\qquad
                    \ln|B_j|\ge jH\quad(1\le j\le m).                \tag{5}
~~~

Extend the chosen prime to the splitting field of $Z^Q-\beta$. Its roots are units. Their reductions give all roots of $Z^Q-x^Q$, since the linear factorization reduces and $p>Q$. Choose a root $\alpha$ reducing to $x$ and put $E=\mathbb Q(\alpha)$, $r=[E:F]$. Thus

~~~math
                   [E:\mathbb Q]=rd,\qquad
                   \ln M(\alpha)=(r/Q)H.                            \tag{6}
~~~

Indeed each embedding of $F$ has $r$ extensions and $`|\sigma\alpha|^Q=|\sigma\beta|`$.

For any difference $g$ of binary words on the full $Qm$ positions with $g(\alpha)\ne0$, we have

~~~math
      \ln|N_{E/\mathbb Q}(g(\alpha))|
                \le rmH+rd\ln(Qm)<\ln p .
~~~

Indeed $r\le Q$, $`d<t`$ and $d\ln(Qm)\le m+o(m)$, so the right side before the strict inequality is at most $(1+(\ln 2)/150+o(1))Qm$ by (5). Hence the nonzero norm cannot vanish modulo $p$. This identifies the full partition and every subword partition with their versions in $E$. We may count in characteristic zero throughout.

## Each row subset has its expected dimension

We claim that every $I$ has

~~~math
       \dim_F\mathop{\mathrm{span}}_F\{\alpha^i:i\in I\}
                              =\min(r,|I|).                           \tag{7}
~~~

For $r=Q$ this is the power basis. If $`r<Q`$, write $`u=N_{E/F}(\alpha)`$. Then $u^Q=\beta^r$. As $Q$ is prime, take integers $a,b$ with $ar+bQ=1$. The unit $\gamma=u^a\beta^b\in F$ satisfies $\gamma^Q=\beta$ and generates $F$. Consequently

~~~math
              \alpha=\gamma\zeta,\qquad \zeta^Q=1,\qquad
                   Q\ln M(\gamma)=H .                               \tag{8}
~~~

If $\zeta=1$ then $r=1$. Otherwise $E=F(\zeta)$ is a splitting field over $F$ with Galois group embedded in $(\mathbb Z/Q\mathbb Z)^\times$, so $r\mid Q-1$.

To verify (7) in the latter case take the $r$ embeddings over $F$. After dividing column $i$ by $\gamma^i$, the columns of the matrix of conjugates are columns of the prime Fourier matrix restricted to $r$ distinct rows. Every square minor of that Fourier matrix is nonzero. Here is the determinant argument. For distinct exponents $`0\le i_1<\cdots<i_s<Q`$, the polynomial

~~~math
          \frac{\det(X_a^{i_b})_{a,b=1}^s}
                    {\prod_{a\lt b}(X_b-X_a)}
~~~

has integer coefficients by alternation and divisibility by each linear factor. Its value at $`X_1=\cdots=X_s=1`$ is

~~~math
                  \det\left(\binom{i_b}{a-1}\right)_{a,b=1}^s
                        =\prod_{a\lt b}\frac{i_b-i_a}{b-a}.
~~~

Expand at one to obtain the lowest alternating term, then use the leading coefficients of the binomial polynomials. This integer is nonzero modulo $Q$. Substituting distinct $Q$-th roots for the $`X_a`$ leaves a nonzero value, since all roots become one modulo $(1-\zeta)$ in $\mathbb Z[\zeta]$, with quotient $`\mathbb F_Q`$ by the cyclotomic polynomial at one. The Vandermonde denominator is nonzero as well. Thus any at most $r$ chosen columns are independent over the field of the conjugates, proving (7).

## Recovering the dimension by counting

If $`r<Q`$, (8) gives $Q\ln M(\gamma)\le(\ln2)/150$. Along any sequence with $Q\to\infty$ this forces $\ln M(\gamma)\to0$. Since $`\deg\gamma=d<t`$, the [degree bound (3)](the-second-term-in-the-fourth-root-bound.md) gives

~~~math
        \ln M(\gamma)\ge(9/4-o(1))(\ln\ln t/\ln t)^3.
~~~

This proves the bound on $Q$ in (3) whenever $`r<Q`$. Bounded $Q$ satisfies it automatically.

For $`|I|\le r`$, all the sums from the different rows are independent by (7), since each coefficient belongs to $F$. For $`|I|\ge r`$, fixing other rows to zero gives $`|A_j(I)|\ge |B_j|^r`$. Conversely the [norm packing estimate](the-subgroup-of-colliding-binary-rows-and-an-abel-test.md#the-exact-subgroup) in $E$ gives

~~~math
                  \ln |A_j(I)|\le rjH+rd\ln(8Qj).
~~~

Indeed at an embedding above $\sigma$ each of the at most $Qj$ contributing powers has modulus at most $`\max(1,|\sigma\beta|)^j`$. Thus for $`|I|>r`$ the excess of the log ratio over $r$ is at most

~~~math
                \frac{rd\ln(8Qj)}{jH}
                  \ll m^{-1/4}(\ln m)^7
                       \qquad(j\ge m^{3/4})
~~~

by (5) and $`r<Q\ll(\ln t)^3`$ in this case. This is less than $1/2$ eventually. Taking all rows at $m$ yields $e=r$. For $`|I|>r`$ it gives strict inequality against the product. This proves (2) and (3), including the assertion about all lengths in the power basis case.

## A single Abel evaluation also gives the integer

Set $z=1-m^{-3/4}$. For all large $m$ we also have

~~~math
    \boxed{\displaystyle
      \mathop{\mathrm{round}}\left(\frac{1-z}{1-z^m}
                \sum_{j=1}^m z^{j-1}\frac{\ln|A_j(I)|}{\ln|B_j|}\right)
                          =\min(e,|I|).}                              \tag{9}
~~~

For $`|I|\le e`$ there is equality before rounding. For $`|I|>e`$ sum the bound $rd\ln(8Qj)/(jH)$ from the preceding proof, valid even for $j=1$. Its normalized weighted sum is $O(m^{-1/4}(\ln m)^8)$ by $`\sum_{j\le m}1/j\le1+\ln m`$. This proves (9).

In particular if the quantity before rounding exceeds $Q-1/2$ for the complete set of rows, then $`|A_j|=|B_j|^Q`$ at **every** length $1\le j\le m$. An average determines exact equalities through the shared integer $e$.

## What would force the full product

If the infimum $h$ of the positive log measures of algebraic units is positive, take a fixed prime $Q>(\ln2)/(150h)$. Equation (8) and (5) exclude $`e<Q`$ at every eligible input for all sufficiently large lengths. Conversely, if $h=0$, the [least degree construction and reductions](the-subgroup-of-colliding-binary-rows-and-an-abel-test.md#why-a-fixed-stride-suffices) give, for **each** fixed prime $Q$, at every sufficiently large $m$, a positive proportion of primes with inputs satisfying (1) and a collision of the first two rows. This forces $e=1$ by (2). The same construction works with the smaller order range.

By the [binary growth equivalence](abel-averages-of-four-dilates-in-prime-cycles.md#one-family-attaining-all-the-coefficients) this proves the claim for (4). In fact, excluding just the value **one** at one fixed prime stride also suffices. The present bound (3) still grows with $m$, so it leaves the fixed-stride question open.
