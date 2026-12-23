# How many denominators can occur in one binary sumset

## Dilates drawn from a translate

For an $n$-bit prime $p$ and an element $x$ of order at least $n$ modulo $p$, use the notation of the [simultaneous height bound (1)–(3)](simultaneous-height-bounds-for-modular-dilates-at-the-original-bit-length.md#one-field-for-every-small-dilate),

~~~math
 \begin{aligned}
     A&=\sum_{i=0}^{n-1}\{0,x^i\},\qquad S=\ln|A|,\qquad s=S/n,\qquad
             \ell=\ln(1/s),
     \\ g(y)&=\ln|A+yA|-S,\qquad Z=S-g(x^n),\qquad E=C Z/\ell,
     \\ Y&=\{y\in\mathbb F_p^\times:g(y)+E\lt S\}.
 \end{aligned}
~~~

Use sufficiently small $s$ and the same sufficiently large absolute $C$ as there. Write $K=\mathbb Q(\alpha)$ for the common field, $d=[K:\mathbb Q]$ and $`\beta_y`$ for the lift of $y\in Y$. Let $\mathfrak b(\beta)$ be the denominator ideal in the maximal order, the product of prime ideals with exponents $`\max(0,-v_{\mathfrak p}(\beta))`$. For $`z\in\mathbb F_p`$ and $`w\in\mathbb F_p^\times`$ put

~~~math
                    B=z+w(A-A),\qquad
         M(y)=\max_c\#\{(a,b)\in A^2:a+yb=c\}.
~~~

**Theorem.** Uniformly in the translate and the scale,

~~~math
      \boxed{\displaystyle
       \ln\big(1+\#\{\mathfrak b(\beta_y):y\in B\cap Y\}\big)
                           \ll s^{1/3}S.}                            \tag{1}
~~~

Consequently, for all $0\le u\le S$,

~~~math
 \boxed{\begin{aligned}
  \ln\big(1+\#\{y\in B:g(y)\le u\}\big)
       &\le u+O(E+s^{1/3}S),
             \\ \sum_{y\in B} M(y)&\le\exp\big(S+O(E+s^{1/3}S)\big).
 \end{aligned}}                                                     \tag{2}
~~~

Here $g(0)=0$. This includes sampling slopes in $A$ itself. For **any invertible projective transformation** $\psi$ over $`\mathbb F_p`$, [both bounds in (2)](#arbitrary-projective-families) hold on $B=\psi(A-A)$, omitting the pole, with $s^{1/3}S$ replaced by $s^{1/6}S$.

With no restriction to $B$, projective packing gives the upper bound $2u+O(E)$ on the first log count for $`u<S-E`$, by [the height count (5)](../2026-12-22/all-dilates-of-two-large-subsets-at-the-same-prime.md#heights-and-two-packing-estimates). The factor of two disappears inside $B$ because many different denominator ideals would force many different sums. We also obtain a bound on [all nonzero product fibers](#multiplying-the-lifted-directions) of directions in $B\cap Y$.

## Denominators of a finite set in a number field

We first give an estimate using just one iterated sumset. Use $tU$ for the sum of $t$ copies of a set $U$. Suppose $K$ has degree $d\ge2$ and at most $`C_0 d`$ prime ideals of norm at most $\sqrt d$. For a nonempty finite $U\subset K^\times$ assume

~~~math
                \ln N\mathfrak b(\beta)\le L\qquad(\beta\in U).
~~~

For every integer $t\ge2$, with $m$ the number of distinct denominator ideals in $U$,

~~~math
  \boxed{\displaystyle
     \ln m\le \frac{2}{t}\ln|tU|
            +O_{C_0}\left(d\ln(2+L/d)+\frac{L\ln t}{\ln d}\right).}   \tag{3}
~~~

Keep just one representative of each denominator ideal. We count ordered $t$-tuples of these representatives with one fixed sum $c$. The denominator of zero is the unit ideal. Fix an ordering of the prime ideals occurring in the denominators.

First record all valuations of the denominator at primes of norm at most $\sqrt d$, separately for each position. They are nonnegative integers of total at most $L/\ln2$ per position. Counting by stars and bars costs $`O_{C_0}(td\ln(2+L/d))`$ in logarithms. Each position has at most $a=\lfloor 2L/\ln d\rfloor$ occurrences of the other primes, with multiplicities. If $a=0$ there is no further cost.

Call a large prime **visible** if it divides $\mathfrak b(c)$. There are at most $ta$ of these since the denominator of a sum divides the least common multiple of the denominators. At each position record the subset of visible primes present there. There are at most $`\sum_{i=0}^a\binom{ta}{i}\le(et)^a`$ choices per position. List the other large primes present at the position in increasing order, without repetition for now. Each such prime occurs in at least two different positions. Indeed a unique summand of negative valuation, all others integral at that prime, would give a sum of negative valuation.

For each of these remaining primes, link the positions containing it in a cycle in increasing order, closing from last to first. At each occurrence record the preceding and following position numbers. This records two opposite directed edges when the prime occurs in exactly two positions. Record the lengths of the lists and all positive exponents, both on visible primes in sorted order and on the other primes in their own sorted order. The exponents at one position sum to at most $a$ and can be recorded in unary. All these data, including the visible subsets, cost $O(ta\ln t)$ in logarithms. The identities of the primes on the cycles are still unknown.

Fix the recorded data. For each ordered pair $i\ne j$ let $`X_{ij}`$ be the sorted list of primes on the directed edge $i\to j$. All lists incident at position $i$ can be read from the denominator there and the recorded data, by filtering its ordered prime list using the predecessor and successor labels. In particular their joint range has size at most $m$. Conversely the full array of edge lists and the data determine all the denominators, hence the tuple.

Choose a tuple uniformly among those with this sum and these data. For each position take the Shannon entropy of all its incident edge lists. The sum of these entropies is at least twice the entropy of the full array. Indeed in a fixed ordering of the edges, the chain rule conditions each list only on preceding incident lists. Conditioning instead on all preceding lists can only reduce entropy, and each edge appears twice. This is Shearer's inequality. Thus there are at most $m^{t/2}$ tuples for the fixed data. Summing over the data and then over possible sums gives

~~~math
       m^t\le |tU|\,m^{t/2}\exp\left(
        O_{C_0}\left(td\ln(2+L/d)+ta\ln t\right)\right),
~~~

proving (3). This bound allows cancellations at arbitrarily many primes of the individual denominators.

## Returning to the prime

The simultaneous lift has $`H_K(\alpha)\le s`$ with $\alpha$ a nontorsion unit, and $`H_K(\beta_y)\le g(y)+E<S`$ for $y\in Y$. The field height is the absolute logarithmic height multiplied by $d$. In particular

~~~math
 H_K(\beta)=\ln N\mathfrak b(\beta)
              +\sum_{\sigma:K\hookrightarrow\mathbb C}
                            \ln\max(1,|\sigma\beta|).
~~~

The [small-prime estimate (2)](../2026-12-16/products-after-arbitrary-translations-of-ordinary-binary-sums.md#small-prime-ideals-in-the-field-generated-by-a-unit) gives the hypothesis of (3) with an absolute $`C_0`$. The degree estimate of the simultaneous lift and the [degree-height bound (3)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md#a-determinant-estimate-with-variable-width) give

~~~math
     d\ll s^{1/3} Z/\ell,\qquad \ln d\gg s^{-1/3}\ell .
~~~

For the second inequality the cited bound gives $s\gg(\ln\ln d/\ln d)^3$ as $d\to\infty$, so first $\ln d\gg s^{-1/3}$ and then $\ln\ln d\gg\ell$. Bounded degrees are excluded for small $s$ since bounded degree and bounded measure give only finitely many monic integral polynomials. Since $Z\le S$ and $d\ln(2+S/d)$ increases with $d$, we get

~~~math
            d\ln(2+S/d)+S\ell/\ln d\ll s^{1/3} S.                   \tag{4}
~~~

Take $t=\lfloor s^{-1/2}\rfloor$ and $`U=\{\beta_y:y\in B\cap Y\}`$. If this set is empty then (1) holds. Otherwise the [height test (10)](simultaneous-height-bounds-for-modular-dilates-at-the-original-bit-length.md#lifting-equations-among-the-multipliers) gives $`|tU|=|t(B\cap Y)|`$ since $`2tS+d\ln(2t)<\ln p`$. The sumset $tB$ is a translate of $w(tA-tA)$. Writing each coefficient from zero through $t$ in base two gives $`|tA|\le |A|^{1+\lfloor\log_2 t\rfloor}`$. Consequently

~~~math
        \frac1t\ln |tU|\ll \sqrt s\,\ell S\ll s^{1/3} S .
~~~

Applying (3) with $L=S$ and using (4) proves (1).

We record a counting observation for each prescribed denominator ideal $\mathfrak b$. At height at most $v\le S$, record the $d$ integers $`\lceil\ln\max(1,|\sigma\beta|)\rceil`$. Their sum is at most $v-\ln N\mathfrak b+d$, so the number of records is at most $\exp(O(d\ln(2+S/d)))$ by stars and bars. With a fixed record all candidates lie in the fractional ideal $\mathfrak b^{-1}$ and in a box with the recorded log radii. By [ideal packing (4)](../2026-12-22/all-dilates-of-two-large-subsets-at-the-same-prime.md#heights-and-two-packing-estimates) there are at most $\exp(v+O(d))$ candidates in this box. Indeed the product of the absolute values of any nonzero difference is at least $1/N\mathfrak b$, so after division by the radii the points have maximum-norm separation at least $\exp(-v/d-1)$. Pack disjoint balls of half that radius in real dimension $d$.

When $`u<S-E`$, apply this with $v=u+E$ and sum over the denominators from (1). Since reduction recovers $y$, adjoining zero proves the first line of (2) in this range.

For larger $u$ and for the second line we need only

~~~math
                \ln |j(A-A)|=\ln |(2j)A|\le S+O(E\ln(2j))\quad(j\ge1).                         \tag{5}
~~~

The equality follows by central symmetry. For the inequality apply the [common metric formula (1)](one-metric-for-all-alphabets-and-all-images.md#a-minimum-of-affine-functions) as in the [scalar modular comparison](the-weighted-cost-of-two-modular-readings.md#applying-the-formula-for-all-images). The ordinary optimizer in the modular kernel is an ordinary optimizer in the smaller kernel of multiples of its gcd $G$. Its codimension $k$ and the excess for binary remainders modulo $G$ are $O(Z/\ell)$ and $O(Z)$ respectively, so the common metric error is $O(Z/\ell)$ for every digit bound. In the modular image take the same trial lattice as for binary words. Passing to digits from zero through $2j$ adds at most $k\ln(2j)$ to its cost, proving (5).

Thus $`|B|\le\exp(S+O(E))`$, giving the remaining case of the first bound. For each $y$ add a largest fiber of $(a,b)\mapsto a+yb$ on $A^2$ to a set of one representative per output. These sums are distinct since applying the map recovers the second output up to a fixed translation. Hence

~~~math
                M(y)|A+yA|\le |2A|^2,\qquad
                M(y)\le \exp(S-g(y)+O(E)).
~~~

Group $y\in B$ by the integer part of $g(y)$ and apply the first bound of (2) at the upper end of each interval, capped at $S$. The logarithmic cost of summing the intervals is $O(\ln(2+S))\ll s^{1/3}S$ by (4), since $d\ge1$. This proves (2).

## Multiplying the lifted directions

There is an absolute $`c_0>0`$ such that for $`1\le r\le c_0/s`$, arbitrary sets $`B_i=z_i+w_i(A-A)`$ as above, and $`a\in\mathbb F_p^\times`$,

~~~math
 \boxed{\displaystyle
  \#\{(y_i)\in\prod_{i=1}^r(B_i\cap Y):\prod_{i=1}^r y_i=a\}
               \le\exp(O(r s^{1/3} S)).}                              \tag{6}
~~~

Indeed [the height test (10)](simultaneous-height-bounds-for-modular-dilates-at-the-original-bit-length.md#lifting-equations-among-the-multipliers) shows that every tuple in a nonempty fiber has the same product $`\gamma=\prod_i\beta_{y_i}`$ in $K$. Fix all denominator ideals $`\mathfrak b_i`$ at a logarithmic cost $O(r s^{1/3} S)$ by (1). The integral numerator ideals $`\mathfrak a_i=(\beta_{y_i})\mathfrak b_i`$ have norms at most $e^S$ by the field height bound applied to the inverses. Their product is the fixed ideal $`(\gamma)\prod_i\mathfrak b_i`$. The small-prime valuations in each numerator cost $O(d\ln(2+S/d))$ in logarithms as in (3). For the other primes there are at most $2rS/\ln d$ occurrences in the fixed ideal, each assignable to one of $r$ positions. By (4) this costs $O(r s^{1/3}S)$ in all.

With both ideals fixed at one position, record the integer parts of the log absolute values at all embeddings. Since both the element and its inverse have height at most $S$, the sum of the absolute values of the recorded integers is at most $2S+d$. The log number of records is again $O(d\ln(2+S/d))$, allowing for signs. Within one record, divide each candidate by one of them. The ratios are units of absolute value at most $e$ at every embedding. Distinct ratios have maximum-norm distance at least one by the nonzero integral norm of their difference. Packing gives at most $(1+2e)^d$ candidates. Multiplying the bounds proves (6).

The restriction to $Y$ in (6) is essential to this argument. The proof supplies no lift of bounded height for an arbitrary element of $`B_i`$.

## Arbitrary projective families

Let $\psi$ be any invertible projective transformation over $`\mathbb F_p`$. For $B=\psi(A-A)$ omit a pole if present. We claim, uniformly for $0\le u\le S$,

~~~math
 \boxed{\begin{aligned}
  \ln\big(1+\#\{y\in B:g(y)\le u\}\big)
       &\le u+O(E+s^{1/6}S),
             \\ \sum_{y\in B} M(y)&\le\exp\big(S+O(E+s^{1/6}S)\big).
 \end{aligned}}                                                       \tag{7}
~~~

The affine case follows from (2). Otherwise write
$\psi^{-1}(y)=a+b/(y-\eta)$ with $b\ne0$. Take $t=\lfloor s^{-1/6}\rfloor$ and $V=B\cap Y$. Then $\eta\notin B$. With $`R=\{1/(y-\eta):y\in V\}`$ we have $`\ln|tR|\ll S`$ for nonempty $V$, since $R\subseteq b^{-1}(A-A-a)$ and (5) applies.

If all sums of $t$ elements of $R$ are distinct up to order, then $`|V|^t\le t!\,|tR|`$, so $`\ln(1+|V|)\ll S/t`$ by (4). This suffices for the first line of (7) when $`u<S-E`$. Empty $V$ is immediate. We may therefore use a nontrivial sum relation

~~~math
              \sum_{i=1}^m\frac{c_i}{y_i-\eta}=0,\qquad
      y_i\in V\text{ distinct},\quad 0\ne c_i\in\mathbb Z,\quad
              \sum_i|c_i|\le2t .
~~~

### Lifting the pole

Use the common place for all the lifts $`\beta_y`$. Form

~~~math
        F(X)=\sum_{i=1}^m c_i\prod_{j\ne i}(\beta_{y_j}-X).
~~~

Its reduction at that place has root $\eta$ and is nonzero by evaluation at $`y_1`$, since $`2t<p`$. There is a root $\theta$ of $F$ reducing to $\eta$ at an extension of the place. Indeed, extend the valuation to an algebraic closure and normalize each linear factor so its two coefficients are integral and at least one is a unit there. The product of these reductions is nonzero, so the remaining scalar is a unit since $F$ has integral coefficients there with nonzero reduction. Some reduced factor has finite root $\eta$, as required.

Put $L'=K(\theta)$, $D=[L':\mathbb Q]$. Then

~~~math
               D\le 2td,\qquad H_{L'}(\theta)\ll tS.                  \tag{8}
~~~

For the height, use absolute values on $K$ extending the usual ones on $\mathbb Q$, summed in logarithms with local degree weights. At a place $v$ put $`C_v`$ equal to the coefficient maximum of $F$ at finite places and the coefficient one-norm at infinite places. With $`a_F`$ the leading coefficient we have

~~~math
  \ln |a_F|_v+\sum_{F(\lambda)=0}\ln\max(1,|\lambda|_v)\le \ln C_v
~~~

counting roots with multiplicity in an algebraic closure of the completion. At finite places equality follows from multiplicativity of the coefficient maximum by the same normalization of factors. At infinite places this is Jensen's formula and the triangle inequality on the circle. Retain the roots of the minimal polynomial of $\theta$ over $K$ in the sum. With the local degree weights their contribution is $`H_{L'}(\theta)`$ after summing over places, since the local embeddings above each place count the corresponding local degrees. The leading coefficient cancels by the product formula. At finite places $`C_v\le\prod_j\max(1,|\beta_{y_j}|_v)`$, and at infinite places the same bound holds with an additional factor $`2t\,2^{m-1}`$. Hence

~~~math
       H_{L'}(\theta)\le d\ln(2t\,2^{m-1})+\sum_j H_K(\beta_{y_j})
                           \ll tS .
~~~

### Counting after the change of coordinates

Put $`\gamma_y=1/(\beta_y-\theta)`$ for $y\in V$. These values are defined at the selected place and reduce to the corresponding members of $R$. Their field heights in $L'$ are $O(tS)$ by (8), since $`H_{L'}(\beta_y)=[L':K]H_K(\beta_y)`$. Consequently all $t$-fold sum identities on $R$ lift to these values. Indeed the difference of the two sums has height at most $`O(t^2S)+D\ln(2t)<\ln p`$, while any nonzero difference reducing to zero has height at least $\ln p$. Thus $`\ln|t\{\gamma_y:y\in V\}|\ll S`$.

Use (3) in $L'$ with the same cutoff $\sqrt d$ as in $K$. There are $O(td)$ primes below this cutoff since each prime in $K$ has at most $2t$ primes above it, and the norm cannot decrease. With denominator log norm at most $O(tS)$, the small-prime cost per position is $O(td\ln(2+S/d))$ by stars and bars. The large-prime cost is $O(tS\ln t/\ln d)$ per position by counting occurrences as before. We obtain

~~~math
 \ln\#\{\mathfrak b(\gamma_y):y\in V\}
    \ll S/t+td\ln(2+S/d)+tS\ln t/\ln d\ll s^{1/6}S                    \tag{9}
~~~

by (4). These are the numerator ideals of $`\beta_y-\theta`$ in $L'$.

Suppose $`g(y)\le u<S-E`$ and $y\ne0$. Choose the denominator ideal of $`\beta_y`$ in $K$, of norm at most $\exp(u+E)$. At $v=1+s^{1/3}$ the number of possibilities is at most

~~~math
    e^{v(u+E)}\prod_{\mathfrak p\subset\mathcal O_K}
               (1-(N\mathfrak p)^{-v})^{-1}
       \le e^{v(u+E)}(1+s^{-1/3})^d
       \le \exp(u+E+O(s^{1/3}S)).
~~~

The product runs over nonzero prime ideals. The first displayed inequality uses at most $d$ primes over each rational prime and the integral bound on the ordinary zeta series. In $L'$ the denominator ideal of $`\beta_y-\theta`$ divides the product of this chosen ideal extended to $L'$ and the denominator ideal of $\theta$. This product has log norm $O(tS)$ by (8). Its divisors cost $O(s^{1/6}S)$ in logarithms, by the same small-prime count as in (9) and at most $O(tS/\ln d)$ other prime factors with multiplicity.

Thus both ideals of $`\beta_y-\theta`$ are specified. The archimedean record and unit packing from (6), now with height $O(tS)$ and at most $2td$ embeddings, cost only $O(td\ln(2+S/d))$. Each resulting value determines $y$. This proves the first bound in (7) for $`u<S-E`$, allowing zero separately. For $u\ge S-E$ use $`|B|\le|A-A|`$. The same fiber estimate and summation as for (2) prove the second bound.
