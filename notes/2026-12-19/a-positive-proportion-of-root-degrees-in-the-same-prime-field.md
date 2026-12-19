# A positive proportion of root degrees in the same prime field

Failure of uniform growth would give a family of multipliers linked by exact power equations. The [whole match test](the-entire-match-series-in-one-prime-field.md#a-finite-test-for-the-infinite-sum) would hold throughout the family. The same is true of the original small support bound. For each sufficiently large bit length the family would occur at a positive proportion of primes of that length.

## Finite statement

For an odd prime $p$ of bit length $n$ and multiplier $w$, let $B_n(w)$ be the set of binary sums of $1,w,\ldots,w^{n-1}$ in the field. Use the [match fractions and binomial targets](an-integer-test-against-one-row-of-pascals-triangle.md#standalone-question) $J_w(j),T_k(j)$, with $T_k(j)=0$ for $j>2k^3$. Write $b_w$ for the constant Fourier contribution, given by $\sum_a L(a)/(pL(0))$ in that notation.

**Theorem.** Suppose uniform exponential growth fails. Let $k$ be any sufficiently large integer, $s$ any positive integer and $0<\varepsilon<1$. There exist $c,\delta>0$, positive integers $Q,B$ and a bit length threshold, depending on these choices, with the following properties. For every $n$ beyond the threshold, at least $`c\,2^n/n`$ primes of bit length $n$ have a nonzero residue $x$ such that

~~~math
  \mathcal Q=\{q\in\mathbb Z: Q\le q\le 2\delta n,
                                      \ \gcd(q,B(p-1))=1\}
~~~

contains at least $c n$ integers from $[\delta n,2\delta n]$ and **every prime** in that interval. For every $q\in\mathcal Q$ let $y_q$ be the unique solution of $y_q^q=x$. For every $1\le i\le s$, at $w=y_q^i$ we have

~~~math
 \boxed{\begin{aligned}
   \mathop{\mathrm{ord}}_p(w)&>p^{1/3},
   \\ n^{-1}\ln |B_n(w)|&=1/k+O(k^{-2}),
   \\ \sum_{j\ge1}|J_w(j)-b_w-T_k(j)|&\ll1,\qquad
                              b_w\le p^{-1+\varepsilon/2},
   \\ \sum_{1\le j\le p^{1-\varepsilon}}|J_w(j)-T_k(j)|&\ll1 .
 \end{aligned}}                                                       \tag{1}
~~~

The constants in (1) are absolute. The multipliers in this list are pairwise distinct. In particular $s$ can be fixed arbitrarily large **after** the scale $k$ has been specified. Only the prime and degree thresholds and the densities change.

## Choosing a unit that allows all the prescribed powers

Put $h=1/k$ and $`m=\mathop{\mathrm{lcm}}(1,\ldots,s)`$. By the [all-prime implication](the-full-small-measure-constant-for-binary-sums-at-every-prime.md) we have algebraic units of arbitrarily small positive log Mahler measure. Among nontorsion units of log measure at most $h^2/(4m)$ choose $\gamma$ of least degree and then least log measure $H_0$. At fixed degree and bounded measure there are only finitely many minimal polynomials by the coefficient bounds.

No two different conjugates of $\gamma$ have torsion quotient, since taking products in the equal-sized classes of such quotients would give smaller degree and the same positive log measure by the [root quotient argument](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices). Also in $K=\mathbb Q(\gamma)$ there is no relation $a^u=\zeta\gamma$ with $a$ in the field, $\zeta$ a root of unity and $u>1$ an integer. Such an $a$ would be a unit by integrality of it and its inverse, with degree at most that of $\gamma$ and positive log measure at most $H_0/u$, by summing over the embeddings of $K$.

Choose $A\equiv1\bmod m$ positive with $|AH_0-h|\le mH_0$. Put $\beta=\gamma^A$. Its field is $K$ and its log measure is $H=AH_0=h+O(h^2)$. The unit is reciprocal for small enough $h$ by the [small measure criterion](asymmetric-widths-for-a-signed-ratio.md#the-entire-original-prime-width). For every $r$ coprime to $A$, the polynomial $X^r-\beta$ is irreducible over $K$. In fact a proper factor of degree $0<j<r$ gives a product $a$ of its roots with $a^r=\gamma^{Aj}$. Put $g=\gcd(j,r)$. Then $a^{r/g}=\zeta\gamma^{Aj/g}$ with $Aj/g$ coprime to $r/g$. Bézout gives a power of exponent $r/g>1$ equal to $\gamma$ up to torsion, which was excluded.

Fix $\theta$ with $\theta^m=\beta$. Take $B$ divisible by $A$ and $s!$. Whenever $q$ is coprime to $B$ and $\alpha^q=\theta$, for each $1\le i\le s$ we have

~~~math
        (\alpha^i)^{r}=\beta,\qquad r=mq/i,\qquad
                       [\mathbb Q(\alpha^i):K]=r.                    \tag{2}
~~~

The degree statement follows from the preceding irreducibility since $(r,A)=1$. The field of $\theta$ is fixed before the bit length varies.

## Avoiding all unwanted relations at once

Consider primes admitting a reduction of $\theta$ to $x$. If $q$ is coprime to $B(p-1)$, reduction of $\alpha$ to $y_q$ is possible. Indeed the monic minimal polynomial of $\alpha$ over $\mathbb Q(\theta)$ is $X^q-\theta$ by (2), so evaluating at $y_q$ extends the reduction on the order. We will ensure that the lifting test for the [whole series](the-entire-match-series-in-one-prime-field.md#estimates-for-a-lifted-return) holds for **all** these $q,i$ at once. A direct norm bound on a single polynomial would lose a factor $\ln n$ in the permissible degrees.

For fixed $r$ as in (2), put $z=\alpha^i$ and divide a polynomial of degree at most $n$ with coefficients in $[-4,4]\cap\mathbb Z$ into classes of exponents modulo $r$. Its value is

~~~math
             \sum_{a=0}^{r-1} z^a U_a(\beta),
           \qquad \ell=n+1,\qquad l_a\in
                    \{\lfloor\ell/r\rfloor,\lceil\ell/r\rceil\},
~~~

where $U_a$ has length $l_a$ and $\sum_a l_a=\ell$. For any such length $l$, the number of distinct values $U(\beta)$ is at most

~~~math
                   C_\beta (1+l)^d e^{Hl},\qquad d=[K:\mathbb Q].
~~~

Indeed in the lattice of the order each expanding coordinate is bounded by $C_\beta|\lambda|^l$ for its corresponding conjugate $\lambda$, each contracting one by $C_\beta$, and the others by $4l$. Cover by unit boxes, counting complex coordinates twice. The same argument works for binary words. Thus the log number of values to be tested for this $r$ is at most

~~~math
            H\ell+C_\beta r\ln(2+\ell/r).                             \tag{3}
~~~

Every nonzero value has log absolute norm at most $H\ell+dr\ln(4\ell)$, since the minimal polynomial of $z$ is that of $\beta$ with $X^r$ substituted. Thus it excludes at most $O_\beta(1+\ln n)$ primes of bit length $n$ when $r\le n$. This estimate counts all reductions simultaneously.

Choose $\delta$ sufficiently small, so that for $r\le2m\delta n$ and large $n$ the second term in (3) is below $n h^3$ and also below $(\varepsilon/4)n\ln2$. This is possible by $u\ln(2+1/u)\to0$. We may decrease $\delta$ further below. Since $h$ is small, even summed over all the $O(n)$ possible $r$, the bad primes are $o(2^n/n)$. Outside these primes all the required comparisons lift. This also applies to $B_n(w)$, so (3) gives its upper log bound in (1).

For the lower log bound the collision probability of the lifted word of length $n$ is at most $\exp(-n(H-O(H^3)))$. Indeed the $r$ classes give independent returning conditions by (2). On each class the [stationary return construction](ordinary-binary-continuations-at-a-random-cut-in-the-original-word.md#a-stationary-process-from-finite-words) has relative entropy per digit equal to minus the log return probability divided by the class length. Apply the [transition bound (1)](the-transition-law-on-a-finite-graph-of-carries.md#a-stationary-process-on-a-finite-set) and sum over the classes. Cauchy–Schwarz now supplies the support lower bound.


## The whole series uniformly in the degree

Take $Q$ sufficiently large that $2k^3/Q\le H^3/(2k^3+1)$ and take $\delta$ so small that $\lfloor\ell/r\rfloor\ge l_0(\beta)$ throughout the range. The [comparison through the binomial support (8)](the-entire-match-series-in-one-prime-field.md#combining-the-estimates-at-one-fixed-prime) therefore applies uniformly, with $r$ in place of the extension degree there. The [exponential bound (4)](the-entire-match-series-in-one-prime-field.md#an-absolute-exponential-bound-through-the-bit-length) sums to $O(H^{-1}\exp(-2cHk^3))$ from $2k^3$ through $n$. The [contraction (7)](the-entire-match-series-in-one-prime-field.md#a-contraction-beyond-the-original-word) bounds the remaining centered tail by $C_\beta rn J_w(n)\le C_\beta n^2 e^{-cHn}$. Thus the centered tail tends uniformly to zero.

At any cut, the coordinate from a single class of length $l_a$ is a state in a returning word over $\beta$. The expanding coordinates of that state are bounded in terms of $\beta$ by solving backwards, and the others are bounded by $C_\beta(1+l_a)$. Thus the possible states at the cut have log count at most $C_\beta r\ln(2+\ell/r)$ by multiplying the individual lattice bounds. This gives $b_w\le p^{-1+\varepsilon/2}$ by the [level set formula](the-entire-match-series-in-one-prime-field.md#evaluating-the-tail) and a further decrease of $\delta$ if needed. In particular the subtraction of the constant over $2k^3$ terms costs $o(1)$, and restoring it through $\lfloor p^{1-\varepsilon}\rfloor$ costs $o(1)$ as well. This proves the two discrepancy bounds.

## A common set of primes

Put $X=2^n$. The [prime ideal theorem of Landau, Theorem 8.9](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/12.0_pp_244_281_Further_discussion_of_the_Prime_Number_Theorem.pdf#page=24) in the fixed field $\mathbb Q(\theta)$ gives at least $c_\theta X/\ln X$ rational primes in $(X/2,X)$ admitting a reduction of $\theta$ for large $n$. Indeed prime ideals of residue degree at least two in this range contribute $O_\theta(\sqrt X)$ and at most the field degree lie over any one prime. The exclusions after (3) cost $o(X/\ln X)$. We can require **every** such reduction to have order greater than $X^{2/5}$ at a further cost of $o(X/\ln X)$ primes, by excluding the prime divisors of the norms of $\theta^j-1$ for $1\le j\le X^{2/5}$. These are nonzero integers of total log absolute value $O_\theta(X^{4/5})$.

For primes $u\le 2\delta n$ the [Brun–Titchmarsh inequality, Lemma 11.1](https://math.dartmouth.edu/~carlp/aks240817.pdf#page=36) bounds the number of primes $p\le X$ with $u\mid p-1$ by $C X/(u\ln X)$. Excluding all such $p$ for prime $u\in[\delta n,2\delta n]$ costs $o(X/\ln X)$ since the reciprocal sum over those primes is $O(1/\ln n)$ by the prime number theorem. They are larger than $B$ for large $n$.

To count composite denominators as well, fix a large integer $R>B$ and put $f_R=\prod_{u\le R,\ u\ {\rm prime}}(1-1/u)$. At least $f_R\delta n-O_R(1)$ integers in the interval avoid every prime factor through $R$, by periodicity. For the remaining factors, Brun–Titchmarsh gives

~~~math
      \sum_{p\le X,\ p\ {\rm prime}}
          \sum_{\substack{R\lt u\le 2\delta n\\u\ {\rm prime},\ u\mid p-1}}
                        \frac1u
                  \ll \frac{X}{R\ln X}.
~~~

Here $f_R\gg R^{-1/2}$, by including all odd integers at least three through $R$ in the product as well as two, and summing $\ln(1-1/j)=-1/j+O(j^{-2})$ over those odd integers. We can therefore choose $R$ so large that fewer than $c_\theta X/(3\ln X)$ primes have inner sum larger than $f_R/8$. At every remaining prime, divisors $u>R$ of $p-1$ remove at most $2\delta n\cdot f_R/8$ further candidates. This proves the count of denominators.

Finally the order of $y_q$ is that of $x$, and raising it to $i\le s$ loses at most a factor $s$. If $y_q^i=y_{q'}^{i'}$, raising to $qq'$ gives $x^{i q'-i' q}=1$. The exponent has absolute value $O_s(n)$ and must vanish by the order bound. Both fractions $i/q$ and $i'/q'$ are reduced since $B$ is divisible by $s!$, so the pairs coincide. This completes (1).

## A sufficient exclusion just for prime degrees

For each $k$ one may prescribe **any** finite $s=s(k)\ge1$. It suffices to prove the following for arbitrarily large $k$, for every fixed sufficiently small $\delta>0$, and arbitrarily large bit lengths $n$ depending on both. At all but $o(2^n/n)$ primes of that bit length there is no $x$ of order above $p^{1/3}$ such that every prime $q\in[\delta n,2\delta n]$ is coprime to $p-1$ and

~~~math
           \sum_{j=1}^{2k^3}|J_{y_q^i}(j)-T_k(j)|
                         \le\lfloor\sqrt k\rfloor
                 \qquad(1\le i\le s,\ y_q^q=x)
~~~

holds for all these $q$. Here the exceptional proportion must tend to zero along the chosen lengths for each fixed $k,\delta$. Indeed under failure of growth (1) remains valid after any further fixed decrease of $\delta$, with a possibly smaller prime density and higher bit length threshold. Conversely uniform growth gives the exclusion by the [linear lower bound](an-integer-test-against-one-row-of-pascals-triangle.md#why-the-question-suffices) already at $i=1$. We have not proved the exclusion.
