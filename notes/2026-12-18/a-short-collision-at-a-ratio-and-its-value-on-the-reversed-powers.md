# A short collision at a ratio and its value on the reversed powers

For a prime $p$ put $n=\lceil\log_2p\rceil$. Let $Y_j(y)$ count the distinct subset sums of $1,y,\ldots,y^{j-1}$ in the field containing $y$. A signed word on $n$ positions is a polynomial of degree below $n$ with coefficients in $`\{-1,0,1\}`$. It represents the difference of two binary sums.

**Theorem.** Fix $0<\epsilon,\eta<1$ and $0<\kappa<\ln2/\ln3$. There are $c>0$ and a set of primes of relative density one such that the following holds at every sufficiently large retained prime. Suppose $`\mathop{\mathrm{ord}}_p(x)\ge n`$. Take any two signed words $U,V$ on all $n$ positions with $U(x),V(x),U(x^{-1}),V(x^{-1})$ nonzero. Set

~~~math
              b=U(x)/V(x),\qquad b'=U(x^{-1})/V(x^{-1}).
~~~

Suppose that $bb'\equiv r/s\pmod p$ for some nonzero integers $r,s$ with $r\ne\pm s$ and $|rs|\le p^{1-\eta}$. The bound makes $s$ invertible modulo $p$. If $Y_n(x)\le e^{cn}$, then for **both** $y=b,b'$,

~~~math
       Y_n(y)>p^{1-\epsilon},\qquad
       Y_m(y)=2^m,\quad m=\lfloor\kappa n\rfloor.                     \tag{1}
~~~

Thus one binary collision by width $m$ at either reading, together with the rational product condition, proves $Y_n(x)>e^{cn}$. The two signed words may use all positions. The condition uses the same pair of words at $x$ and $x^{-1}$.

## Lifting the rational product

Write $X=2^{n-1}$, so $X<p<2X$. Choose $\theta>0$ with $\theta<\eta$, $2\theta<\epsilon$ and $\theta+\kappa\ln3/\ln2<1$. At sufficiently small $c$, the every-prime inverse gives a marked nontorsion unit $\alpha$ of degree $d\le n$, with logarithmic Mahler measure $H\le1$. Its minimal polynomial vanishes at $x$ modulo $p$. We can make both $H$ and $n^{-1}\ln Y_n(\alpha)$ as small as needed by decreasing $c$. In particular Smyth's nonreciprocal lower bound makes $\alpha^{-1}$ a conjugate of $\alpha$. In $K=\mathbb Q(\alpha)$ the map $\iota(\alpha)=\alpha^{-1}$ is an automorphism of order two. Evaluation at the marked residue sends $\iota U(\alpha)$ to $U(x^{-1})$, since $\alpha$ is a unit in $\mathbb Z[\alpha]$. [Marked inverse and native support, equations (1) and (4)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Smyth's nonreciprocal lower bound](https://doi.org/10.1112/blms/3.2.169)

List one root of each possible reciprocal minimal polynomial before choosing $p$. There are $\exp(O(n/\ln n))$ candidates of degree at most $n$ and $H\le1$. Retain only candidates with $Y_n(\alpha)\le X^{\theta/8}$, which includes the marked candidate when $c$ is sufficiently small. For each list ordered pairs of nonzero values $u,v$ in $S_n(\alpha)-S_n(\alpha)$, where $S_n$ denotes the subset sums. Across all candidates the number of entries $(\alpha,u,v)$ is at most $X^\theta$ for large $n$, since each candidate costs at most $Y_n(\alpha)^4$. Conjugation covers all choices of marked root. Equal native values have equal images under $\iota$ regardless of their word representations. [Bounded-measure catalogue](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md)

Test every entry against all nonzero pairs of integers with $|rs|\le(2X)^{1-\eta}$ and $r\ne\pm s$. There are $O(X^{1-\eta}\ln X)$ pairs by summing over $|r|$. Exclude primes of the dyad dividing a nonzero integer norm

~~~math
                      N_{K/\mathbb Q}\big(su\,\iota(u)-rv\,\iota(v)\big).
~~~

Its log absolute size is at most $d\ln((|r|+|s|)n^2)+2(n-1)H$. Indeed at a conjugate $a$ the word and its reverse product are bounded by $n^2\exp((n-1)|\ln|a||)$, and the sum of the absolute log moduli of all conjugates is $2H$ for a unit. Thus each norm excludes at most $n^{O(1)}$ primes. The total is $X^{1-\eta+\theta+o(1)}$. At each remaining prime an admissible product congruence lifts to the equality $`z\,\iota(z)=r/s`$ in $K$, where $z=u/v$. Otherwise the nonzero algebraic integer in the norm would vanish at the marked reduction. Neither $z$ nor $\iota(z)$ is an algebraic unit, since their product would then be a rational unit. Every nonzero root of a nonzero signed word is an algebraic unit by trimming zero ends. Hence no signed word vanishes at either native reading.

## Sums at the two readings

Before choosing the prime, retain from the original list all entries for which $z$ is a nonunit. For every nonzero signed word $W$ on $j\le n$ positions, the algebraic integer $v^{j-1}W(u/v)$ is nonzero. Its norm has log absolute size at most $dj\ln n+(j-1)(n-1)H$, by clearing the denominator at each embedding. The conjugate under $\iota$ has the same norm. A collision from this word at either admissible reduction makes $p$ divide this integer norm. For $j=m$, all $3^m-1$ possible words therefore exclude at most $X^{\theta+\kappa\ln3/\ln2+o(1)}$ primes in the dyad. This proves injectivity in (1).

For $j=n$, take $W$ to be the difference of two independent fair binary words. On the event $W\ne0$, count a prime if it divides the preceding norm. Summing the charge probabilities over all entries and primes costs at most $X^{\theta+o(1)}$, since for each draw each norm has only $n^{O(1)}$ prime divisors. Except at $X^{1-\theta+o(1)}$ primes, the sum over entries at a single prime is therefore at most $X^{-1+2\theta}$. At either reading the probability of a collision is at most $2^{-n}+X^{-1+2\theta}$, including the event $W=0$. Its reciprocal bounds $Y_n(y)$ below by Cauchy–Schwarz and exceeds $p^{1-\epsilon}$ for large $p$. Each of the three exceptional sets saves a fixed power on its dyad, giving relative prime density zero on summation. The remaining combinatorial question is whether every sufficiently slow $x$ supplies words satisfying the rational product condition and a collision at one reading.

## Reversal preserves the whole partition into equal sums

There is a test without the rational product hypothesis. For each fixed $0<\kappa<\ln2/\ln3$, take $m=\lfloor\kappa n\rfloor$. On a density-one set of primes there is a $c_\kappa>0$ such that, simultaneously for every large retained prime and every eligible $x$ with $Y_n(x)\le e^{c_\kappa n}$, reversal induces a well-defined involution on the nonzero ratios

~~~math
 R_n(x)=\{U(x)/V(x):U,V\text{ signed of width }n,\ U(x)V(x)\ne0\},
 \qquad b\longmapsto b'.
~~~

For every $b\in R_n(x)$ and every signed word $W$ of width $m$,

~~~math
                         W(b)=0\quad\Longleftrightarrow\quad W(b')=0.    \tag{2}
~~~

Thus the same pairs of binary words have equal values at the two ratios. One pair agreeing at exactly one of the readings proves $Y_n(x)>e^{c_\kappa n}$. The ratio words can use all $n$ original positions.

To prove this, use the same slow-source catalogue, now taking $\theta$ small enough that $2\theta<1$ and $\theta+\kappa\ln3/\ln2<1$. For each native entry discard prime divisors of the nonzero norms of the numerator and denominator. Also discard those of the nonzero determinants $u_1v_2-u_2v_1$ of pairs from the same source. There are at most $X^{2\theta}$ such tests for large $n$, each with polynomial logarithmic norm. Reduction now injects the native ratio set into the residue field and maps it onto $R_n(x)$. The native involution preserves the ratio set since $`U(\alpha^{-1})=\alpha^{1-n}U^*(\alpha)`$ where $`U^*(T)=T^{n-1}U(1/T)`$, and the scale cancels from the quotient. The same norm tests cover the reversed words. Hence $b'$ exists and is independent of the representing pair.

Finally use the short-width norm sieve on **all** entries. Whenever $W(u/v)\ne0$, exclude divisors of the nonzero norm of $v^{m-1}W(u/v)$, with the same power-saving count as above. Every vanishing at $b$ lifts to a native equality, which the native involution transports to $\iota(u/v)$. Reducing gives $W(b')=0$. Applying the involution twice proves the converse.

In particular, it would suffice to force one asymmetric collision in (2) at every sufficiently slow, high-order multiplier on a density-one prime set, with the rate ceiling fixed and positive. A fixed unit of arbitrarily small positive log measure, if one existed, would give slow reductions through arbitrarily large splitting primes of order above $p^{1/3}$ and contradict this property. Whether the slow support forces such an asymmetry is open. [Fixed-source high-order reduction](excluding-short-relations-at-a-power-of-the-original-slow-multiplier.md#a-sufficient-problem-about-one-finite-cyclic-group)
