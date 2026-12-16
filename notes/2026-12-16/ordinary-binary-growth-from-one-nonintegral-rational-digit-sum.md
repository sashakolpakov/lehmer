# Ordinary binary growth from one nonintegral rational digit sum

Fix positive integers $j,K$ and a nonintegral rational number $a/b$ in lowest terms, with $b>1$. Put $n=\lceil\log_2p\rceil$ and let $S_m(x)$ be the subset sums of $1,x,\ldots,x^{m-1}$ in $\mathbb F_p$. Set

~~~math
 C=j\log_2(K+1),\qquad C_0=\max(2,C).
~~~

On a set of primes of relative density one, simultaneously for **every** multiplier $x$, a single representation of the prescribed residue gives

~~~math
 a/b\in K S_{jn}(x)
 \quad\Longrightarrow\quad
 \log|S_n(x)|\ge (\log p)/C_0-O_{j,K,a,b}(n/\log(2n)).               \tag{1}
~~~

Here $K S_{jn}(x)$ allows every digit from zero to $K$ at all $jn$ consecutive positions. When $C<2$ the error in (1) can be replaced by $O_{j,K,a,b}(\log(2n))$.

For ordinary binary digits, **one word of width $jn$ hitting $1/2$** implies $|S_n(x)|\ge p^{1/j-o(1)}$ for each fixed integer $j\ge2$. This is the same exponent that elementary counting gives from full coverage. If $S_{jn}(x)=\mathbb F_p$, splitting its words into $j$ consecutive blocks gives $p\le |S_n(x)|^j$. The single-target implication holds on the density-one set in (1).

Since $K S_n(x^j)\subseteq K S_{jn}(x)$, one occurrence of $1/2$ in $8S_n(x^{15})$ gives $|S_n(x)|\ge p^{1/(15\log_2 9)-o(1)}$. This only requires the word at the fifteenth power. The application to the three- and five-power test follows at the same primes, for arbitrary multiplicative order. [Fixed-alphabet three- and five-power test](a-fixed-digit-alphabet-for-the-three-and-five-power-test.md)

There is a stronger estimate when the original bits have a short collision. On the same density-one set, if $a/b\in K S_{jn}(x)$ and $|S_w(x)|<2^w$ for some $1\le w\le n$, then

~~~math
 C\log|S_n(x)|\ge \log p-w\log3-5\log n-O_{j,K,a,b}(1).                \tag{2}
~~~

The same primes work for every choice of $w$, including a width chosen after observing $x$. In the ordinary case $j=K=1$, one binary word hitting $1/2$ and one signed relation on a prefix of width $o(n)$ give $|S_n(x)|=p^{1-o(1)}$. The estimates leave open the uniform positive exponent at multipliers without the specified rational hit.

## The native count and the cost of one prime

Work on a dyad $X=2^{n-1}<p\le2X$. Discard the finitely many prime divisors of $b$. Consider a monic irreducible factor $P$ of a signed polynomial of width at most $n$, after stripping the initial monomial and choosing the positive leading sign. It is a unit polynomial, meaning its constant coefficient is $\pm1$. At a complex root $\alpha$, let $Y=|S_n(\alpha)|$. Its degree satisfies $d\le n$ and $\log M(P)\le\tfrac12\log n$ by multiplicativity of Mahler measure, Jensen and Parseval.

The native values of the target words number at most $Y^C$. Indeed the $j$ blocks of $n$ consecutive positions give $|S_{jn}(\alpha)|\le Y^j$. The sharp digit-alphabet comparison on this entire list gives $|K S_{jn}(\alpha)|\le |S_{jn}(\alpha)|^{\log_2(K+1)}$. [Sharp comparison of digit alphabets](../../research/lehmer-mahler-measure/sharp-comparison-of-digit-alphabets-for-subset-sums.md#counting-the-larger-words)

For each distinct native value $v$ take one word representing it. The integer $N_{\mathbb Q(\alpha)/\mathbb Q}(bv-a)$ is nonzero since $v$ is an algebraic integer and $a/b$ is nonintegral. If a root $x$ of $P$ modulo $p$ has a target word, then reduction of its native value makes $p$ divide that norm. Congruent native words always reduce alike. The logarithm of its absolute value is at most

~~~math
 d\log(|a|+bKjn)+(jn-1)\log M(P)=O_{j,K,a,b}(n\log(2n)).
~~~

Consequently one value involves only $O_{j,K,a,b}(\log(2n))$ primes on the dyad. For a nonzero difference of two ordinary native endpoints the identical bound holds with coefficient one-norm at most $n$ and degree at most $n-1$.

Fix $V\ge1$. If $Y\ge\lceil2V\rceil$, choose this many distinct native endpoints. At a prime with $P(x)=0$ and $|S_n(x)|\le V$, at least $V$ pairs of the representatives merge. In each occupied fiber of size $m$, the number $\binom m2$ is at least $m-1$. Summing the prime divisors of all nonzero difference norms and dividing by $V$ bounds the number of such primes by $O(V\log(2n))$ for this polynomial. If $Y<\lceil2V\rceil$, the target norms instead give $O_{j,K,a,b}((2V+1)^C\log(2n))$ primes. These two bounds permit cyclotomic factors. For $x=0$ the target digits take only the rational integer values from zero through $K$, which excludes the fixed nonintegral target for all sufficiently large primes.

## A short collision costs only its coefficient list

For a fixed width $w$, at most $w3^w$ polynomials $P$ are needed to mark all nonzero $x$ with $|S_w(x)|<2^w$. Two equal binary values supply a nonzero signed difference, and at least one of the irreducible factors after removing the initial monomial vanishes at $x$. There are at most $3^w$ coefficient lists and at most $w$ factors per list.

Use $V=(X/(3^w n^5))^{1/C}$ when $V\ge1$. The preceding two estimates, with $C\ge1$, bound the primes carrying both a target word and a mark with $|S_n(x)|\le V$ by $O_{j,K,a,b}(wX\log(2n)/n^5)$. Summing over all $w\le n$ costs $O_{j,K,a,b}(X\log(2n)/n^3)$ primes. At the remaining primes $|S_n(x)|>V$, which gives (2) since $p\le2X$. When $V<1$ the same logarithmic inequality follows from $|S_n(x)|\ge1$.

## A small catalogue without a specified collision width

For $2\le V\le\sqrt{2X}$, the short-collision sampling argument gives $O(n^2 V)$ possible factors marking every nonzero $x$ with $|S_n(x)|\le V$ across the dyad. To see this, take independent pairs of uniform binary words of width $m=\lceil\log_2 V\rceil+2\le n$ for large $n$. At a qualifying mark the probability that a pair agrees in value is at least $1/V$, by Cauchy–Schwarz. Identical words have probability $2^{-m}\le1/(4V)$. Thus $\lceil10nV\rceil$ pairs suffice for one choice to cover every qualifying mark, by the union bound over fewer than $4X^2$ possible pairs $(p,x)$. Taking all monic irreducible unit factors of the nonzero differences gives the stated size. The merger count for large native sets excludes $O(n^2 V^2\log(2n))$ primes in total. [Full-width short-collision catalogue and merger count](../2026-12-15/when-two-prime-powers-of-slow-multipliers-have-the-same-value.md#uniform-lifting-of-two-slow-powers)

For the remaining factors $Y<\lceil2V\rceil$. The finite native binary estimate gives $\log Y/n\ge(1-M(P)^{-2})/2$. Since $V\le\sqrt{2X}$, we have $\log(2V+1)/n<0.4$ for all sufficiently large $n$, so $M(P)<3$. A cyclotomic factor also has measure one. There are only $\exp(O(n/\log(2n)))$ monic irreducibles of degree at most $n$ and measure at most three. [Finite native binary estimate](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Bounded-measure polynomial catalogue](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md)

Applying the target norm count to this smaller catalogue, the number of exceptional primes altogether is at most

~~~math
 O_{j,K,a,b}(n^2 V^2\log(2n))
   +\exp(O_{j,K,a,b}(n/\log(2n)))V^C.                                 \tag{3}
~~~

Taking $V=X^{1/C_0}\exp(-A n/\log(2n))$ with $A$ sufficiently large in terms of the fixed parameters makes (3) at most $X\exp(-c n/\log(2n))$ for some $c>0$. At $C<2$ one may instead take $V=\sqrt X/n^3$ in (3). In both cases the number removed is $o(X/\log X)$, as is the simultaneous exception count for (2). This proves the relative density assertion and (1).
