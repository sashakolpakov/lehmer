# Near-full ordinary binary growth from separated sparse sums

Let $n=\lceil\log_2 p\rceil$ and $x\ne0$ in $\mathbb F_p$. Write $K_t(x)$ for the reciprocal probability that two independent fair binary words on $1,x,\ldots,x^{t-1}$ have equal sums. The number of distinct sums is at least $K_t(x)$ by Cauchy–Schwarz.

On a set of primes of relative natural density one, a single equality
~~~math
              5w(x)=4x^m v(x)\ne0,\qquad
   \deg w,\deg v<m\le12 n,\qquad \|w\|_1,\|v\|_1\le4
~~~
implies $K_n(x)\gg p/[n^8(\ln n)^2]$. Both polynomials can be chosen after seeing the prime and the multiplier. This includes all eligible orders and works also at other nonzero multipliers. The same trigger gives more than $e^{n/55}$ distinct ordinary endpoints at every prime of eligible order. [All-prime adjacent-block argument](the-first-slope-between-two-adjacent-blocks-of-cyclic-powers.md#a-sparse-equality-forces-ordinary-binary-growth)

The number of occupied sites can grow. For any prescribed integer budget $J=o(n)$, $J\ge1$, allow two integer polynomials $w,v$ with $\|w\|_1,\|v\|_1\le J$, every exponent of $w$ strictly below every exponent of $v$, and combined span $O(n)$. One nonzero hit $(J+1)w(x)=Jv(x)$ then forces $K_n(x)\ge p^{1-o(1)}$ on a density-one set of primes. With fixed $J$ the same estimate holds throughout spans $p^{o(1)}$. At spans up to $p^\kappa$, $0<\kappa<1/(2J)$, the lower bound becomes $p^{1-2J\kappa-o(1)}$. For each statement a single prime set works for its whole prescribed range.

## Why the equality separates every integral unit

A template consists of nonzero integer polynomials $w,v$ with $\max\operatorname{supp}w<\min\operatorname{supp}v$, and coprime positive integers $A,B$ such that $A\ge\|w\|_1$, $B\ge\|v\|_1$. Require at least one of the two norm inequalities to be strict. Common shifts of the exponents are immaterial at $x\ne0$. Normalize the minimum exponent to zero and call the greatest exponent $D'$. Write $R=Bw-Av$. If a nonzero algebraic unit $\alpha$ satisfies $R(\alpha)=0$, then $w(\alpha)=v(\alpha)=0$.

Indeed, if both values were nonzero, Bézout's identity for $A,B$ makes $z=w(\alpha)/A=v(\alpha)/B$ a nonzero algebraic integer. Put $u=\deg w$, $l=\min\operatorname{supp}v$. At expanding embeddings, $|\sigma z|\le |\sigma\alpha|^u$ by using $w$. At all other embeddings $|\sigma z|\le|\sigma\alpha|^l$ by using $v$. The product of these bounds is $M(\alpha)^{u-l}$, strictly less than one for a nontorsion unit. For torsion every modulus equals one. The strict inequality for at least one of the two budgets bounds every $|\sigma z|$ strictly below one using that same polynomial at all embeddings. Both outcomes contradict the nonzero integral norm. This uses the gap of at least one position, independent of the lengths of the two individual blocks. [Native separation of adjacent blocks](the-first-slope-between-two-adjacent-blocks-of-cyclic-powers.md#separation-in-the-number-field)

## Prime count for an arbitrary list

Work on a dyad $X<p\le2X$, $N=\lceil\log_2(2X)\rceil$. Prescribe a list of $T\ge1$ templates for the whole dyad, with normalized spans $D'\le D$ and $B\|w\|_1+A\|v\|_1\le L$. Define the log norm budget
~~~math
                      E=N\ln L+\tfrac12 D\ln N .
~~~
For each prime let $\mathcal H_p$ be the set of nonzero field multipliers admitting at least one listed hit $Bw(x)=Av(x)\ne0$. With a maximum of zero for an empty set, we have
~~~math
 \sum_{X<p\le2X}\max_{x\in\mathcal H_p}
        (K_n(x)^{-1}-2^{-n})\le\frac{2TE}{\ln X}.                     \tag{1}
~~~
The same bound applies with the factor two removed for any fixed width $t\le N$ in place of $n$. The $2^{-t}$ is the probability that the two sampled binary words are identical. In particular the proportion of primes at which a hit has collision excess larger than $\epsilon>0$ is $O(TE/(X\epsilon))$.

To prove the fixed-width bound, take a pair of different binary words and trim the initial zero coefficients from their signed difference, changing the overall sign to make the result $F$ monic. Its nonzero constant coefficient is $\pm1$, so every root is an algebraic unit. For each template remove from $F$ every irreducible factor dividing $wv$, with its entire multiplicity in $F$, to obtain $F_0$. At a modular hit the removed factors are all nonzero at $x$, since $w(x)v(x)\ne0$ and each removed monic factor divides $wv$ over $\mathbb Z$. Therefore $F(x)=0$ at a hit forces $F_0(x)=0$. The native separation assertion makes the integer resultant $\operatorname{Res}(F_0,R)$ nonzero, including the case $F_0=1$. Any prime carrying a word collision at this template's hit divides this resultant. Its log magnitude is at most
~~~math
    (\deg F_0)\ln L+D\ln M(F_0)\le E .
~~~
Indeed $F_0$ is monic, $M(F_0)\le M(F)\le\|F\|_2\le\sqrt N$ by multiplicativity, Jensen and Parseval. The bound follows by evaluating $R$ at each root. Thus each different word pair can contribute to at most $TE/\ln X$ primes, even if any number of their hits are available. Average over the two independent words, giving identical pairs zero weight. The probability of a collision at some hit dominates the maximum of the separate off-diagonal probabilities, giving the fixed-width assertion. The dyad has at most two possible values of $n$, proving (1). This argument uses only the root separation and norm budget. It generalizes the resultant sieve for prescribed lists of words at rational dilations. [Earlier sparse-list sieve](../2026-12-15/simultaneous-rational-dilations-of-ordinary-endpoints-at-the-cardinality-threshold.md#separating-the-dilations-over-the-integers)

There is a simultaneous exact prefix result. For any $t\le N$, the number of these dyadic primes with a hit having even one binary collision by width $t$ is at most $3^t TE/\ln X$. Indeed there are at most $3^t-1$ possible nonzero signed differences. Thus if $3^t TE=o(X)$, outside relative proportion $o(1)$ the first $t$ binary positions are completely dissociated at every hit.

## Choosing the budgets

For prescribed $A,B$ and coefficient one-norms at most $J$, the number of templates of span at most $D$ after the shift normalization is at most
~~~math
 T(D,J)=\sum_{s=2}^{\min(2J,D+1)}
      (s-1)2^s\binom{2J}{s}\binom{D}{s-1}.
~~~
The union of the supports contains zero. After choosing its other $s-1$ exponents, split the ordered support at any of $s-1$ possible cuts. The signs and the positive coefficient magnitudes of total at most $2J$ account for the remaining factors. The same bound can be multiplied by the number of distinct tag pairs $A,B$ allowed on the dyad. In particular $A=J,B=J+1$ always meets the strict separation hypotheses. If a prescribed budget $J=J(n)$ takes two values on a dyad, include both template lists.

For $J=4$, $A=4,B=5$, $D\le24N$, this gives $T=O(N^7)$, $L\le36$ and $E=O(N\ln N)$. Use $\epsilon=TE\ln N/X$ in (1) and sum dyads. At all sufficiently large remaining primes $K_n^{-1}\le2^{-n}+O(n^8(\ln n)^2/p)$, proving the first assertion. For these same hits every width through $\lfloor(\ln p-10\ln n)/\ln 3\rfloor$ is completely dissociated, on a common density-one set by the exact prefix result.

For sublinear $J$ and $D=O(N)$ one has $\ln T=o(N)$. Indeed $s\le2J=o(N)$, and summing the first $2J$ binomial coefficients from a row of length $O(N)$ costs at most $\exp(O(J\ln(2+N/J)))$. The other factors cost $\exp(O(J))$. Also $\ln E=o(N)$, so $TE=X^{o(1)}$. For fixed $J$ and $D=X^{\kappa+o(1)}$, $\ln N=X^{o(1)}$ gives $TE\le X^{2J\kappa+o(1)}$. Applying (1) as before yields the two growth exponents. These are positive conclusions at the original multiplier for each specified hit. Establishing a trigger for every sufficiently slow multiplier remains open.
