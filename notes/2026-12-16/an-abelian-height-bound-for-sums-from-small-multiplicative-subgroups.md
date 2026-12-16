# A short sum from a multiplicative subgroup forces square-root binary growth

Put $n=\lceil\log_2p\rceil$ at an odd prime and let $K_n(x)$ be the reciprocal probability that two independent fair binary words on $1,x,\ldots,x^{n-1}$ have equal sums. The number of distinct subset sums is at least $K_n(x)$. Write $H_m$ for the subgroup of order $m$ when $m\mid p-1$.

Fix a positive integer $k$. On a set of primes of relative natural density one, at all sufficiently large primes, take any $x$ of order at least $n$. Suppose some nonzero $a$ is a sum of $k$ elements of $H_m$, with signs and repetitions allowed, and $a^u=x^v$ for $u\ge1$, $v\ne0$. For a constant $C_k$ independent of $p,m,x,u,v$, the following implication holds:
~~~math
 m^{k+1}u|v|(u+|v|)\ \le\ p\exp(-C_k n/\ln n)
 \quad\Longrightarrow\quad
 K_n(x)>\frac{\sqrt p}{\sqrt{\ln p}\,\ln\ln p}.                         \tag{1}
~~~
In particular, if $x$ is a difference of two elements of a common subgroup of order at most $p^{1/3-\epsilon}$, (1) holds for every fixed $\epsilon>0$. For three signed summands the corresponding exponent is $1/4-\epsilon$. The order and the witness may vary at each prime. For a fixed list of independently chosen subgroups $H_{m_1},\ldots,H_{m_k}$, meaning one summand from each but arbitrary choices of all $m_i$ after seeing $p$, replace $m^{k+1}$ in (1) by $\prod_i m_i^2$.

## No abelian power at a small binary count

Suppose a nontorsion algebraic unit $\alpha$ has a nonzero power in $\mathbb Q^{\rm ab}$, the maximal abelian extension of $\mathbb Q$. Then $M(\alpha)\ge5^{1/4}$, and the inverse native binary collision probability at every width $n$ exceeds $(10/7)^n$. To see this put $K=\mathbb Q(\alpha)$, $F=\mathbb Q(\alpha^v)$ and $w=N_{K/F}\alpha$. The relation $w^v=\alpha^{v[K:F]}$ makes $w$ a nontorsion abelian unit and gives the exact identity
~~~math
                  \ln M(\alpha)=[F:\mathbb Q]h(w)
~~~
for absolute logarithmic height $h$. If $[F:\mathbb Q]\ge3$, the Amoroso–Dvornicich bound $h(w)\ge(\ln5)/12$ gives the result. In degrees at most two a nontorsion unit has degree two and measure at least the golden ratio, as follows from its integral trace and norm $\pm1$. This again gives the claimed bound. [Amoroso and Dvornicich, Theorem 1](https://www.sciencedirect.com/science/article/pii/S0022314X99924514)

The native Gaussian estimate gives $K_n(\alpha)^{1/n}\ge\Theta(1)/\Theta(M(\alpha)^2)$, with $\Theta(t)=\sum_{s\in\mathbb Z}e^{-ts^2}$. The terms with $|s|\le2$ give $\Theta(1)>7/4$ using $e<11/4$. Since $e^{\sqrt5}>9$, consecutive squared exponents after the first differ by at least three, giving $\Theta(\sqrt5)<1+(2/9)/(1-9^{-3})<49/40$. For example $\sqrt5>11/5$ and the exponential series through degree eight at $11/5$ exceeds nine. Thus the ratio exceeds $10/7>\sqrt2$. [Native collision bound](../2026-12-15/the-product-of-two-full-width-binary-counts-at-a-rational-difference.md#a-native-collision-estimate-in-both-inputs)

On a dyad $X=2^{n-1}<p<2X$, the square-root inverse gives a list of at most $\exp(O(n/\ln n))$ monic unit polynomials of degree at most $n$ and absolutely bounded log measure. Outside a set of relative prime density zero, any eligible $x$ with $K_n(x)\le\sqrt p/(\sqrt{\ln p}\ln\ln p)$ is a reduction of a nontorsion candidate. The inverse is stated at width $n-1$. Adjoining an independent bit can only increase inverse collision probability, so its hypothesis follows from the one at $n$. Cyclotomic candidates are removed on the same prime set by the totient exclusion for eligible orders. [Square-root inverse](../2026-12-11/four-of-six-consecutive-powers-give-a-multiplier-with-many-binary-sums.md#transfer-from-a-complex-conjugate-to-the-finite-field) · [Cyclotomic exclusion](../2026-12-15/one-distant-power-in-the-original-binary-subset-sums.md#the-endpoint-sieve)

At such marks the source may be required to have **no nonzero abelian power**. For a random difference $D$ of fair width-$n$ words, whenever $D(\alpha)\ne0$ the logarithm of its absolute norm is at most $n\ln n+n\ln M(\alpha)$. The sum over all primes in the dyad and all labels of the probabilities of divisibility of these nonzero norms is at most $\exp(O(n/\ln n))$. Markov's inequality discards $O(X/n^3)$ primes so that, simultaneously for all labels and all their scalar reductions, the probability added by reduction is at most $p^{-1}\exp(O(n/\ln n))$. A source with an abelian power would therefore have modular collision probability at most $(7/10)^n+p^{-1}\exp(O(n/\ln n))$, which contradicts the stipulated reciprocal count for large $n$.

## Transferring the subgroup sum

For each $m$ and each of the $2^k$ sign patterns $s$, form the monic polynomial $R_{m,s}$ whose roots, with multiplicity, are all the sums $s_1\zeta_1+\cdots+s_k\zeta_k$ with $\zeta_i^m=1$. It is integral by Galois invariance. Its degree is $m^k$ and its one-norm is at most $(1+k)^{m^k}$. Every root lies in a cyclotomic field, so for every retained source the resultant of $T^u-\alpha^v$ and $R_{m,s}(T)$ is nonzero. This uses the abelian-power exclusion and works for any number of summands.

If a modular witness exists, $p$ divides the norm of this resultant: the two polynomials have the common root $a$ at the reduction taking $\alpha$ to $x$. Every $m$th root of unity in the residue field is the reduction of one in the algebraic closure of the number field. With $d=\deg\alpha$, $H=\ln M(\alpha)$, multiplication over the $u$ roots of $T^u-\alpha^v$ and all embeddings gives the log norm bound
~~~math
               m^k\big(du\ln(1+k)+|v|H\big).
~~~
Use dyadic boxes with upper endpoints $M,U,V$ for $m,u,|v|$. Summing this bound over the labels, signs and exponents in a box costs at most $\exp(O_k(n/\ln n))M^{k+1}UV(U+V)$ in log prime weight. There are $O(n^3)$ boxes relevant to (1), and rounding their ends up costs only a factor depending on $k$. For $C_k$ sufficiently large their total log weight is $o(X)$. This proves (1). For different orders the polynomial degree is $\prod_i m_i$ and summing over the choices gives $\prod_i M_i^2$ instead. The proof also permits one or more prescribed fixed summands $\pm1$ at no extra order cost.

These results establish growth for every multiplier admitting the indicated additive representation on the retained primes. They do not establish that these subgroup sums meet a power of every eligible multiplier.
