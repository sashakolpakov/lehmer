# The small Mahler values with at most seven conjugates of complex conjugation

Let $\mu>1$ be the Mahler measure of an integer polynomial. In the normal closure of $\mathbb Q(\mu)$ let $s$ be the size of the conjugacy class of complex conjugation. **If $s\le7$ and $\mu\le2^{1/4}$, then $\mu$ is Lehmer's degree-ten Salem number $\tau=1.176280818\ldots$.** The conclusion allows reducible polynomials and input degrees of arbitrary size.

There is also a test on one pair of roots that does not require counting a whole conjugacy class. If an irreducible algebraic unit of degree at least 56 has Mahler measure at most $2^{1/4}$, take any conjugate $\alpha$ of modulus greater than one. Fewer than one seventh of the automorphisms $\sigma$ of the splitting field can satisfy

~~~math
                          \sigma(\overline\alpha)=\overline{\sigma(\alpha)}.
~~~

## A norm bound from positive conjugates

In fact any nontorsion algebraic unit $\beta$ with at least one seventh of its conjugates positive satisfies $h(\beta)>\log(2)/112$, where $h$ denotes absolute logarithmic height. The following argument proves the required explicit constant.

Write $h'=h(\beta)$, and take uniform probability on the embeddings of its field. Mark a mass $q=1/7$ among embeddings where $\beta$ is positive, splitting their probability weights if necessary. The unit norm gives $\mathbb E|\log|\sigma\beta||=2h'$. Consider $F(Z)=\prod_j(1-Z^j)^{w_j}$ with the following nonzero exponents.

| $j$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 13 | 14 | 17 | 19 | 23 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| $w_j$ | 31 | 20 | 22 | 14 | 18 | 6 | 14 | 5 | 5 | 1 | 6 | 4 | 1 | 2 | 1 | 1 |

Its degree is $D=720$. Let $K=\max_{|z|=1}|F(z)|$. Inside the unit disk the maximum principle bounds $|F(z)|$ by $K$. Reciprocity then gives $|F(z)|/\max(1,|z|)^D\le K$ everywhere. At a marked embedding the logarithm of the normalized value is exactly $f(u)=\sum_j w_j\log(1-e^{-ju})$, with $u=|\log|\sigma\beta||$. The function $f$ is increasing and concave on $u>0$. The mean of $u$ on the marked mass is at most $2h'/q$. Since $F(\beta)$ is a nonzero algebraic integer, its norm and Jensen's inequality give

~~~math
                  0\le D h'+(1-q)\log K+q f(2h'/q).
~~~

The right side increases with $h'$. At $h'=\log(2)/112$, exponentiating after multiplication by seven gives $2^{45}K^6\prod_j(1-2^{-j/8})^{w_j}$. This quantity is strictly smaller than one, by the following integer certificate. If $c_k$ are the coefficients of $F^4$, Cauchy–Schwarz gives $K^8\le S=2881\sum_k c_k^2$. Also $917/1000<2^{-1/8}$. Set $U=\prod_j(1000^j-917^j)^{w_j}$ and $V=1000^{720}$. The exact comparison is

~~~math
                              4000\cdot 2^{180}S^3 U^4 < V^4.
~~~

Thus the fourth power of the exponential is less than $1/4000$. The certificate uses integer additions and multiplications and has no numerical root isolation step. Garza's general height bound uses the fraction of all real conjugates. Here the positivity of the marked conjugates permits factors vanishing at $+1$ at every marked embedding. [Exact certificate](verify_complex_conjugation_measure_cutoff.py) · [Garza's height theorem](https://www.impan.pl/shop/en/publication/transaction/download/product/83776#page=1)

Apply this to $\beta=\alpha\overline\alpha>1$. Every automorphism satisfying the displayed matching condition gives $\sigma\beta=|\sigma\alpha|^2>0$. Uniform probability on the splitting group induces uniform probability on the conjugates of $\beta$. The height triangle inequality gives $h(\beta)\le2h(\alpha)$. If the degree $d$ of $\alpha$ is at least 56 and $M(\alpha)\le2^{1/4}$, then $h(\beta)\le 2\log M(\alpha)/d\le\log(2)/112$. This proves the strict bound on the matching fraction.

## Recovering the value of the measure

First take $\mu$ to be the measure of an irreducible polynomial. Since $1<\mu<2$, its leading and constant coefficients have modulus one and $\mu$ is a unit. Theorem 1 of Dixon and Dubickas gives a unit $\alpha$ inside the normal closure $L$ of $\mathbb Q(\mu)$ with $M(\alpha)=\mu$. Choose a conjugate of $\alpha$ exterior to the unit circle. Every member of the centralizer of complex conjugation in $\mathrm{Gal}(L/\mathbb Q)$ satisfies the matching condition. The fraction of those members is $1/s\ge1/7$. Restricting the automorphisms to the splitting field of $\alpha$ preserves the uniform distribution. Thus $\deg(\alpha)\le55$. [Dixon and Dubickas, Theorem 1 and Lemma 2](https://people.math.carleton.ca/~jdixon/Mahler.pdf#page=2)

The complete finite census in that range has only two distinct measures in $(1,6/5)$, namely $\tau$ and $\lambda=1.188368147\ldots$, a Salem number of degree 18. Smyth's bound reduces the census to reciprocal polynomials of even degree. An input of the form $P(X)=Q(X^m)$ has the same measure as $Q$, so the exhaustive primitive census and the degree minima apply. For a Salem number of degree $2b$, complex conjugation fixes its real reciprocal pair and interchanges the members of every other pair. All automorphisms preserve reciprocal pairs and act transitively on them. The class of complex conjugation consequently consists of the $b$ permutations obtained by choosing which pair to fix. Thus $s(\tau)=5$ and $s(\lambda)=9$. Only $\tau$ occurs under the hypothesis, and its known upper bound $\tau<1.1763$ puts it below $2^{1/4}$. [Mossinghoff, Rhin and Wu](https://doi.org/10.1080/10586458.2008.10128872) · [Census comparisons and exact root checks](../2026-12-14/the-rational-degree-series-at-bounded-stable-degree.md#the-exact-series-at-stable-degree-55-and-threshold-65)

For a reducible input every nontrivial irreducible factor measure belongs to $\mathbb Q(\mu)$ by the Perron product lemma of Dixon and Dubickas. Its normal closure is a quotient at the level of Galois groups, so its conjugacy class of complex conjugation has at most $s$ members. Each nontrivial factor therefore has measure $\tau$. Since $\tau>7/6$ and $(7/6)^2>2^{1/4}$, there can be only one such factor, with multiplicity one. [Dixon and Dubickas, Lemma 2(iv)](https://people.math.carleton.ca/~jdixon/Mahler.pdf#page=4)

## An infinite family of fields and a finite-group consequence

Let $T$ be the field of totally real algebraic numbers and $N/\mathbb Q$ any finite normal extension in which complex conjugation has at most seven conjugates. If $\mu^a\in TN$ for some positive integer $a$, then $\mu\in TN$, since every Mahler value greater than one is strictly dominant over its other conjugates and therefore generates the same field as each of its positive powers. The compositum $TN$ is normal. Every conjugate of complex conjugation acts trivially on $T$, so its action on $TN$ is determined by its restriction to $N$. Restriction to the normal closure of $\mathbb Q(\mu)$ can only decrease the number of distinct actions. The theorem therefore applies to every such $N$ simultaneously. For example it applies to the full normal closure of $T(\tau)$, which contains nonreal conjugates of $\tau$ whereas $T(\tau)$ lies in the reals. [Prior classification inside the real field](a-quadratic-trace-cutoff-in-the-totally-real-extension-of-lehmers-field.md)

At a sufficiently large prime let $A_n(x)$ be the ordinary subset sums of the first $n=\lceil\log_2 p\rceil$ powers of an element of order at least $n$. Under the full-width missing-residue condition of the linked theorem these sums lift exactly to one algebraic unit $\alpha$, and $\log|A_n(x)|/n\ge(1-M(\alpha)^{-2})/2$. If the normal closure of $\mathbb Q(M(\alpha))$ has at most seven conjugates of complex conjugation, then $M(\alpha)\ge\tau$. Thus the same finite-group count has normalized logarithm at least $(1-\tau^{-2})/2$ throughout this family. A uniform bound when the matching fractions tend to zero remains open. [Full-width lift, digit cap and finite binary estimate](lifting-every-binary-collision-at-one-residue-without-increasing-the-width.md)
