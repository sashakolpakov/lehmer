# Repeated representations of one sparse target at the original and faster powers

Let $`n=\lfloor\log_2 p\rfloor`$, let $`y\in\mathbb F_p^\times`$ have order greater than $`p^{1/3}`$, and write $`L=\ln|S_n(y)|`$ and $`h=L/n`$. Here $`S_n(y)`$ is the set of ordinary subset sums of the first $`n`$ powers starting at exponent zero. Suppose $`h\to0`$ along a sequence of marks. Fix a sufficiently small $`\delta>0`$.

There is a residue $`u`$, a size $`\lceil L\rceil/3<\ell\le\lceil L\rceil`$, and an integer $`r=\lfloor\delta n/\ell\rfloor`$. At one ordinary endpoint there are at least

```math
             \exp\{n[\theta\ln(1/\theta)-C\theta]-\ln2\},
             \qquad \theta=r\ell/n,
```

distinct binary words of weight at most $`\theta n`$, with an absolute $`C`$. Each word is the union of $`r`$ size-$`\ell`$ ordinary representations of the **same** $`u`$. The integer vector recording the excess multiplicity above one at each occupied site is identical for all the words and has total at most $`C\theta^2n`$. At each fixed $`\delta`$ we have $`\theta\to\delta`$. The logarithmic count attains the leading term of the whole dilute Hamming ball as $`\delta\downarrow0`$ after the width limit.

On a single set of primes of relative natural density one, each stride $`4\lceil-\log_2 c_n(y)\rceil\le q=p^{o(1)}`$ distinguishes all these words at $`y^q`$. Here $`c_n(y)`$ is the collision probability of two independent fair binary words. In fact each such stride distinguishes the entire ball of binary words of weight at most $`\delta n`$ whenever $`H_2(2\delta)+2\delta\ln2<\ln2`$ and $`0<2\delta<2/3`$, where $`H_2(t)=-t\ln t-(1-t)\ln(1-t)`$.

## Counting unions with the same repeated sites

This step works for any finite list in an abelian group. Put $`s=\lceil L\rceil`$ and $`\kappa=n/(e^3s)`$. Some ordinary fiber of the $`s`$-sets has at least $`(n/(es))^s`$ members. Choose a set $`D`$ maximizing $`\kappa^{|D|}`$ times the number of its supersets in that fiber. Remove $`D`$ from those supersets to obtain a family $`\mathcal F`$ of $`\ell=s-|D|`$ site sets with common target $`u`$. Comparison with the empty core gives $`|\mathcal F|\ge e^{2s}\kappa^\ell`$. As $`\binom n\ell\le(en/\ell)^\ell`$, this implies $`2s\le\ell(4+\ln(s/\ell))`$ and hence $`\ell>s/3`$. The case $`\ell=0`$ is already impossible by the same cardinality lower bound. Maximality bounds the marginal inclusion probability of each site under a uniform member by $`1/\kappa`$. Also $`\kappa\ge n/(3e^3\ell)`$. [Spread on all sets of sites](many-ordinary-prime-sums-have-representations-spread-over-all-the-sites.md)

Take $`r\ge1`$ independent uniform members. Let $`W_i`$ be the number using site $`i`$, and $`a_i`$ its marginal inclusion probability, so $`\sum_i a_i=\ell`$. The excess vector $`D'_i=(W_i-1)_+`$ satisfies

```math
       \mathbb E\|D'\|_1\le\binom r2\sum_i a_i^2
                \le r^2\ell/(2\kappa)\le (3e^3/2)\theta^2n.
```

At least half of the ordered tuples have total excess at most $`t=\lfloor3e^3\theta^2n\rfloor`$. For any multiplicity vector $`w`$ there are at most $`\prod_i\binom r{w_i}\le r^{r\ell}`$ ordered tuples, since the row labels at each site specify every row. The possible excess vectors with total at most $`t`$ number at most $`\binom{n+t}t`$. Fixing one excess vector leaves at least

```math
             \frac12\left(\frac{\kappa}{r}\right)^{r\ell}
                         \binom{n+t}{t}^{-1}
```

different multiplicity vectors. Their binary unions are exactly $`w-D'`$ and have common endpoint $`ru-\sum_iD'_iy^i`$. Finally $`\kappa/r\ge1/(3e^3\theta)`$ and $`\ln\binom{n+t}t=O(\theta^2\ln(e/\theta)n)`$ for sufficiently small $`\theta`$. This proves the count, including $`t=0`$.

## Exact separation of dilute binary words at all high strides

Work in a dyad $`X=2^n\le p<2X`$. Write $`N_k=\sum_{j=1}^k\binom nj2^j`$ for $`1\le k\le n`$, counting nonzero signed polynomials $`G`$ of width $`n`$ and weight at most $`k`$. Sample a difference $`F`$ of two independent fair binary words of width $`2\le w\le n`$, ignoring the identically zero outcome without renormalizing. Strip the monomial and all cyclotomic factors from $`F`$ and normalize the remaining factor $`D_F`$ to be monic. At a root of $`F`$ whose order is greater than $`2(w-1)^2`$, the reduction of $`D_F`$ vanishes. Indeed a cyclotomic index $`j`$ occurring here has $`j\le2\varphi(j)^2\le2(w-1)^2`$.

For $`q\ge4(w-1)`$, every irreducible factor of $`D_F`$ has a complex root $`z`$ with $`|z^q|\ge2`$ by Dimitrov's house bound. The largest term of $`G(z^q)`$ strictly dominates all previous terms in absolute value. Hence $`R=\operatorname{Res}(D_F,G(T^q))\ne0`$, with $`R=1`$ for $`D_F=1`$. Jensen and Parseval give $`M(D_F)\le\sqrt w`$. Thus $`\ln|R|\le(w-1)\ln n+q(n-1)\ln M(D_F)`$, and there are at most $`O((q+1)\ln(2n))`$ prime divisors in the dyad. [House bound and weighted resultant proof](../2026-12-09/how-quickly-the-powers-of-an-arbitrary-slow-generator-recover-binary-growth.md#counting-two-independent-signed-returns)

For each prime sum the $`F`$-probabilities of $`p\mid R`$ over all the above $`w,k,G`$ and $`4(w-1)\le q\le2X`$ with weight $`1/(N_kq^2)`$. The sum over all primes of the dyad is $`O(n^3\ln(2n))`$ by the divisor bound and the harmonic sum in $`q`$. Discard primes with weight greater than $`n^7/X`$. At most $`O(X\ln(2n)/n^4)`$ primes are discarded, giving the claimed single density-one set. If an eligible mark admits a signed $`G(y^q)=0`$ in the specified class, every nonzero $`F`$ with $`F(y)=0`$ contributes for that same $`w,k,G,q`$. Consequently

```math
                  c_w(y)-2^{-w}\le N_k q^2 n^7/X.
```

Take $`w=1+\lceil-\log_2 c_n(y)\rceil`$. Since $`c_n(y)\ge e^{-L}`$ and $`h\to0`$, eventually $`w\le n`$. Adding independent bits decreases collision probability, so the left side is at least $`c_n(y)/2\ge e^{-L}/2`$. Two different binary words of weight at most $`\delta n`$ agreeing at $`y^q`$ supply such a $`G`$ with $`k=\lfloor2\delta n\rfloor`$. Under the stated entropy condition, $`N_k\le\exp(n[H_2(2\delta)+2\delta\ln2]+O(\ln n))`$, making the right side exponentially smaller than $`e^{-L}/2`$ when $`q=p^{o(1)}`$. This proves simultaneous separation. A uniform exponential lower bound on the original support remains open.
