# How many powers the integer hitting test needs at a typical multiplier

Fix $0<\epsilon<1/4$, write $n=\lfloor\log_2p\rfloor$ and let $s_p(y)$ be the minimum number of nonzero coefficients of a signed polynomial $F$ of degree less than $n$ with
```math
                         n< |F(y)|_p\le p^{1-\epsilon}.
```
All polynomials here have coefficients in $\{-1,0,1\}$. Set the minimum to infinity if there is no hit. For every prime tending to infinity, $s_p(y)/n$ converges in probability, under the uniform multiplier, to the unique solution in $(0,2/3)$ of
```math
           H_{\rm bin}(\rho)+\rho=\epsilon,\qquad
       H_{\rm bin}(v)=-v\log_2 v-(1-v)\log_2(1-v).
```
The same holds upon restricting to order greater than $p^{1/3}$, since at most $O(p^{2/3})$ elements have smaller or equal order by summing the degrees of $T^j-1$. The conclusion at most multipliers does not decide the uniform hitting question. [The uniform criterion on the original prime circle](the-first-integer-gap-between-ordinary-subset-sums-in-the-prime-circle.md)

Take a fixed $v<\rho$ with $v>0$. At most $2^{n(H_{\rm bin}(v)+v+o(1))}$ signed polynomials have weight at most $vn$. For each integer $u$ in the test interval a nonconstant one has at most $n$ roots of $F(y)=u$ modulo $p$. Constants give no hit. The proportion of multipliers these words can reach is at most $p^{H_{\rm bin}(v)+v-\epsilon+o(1)}$.

For the upper bound choose $v>\rho$ arbitrarily close to $\rho$, with $H_{\rm bin}(v)+v>\epsilon$. Use polynomials of weight $\lfloor vn\rfloor$ on sites $1,\ldots,n-1$, normalizing the first nonzero coefficient to $+1$. There are $N=p^{H_{\rm bin}(v)+v+o(1)}$ of them. Distinct polynomials $F,G$ in this list are linearly independent modulo constants over $\mathbb F_p$: each constant coefficient is zero and the normalization eliminates proportionality.

Let $I$ be the positive half of the target interval and $a=|I|/p=(1+o(1))p^{-\epsilon}$. For each $F$ the probability that $F(y)\in I$ at a uniform $y\in\mathbb F_p$ is $a+O(n p^{-1/2}\ln p)$. For each distinct pair the probability of two hits is $a^2+O(n p^{-1/2}(\ln p)^2)$. Indeed the normalized Fourier coefficients of an interval have absolute sum $O(\ln p)$ by the geometric progression formula. Every nontrivial Fourier character in the two-variable expansion gives a nonconstant polynomial $cF+dG$ of degree less than $n<p$, so the complete additive Weil bound applies. [Additive Weil bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC10941333/)

The expected hit count is $(1+o(1))Na$ and its variance is $O(Na+N^2 n p^{-1/2}(\ln p)^2)$. Thus the zero-hit fraction is $O((Na)^{-1}+n(\ln p)^2p^{-1/2+2\epsilon})=o(1)$. The restriction $\epsilon<1/4$ enters at this variance estimate. Removing the multiplier zero has no effect on the limit.

One can also require as many positive as negative terms in each residue class modulo any prescribed $b=o(n)$. With $m_i$ available sites in a class, choose $r_i=2\lfloor v m_i/2\rfloor$ occupied sites, half with each sign. Before sign normalization the count is the product of $\binom{m_i}{r_i}\binom{r_i}{r_i/2}$. Stirling's bounds give the same exponential rate because $\min_i m_i\to\infty$ and the aggregate logarithmic error is $O(b\ln(2+n/b))=o(n)$. The same two-moment proof applies; the resulting polynomial is a multiple of $T^b-1$. For each fixed margin $v-\rho>0$ the exceptional fraction decays by a fixed power of $p$, so the conclusion may be imposed simultaneously for every $1\le b\le b_0(n)$ whenever $b_0(n)=o(n)$.

## One common list at each dyadic width

Fix $0<\epsilon<1$ and $X=2^n$. There is a single list of $O_\epsilon(X^\epsilon\ln X)$ signed words of width $n$ such that, at *every* prime $X\le p<2X$, the list hits the annulus at *every* nonzero multiplier with
```math
                    c_n(y)\le \frac{p^{-\epsilon}}{16(n+1)} .
```
This assertion has no exceptional primes. Draw each test as the difference of two independent fair binary words. Partition the integer circle into at most $\lceil p/\lfloor p^{1-\epsilon}\rfloor\rceil$ intervals of length at most $\lfloor p^{1-\epsilon}\rfloor$. Two independent endpoints land in the same interval with probability at least the reciprocal of that number. The probability their distance is at most $n$ is at most $(2n+1)c_n(y)$, because each translated collision probability is at most the untranslated one by Cauchy–Schwarz. Hence each retained mark is hit by one trial with probability at least $p^{-\epsilon}/4$ for sufficiently large $X$. A union bound over fewer than $4X^2$ marks proves the list claim. It also gives a random construction succeeding with probability at least $1-X^{-2}$ on increasing the absolute sample size.

More generally one may restrict to pairs of words with the same value of a fixed combinatorial label taking at most $L$ values on the dyad. Partition by the label as well as the interval. The per-trial lower bound becomes $p^{-\epsilon}/(4L)$ if $c_n(y)\le p^{-\epsilon}/(16(n+1)L)$. Sample $O_\epsilon(L X^\epsilon\ln X)$ trials and discard unequal-label pairs. This works in particular for the prescribed moment and period data of the first-gap criterion at subpower cost.

At any one prime, a preassigned list that hits a positive fraction of all multipliers requires $\gg p^\epsilon/n$ distinct words. A nonconstant word hits at most $2n p^{1-\epsilon}$ multipliers by root counting, and a constant signed word hits none. Thus the optimal exponent of the common list size for positive-fraction coverage is $\epsilon$ whenever that many multipliers meet the stated entropy bound. In fact a $1-o(1)$ fraction meets it at every large prime for each fixed $\epsilon<1$. Averaging $c_n(y)$ over $y$, the identical pair contributes $2^{-n}$ and each nonzero difference has at most $n$ roots, giving mean $O(n/p)$. Markov gives the claim. Extending the coverage of one such list to all high-order multipliers on a density-one set of primes is equivalent, for some positive exponent, to the first-gap formulation. The implication from exponential support to exponential collision entropy uses the elementary dissociation and shattering bound proved in the [fair-pair criterion](how-much-fair-pair-mass-reaches-the-first-integer-gap.md).
