# Multiplicative collision entropy after one product of two ordinary words

Let $`W=\sum_{j=0}^{m-1}\epsilon_j a_j`$ be a sum of independent fair binary choices on arbitrary steps $`a_j\in\mathbb F_p`$. With independent copies $`W_1,\ldots,W_4`$, write

~~~math
 K=\frac1{\Pr(W_1=W_2)},\qquad
 K_\times=\frac1{\Pr(W_1W_2=W_3W_4)} .
~~~

These probabilities include zero. Write $`K_{\times,*}`$ for the product inverse collision probability conditional on all four inputs being nonzero. All logarithms are natural.

**Theorem.** For each $`0<\epsilon<1`$ there exist $`c_\epsilon>0`$ and $`K_0(\epsilon)`$ such that at every prime, for every list of steps and every width satisfying $`K_0(\epsilon)\le K\le p^{1-\epsilon}`$,

~~~math
                       \min(K_\times,K_{\times,*})\ \ge
                                      K^{1+c_\epsilon}.               \tag{1}
~~~

For the ordinary powers $`a_j=x^j`$, with $`m=\lceil\log_2p\rceil`$ and $`\operatorname{ord}_p(x)\ge m`$, one has $`K\to\infty`$ uniformly. Consequently any upper bound $`K_\times/K\le K^{o(1)}`$ along a sequence of eligible multipliers as $`p\to\infty`$ forces $`K=p^{1-o(1)}`$, hence the same bound from below for the support size. Rapid growth under multiplication is compatible with small support for the original additive word.

## Shifted intersections of small product sets

For $`0<e<1`$ put $`\gamma(e)=\min(e/10,1/2000)`$. At every sufficiently large prime and for $`A\subset\mathbb F_p^\times\setminus\{-1\}`$ with $`|A|`$ sufficiently large and $`|A|\le p^{1-e}`$, one has

~~~math
                         |A(A+1)|\ \ge\ |A|^{1+\gamma(e)} .           \tag{2}
~~~

Here and below the lower size thresholds may depend on $`e`$. Write $`N=|A|`$. For $`N<\sqrt p`$, Theorem 1 of Garaev and Shen gives at least $`N^{1+1/210}`$ for sufficiently large $`N`$. For $`\sqrt p\le N\le p^{1/2+1/1000}`$ apply this bound to a subset of size $`\lfloor\sqrt p/2\rfloor`$. Its shifted product eventually exceeds $`N^{1+1/2000}`$, since $`(1+1/210)/2>(1/2+1/1000)(1+1/2000)`$. For $`N>p^{1/2+1/1000}`$, Theorem 2 of the same paper gives $`|A(A+1)|\gg\min(\sqrt{pN},N^2/\sqrt p)`$. The first term is at least $`N^{1+e/2}`$ for $`N\le p^{1-e}`$. The second is at least $`N^{1+1/501}`$ since $`N\ge p^{501/1000}`$. Both exponents leave room to absorb the absolute constant. [Garaev and Shen, Theorems 1 and 2](https://arxiv.org/pdf/0811.4206#page=2)

If $`S\subset\mathbb F_p^\times`$ and $`h\ne0`$, put $`A=\{s/h:s\in S,\ s+h\in S\}`$. Then $`h^2 A(A+1)\subset SS`$ and $`|A|=|S\cap(S+h)|`$. Consequently, whenever $`|S|\le p^{1-e}`$, its largest nontrivial shifted intersection has size at most $`\max(C_e, |SS|^{1/(1+\gamma(e))})`$ for some constant $`C_e`$.

## Splitting the independent bits

For any independent additive sums $`U,V`$ with $`W=U+V`$, put $`K_U=1/\Pr(U=U')`$. Independent equalities of both components imply equality of their sums, giving $`\Pr(V=V')\le K_U/K`$. If $`\rho=\Pr(W\in S)`$, condition on a common $`V`$ and apply Cauchy–Schwarz to two independent $`U,U'`$. On $`U=U'`$ the conditional probability of two hits is at most one. Otherwise the possible values of $`V`$ lie in the intersection of two distinct translates of $`S`$. Applying Cauchy–Schwarz on that intersection gives

~~~math
 \rho^2\ \le\ \frac1{K_U}+
       \left(\frac{K_U}{K}\max_{h\ne0}|S\cap(S+h)|\right)^{1/2}.       \tag{3}
~~~

For any $`0<\alpha<1`$, choose the shortest prefix with $`K_U\ge K^\alpha`$ and take the remaining bits in $`V`$. Each added bit replaces a probability vector by the average of itself and a translate. Its squared norm decreases by convexity, and remains at least half the old squared norm by nonnegativity. Thus $`K^\alpha\le K_U\le2K^\alpha`$.

## From a product collision to a charged approximate subgroup

Let $`\lambda`$ be the law of $`W`$, $`u=\lambda(0)`$, and $`\mu`$ the law on $`\mathbb F_p^\times`$ conditional on $`W\ne0`$. Write $`K_1=1/\|\mu\|_2^2`$ and $`K_2=K_{\times,*}=1/\|\mu*\mu\|_2^2`$ using multiplicative convolution and counting measure. Since $`K>1`$, some step $`a_j`$ is nonzero. Conditioning on the other bits gives $`u\le1/2`$. Flipping the chosen bit injects zero words into words taking the values $`\pm a_j`$. Thus $`u^2\le2\sum_{y\ne0}\lambda(y)^2`$ and

~~~math
                 K/4\ \le\ K_1
           =\frac{(1-u)^2K}{1-Ku^2}\ \le\ 3K .                       \tag{4}
~~~

Put $`\nu(z)=(\mu(z)+\mu(z^{-1}))/2`$. Positivity gives $`\|\mu\|_2/2\le\|\nu\|_2\le\|\mu\|_2`$ and $`\|\nu*\nu\|_2\ge\|\mu*\mu\|_2/4`$. If $`K_2<K^{1+\delta}`$, (4) gives $`\|\nu*\nu\|_2\ge\|\nu\|_2/(8K^{\delta/2})`$. Apply the weighted Balog–Szemerédi–Gowers lemma with parameter $`16K^{\delta/2}`$. It supplies an approximate subgroup $`H`$ of size at most $`O(K^{1+O(\delta)})`$ and doubling factor $`O(K^{O(\delta)})`$, with a translate carrying $`\nu`$-mass at least $`\gg K^{-O(\delta)}`$. At least one of that translate and its inverse carries as much $`\mu`$-mass. Since $`H`$ is symmetric and the group abelian, either is a translate $`S`$ of $`H`$. Also $`\lambda(S)=(1-u)\mu(S)\ge\mu(S)/2`$. Hence for an absolute $`C_0`$ and every fixed $`\delta>0`$, once $`K`$ is sufficiently large,

~~~math
          |S|\le |SS|\le K^{1+C_0\delta},
          \qquad \Pr(W\in S)\ge K^{-C_0\delta}.                       \tag{5}
~~~

This is the step that uses the multiplicities of endpoints among the words. [Weighted Balog–Szemerédi–Gowers lemma, Tao, Lemma 1](https://terrytao.wordpress.com/2012/01/13/254b-notes-4-the-bourgain-gamburd-expansion-machine/)

Set $`e=\epsilon/2`$, $`\gamma=\gamma(e)`$ and choose $`\delta>0`$ so small that $`C_0\delta\le\min(\epsilon/4,\gamma/32)`$. If $`K\le p^{1-\epsilon}`$ then (5) gives $`|S|\le p^{1-e}`$. By (2) its shifted intersections have size at most $`K^{1-\gamma/2}`$ for all large $`K`$, since $`(1+C_0\delta)/(1+\gamma)\le1-\gamma/2`$. Now apply (3) with $`\alpha=\gamma/8`$. Its right side is at most $`K^{-\gamma/8}+\sqrt2 K^{-3\gamma/16}`$. Thus $`\Pr(W\in S)\le2K^{-\gamma/16}`$, contradicting (5) for all sufficiently large $`K`$. This proves $`K_2\ge K^{1+\delta}`$. For eligible ordinary powers, the $`m`$ powers are distinct. Each fixed word has at most two one-bit flips leading to a prescribed value. Averaging gives $`\|\lambda\|_\infty\le2/m`$, so $`K\ge m/2`$.

## Restoring the atom at zero

For every sum of independent fair binary choices in an abelian group, the relative atom bound gives $`K\max_z\lambda(z)^2\le K^{-1/3}`$. It applies directly to the additive group of the prime field and to every list of steps in (1). [Relative atom bound for fair binary sums](a-relative-atom-bound-for-fair-binary-sums-in-any-abelian-group.md)

The product is zero with probability $`2u-u^2`$. Collisions at nonzero products require all four operands to be nonzero, giving

~~~math
 \frac{K}{K_\times}
     =K(2u-u^2)^2+\frac{K(1-u)^4}{K_{\times,*}}
     \ \le\ 4K^{-1/3}+K^{-\delta}.
~~~

Taking $`c_\epsilon=\tfrac12\min(1/3,\delta)`$ and increasing $`K_0(\epsilon)`$ absorbs the factor five. This proves (1). For the stated consequence, failure of $`K=p^{1-o(1)}`$ supplies a subsequence with $`K\le p^{1-\epsilon}`$ for some fixed $`\epsilon>0`$. Along that subsequence (1) forces $`K_\times/K\ge K^{c_\epsilon}`$, contradicting the assumed upper bound.

For comparison, take the distinct additive steps $`1,2,\ldots,n`$ with the same $`n=\lceil\log_2p\rceil`$. Their subset sums fill the integer interval from zero to $`n(n+1)/2<p`$ for large $`p`$, by successively adjoining each step. The one-bit bound gives $`K\ge n/2`$, so the product theorem applies although the original support is polynomial in $`n`$. For powers of a single multiplier, the open question is how the geometric progression constrains the original support in the regime of fast multiplicative growth.
