# Short differences between disjoint pairs of powers at a second multiplier

Let $`p`$ be an odd prime and $`n=\lceil\log_2p\rceil`$. Write $`Y_x`$ for the number of ordinary subset sums of $`1,x,\ldots,x^{n-1}`$ in $`\mathbb F_p`$, and let $`s_x=-\log\Pr(W_x=W'_x)`$ for two independent fair binary sums on these powers. Then $`s_x\le\log Y_x`$. All other logarithms are natural. For a residue $`u`$, measure the cost of an integer representation on the original $`x`$-powers by

~~~math
 c_x(u)=\min_{\sum_{j<n}a_jx^j=u\bmod p}\sum_{j<n}\lceil a_j^2/2\rceil,
 \qquad a_j\in\mathbb Z .
~~~

In particular a signed sum of $`K`$ distinct powers costs at most $`K`$. Different representations may use the same sites. For a second nonzero multiplier $`y`$ let $`d_y=n\log2-\mathcal H(W_y)`$ be the Shannon entropy lost in reading its $`n`$ fair bits as one residue.

Choose any $`m`$ disjoint **pairs of indices** $`(i,j)`$ from $`[0,n)`$, and any nonzero common scalar $`b`$. Put $`B=\sum_{(i,j)}c_x(b(y^i-y^j))`$. At **every prime**, for all these choices,

~~~math
                 \frac{m\log2}{2}\ \le\ d_y+s_x+2\sqrt{B s_x}.       \tag{1}
~~~

This tests differences of arbitrary pairs in the second orbit. Neither endpoint of a pair needs a short representation. No condition on the spacings of the pairs is needed. For instance, if $`d_y=o(n)`$, $`m\ge\theta n`$, and $`B\le Km`$ for fixed $`K,\theta>0`$, then (1) gives $`Y_x\ge\exp(c_{K,\theta}n)`$ at the original multiplier.

## How the theta estimate enters the entropy comparison

Put $`h=(1,x,\ldots,x^{n-1},-1,-x,\ldots,-x^{n-1})`$. Splitting an integer coefficient between the two copies of each site shows $`c_x(u)=\min_{h\cdot v=u}\|v\|^2`$ for $`v\in\mathbb Z^{2n}`$. The cyclic collision theta series, by Gaussian translation and Jacobi's product, gives for every $`t>0`$

~~~math
          \log\sum_{u\in\mathbb F_p}e^{-4tc_x(u)}\le (1+1/(2t))s_x .
~~~

For any random residue $`V`$, nonnegativity of its relative entropy against the probability law proportional to $`e^{-4tc_x(u)}`$ bounds $`\mathcal H(V)`$ by the right side plus $`4t\mathbb E c_x(V)`$. Minimizing in $`t`$ gives

~~~math
             \mathcal H(V)\le s_x+2\sqrt{2s_x\,\mathbb E c_x(V)}.       \tag{2}
~~~

For a fixed collection of residues $`v_j`$ and independent fair signs $`\epsilon_j`$, the signed sum has expected cost at most $`\sum_j c_x(v_j)`$. Indeed add the minimizing integer lifts with those signs and take the expectation of the squared norm. The cross terms vanish even when the lifts have overlapping support. [Theta bound from Gaussian translation](comparing-the-first-two-shells-and-a-fixed-value-of-the-cyclic-collision-theta-series.md#a-growth-test-using-integer-representatives-of-bounded-quadratic-cost)

To prove (1), reveal the fair bits outside the pairs and the number of ones in each pair. Write $`Z`$ for this information. A pair is active when its two bits differ, an event of probability $`1/2`$. Given $`Z`$, the active orientations are independent fair bits. Thus the input word has conditional entropy $`(m/2)\log2`$ on average. The residual ambiguity of the input given both $`W_y`$ and $`Z`$ is at most its residual ambiguity $`d_y`$ given $`W_y`$ alone. As $`W_y`$ is a function of the bits, it follows that

~~~math
            \mathcal H(W_y\mid Z)\ge(m/2)\log2-d_y .
~~~

Given $`Z`$, the variable $`2bW_y`$ is a fixed translate of the independent signed sum of the active differences $`b(y^i-y^j)`$. Translation and the invertible factor $`2b`$ preserve entropy. For this signed sum apply the probability bound before optimizing (2). The expected total cost of the active differences, averaged over $`Z`$, is $`B/2`$. Hence $`\mathcal H(W_y\mid Z)\le(1+1/(2t))s_x+2tB`$ for every $`t>0`$. Optimization gives the other side of (1), including zero costs by limits.

## A graph on the powers of a translate of the original multiplier

On a relative-density-one set of primes, uniformly when $`\operatorname{ord}_p(x)\ge n`$ and $`y=x+a\ne0`$ for $`a\ne0`$, the full-width product estimate gives

~~~math
 d_y\le s_x+E_p(a),\qquad E_p(a)=8\log n+\log(2H_p(a)),
 \quad H_p(a)=\min_{u/v=a\bmod p}|u|v.
~~~

Here $`u/v`$ ranges over reduced rationals with $`v\ge1`$ and $`p\nmid v`$. Indeed Shannon entropy is at least collision entropy, $`s_x+s_y\ge\log p-8\log n-\log H_p(a)`$, and $`n\log2-\log p<\log2`$. [Product estimate at rational differences](the-product-of-two-full-width-binary-counts-at-a-rational-difference.md)

Draw an edge between indices $`i,j`$ if $`c_x(b(y^i-y^j))\le K`$. For **any** matching of size $`m`$ one has

~~~math
          (m/2)\log2\le 2s_x+E_p(a)+2\sqrt{K m s_x}.                 \tag{3}
~~~

For $`m>0`$ put $`A=((\log2)/2-E_p(a)/m)_+`$, where $`r_+=\max(r,0)`$. Solving the quadratic yields $`s_x\ge (m/4)(\sqrt{K+2A}-\sqrt K)^2`$. This also applies whenever the *average* cost of the matching is at most $`K`$. In particular, at $`a=1`$ any fixed positive fraction of the indices in disjoint pairs of bounded average cost forces a positive exponential rate at $`x`$. The scalar $`b`$ and all pairs may be chosen after seeing the prime and multiplier.

Conversely a small original support forces separation in this graph. The elementary bound $`2\sqrt{Km s_x}\le m\log(2)/4+4Ks_x/\log2`$ in (3) shows that a maximum matching has size at most

~~~math
            \frac{4}{\log2}\left(E_p(a)+\left(2+\frac{4K}{\log2}\right)s_x\right).
~~~

Deleting the endpoints of this matching removes all edges. Thus if $`s_x=o(n)`$ and $`\log H_p(a)=o(n)`$, for each fixed $`K`$ and each scale $`b`$ all but $`o(n)`$ powers of $`x+a`$ have pairwise differences of cost exceeding $`K`$ at that scale. Establishing large matchings, or another source of exponential growth, for all eligible multipliers remains open.

## A graph with a bound at every prime

Use $`y=2`$ and indices in $`[0,n-1)`$. At every odd prime all binary words on these indices are distinct modulo $`p`$ since their integer sums are less than $`2^{n-1}<p`$. Choosing one endpoint of each of $`m`$ disjoint pairs therefore gives $`2^m`$ distinct residues. The signed sums of the $`m`$ scaled differences are also distinct, since they are obtained from those residues by an invertible affine map. Their entropy is $`m\log2`$, and (2) now gives $`m\log2\le s_x+2\sqrt{2B s_x}`$. This uses every pair simultaneously, even if no individual power of two has a low-cost lift. For instance a linear matching of scaled differences $`2^i-2^j`$ represented by boundedly many signed original sites proves exponential growth with no exceptional primes.
