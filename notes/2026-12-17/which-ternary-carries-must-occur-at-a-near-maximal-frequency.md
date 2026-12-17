# Which ternary carries must occur at a large set of near-maximal frequencies

Let $`p>3`$ be prime and $`x\in\mathbb F_p^\times\setminus\{1\}`$. Fix any integer $`m\ge1`$, write $`Y`$ for the number of distinct binary subset sums of $`1,x,\ldots,x^{m-1}`$, and let

~~~math
 N=\#\left\{\xi\in\mathbb F_p:
       \left|\sum_{j=0}^{m}e^{2\pi i\xi x^j/p}\right|\ge m\right\}.
~~~

The original near-maximal count uses $`m+1=\lfloor\log_2\lceil\log_2 p\rceil\rfloor`$. The following bounds apply at every prime and width. Let $`R\subset\mathbb F_3^m`$ be the centered signed relations, so $`r\in R`$ if $`\sum_j[r_j]x^j=0`$ in $`\mathbb F_p`$, where $`[r_j]\in\{-1,0,1\}`$. For $`u,v,w\in R`$ with $`u+v+w=0`$ in $`\mathbb F_3^m`$, define their carry by

~~~math
                       c_i=([u_i]+[v_i]+[w_i])/3.
~~~

This is an ordinary signed vector and lies in $`R`$, because three is invertible modulo $`p`$. Let $`T_0=R`$ and let $`T_{k+1}`$ consist of the carries of nonconstant triples in $`T_k`$. Nonconstant means that the three points are distinct.

Fix a fraction $`0<q<1`$ and let $`\mu_q`$ be the product law on $`\mathbb F_3^m`$ that first retains each site independently with probability $`q`$, then independently gives each retained site a uniform ternary value. The probability of a nonzero digit is $`2q/3`$. Put $`\gamma=\log_2 3`$ and $`B=\lfloor\log_2Y\rfloor+1`$. Then, for integer $`k\ge0`$,

~~~math
 \mu_q(T_k)\ge Y^{-\gamma}\Pr\{\mathrm{Bin}(m,1-q)\ge kB\},\qquad
 \frac{N}{p}\le e^{\pi\sqrt{m/2}}
 \left(\frac{\mu_q(T_k)}
 {\Pr\{\mathrm{Bin}(m,1-q)\ge kB\}}\right)^{1/\gamma}.              \tag{1}
~~~

The second inequality is used when its denominator is positive. In particular a sequence with $`N/p=e^{-o(m)}`$ must have $`\mu_q(T_k)=e^{-o(m)}`$ even for $`k=\lfloor(1-q)m/(2B)\rfloor`$. This depth grows without bound. At $`q=1/3`$ these returns have the same digit law as the carries of uniform ternary lines.

## Supports and the number of disjoint relations

For any prescribed subset $`S`$ of the sites, choose a largest fiber $`A\subset\{0,1\}^S`$ of the ordinary endpoint. Then $`|A|\ge2^{|S|}/Y`$. Every coordinatewise difference in $`A-A`$ is a genuine centered signed relation supported on $`S`$. The map from its integer differences to $`\mathbb F_3^S`$ is injective. Applying the Hajela–Seymour cube sumset bound to $`A`$ and its reflection $`\mathbf1-A`$ yields

~~~math
       |R\cap\mathbb F_3^S|\ge|A-A|\ge |A|^{\log_2 3}
                            \ge 3^{|S|}Y^{-\gamma}.                    \tag{2}
~~~

Here $`\mathbb F_3^S`$ is embedded with zero coordinates off $`S`$. The estimate also holds for the empty set. [Hajela and Seymour, *Counting points in hypercubes and convolution measure algebras*](https://collaborate.princeton.edu/en/publications/counting-points-in-hypercubes-and-convolution-measure-algebras/)

Exactly those $`c\in R`$ for which the complement of $`\mathrm{supp}(c)`$ contains $`k`$ pairwise disjoint nonzero signed relations belong to $`T_k`$. For a nonconstant ternary triple, every member agrees with its carry at the nonzero carry positions. Subtracting the carry from each member therefore gives three centered relations supported outside the carry. At least one is nonzero. In a tree of nonconstant triples follow such a member at each step. The successive additions of support give $`k`$ disjoint nonzero relations. Conversely let $`d_1,\ldots,d_k`$ be such disjoint returns. Use $`c,c+d_1,c-d_1`$ as the three parents of $`c`$; each has the remaining $`d_2,\ldots,d_k`$ available. Induction constructs the complete tree.

Every prescribed block of $`B`$ sites contains a nonzero signed relation by pigeonhole, since $`2^B>Y`$. If at least $`kB`$ sites lie outside $`S`$, then every return supported on $`S`$ therefore belongs to $`T_k`$. Conditioning on the retained set and applying (2) proves the first half of (1).

There is a uniform-cube version with a larger depth. Averaging (2) over any retained-set law gives $`\mu_q(R)\ge Y^{-\gamma}`$, including at $`q=1`$. Every true relation with at least $`kB`$ zero digits belongs to $`T_k`$. In particular for $`k=\lfloor m/(6B)\rfloor`$,

~~~math
                      |T_k|/3^m\ge Y^{-\gamma}-e^{-m/24}.              \tag{2a}
~~~

Indeed a uniform ternary vector has $`\mathrm{Bin}(m,1/3)`$ zero digits, and the probability of fewer than half their mean is at most $`e^{-m/24}`$. Thus when $`N/p=e^{-o(m)}`$ there are $`3^{m-o(m)}`$ distinct carries at this growing depth, even after requiring $`(2/3+o(1))m`$ occupied sites. For any fixed depth $`k_0`$, the condition $`|T_{k_0}|\le 3^m e^{-\epsilon m}`$ suffices for exponential near-maximal frequency decay. If $`k_0>m/(6B)`$ the binary support already grows exponentially at fixed $`k_0>0`$; otherwise apply (2a) and $`T_k\subseteq T_{k_0}`$.

## Near-maximal frequencies and a discrete Gaussian

For a counted $`\xi`$, write $`z_j=e^{2\pi i\xi x^j/p}`$ and let $`z`$ be the unit direction of their sum. Then $`\sum_{j=0}^m|z_j-z|^2\le2`$ and $`\sum_{j<m}|z_{j+1}-z_j|^2\le8`$. With $`\eta=(x-1)\xi`$ and $`\|\cdot\|`$ denoting distance to the nearest integer, this implies

~~~math
                      \sum_{j\lt m}\|\eta x^j/p\|^2\le 1/2 .
~~~

Indeed $`|e^{2\pi i t}-1|\ge4\|t\|`$. Multiplication by $`x-1`$ permutes the frequencies.

Give each independent integer digit mass proportional to $`e^{-j^2/t}`$ with $`t>0`$. Its Fourier transform at $`s`$ is nonnegative and at least $`e^{-\pi^2t\|s\|^2}`$ by Poisson summation and pairing opposite translates. The probability that these digits have endpoint zero is consequently at least $`(N/p)e^{-\pi^2t/2}`$. It is at most $`e^{m/(4t)}/Y`$: choose one binary representative $`b`$ per endpoint, center the Gaussian at the vector with every coordinate $`1/2`$, and sum over the disjoint translates by $`b`$ of the integer zero lattice. Pairing opposite lattice points bounds each translated sum below by $`e^{-m/(4t)}`$ times the centered-at-zero lattice sum. The full half-shifted Gaussian sum is at most the unshifted sum by Poisson summation. Taking $`t=\sqrt{m/(2\pi^2)}`$ gives $`N/p\le e^{\pi\sqrt{m/2}}/Y`$, proving (1). [Gaussian translate inequality and Fourier normalization](../../research/lehmer-mahler-measure/how-the-original-binary-support-bounds-low-loss-frequency-counts.md#translating-the-gaussian-zero-fiber)

## Two sufficient estimates using only the observed carries

Fix $`q`$ and $`k`$. If $`k\ge1`$ and $`kB>(1-q)m/2`$ then $`\ln Y\ge ((1-q)m/(2k)-1)\ln2`$, already giving exponential decay of $`N/p`$. Otherwise the denominator in (1) tends to one exponentially fast. Consequently either of the following conditions at sufficiently large widths forces $`N\le pe^{-c m}`$ for some $`c>0`$ depending only on the fixed margins.

* Write $`s=2q/3`$ and $`H_{\rm tern}(s)=-s\ln s-(1-s)\ln(1-s)+s\ln2`$. Suppose $`|T_k|\le e^{(H_{\rm tern}(s)-\epsilon)m}`$ for fixed $`\epsilon>0`$. Outside an exponentially unlikely binomial tail each vector has $`\mu_q`$-mass at most $`e^{-(H_{\rm tern}(s)-\epsilon/2)m}`$, so $`\mu_q(T_k)`$ is exponentially small.
* Suppose $`T_k`$ is contained in $`K`$ affine ternary subspaces, each of codimension at least $`r`$, and $`K(1-2q/3)^r\le e^{-\epsilon m}`$. Condition on parametrizing coordinates in each flat; each of the $`r`$ prescribed independent digits costs at most $`1-2q/3`$. The union bound then applies to (1).

Conversely when $`N/p=e^{-o(m)}`$, at the growing depth in (1) there are at least $`e^{(H_{\rm tern}(2q/3)-o(1))m}`$ distinct carries with $`(2q/3+o(1))m`$ occupied positions. To obtain the shrinking error choose a binomial window whose squared relative width tends to zero more slowly than $`-m^{-1}\ln\mu_q(T_k)`$. The ternary span of these carries has codimension $`o(m)`$ by the same flat estimate.

## Multiplicity of the lines at their typical carry

There is also a joint constraint on the three signed relations producing a carry. For fixed $`c`$ of weight $`w`$, exactly $`7^{m-w}`$ ordered pairs $`(u,v)\in(\mathbb F_3^m)^2`$ give this carry with third vertex $`-u-v`$. At a nonzero site the three entries are prescribed and equal. At a zero site they are all zero or a permutation of $`(-1,0,1)`$. Let $`A(c)`$ be the fraction of these pairs whose three vertices are distinct and in $`R`$. The carry of an unrestricted uniform pair has law $`\mu_{1/3}`$, with probability $`1/9`$ at each sign on each site. One has

~~~math
            \mathbb E_{\mu_{1/3}} A(c)
               \ge Y^{-\gamma C_3}-3^{-m},\qquad C_3=13.901\ldots .   \tag{3}
~~~

Indeed if $`\delta=|R|/3^m`$, the triples $`(r,r,r)`$ for $`r\in R`$ form $`|R|`$ disjoint triangles between three copies of the set. Fox–Lovász's disjoint-triangle theorem gives at least $`\delta^{C_3}9^m`$ solutions in $`R^3`$. The constant triples cost at most $`3^m`$. Apply (2) on the full cube. [Fox and Lovász, Theorem 3](https://arxiv.org/pdf/1606.01230#page=3)

Thus if $`N/p=e^{-o(m)}`$, there are $`e^{(H_{\rm tern}(2/9)-o(1))m}`$ distinct carries of weight $`(2/9+o(1))m`$, each admitting at least $`7^{m-w}e^{-o(m)}`$ distinct ordered pairs of true parents. To see this, discard the carries with $`A(c)`$ below half the right side of (3) and apply the binomial typical-set argument above. An independent exponential upper bound on this weighted line density would give the desired near-maximal frequency decay. The estimates proved here leave that uniform upper bound open.
