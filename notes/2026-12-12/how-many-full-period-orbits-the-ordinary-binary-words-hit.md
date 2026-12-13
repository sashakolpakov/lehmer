# How many full-period orbits the ordinary binary words hit

Let $\alpha$ be a nontorsion algebraic unit of degree $d$, let $O=\mathbb Z[\alpha]$, and put $H=\log M(\alpha)$. Write $S_n$ for the distinct ordinary sums $\sum_{j=0}^{n-1}e_j\alpha^j$, with $`e_j\in\{0,1\}`$. Form the finite ring $B_n=O/(1+\alpha^n)O$, write $a$ for the image of $\alpha$, and let $L_n$ count the orbits of length exactly $2n$ under $F(y)=1+ay$ that contain the reduction of an ordinary word. This uses the original word width as the half-period.

At the prescribed minimizing prime and multiplier, the full-width labeled binary partition agrees with that at $\alpha$, the degree satisfies $d\le\log n$, and $0<H\le(25/44)\log 2$. At these marks,

```math
 0\le \log |S_n|-\log(2nL_n)
        \ll d^3\log(2d)\log(2n).
```

If $K_n=|S_n|$, at most $K_n^{1/3}\exp(O(d^3\log(2d)\log(2n)))$ distinct endpoints reach a shorter orbit. The exponent $1/3$ is sharp. Among the distinct original endpoints, the fraction reducing to an orbit of length less than $2n$ is at most $\exp(-(22/75-o(1))nH)$, uniformly even along a sequence with $H\to0$. Thus an exponential lower bound for the number of full-period orbits actually reached gives the corresponding bound for ordinary endpoints. The estimate also transfers any subexponential ordinary support along the minimizing sequence to the same orbit count. [Definition of the prescribed marks and antiperiodic norm estimates](a-single-product-of-two-term-sums-at-the-minimizing-prime.md)

## How many distinct endpoints one residue can represent

Let $A_n=|N_{\mathbb Q(\alpha)/\mathbb Q}(1+\alpha^n)|=|B_n|$, set $b_\sigma=\sum_{j=0}^{n-1}|\sigma\alpha|^j$ for all $d$ embeddings, and put $V_n=\prod_\sigma b_\sigma/A_n$. For every $n$ and every residue $y$, the number of distinct native sums reducing to $y$ satisfies

```math
  |S_n\cap(y+(1+\alpha^n)O)|\le(1+V_n^{1/d})^d.
```

Here the coset denotes the preimage of $y$. Embed the endpoints in real Minkowski space, subtract the common center $\tfrac12\sum_{j<n}\alpha^j$, and divide each coordinate by $b_\sigma$. The scaled points are in the ball of radius $1/2$ for the maximum of the real absolute values and complex moduli. For two different points in the fiber, their unscaled difference is $(1+\alpha^n)v$ for a nonzero $v\in O$. Its absolute norm is at least $A_n$. Counting a complex coordinate twice in the norm product shows that the scaled points have mutual distance at least $V_n^{-1/d}$. Disjoint open balls of half that radius about them lie in the concentric ball of radius $(1+V_n^{-1/d})/2$. The ratio of their real $d$-dimensional volumes proves the bound.

In particular $\log |S_n|-\log |S_n\bmod B_n|\le d\log 2+\max(0,\log V_n)$. Since $\prod_\sigma b_\sigma\le n^d e^{(n-1)H}$, the marked-unit norm estimate $\log A_n=nH+O(d^3\log(2d)\log(2n))$ gives the stated error uniformly. Each argument here concerns different endpoint values. An individual endpoint can have many binary representations. [Single-exponent norm estimate](a-single-product-of-two-term-sums-at-the-minimizing-prime.md#recovering-the-growth-rate-at-one-prescribed-exponent)

## Removing every shorter period

Write $T=\sum_{j=0}^{n-1}a^j$. The permutation $F$ takes the evaluation of $(e_0,\ldots,e_{n-1})$ to that of $(1-e_{n-1},e_0,\ldots,e_{n-2})$, since $a^n=-1$. Hence the ordinary image is a union of orbits and $F^n(y)=T-y$.

If the period of $y$ properly divides $2n$, it divides either $n$ or $2s$ for some $s=n/\ell$ with $\ell$ an odd prime divisor of $n$. In the first case $2y=T$, with at most $2^d$ solutions. In the second case $F^s(y)=F^n(y)$, since $n-s$ is a multiple of $2s$. Write $T_s=\sum_{j<s}a^j$. The condition becomes $(1+a^s)y=T-T_s$. Conversely this equation implies $F^{n-s}(y)=y$, hence $F^{2s}(y)=y$ because $\gcd(2n,n-s)=2s$. It has exactly $A_s$ solutions. Indeed $T-T_s=a^sT_s\sum_{j=0}^{\ell-2}a^{js}$ is divisible by $1+a^s$, since $\ell-1$ is even. The kernel of multiplication by $1+a^s$ on $B_n$ has the same size as its cokernel, and the latter is $O/(1+\alpha^s)O$ since $n/s$ is odd. Thus the total number of points of shorter period for $F$ is at most

```math
    2^d+\sum_{\substack{\ell\mid n\\ \ell\text{ odd prime}}}A_{n/\ell}
       \le 2^d\bigl(1+\omega(n)e^{nH/3}\bigr).
```

## Counting short periods inside the ordinary support

Write $K_j=|S_j|$, $Q_n=|S_n\bmod B_n|$ and $E=d^3\log(2d)\log(2n)$. Each proper-period locus above is covered by at most $r=1+\omega(n)$ cosets of kernels of multiplication by $v$. For the locus $2y=T$ take $v=2$ and put $s=0$. For the other loci take $v=1+a^s$ with $s=n/\ell\le n/3$. An empty coset can be discarded. Take an integer $\Delta=\lceil CE/H\rceil$ with a sufficiently large absolute $C$, and set $k=n-s-\Delta$. At the prescribed marks $H\gg 1/d$, so $\Delta=o(n)$ uniformly. [Dimitrov's house bound](https://arxiv.org/abs/1912.12545)

Fix one such coset. For each distinct native endpoint $y$ reducing into it, choose one binary representative and replace its first $k$ digits arbitrarily. The resulting neighborhood of $y$ consists of $K_k$ distinct native endpoints in $S_n$. These neighborhoods are disjoint for different $y,z$ reducing into the same coset. Indeed an intersection gives $y-z=U(\alpha)$ with $U$ of degree less than $k$ and coefficient magnitudes at most two, by subtracting the changes in the first $k$ bits. Since $y\ne z$, this is a nonzero field element. Membership in the same coset implies that $vU$ vanishes modulo $(1+\alpha^n)O$. Using the indicated native representative for $v$, its nonzero absolute norm is at most $(4k)^d e^{(k-1+s)H}<A_n$, a contradiction. The same argument in the finite ring gives neighborhoods of size $K_k$: reduction preserves the native distinctions in the first $k$ sites by the same norm bound. If two modular neighborhoods met, $y-z$ would be represented modulo the ideal by such a $U$, which again has nonzero value at $\alpha$ for distinct modular $y,z$.

Thus the proportion, in either population, contributed by this coset is at most $1/K_k$. This already gives a bound $r/\sqrt{K_n}$ for the total native proportion without invoking a lower bound on binary growth: $k\ge n/2$ and $K_n\le K_k^2$. To sharpen the exponent, retain the cyclic structure. For every $1\le k\le n$,

```math
                 K_k\ge Q_n^{k/n}.
```

Give each of the $Q_n$ different values in the ring its lexicographically smallest binary representative, and sample these representatives uniformly. Its restriction to any subset of indices is the lexicographically smallest representative of its partial sum on that subset. Otherwise substituting a smaller representative there would give a smaller word of the same total value. Each of the $n$ cyclic intervals of $k$ positions has partial entropy at most $\log K_k$. Indeed its partial sums are a multiplicative translate of the initial interval's sums, followed by a fixed additive translation where bits change sign across $a^n=-1$ and are complemented. Summing the chain rule for the projected tuples in the fixed original order gives total entropy at least $k\log Q_n$, since every coordinate occurs $k$ times and each conditioning set uses only some of its predecessors. This proves the inequality.

The short-period fraction is therefore at most $r Q_n^{-2/3+\Delta/n}$ in both populations. We have $\log Q_n\le\log A_n=nH+O(E)$, $\log K_n-\log Q_n=O(E)$ and $\Delta=o(n)$, so the number of shorter-period endpoints is at most $e^{O(E)}K_n^{1/3}$ among native endpoints, and $e^{O(E)}Q_n^{1/3}$ among distinct residues hit. To justify the main logarithmic comparison without any binary growth theorem, note that $K_n\ge n+1$ from zero and the individual powers, so $r/\sqrt{K_n}=o(1)$. The modular fraction is also $o(1)$ by the neighborhood bound $r/K_k$ and $K_k\ge k+1$. Subtract this modular fraction from $Q_n$, count $2n$ points per remaining orbit, and use $\log K_n-\log Q_n=O(E)$.

For the numerical exponential proportion quoted above, the binary support growth theorem and submultiplicativity give $\log K_n\ge(11/25)nH$. Since $E=o(nH)$, two thirds of $11/25$ gives $22/75$. An absolute lower bound $L_n\ge e^{cn}$ along arbitrarily large prescribed widths would settle the general Lehmer question. [Binary support growth, Theorem 1](https://arxiv.org/pdf/1810.13363#page=2)

Uniform input words admit a separate estimate despite the unequal multiplicities of native endpoints. Conditional on the digits outside the first $k$ sites, each exceptional coset allows at most one native partial value there by the norm bound just proved. Some embedding has $\log|\sigma\alpha|\ge H/d$. Taking the stride $h=\lceil d\log 2/H\rceil$ gives $|\sigma\alpha|^h\ge2$, so the powers on sites $0,h,2h,\ldots<k$ have distinct binary sums by dominance of the highest differing term. Conditional on all other digits the largest atom is at most $2^{-\lceil k/h\rceil}$. The short-period fraction of all binary words is consequently at most $r\exp(-c nH/d)$ for an absolute $c>0$. Using the established degree-independent dissociation estimate, one can choose at least $kH/(20\log64)$ sites in that prefix whose binary sums are all distinct. Conditioning on their complement yields the sharper bound $\exp(-(1/180-o(1))nH)$ for the short-period fraction of all words, since $k\ge (2/3)n-\Delta$ and $\log r=o(nH)$. [Dissociation density of ordinary powers](../../solved-conjectures/research/lehmer-mahler-measure/periodic-dissociated-powers-and-the-mahler-gap.md)

## Every orbit is reached for a fixed small Salem number

Suppose $\alpha$ is a fixed Salem number in $(1,2^{1/4})$. Then for every sufficiently large $n$ the ordinary image fills $B_n$. In particular every full-period affine orbit occurs. Indeed the covering theorem for this fixed order places the least full width at $(\log A_n-(d-2)\log\log A_n)/H+O_\alpha(1)$. The norm upper bound $A_n\le 2^d e^{nH}$ and the single-exponent estimate $\log A_n=nH+O_\alpha(\log n)$ give a full width of at most $n-((d-2)/H)\log n+O_\alpha(1)$. [Binary coverage on finite quotients of a Salem order](../../solved-conjectures/research/lehmer-mahler-measure/binary-coverage-on-finite-quotients-and-periodic-points-of-a-salem-order.md)

The exponent $1/3$ in the short-period count is attained. Along multiples of three the ordinary image includes all $A_{n/3}$ points fixed by $F^{2n/3}$. The fixed-unit norm estimates give $\log A_{n/3}=(n/3)H+O_\alpha(\log n)$ and $\log Q_n=nH+O_\alpha(\log n)$. The fiber bound gives the same latter estimate for $\log K_n$. Each of those $A_{n/3}$ points has a native representative, so the exponent holds in both populations.

Consequently, if Salem numbers $\alpha_k\downarrow1$ exist, one can choose arbitrarily large widths $n_k$ in each order such that every affine orbit is reached and $\log(2n_k L_{n_k})/n_k=\log\alpha_k+o(1)\to0$. Choose each width large enough that the fixed-unit error in $\log A_{n_k}/n_k$ is below $1/k$ and the shorter-period contribution is negligible compared with $A_{n_k}$. This rules out low *occupancy proportion* as a necessary feature of such a sequence. A uniform lower bound must control the absolute orbit count.

## Exact recording by one primitive orbit after a short extension

There is also a lossless observation of all the original endpoints with a slightly longer half-period. Choose an odd prime $q$ between $n+\sqrt n$ and $n+O(n^{0.525})$, using the prime gap theorem. Put $b=\Phi_{2q}(\alpha)$ and take the factor $R$ of the finite ring $O/bO$ on which the additive order is coprime to $2q$. Equivalently discard all additive primary components at primes dividing $2q$. Its cardinality $D$ is the part of $|N(b)|$ coprime to $2q$. At every marked unit,

```math
  \log D=(q-1)H+O(d^3\log(2d)\log(2q)).
```

The norm estimate applies here directly to $(1+\alpha^q)/(1+\alpha)$, removing the factors over $2q$ by the primitive valuation bound. Its proof uses $2q>2d2^d$, which holds in this range. The excess $(q-n)H$ exceeds the error and $d\log n$ uniformly for large $n$. Thus every nonzero difference of length-$`n`$ ordinary words has absolute norm at most $n^d e^{(n-1)H}<D$. Reduction to $R$ preserves the full labeled ordinary binary partition, since the norm of a nonzero element of its kernel is divisible by $D$. [Primitive valuation estimate](a-single-product-of-two-term-sums-at-the-minimizing-prime.md#points-of-exact-period-and-primes-of-exact-multiplicative-order) · [Baker, Harman and Pintz on prime gaps](https://doi.org/10.1112/plms/83.3.532)

Writing $a$ also for the image of $\alpha$ in $R$, it has order $2q$ in every residue field, since those fields have characteristic coprime to $2q$ and $\Phi_{2q}(a)=0$. Thus $a^j-1$ is a unit for $0<j<2q$. Every nonzero element and every nontrivial additive character has orbit of length $2q$.

The additive character module of $R$ is free of rank one over $R$. To see this directly, let $h:O\to\mathbb Z$ read the coefficient of $\alpha^{d-1}$ in the power basis. The bilinear pairing $(v,w)\mapsto h(vw)$ is unimodular. Its matrix has zeros below degree $d-1$ and ones on the opposite diagonal, so reversing columns is triangular with diagonal one. Extend $h$ rationally to the field. On $O/bO$, the pairing $(v,w)\mapsto h(vw/b)\bmod\mathbb Z$ is well defined and perfect: a vector in its radical has $v/b\in O$ by unimodularity. Additive primary components of mutually coprime orders are orthogonal, so the restriction to $R$ stays perfect. Under this pairing the generating characters correspond precisely to the units of $R$.

If $\chi$ generates that module, then the $d$ consecutive readings $\chi(a^ju)$, $0\le j<d$, separate all elements $u\in R$: the first $d$ powers span $R$ additively and perfection gives a trivial common kernel. Thus one orbit of characters separates all binary endpoints at the original width. In fact a uniform character fails to generate with probability at most

```math
  \sum_{\mathfrak m\in\mathop{\mathrm{Max}}(R)}\frac1{|R/\mathfrak m|}
       \le \frac{\log D}{(2q+1)\log(2q+1)}.
```

Here the sum is over maximal ideals, each residue field has order at least $2q+1$, and the product of their sizes is at most $D$ by the Chinese remainder theorem. Thus a fraction $1-O(1/\log n)$ of the characters each give the full observation. All generating characters are nontrivial and this property is constant along each orbit.

For this prime half-period the ordinary $q$-bit support in $R$ satisfies the exact identity $|S_q(R)|=1+2q L'_q$, where $L'_q$ counts nonzero linear orbits hit by the signed evaluations $\sum_{j<q}\epsilon_j a^j$, $`\epsilon_j\in\{-1,1\}`$. Multiplication by two is invertible here, so the signed evaluation is a bijective recentering of ordinary endpoints. The signed shift acts by multiplication by $a$ and the two alternating sign words give zero because $\Phi_{2q}(a)=0$. Appending $q-n$ bits to the exactly recorded prefix therefore gives $0\le\log(1+2q L'_q)-\log|S_n|\le(q-n)\log2$. This formula counts the orbits that the ordinary digits actually reach in the primitive quotient.
