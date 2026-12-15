# The prime distribution of common values at the two moving indices

Fix a rational $1<\lambda<e^{1/5}$. For a prime $p$ put $w=\lfloor\sqrt{\log p}\rfloor$, $L=\log\log w$, and let $q,r$ be the two largest primes at most $w/L$. Write $K_j(u)$ for the number of distinct sums of subsets of $1,u,\ldots,u^{j-1}$ in the field containing $u$. Put $`B_p=\{y\in\mathbb F_p^\times:K_w(y)<\lambda^w\}`$ and count distinct common values by

~~~math
 C_p=\#\{x\in B_p^{[q]}\cap B_p^{[r]}:\mathop{\mathrm{ord}}_p(x)\ge w\},
 \qquad B_p^{[m]}=\{y^m:y\in B_p\}.
~~~

For each $`m\in\{q,r\}`$ write $w=mj_m+t_m$, with $0\le t_m<m$. Form the finite set $\mathcal A_w$ of monic irreducible minimal polynomials of nontorsion algebraic units $\alpha$ satisfying both inequalities

~~~math
 K_{j_m}(\alpha)^{m-t_m}K_{j_m+1}(\alpha)^{t_m}<\lambda^w,
 \qquad m\in\{q,r\}.                                                   \tag{1}
~~~

For every sufficiently large dyad $(X,2X]$ on which $w$ is constant, the prime mean of $C_p$ rounds to the exact integer $|\mathcal A_w|$. In fact with $N_w=\sum_{P\in\mathcal A_w}\deg P$,

~~~math
 \left|\mathbb E_{X\lt p\le 2X} C_p-|\mathcal A_w|\right|
       \ll_\lambda |\mathcal A_w| L/w,
 \qquad N_w\le \exp\!\left(O_\lambda\left(\frac L{\log(2L)}\right)\right).    \tag{2}
~~~

Here each prime in the dyad has equal weight. For example $X=\lceil e^{w^2}\rceil$ gives a constant width for every sufficiently large integer $w$. The estimates below also give the law of the whole vector of root counts and handle dyads crossing a change of width.

## From common values to a computable catalogue

Set $b=\log_2\lambda$ and $h=-\tfrac12\log(1-2\log\lambda)$. In each product (1), some occupied lane of length $k\le\lceil w/m\rceil$ has $K_k(\alpha)<\lambda^k$. Its first $\lceil bk\rceil$ powers then have a binary collision, since restricting the positions only decreases the number of endpoints. The signed difference gives $\deg\alpha<bk$. Also $H(\alpha)=\log M(\alpha)<h$, by the finite-width native bound $k^{-1}\log K_k(\alpha)\ge(1-e^{-2H(\alpha)})/2$. Thus to compute the catalogue one may factor the nonzero signed differences of width at most $\lceil b\lceil w/\min(q,r)\rceil\rceil$, strip initial monomials, and test the nontorsion factors by exact polynomial remainders in (1). Both $q,r\sim w/L$, so every degree is $O_\lambda(L)$. The bounded-measure polynomial count, multiplied by the maximum degree, gives the bound on $N_w$ in (2). [Finite-width native bound](an-explicit-all-prime-bound-for-ordinary-binary-words.md) · [Count of bounded-measure polynomials](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md)

At every sufficiently large prime, each common value counted by $C_p$ is a scalar root of some $P\in\mathcal A_w$. To see this, the all-prime transfer gives native preimages $\gamma^q=\xi^r=\alpha$ of a single anchor, with the modular word partitions preserved and $H(\gamma),H(\xi)<h$. Its order hypothesis is $`\mathop{\mathrm{ord}}_p(x)\ge w`$ here because $\log\lambda<1/5$ excludes cyclotomic preimages. Let $g$ be the content of the anchor in the free unit group of $\mathbb Q(\alpha)$. The transfer gives $g<\tfrac12\min(q,r)h\log^3(3w)$. At least one of the two primes does not divide $g$ since their maximum exceeds $h\log^3(3w)/2$. At this prime $m$ the radical has relative degree $m$, giving degree $D=\deg\alpha<bw/m=O_\lambda(L)$ and $H(\alpha)<h$ by the height power law. The sharper content bound $g<\tfrac12 H(\alpha)\log^3(3D)$ now excludes divisibility by either prime. Both radicals therefore have full relative degree. Independence of the exponent classes gives (1) at each index. [All-prime transfer, content bound and lane formula](disjoint-large-powers-of-slow-multipliers-at-every-prime.md#when-a-common-power-forces-independent-exponent-classes)

Conversely each scalar root $x$ of a member of $\mathcal A_w$ has order at least $w$ for all sufficiently large $p$, uniformly over the list. Indeed for $1\le i<w$ the nonzero norm of $\alpha^i-1$ has log absolute value at most $D\log 2+iH(\alpha)=O_\lambda(L+w)<\log p$. Also all polynomial discriminants and pairwise nonzero resultants on the list have log absolute value $O_\lambda(L^2+L\log(2L))<\log p$. This follows from the discriminant bound $D\log D+2(D-1)H(\alpha)$ and the root-difference resultant bound. The scalar roots of all members are consequently simple and disjoint. If $m\nmid p-1$ there is a unique $`m`$th root of $x$ in the prime field. Grouping its positions modulo $m$ bounds its support by the corresponding product (1), since reduction preserves all native equalities. Thus when neither $q$ nor $r$ divides $p-1$, **each scalar root gives one common value, and every common value arises this way**. At every other prime in the dyad the number of common values is still at most $N_w$.

## Uniform Frobenius estimate for the splitting field

Let $F$ be the splitting field of the whole catalogue, $`G=\mathop{\mathrm{Gal}}(F/\mathbb Q)`$, $n=|G|$, and $\Delta$ its absolute discriminant. For an empty catalogue take $F=\mathbb Q$. Write $Z_P(\sigma)$ for the number of roots of $P$ fixed by $\sigma$. All primes in the dyad are unramified for large $X$ by the individual discriminant estimates, so these counts at Frobenius give the scalar root counts.

Put $`D_*=\max(2,\max_{P\in\mathcal A_w}\deg P)`$ for a nonempty list. The composite has degree $`n\le(D_*!)^{|\mathcal A_w|}`$. The sum of $\log\ell$ over its ramified primes is at most $`\sum_{P}\log|\mathop{\mathrm{disc}}(P)|`$. Both this sum and $\log n$ are at most $\exp(O_\lambda(L/\log(2L)))$. The local different bound gives $v_\ell(\Delta)/n\le1+v_\ell(n)$ for ramified $\ell$, since the extension is normal. Hence $\Delta^{1/n}\le n\prod_{\ell\ \mathrm{ramified}}\ell$. In particular

~~~math
       n,\quad \Delta^{1/n},\quad \log(2\Delta)\ \le\ w^{o(1)}.         \tag{3}
~~~

Indeed the logarithms of these three quantities are $O(\exp(O_\lambda(L/\log(2L))))=o(\log w)$. [Local different and root-discriminant bound](../../research/lehmer-mahler-measure/how-many-exceptional-multipliers-come-from-power-preimages.md#many-branches-at-the-same-prime)

For every fixed $0<\varepsilon<1$, uniformly over unions of conjugacy classes $U\subseteq G$ and $X\le Y\le2X$, effective Chebotarev at the two endpoints gives

~~~math
 \frac{\#\{X\lt p\le Y:\mathop{\mathrm{Frob}}_p\in U\}}{\pi(2X)-\pi(X)}
 =\frac{|U|}{n}\frac{\pi(Y)-\pi(X)}{\pi(2X)-\pi(X)}
       +O_{\lambda,\varepsilon}(e^{-w^{1-\varepsilon}}).              \tag{4}
~~~

The size condition $\log X\ge10n(\log\Delta)^2$ holds by (3) and $\log X\sim w^2$. The ordinary error after division by the number of dyadic primes is $O(n\log X\exp(-c\sqrt{\log X/n}))$. A possible exceptional real zero of this **whole normal field** satisfies $1-\beta\gg1/\max(\Delta^{1/n},\log\Delta)$. Its normalized contribution is $O(\log X\exp(-c\log X/\max(\Delta^{1/n},\log\Delta)))$ when $n>1$. These are at most the error in (4) for every fixed $\varepsilon>0$ once $w$ is large. Applying the same estimate with $U=G$ permits prime counts in the main term. For $F=\mathbb Q$ the class law is exact. The same proof applies to any subinterval of the dyad by subtracting at its endpoints, always normalizing by the whole dyad. [Kurlberg, Luca and Shparlinski, Lemma 2](https://kurlberg.github.io/eprints/FixPoint_x%5Ex.pdf#page=6)

## Label weights and exceptional indices

Assign a real or complex weight $a_P$ to each label $P$, with $|a_P|\le A$. Both the weights and $A$ may depend on $w$. Give every common value the weight of its unique label and denote the total by $S_p(a)$. On any constant-width dyad,

~~~math
 \mathbb E_{X\lt p\le2X} S_p(a)=\sum_{P\in\mathcal A_w}a_P
 +O_{\lambda,\varepsilon}\!\left(A N_w\left(
         e^{-w^{1-\varepsilon}}+\frac{L}{w}\right)\right).             \tag{5}
~~~

More generally the weight at a label may be $a_P(\sigma)$, a class function evaluated at Frobenius with absolute value bounded by $A$. Then replace $\sum_P a_P$ in (5) by

~~~math
              \frac1n\sum_{\sigma\in G}\sum_{P\in\mathcal A_w}
                                      a_P(\sigma) Z_P(\sigma).         \tag{6}
~~~

The inner sum has absolute value at most $A N_w$. Formula (4) integrates every real class function in this range with error $O(A N_w e^{-w^{1-\varepsilon}})$ by integrating indicators of its level sets. Apply this separately to the real and imaginary parts for complex weights. For class-independent weights the action on each irreducible polynomial's roots is transitive, so its mean fixed-root count is one by Burnside's lemma. This gives the main term of (5).

Brun–Titchmarsh at each of the two moduli bounds the proportion of dyadic primes with $q\mid p-1$ or $r\mid p-1$ by $O(L/w)$ since $q,r\sim w/L$ and $\log(X/q)\sim\log X$. Only at these primes can scalar roots be missing from the common values. Their total missing absolute weight is bounded by $A N_w$ at each such prime. This proves (5). For any set of possible count vectors, the discrepancy between its prime probability and its probability under $`(Z_P(\sigma))_P`$ for uniform $\sigma\in G$ is $O_{\lambda,\varepsilon}(L/w+e^{-w^{1-\varepsilon}})$, by applying (4) to its inverse image and using the same exceptional set. [Brun–Titchmarsh inequality](https://encyclopediaofmath.org/wiki/Brun-Titchmarsh_theorem)

There is a sharper bound for weighted means. With $A_P=\max_{\sigma\in G}|a_P(\sigma)|$, the absolute error about (6) satisfies

~~~math
 \left|\mathbb E_{X\lt p\le2X} S_p(a)
   -\frac1n\sum_{\sigma\in G}\sum_{P\in\mathcal A_w}a_P(\sigma)Z_P(\sigma)\right|
     \ll_\lambda \frac{L}{w}\sum_{P\in\mathcal A_w} A_P .               \tag{7}
~~~

Fix a label $P$, put $K=\mathbb Q(\alpha)$, and take $m=q$ or $r$. The prime $m$ exceeds $|\mathrm{disc}(P)|$ eventually, since the latter has logarithm $O_\lambda(L\log(2L))$ and $\log m\sim\log w=e^L$. Thus $m$ is unramified in $K$. Every nontrivial subfield of the prime cyclotomic field $\mathbb Q(\zeta_m)$ ramifies at $m$, so $E=K(\zeta_m)$ is abelian over $K$ of degree $m-1$. All its relative ramification lies over $m$. Every scalar root at a prime $p\equiv1\pmod m$ in the dyad gives a distinct degree-one prime of $K$ splitting in $E/K$, since the reduction of $P$ is squarefree and such Frobenius fixes $\zeta_m$. Thorner and Zaman's Chebotarev Brun–Titchmarsh estimate for the identity class bounds the number of these prime ideals through $2X$ by $O(\mathrm{Li}(2X)/(m-1))$ with an absolute constant. Indeed their Theorem 9.1 requires $\log(2X)\gg D\log(D\mathcal M)$, where $\mathcal M$ is the product of $[E:K]$, the root discriminant of $K$, and the rational primes of relative ramification. Here $\mathcal M\le (m-1)m|\mathrm{disc}(P)|^{1/D}$ and $D=O_\lambda(L)$, giving $D\log(D\mathcal M)=O_\lambda(L\log w)=o(\log X)$. [Thorner and Zaman, Theorem 9.1](https://arxiv.org/pdf/1606.09238#page=23)

Each label therefore loses at most $O(A_P L/w)$ in its weighted mean from the two possible divisibilities. Its Chebotarev error from (4) is $O(A_P D e^{-\sqrt w})$ on taking $\varepsilon=1/2$, which is smaller. Summing gives (7), and setting all weights to one gives (2). For nonnegative weights independent of the conjugacy class, (7) bounds the relative error by $O_\lambda(L/w)$ whenever their sum is positive.

On an arbitrary dyad at most two consecutive widths occur. Apply (4) separately on the portions with each width, weight each main term (6) by that portion's fraction of the dyadic primes, and bound its exceptional progressions by counting them on the full dyad. The total error is bounded by the sum of the two errors in (7). This estimate stays uniform when one portion contains very few primes. It identifies the moving prime mean with a finite catalogue at each width. A degree cutoff valid simultaneously for all widths would additionally require control of which catalogues can occur.
