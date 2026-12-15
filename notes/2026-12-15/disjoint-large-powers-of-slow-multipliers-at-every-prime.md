# Disjoint large powers of slow multipliers at every prime

For a prime $p$ and $u\in\mathbb F_p^\times$, write $K_w(u)$ for the number of distinct sums of subsets of $1,u,\ldots,u^{w-1}$. At the base $\lambda=2049/2048$, set $L_0=4.65\cdot10^{24}$. For every prime and integer width satisfying

~~~math
                   2\le w\le\min\big(\lceil\log_2p\rceil,980\sqrt{\log p}\big),
~~~

the sets below are **pairwise disjoint** as $q$ ranges over primes from $w/L_0$ to $w$.

~~~math
       \left\{ y^q:\ y\in\mathbb F_p^\times,\quad K_w(y)<\lambda^w,\quad
                                      \mathop{\mathrm{ord}}_p(y^q)\ge w\right\}.
~~~

Thus at a common target of the stated order, in any two representations by distinct prime exponents in this interval, at least one of the two multipliers has at least $(2049/2048)^w$ ordinary subset sums. The power maps may have multiple preimages. No test on the subset sums at the target is needed. All logarithms are natural except for $\log_2$.

## Transfer at every prime

More generally take $1<\lambda\le\sqrt2$ and put

~~~math
 s=\log\lambda,\qquad b=\log_2\lambda,\qquad
 h_\lambda=-\tfrac12\log(1-2s),\qquad
 C_\lambda=b^2\log2+2b h_\lambda .
~~~

The following argument applies at every $w\ge2$ with

~~~math
       \max\big((b+\tfrac12)w\log w,\ C_\lambda w^2\big)<\log p .        \tag{1}
~~~

In particular (1) holds for $w\le\sqrt{\log p}$ because $b\le1/2$, $h_\lambda<0.60$, and $C_\lambda<0.78$. Assume that $K_w(y)<\lambda^w$ and that $x=y^q$ has order greater than $2w^2$ for a prime $q\le w$. Among binary words of width $\lceil bw\rceil$ two share an endpoint at $y$. After stripping the common initial power and choosing the leading sign, their difference is a monic signed polynomial with constant term $\pm1$. Choose an irreducible integer factor $P$ vanishing at $y$ modulo $p$. A complex root $\gamma$ of $P$ is a nontorsion unit of degree $d<bw$. Indeed if $\gamma$ had order $k$, then $k\le2\varphi(k)^2\le2d^2$ and $y^k=1$. Jensen and Parseval bound $M(P)$ by the coefficient two-norm of the signed difference, at most $\sqrt w$.

For any signed word difference $W$ of width $w$ coprime to $P$ the nonzero integer resultant satisfies

~~~math
       \log|\mathop{\mathrm{Res}}(P,W)|
          \le d\log w+(w-1)\log M(P)<(b+\tfrac12)w\log w .
~~~

By (1) the resultant cannot be divisible by $p$. Conversely divisibility of $W$ by $P$ gives the same equality at $y$. Thus the complete word partition transfers and $K_w(\gamma)=K_w(y)$. Writing $H(\gamma)=\log M(P)$, the native all-width inequality gives $w^{-1}\log K_w(\gamma)\ge(1-e^{-2H(\gamma)})/2$, so $H(\gamma)<h_\lambda$. [Native bound and signed collision argument](an-explicit-all-prime-bound-for-ordinary-binary-words.md#transfer-from-a-short-collision)

Suppose another slow multiplier $z$ has $z^r=x$ for a distinct prime $r\le w$. Use $\xi$ for its native unit. Let $A$ and $B$ be the monic minimal polynomials of $\gamma^q$ and $\xi^r$. Both vanish at the common target modulo $p$. Their degrees are at most $bw$ and their log measures satisfy $H(A)\le qH(\gamma)$ and $H(B)\le rH(\xi)$ by taking powers of all conjugates. If the polynomials differed, the resultant would be nonzero and divisible by $p$. Bounding each root difference by twice the product of the two corresponding $\max(1,|\cdot|)$ gives

~~~math
 \log|\mathop{\mathrm{Res}}(A,B)|
 \le (\deg A)(\deg B)\log2+(\deg B)H(A)+(\deg A)H(B)\lt C_\lambda w^2 .
~~~

This contradicts (1). Thus every slow root of prime index at this target gives the same powered minimal polynomial. Choose any root $\alpha$ of it and take conjugates of each preimage so that $\gamma^q=\xi^r=\alpha$. All support counts are invariant under these choices.

## When a common power forces independent exponent classes

Put $K=\mathbb Q(\alpha)$ and $D=[K:\mathbb Q]$. In the free part of the unit group of $K$, let $g\ge1$ be the gcd of the coordinates of $\alpha$. This definition is independent of the lattice basis. We may write $\alpha=\zeta u^g$ with $\zeta$ torsion and $u$ a nontorsion unit of $K$. Absolute logarithmic height gives $H(\alpha)/D=gH(u)/\deg u$. Voutier's bound $H(u)>2/\log^3(3\deg u)$ and $\deg u\le D$ imply

~~~math
       g<\tfrac12 H(\alpha)\log^3(3D)
        <\tfrac12\min(q,r) h_\lambda\log^3(3w).
~~~

For a prime $q\nmid g$, taking the norm of $\gamma^q=\alpha$ down to $K$ gives $q\mid g[\mathbb Q(\gamma):K]$. Hence this extension has degree exactly $q$. With $w=qj+t$, $0\le t<q$, independence of $1,\gamma,\ldots,\gamma^{q-1}$ over $K$ gives

~~~math
                   K_w(y)=K_j(\alpha)^{q-t} K_{j+1}(\alpha)^t .        \tag{2}
~~~

Distinct choices of one endpoint per exponent class give separate full endpoints. The right side also bounds $K_w(\alpha)$ from above by ordinary block concatenation. Reduction then gives $K_w(x)\le K_w(\alpha)\le K_w(y)$. In (2) the product of the shorter counts at $x$ lies between $K_w(y)$ and the displayed native product, hence gives the same integer. [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)

If $q,r$ both divided $g$, then $qr\le g$. Thus as soon as $\max(q,r)\ge h_\lambda\log^3(3w)/2$, at least one of them gives (2).

In particular, fix $\delta>0$ and suppose there are at least two slow prime-index roots with indices in $[\delta w,w]$. For sufficiently large $w$ a prime index in that interval gives a full extension. Consequently $D<b/\delta$ and $H(\alpha)=H(\gamma)<h_\lambda$. Such $\alpha$ belong to a fixed finite list because each coefficient of the minimal polynomial is bounded by $e^{h_\lambda}\binom{D}{i}$. Now $g$ is bounded in terms of $\lambda,\delta$ alone, so every prime in this interval giving a slow root satisfies (2) once $w$ is sufficiently large. This conclusion holds for all primes satisfying (1).

## The numerical interval

At $\lambda=2049/2048$ we have $s<1/2048$, $h_\lambda\le s/(1-2s)<1/2046$, and $\log2>69/100$. In particular

~~~math
         980^2 C_\lambda
           < 980^2\frac{100}{69}
             \left(\frac1{2048^2}+\frac2{2048\cdot2046}\right)<1 .
~~~

For $w\ge10^{27}$, $w>980^2\log w$ and $w/L_0>h_\lambda\log^3(3w)/2$. Both comparisons hold at $10^{27}$ using $\log(3\cdot10^{27})<64$, and $w/\log^3(3w)$ and $w/\log w$ increase thereafter. Thus (1) and the condition forcing at least one full extension hold in the stated range.

For $w\le L_0$ the previously proved finite-field width bound gives $\log K_w(y)>\min(w,4.55\cdot10^{24})/2002>w\log\lambda$ as soon as $w\le\lceil\log_2p\rceil$ and the order of $y$ is at least $w$. The strict comparison uses $465\cdot2002<455\cdot2048$. This settles those widths directly. For $L_0<w<10^{27}$ the condition (1) already holds because $w>980^2\log w$ throughout this interval. In this remaining range $\deg u\le D<bw<10^{24}$. Every nontorsion unit of degree at most $10^{24}$ has $H>1/6000$. To check this last bound use the powered discriminant certificate with $T=867$, $U=334485$ and $V=13647$. It gives $H>1/2000$ through degree $10^{19}$. Beyond that degree its same inequality, evaluated at $d\le10^{24}$, lowers this certified bound by at most $V\log(10^5)/(2TU)$. If conjugates have torsion quotients use their class products as in the certificate, preserving $H$ and decreasing the degree. Since $\log(10^5)<12$ and $1/2000-12V/(2TU)>1/6000$, the assertion follows. If both primes divided $g$, the height power law would give $H(u)\le H(\alpha)/(qr)<h_\lambda/\max(q,r)<1/6000$, a contradiction since distinct primes have maximum at least three. Thus one full extension exists in this range too. [Powered discriminant inequality and integer certificate](a-degree-bound-of-ten-to-the-nineteenth-from-powered-discriminants.md#one-integer-certificate-for-the-degree-range)

For that extension $q\ge w/L_0$, every exponent class of a width-$`w`$ word has length at most the integer $L_0$. At every such length $k\ge1$, the native width certificate and monotonicity give $\log K_k(\alpha)>\min(k,4.55\cdot10^{24})/2002$. This exceeds $k\log(2049/2048)$ for $k\le L_0$, by $465\cdot2002<455\cdot2048$ and $\log(2049/2048)<1/2048$. Inserting these counts in (2) contradicts the slow-root condition. The preceding transfers in the numerical proof apply under the stated order bound $\mathrm{ord}_p(x)\ge w$. Indeed the complete transfer of the partition under (1) applies even if the initial factor is cyclotomic. A cyclotomic root giving that mark then has at least $w$ distinct powers, since the reduced target already has order at least $w$. Its native support has at least $e^{w/5}$ elements, which exceeds $\lambda^w$. Thus the initial factor is nontorsion here as well. [Entropy of distinct roots of unity](../../research/lehmer-mahler-measure/an-exponential-lower-bound-for-subset-sums-of-distinct-roots-of-unity.md)

The finite width certificate for the native sums is what removes every possible degree in this interval. A target supporting smaller prime indices remains possible under the argument. [Native finite-width certificate](an-all-prime-binary-subset-bound-through-four-septillion-positions.md)

## The remaining pair of indices

For each sufficiently large prime take $w=\lfloor\sqrt{\log p}\rfloor$, and let $q,r$ be the two largest primes at most $w/\log\log w$. Write $`B=\{y:K_w(y)<\lambda^w\}`$. A uniform positive Mahler gap is equivalent to the following statement for **some** rational $1<\lambda<e^{1/5}$. At a density-one set of primes the two images $B^{[q]}$ and $B^{[r]}$ have no common value of order at least $w$. If a uniform gap holds, the same emptiness holds at every sufficiently large prime for a suitable $\lambda$.

Indeed suppose $H(\alpha)\ge H_0>0$ for every nontorsion unit. Choose $\log\lambda<\min(1/5,(1-e^{-2H_0})/2)$. The individual partition transfer under (1) and the root-of-unity estimate exclude every slow preimage of an eligible value. Conversely, if the positive gap fails, choose a fixed nontorsion unit $\alpha$ with $H(\alpha)<\log\lambda$. Its binary support satisfies $K_j(\alpha)\le C_\alpha j^d e^{jH(\alpha)}$, by the embedding box in degree $d$. For either prime index $q$, the lane lengths tend to infinity since $q\sim w/\log\log w$. The product of the shorter native counts is then strictly below $\lambda^w$. At a scalar reduction $x$ of $\alpha$ it bounds the count of any $`q`$th root of $x$ by grouping exponents. Chebotarev gives scalar reductions on a positive fraction of every large dyad, and the fixed-unit norm bound for $\alpha^j-1$ removes the reductions of order less than $w$ at a negligible cost. The width changes by at most one within each sufficiently large dyad. Brun–Titchmarsh therefore excludes a vanishing proportion of primes to ensure that neither of the two selected prime indices divides $p-1$, at each of the at most two possible widths. Both required slow roots then exist. In particular, proving disjointness at the specified base $2049/2048$ for this pair would imply $M(\alpha)\ge2049/2048$ for every nontorsion unit by the same converse with any smaller-measure source. The proved fixed denominator $L_0$ leaves this unbounded denominator open. [Embedding box and finite-field reduction](https://arxiv.org/pdf/1810.13363#page=4)

There is a quantitative lower bound at these very indices even when $\log\log w$ exceeds the finite width certificate. Write $g=w^{-1}\log\max(K_w(y),K_w(z))$, keep $\lambda_0=2049/2048$, and put $L=w/\min(q,r)$. At $w\le\sqrt{\log p}$, order at least $w$, and $\max(q,r)\ge h_{\lambda_0}\log^3(3w)/2$, the proof gives

~~~math
            g\ge \min\left(\log\lambda_0,
                \ \frac{1-\exp(-4/\log^3(3L))}{2}\right).
~~~

Indeed if both roots are slow at $\lambda_0$, one is a full radical, of native degree $qD$ if its index is $q$. Its anchor degree satisfies $D<bL\le L$, and the radical has the same log Mahler measure $H$ as its anchor. The native atom bound at the radical gives $g\ge(1-e^{-2H})/2$, and Voutier gives $H>2/\log^3(3D)$. The cyclotomic case is excluded by the distinct-root estimate at order at least $w$.

In fact, for the two prescribed primes near $w/\log\log w$ one has, uniformly for all eligible common values as $p$ grows,

~~~math
       g\ \ge\ (1/4-o(1))
                    \left(\frac{\log_4 w}{\log_3 w}\right)^3 ,
~~~

where $\log_j$ denotes the $j$-fold iterated natural logarithm. To see the constant, it suffices to consider sequences with $g\to0$. The full radical then has $H\to0$ and $D\to\infty$. The full Voutier inequality gives $H>\tfrac14(\log\log D/\log D)^3$. This ratio decreases for $D>e^e$, and $D\le L$ with $L\sim\log\log w$ by the prime number theorem. Finally $(1-e^{-2H})/2\sim H$. This lower bound applies at every sufficiently large prime. Its exponent still tends to zero, so a constant exponent for this same pair remains unproved. [Voutier's theorem and Corollary 2](https://arxiv.org/pdf/1211.3110#page=3)
