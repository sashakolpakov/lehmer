# Which prime spacings make a short binary word cover the prime cycle

Write $A_n(x)$ for the distinct sums of subsets of $1,x,\ldots,x^{n-1}$ in $\mathbb F_p$, and $Y_n(x)=|A_n(x)|$. Put $m=\lfloor(\log_2 p)/2\rfloor$. Retain the elements $y$ of odd order greater than $p^{1/3}$ with $0.18m\le\log Y_m(y)\le0.20m$. All other logarithms are natural. For a prime $q$ coprime to $p-1$, let $w_q$ be the unique solution to $w_q^q=y$ in $\mathbb F_p$.

**Unconditional bound.** Fix $C>3$ and let $z=C\log\log m$. On a density-one set of primes, for every retained $y$, at least a fraction $1-3/C-o(1)$ of all primes $q\le z$ are coprime to $p-1$ and satisfy

```math
                         Y_{8m}(w_q)\ge p^{0.95}.
```

With the additional finite condition $Y_b(y)\le e^{0.20b}$ at $b=\lfloor\sqrt m\rfloor$, the same fraction satisfies $A_{16m}(w_q)=\mathbb F_p$. The number of ordinary binary words of length $16m$ giving each residue is then $2^{16m}p^{-1}(1+O(p^{-0.004}))$, uniformly in the residue. For example, $C=4$ gives at least a quarter of the candidate primes up to a vanishing error. Already at width $8m$ the short-prefix family has full coverage with relative representation error $O(p^{-0.001})$. Seven blocks can fail at every tested spacing for the same retained mark. The widths $8m$ and $16m$ are independent of the selected spacing and the spacing may depend on $p,y$.

## A simultaneous obstruction at different prime spacings

At the surviving primes of the ordinary support transfer, use the same algebraic unit $u$ lifting $y$ for every spacing. Its minimal polynomial $P$ has degree $d\le\lceil0.20m/\log2\rceil$ and $H(u)=\log M(u)<0.204$. Every equality at width $m$ holds for exactly the same words at $y$ and at $u$. [Ordinary support transfer and measure ceiling](one-prescribed-power-of-a-slope-of-the-ordinary-subset-sum-grid.md#the-single-equation-lifts-simultaneously-for-growing-exponents)

Put $K=\mathbb Q(u)$. If $u$ has a $`q`$th root in $K$ for each prime $q$ in a finite set $\mathcal B$, then $u=v^D$ in $K$ for $D=\prod_{q\in\mathcal B}q$. Indeed one combines roots for coprime exponents $a,b$ by taking integer powers of the two roots using $ha+kb=1$. The resulting root is a unit and generates $K$ because its $`D`$th power does. Dobrowolski's theorem and bounded-degree finiteness consequently give

```math
         D\ll \left(\frac{\log(3d)}{\log\log(6d)}\right)^3,\qquad
         \sum_{q\in\mathcal B}\log q\le 3\log\log m+O(1).
```

Here $D H(v)=H(u)<0.204$. Equivalently, simultaneous failures giving $`q`$th roots in $K$ certify a nontorsion unit of log measure less than $0.204/\prod q$. This multiplication of degrees requires all tests at the same mark. [Dobrowolski's lower bound](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/34/4/102213/on-a-question-of-lehmer-and-the-number-of-irreducible-factors-of-a-polynomial)

If $u$ has no $`q`$th root in $K$, then $Z^q-u$ is irreducible over $K$. Otherwise a root $\omega$ of a proper irreducible factor has relative degree $e<q$. The relative norm $\eta$ satisfies $\eta^q=u^e$, and Bézout for $e,q$ yields a $`q`$th root of $u$ in $K$. In the irreducible case $P(Z^q)$ is the minimal polynomial of $\omega$ over $\mathbb Q$ and $H(\omega)=H(u)$. These statements hold at every prime exponent $q$.

## Eight times the original width

Take dyads $X=2^j\le p<2X$ so that $m$ is constant. It suffices to treat $q$ between $\sqrt z$ and $z$ since the smaller primes contribute $o(\pi(z))$. Suppose $Z^q-u$ is irreducible. Put $t=\lfloor8m/q\rfloor$ and choose an independent uniform endpoint in $A_t(u)$ in each of the $q$ residue classes of sites. The native sums $\sum_{i=0}^{q-1}\omega^i b_i$ are all distinct by linear independence over $K$. Their number $L=Y_t(u)^q$ satisfies

```math
              \log L\ge \frac{q}{\lceil m/t\rceil}\log Y_m(u)
                         \ge (1.44-o(1))m.
```

The first inequality follows by splitting the original $m$ sites into blocks of length at most $t$. The estimate $q/\lceil m/t\rceil=8+o(1)$ holds uniformly in the chosen interval. The sums use at most $8m$ sites.

The norm of any nonzero difference of two of these sums has log absolute value at most $qd\log(8m)+8mH(u)$, by bounding each embedding of a signed word in $\omega$. Reduction at any $w$ with $w^q=y$ is a ring map on $\mathbb Z[\omega]$. A collision forces $p$ to divide this norm. Assign each ordered pair of distinct native sums weight $L^{-2}$. Summing the weight of pairs with norm divisible by $p$ over the dyad gives at most a polynomial in $m$ for each $P,q$, since the total pair weight is at most one. The catalog of possible $P$ has size at most $\exp(0.059m+o(m))$. This uses the bounded-measure polynomial count after the first word transfer. [Catalog and normalized pair sieve](how-filling-in-the-missing-powers-expands-ordinary-subset-sums-in-a-prime-cycle.md#counting-collisions-in-eight-residue-classes) · [Dubickas and Konyagin](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf)

Summing over the catalog and $q$ and discarding primes where any of these weights exceeds $X^{-0.951}$ costs $O(X^{0.995})$ primes. Thus at every remaining mark with irreducible binomial the collision probability is at most $L^{-1}+X^{-0.951}$. Cauchy–Schwarz gives more than $p^{0.95}$ endpoints at every $w$ over the mark.

It remains to count the prime spacings available in $\mathbb F_p$. By Brun–Titchmarsh, the mean over primes $X\le p<2X$ of $\sum_{q\le z,\ q\mid p-1}\log q$ is $O(\sum_{q\le z}\log q/(q-1))=O(\log(2z))$. Consequently this sum is $o(z)$ outside $o(X/\log X)$ primes, for example by using the threshold $\sqrt{z\log(2z)}$. The prime number theorem gives total weight $z+o(z)$ up to $z$. At each retained $y$ at least $(1-3/C-o(1))z$ weight remains after discarding the unavailable primes, the primes below $\sqrt z$, and the primes at which $u$ has a root in $K$. Dividing by $\log z$ and using $\pi(z)\sim z/\log z$ proves the fraction asserted above. [Brun–Titchmarsh inequality](https://encyclopediaofmath.org/wiki/Brun-Titchmarsh_theorem)

## Full coverage and the number of representations

Now suppose $Y_b(y)\le e^{0.20b}$ at $b=\lfloor\sqrt m\rfloor$. Padding the sites transfers this prefix to $u$, so its first collision has degree $O(\sqrt m)$ and is divisible by $P$. The number of possible $P$ is at most $\exp(O(\sqrt m))$ by enumerating the signed collision polynomials. The norm packing bound in the archimedean embedding box gives $\log Y_m(u)\le mH(u)+O(d\log(2m))$. For this bound one can partition into cells of side $1/4$ in real and imaginary coordinates, since a nonzero integral difference within a cell would have absolute norm less than one. We obtain $0.179\le H(u)<0.204$ for all sufficiently large $m$.

For every $17\le q\le z$ at which the binomial is irreducible, let $F=\mathbb Q(\omega)$, of degree $qd=O(\sqrt m\log\log m)$. Give each of the $8m$ binary digits at $\omega$ an independent fair law, with endpoint distribution $\nu$. The Gaussian collision inequality gives

```math
       \sum_{v\in\mathcal O_F} \nu(v)^2\le \exp(-8mG(H(\omega)))
                     \le \exp(-8m\cdot0.1769).
```

Here $H(\omega)=H(u)$, $G$ is increasing, and $G(0.179)\ge0.179-\log(1+2/(\exp(\pi^2e^{-0.358})-1))>0.1769$. [Finite fair-binary collision bound, equation (6)](../../solved-conjectures/research/lehmer-mahler-measure/total-variation-cutoff-at-degree-one-primes-of-a-fixed-algebraic-unit.md#high-fourier-moments-and-disjoint-complete-binary-sums)

The product $V$ of the embedding box radii satisfies $\log V\le qd\log(8m)+8mH(\omega)\le1.632m+o(m)$. The discriminant of $P(Z^q)$ has log absolute value $O(qd\log(qd)+qdH(\omega))=o(m)$ by Mahler's discriminant bound. Thus every marked root modulo $p$ gives a degree-one prime ideal for large $p$, and the absolute field discriminant $\Delta_F$ is $X^{o(1)}$. The rectangular additive large sieve bounds the sum of the squared nontrivial Fourier coefficients of the reduced law, over all dyadic primes and their degree-one ideals, by

```math
              C_0^{qd}(V+\Delta_F X^2)\sum_v\nu(v)^2
                        \le X^{\,2-8(0.1769)/(2\log2)+o(1)} .
```

After summing over the $\exp(o(m))$ candidates and exponents, the primes with any nontrivial Fourier square sum exceeding $X^{-0.005}$ number $O(X^{0.99})$. At each remaining mark the $16m$-digit law is the convolution of the $8m$-digit law with its nonzero scalar multiple by $w^{8m}$. Cauchy–Schwarz bounds the sum of the absolute values of its nontrivial Fourier coefficients by $X^{-0.005}$. Fourier inversion gives relative pointwise error $O(p^{-0.004})$ and every residue occurs. [Rectangular sieve with field and dimension dependence](../../solved-conjectures/research/lehmer-mahler-measure/simultaneous-pointwise-mixing-at-prime-reductions-of-small-measure-units.md#a-rectangular-large-sieve-with-the-discriminant-visible)

Conversely, if $q$ is coprime to $p-1$ and $u=v^q$ in $K$, reduction of the integral unit $v$ at the marked degree-one ideal gives precisely $w_q$. The same discriminant argument for $P$ ensures that this ideal exists. Now $H(v)=H(u)/q$, and the embedding box at $v$ gives

```math
             \log Y_{16m}(w_q)\le (16m/q)H(u)+O(d\log(2m)).
```

In particular for every $17\le q\le z$ coprime to $p-1$ there are only two possibilities at these primes and marks. The word covers the whole group with the stated representation estimate, or $Y_{16m}(w_q)\le p^{0.139}$. Full coverage detects exactly the prime exponents for which $u$ has no $`q`$th root in $K$. The count at the same width $16m$ distinguishes these possibilities for all the tested primes at once.

## Eight blocks suffice and seven can fail

Under the short-prefix condition the full-coverage assertion improves to width $8m$ with representation counts $2^{8m}p^{-1}(1+O(p^{-0.001}))$. Continue with an irreducible binomial, $\alpha=\omega$, $F=\mathbb Q(\alpha)$ and $f=[F:\mathbb Q]$. Choose the first dyadic $k$ with $k/e=4$, where $e=[F:\mathbb Q(\alpha^k)]$. The quotient starts at one, stays fixed or doubles at each step, and tends to infinity since $e\le f$. Thus $k=4e\le4f$, and the log measure of $\alpha^k$ is $4H(\alpha)$.

Take $t=\lfloor8m/k\rfloor$ and use the first $kt$ sites. Split the $k$ residue classes modulo $k$ into four consecutive groups of $e$ classes each. In one group the native fair law $\lambda$ is a scalar multiple of a sum of $e$ independent length-$`t`$ words at $\alpha^k$, with multipliers $1,\alpha,\ldots,\alpha^{e-1}$ linearly independent over $\mathbb Q(\alpha^k)$. This also factors the squared-atom sum of the twofold convolution $`\lambda*\lambda`$ into a product of $e$ squared-atom sums. The Gaussian inequality for two convolutions gives
```math
        \sum_v (\lambda*\lambda)(v)^2
        \le \exp(-etG_2(4H(\alpha))),\qquad
        G_2(s)=s-\log\frac{\Theta(e^{-2s})}{\Theta(1)} .
```
Here $\Theta(a)=\sum_{n\in\mathbb Z}\exp(-2\pi^2an^2)$. Poisson summation shows $G_2$ is increasing, by expressing it as the log ratio of Gaussian sums at variances $1$ and $e^{-2s}$ on the original lattice. Since $H(\alpha)\ge0.179$, the elementary bound $G_2(0.716)\ge0.716-\log(1+2/(\exp(2\pi^2e^{-1.432})-1))>0.698$ applies. Also $et=2m+O(f)$. [Gaussian inequality for convolution powers, equation (6)](../../solved-conjectures/research/lehmer-mahler-measure/total-variation-cutoff-at-degree-one-primes-of-a-fixed-algebraic-unit.md#high-fourier-moments-and-disjoint-complete-binary-sums)

The convolution has coordinate box radii at most $16m\max(1,|\sigma\alpha|)^{8m}$ at embedding $\sigma$, so $\log V\le1.632m+o(m)$. Apply the same rectangular sieve to $`\lambda*\lambda`$. The sum of nontrivial fourth powers of the Fourier coefficients of $\lambda$ over the primes and degree-one markings is at most $X^{2-0.698/\log2+o(1)}$. Summing over all four groups and the catalog and excluding fourth-power sums above $X^{-0.002}$ costs $O(X^{0.998})$ primes. Hölder's inequality bounds the sum of the absolute values of the product of the four nontrivial Fourier coefficients by $X^{-0.002}$. Adding the remaining independent digits preserves this bound. Fourier inversion proves the stated uniform estimate.

The integer multiplier eight is sharp in this size window. Use the real Salem root of $P=X^{10}-X^6-X^5-X^4+1$, with $0.1958<H(u)<0.1960$. A positive fraction of primes in each sufficiently large dyad have retained odd high-order reductions of $u$ with the prefix bound. For every $q\le C\log\log m$, any finite-field $`q`$th root over such a mark lifts as a root $\omega$ of a factor of $P(X^q)$ of degree at most $10q$, with $H(\omega)\le H(u)$. The fixed-width embedding box therefore gives $\log Y_{7m}(w)\le 7m\cdot0.196+O(q\log(2m))<\log p$ simultaneously at all these roots. Thus seven blocks fail to cover along this positive-proportion family at every tested spacing. [Boyd's table, entry 5](https://www.cecm.sfu.ca/organics/papers/boyd/paper/html/Salem.html) · [Prime reductions of the degree-ten example](when-eight-independent-lanes-cover-the-entire-prime-field.md#which-level-first-covers)

## Spacings below any prescribed divergent cutoff

One can prescribe any integer cutoff $z=z(m)\to\infty$ with $z\le4\log\log m$ and still obtain full coverage for a fraction $1-o(1)$ of all primes up to $z$. Use the short-prefix condition at the following width in place of $\lfloor\sqrt m\rfloor$:

```math
              b=\min\{\lfloor\sqrt m\rfloor,\lfloor\exp(\exp(\sqrt z))\rfloor\}.
```

Indeed $b\to\infty$ and $d=O(b)$, so the sum of the logs of all the prime exponents at which $u$ has a root in $K$ is at most $3\log\log(3d)+O(1)=O(\sqrt z)$. The same prime progression estimate removes another $o(z)$ in logarithmic weight. The degree, discriminant and catalog costs in the full-coverage proof only decrease. Thus on a density-one set of primes every retained mark passing this prefix test gives the full uniform representation estimate for a fraction $1-o(1)$ of prime spacings up to $z$. If a larger divergent cutoff is given one may first take its minimum with $4\log\log m$ to obtain a successful spacing within that cutoff.

Every fixed source used in the failure construction below passes this extra test eventually, since $b\to\infty$. If $b$ were held fixed, its collision would force the recovered unit to have bounded degree. In particular every unit of degree at least $b$ has all $2^b$ distinct prefix sums, so the prefix cap at that fixed width excludes those units. The variable-width theorem therefore gives no compactness argument for a constant cutoff.

## The fixed finite question

Consider a finite set of primes $q\ge17$. For this statement take retained marks with the short-prefix bound and order coprime to every prime in the set. Use the canonical $`q`$th root in the subgroup generated by $y$. This definition still gives a root when $q$ divides $p-1$.

Lehmer's conjecture is equivalent to the existence of such a fixed nonempty set for which every indicated mark on a density-one set of primes has $Y_{16m}(w_q)\ge p^{0.14}$ for at least one member. If there is a gap $`H_*>0`$, choose one prime $`q>0.204/H_*`$ with $q\ge17$. The lifted $u$ cannot have a $`q`$th root in $K$, and the full-coverage proof works at every root reducing over $y$ for this fixed $q$.

If there is no gap, fix any finite set and let $D$ be its product. Choose a unit $\beta$ of arbitrarily small positive measure such that every positive power generates $\mathbb Q(\beta)$. Take $k$ a multiple of $D$ with $0.19<kH(\beta)<0.190001$, and use the fixed source $u=\beta^k$. Its selected reductions have order coprime to $2k$ and occur on a positive proportion of the primes in every sufficiently large dyad. They are retained and obey the short-prefix condition by the fixed-source bounds at all large widths. Each canonical $w_q$ is the image of $\beta^{k/q}$, so the embedding boxes give $Y_{16m}(w_q)\le p^{0.130}$ simultaneously, using $16\cdot0.190001/(17\cdot2\log2)<0.130$. This establishes the reverse implication. The unconditional result allows spacings increasing like $\log\log\log p$. A fixed bound for the spacings remains open. [Fixed-source construction and prime densities](one-prescribed-power-of-a-slope-of-the-ordinary-subset-sum-grid.md#ordinary-witnesses-in-the-fixed-size-window)

There is a quantitative version for each prescribed finite set with product $D$. If $`DH_*\ge0.204`$, full coverage at one of its spacings follows on a density-one set of primes: otherwise all the binomials would be reducible and the simultaneous root would have positive log measure below $0.204/D$. Conversely the lower bound $p^{0.14}$ for this set implies $`H_*\ge0.017/D`$. To see this, any nontorsion unit of log measure below $0.017/D$ gives a power-stable source $\beta$ of no larger measure by descent. The step $DH(\beta)<0.017$ allows a multiple $k$ of $D$ with $0.183<kH(\beta)<0.20$. Here $G(0.183)>0.1808$, so the reductions are retained, and $16\cdot0.20/(17\cdot2\log2)<0.136$ makes all their indicated words too small.

Under failure of Lehmer, every prescribed pattern of the two outcomes on a finite set of primes $q\ge17$ occurs on a positive fraction of primes in every sufficiently large dyad. Choose $\beta$ also primitive modulo roots of unity in the unit group of $K=\mathbb Q(\beta)$. In choosing $k$, impose $k=0\bmod q$ for each desired small count and $k=1\bmod q$ for each desired full count. The Chinese remainder theorem and arbitrarily small $H(\beta)$ allow $0.19<kH(\beta)<0.190001$ in that progression. Select degree-one reductions of $\beta$ with order coprime to $2kD$, and remove the sieve exceptions. At the primes dividing $k$ the canonical roots give the small counts as above. At the other tested spacings primitivity in the free unit group implies $\beta^k$ has no $`q`$th root in $K$. The irreducible binomial then gives the pointwise representation estimate at its canonical root. [Primitive descent and canonical reduction](one-prescribed-power-of-a-slope-of-the-ordinary-subset-sum-grid.md#ordinary-witnesses-in-the-fixed-size-window)
