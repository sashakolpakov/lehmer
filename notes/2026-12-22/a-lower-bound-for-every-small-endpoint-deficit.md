# A lower bound for every small endpoint deficit

Let $p$ be an $n$-bit prime and $x$ have order $r\ge n$ in $`\mathbb F_p^\times`$. For a set of positions $A$ let $`\mu_A`$ be the law of $`\sum_{i\in A}B_i x^i`$ for independent fair bits. Write

~~~math
        d_k=\mathbb E_{|A|=k}\frac12\sum_y|\mu_A(y)-\mu_A(y-1)| ,
~~~

with a uniform $k$-element set in $`\{1,\ldots,n-1\}`$. This is the [unmatched fraction at step one](one-endpoint-on-a-uniform-set-of-fixed-size.md). Let $`h_n`$ be the least positive log Mahler measure of an algebraic unit of degree at most $n$.

## The lower bound

At any sequence of inputs with $n\to\infty$, $`1\le k<n`$,

~~~math
        \limsup\max\left\{\frac{k}{n},\frac{3k}{r}\right\}<1,
                           \qquad d_k\to0,
~~~

we have

~~~math
 \boxed{\displaystyle
    d_k\ge\left(\frac2{\sqrt\pi}-o(1)\right)
                 \sqrt{\frac nk\max\left\{h_n,\frac{2\ln p}{r}\right\}}.}     \tag{1}
~~~

In particular this applies to $k/n\to0$ and to every fixed sampling fraction strictly between zero and one third. For $r/n\to\infty$ it applies at every fixed sampling fraction strictly below one. No closeness to a minimizing rate is assumed. For each fixed $`0<c<1/3`$ there is a constant $c'>0$ such that at $k=\lfloor cn\rfloor$ the unmatched fraction is at least

~~~math
        c'\max\left\{\left(\frac{\ln\ln n}{\ln n}\right)^{3/2},
                                     \sqrt{n/r}\right\}
~~~

at every sufficiently large input. Indeed use the [degree bound (3)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md#the-degree-and-discriminant) in (1) on any sequence contradicting this assertion.

The coefficient of $`\sqrt{nh_n/k}`$ in (1) agrees with the [fixed-size asymptotic (6)](one-endpoint-on-a-uniform-set-of-fixed-size.md#the-sharp-profile-near-the-minimum) when $`s=n^{-1}\ln|\mathop{\mathrm{supp}}\mu_{\{0,\ldots,n-1\}}|`$ satisfies $s\to0$, $`s/h_n\to1`$ and $k/(ns)\to\infty$. The lower bound alone does not establish a fixed positive unmatched fraction.

## Extending the observation until a lift is accurate

Use natural logarithms. Let $S$ be the log of the full binary support on the first $n$ powers. By the [periodic estimate (1) and binary shattering](one-endpoint-on-a-uniform-set-of-fixed-size.md#the-fixed-size-estimate), the largest number of sites having distinct subset sums is at most $4(k+1)$ eventually, since $`d_k<1/2`$. Thus

~~~math
             S\ll k\ln(en/k).
~~~

The [one-in-sixty-eight estimate (2)](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) and the degree bound give $S\gg n/\ln^3 n$, so $k\gg n/\ln^4 n$.

Put $`D=\max(d_k,1/n)`$ and $L=\ln(1/D)$. Fix $\epsilon>0$ sufficiently small in terms of the strict margin in the hypothesis. Set

~~~math
 z=\frac{(1+\epsilon)k}{n-1},\qquad
 z_0=\max(z,L^{-3}),\qquad
 w=\lfloor n/\sqrt D\rfloor,\qquad v=D^{1/16}.
~~~

Both densities are below one eventually. At any length $m\ge n$, sample the positions $1,\ldots,m-1$ independently at any density $a\ge z$. The mean endpoint distance is at most

~~~math
                   d_k+e^{-c_\epsilon k}.                              \tag{2}
~~~

Indeed on the first $n-1$ available positions the sample size is below $k$ with probability at most the indicated binomial tail. Conditional on the size it is uniform, and adding positions contracts total variation.

Write $`f_m(a)`$ for the expected entropy of the binary sum on a known mask of density $a$ on all $m$ sites starting at zero. The increment $`f_m-f_{m-1}`$ is $a$ times the mean information about a forced endpoint bit, by conditioning on its inclusion and shifting the other powers. By the [information bound (2)](a-common-set-of-positions-for-matching-every-power.md#the-two-entropy-estimates), the latter information is at most $\ln2$ times (2). Since $`f_n(a)\le an\ln2`$ and $wD=o(n)$,

~~~math
                       f_w(z_0)\le z_0 n\ln2+o(n).                    \tag{3}
~~~

On the full list of $w$ powers, with relation lattice $\Lambda\subseteq\mathbb Z^w$, put

~~~math
 C_t(w)=\min_{M\subseteq\Lambda}
            \{\ln\det M+t(w-\mathop{\mathrm{rank}} M)\},\qquad B=C_v(w).
~~~

Determinants are covolumes in the spans. We have

~~~math
                    B\le z_0\ln p+o(n).                              \tag{4}
~~~

In fact entropy dominates negative log collision probability. Jensen and Fourier inversion bound $`f_w(z_0)`$ below by minus the logarithm of

~~~math
 \frac1p\sum_{b\bmod p}\prod_{j\lt w}
           (1-z_0\sin^2(\pi b x^j/p))
 \ \le\ \frac1p\sum_{b\bmod p}
        \exp\left(-\frac{z_0}2\sum_{j\lt w}(1-\cos(2\pi b x^j/p))\right).
~~~

Apply the [arbitrary-list scalar estimate (3)](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#a-scalar-estimate-on-arbitrary-subsets) with auxiliary integer $`a_0=\lfloor D^{-1/8}\rfloor`$. Here $`v\le a_0^{-1/2}`$ and $`z_0/2\ge(\ln a_0)^{-6}`$ eventually. This gives $`f_w(z_0)\ge(1-o(1))B`$ and proves (4). This step permits repeated powers.

Let $b$ be the codimension of the greatest-rank minimizer at $v$. We have $`B<wv/4`$ eventually. By the [active-coordinate estimate (11)](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#before-saturation-in-the-prime-field),

~~~math
             1\le b\ll B/L=o(n),\qquad C_1(w)\le B+b .
~~~

The lower bound follows from $`B<\ln p`$, since a full rank trial costs at least $\ln p$. In fact $`w<r`$. Otherwise by monotonicity in the width and the [full cycle slope (1), (5)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#exact-transfer-over-the-prime-field),

~~~math
             C_1(w)\ge C_1(r)\ge\min\{r(\ln2)/3,\ln p\}.
~~~

This contradicts (4) and the choice of $\epsilon$, since $`z_0 n`$ is below both $r/3$ and $n$ by a fixed positive fraction of $n$. This is the only use of the restriction on $3k/r$.

Set $U=(\ln p-B)/(4b)$. Then $U\gg L$ and $`B+2bU<\ln p`$. Here and below constants may depend on the margin. The [lifting lemma (12)–(13)](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#before-saturation-in-the-prime-field) at width $w$ gives a nontorsion unit $\alpha$ reducing to $x$ of degree $d\le b$ and log measure

~~~math
                         h_n\le H\le B/w\ll\sqrt D .                 \tag{5}
~~~

The minimizing lattices agree at the prime and the unit through threshold $U$. In particular $`D=d_k`$ eventually by the degree bound. Also $U\gg\ln(1/z)$, immediately if $z\ge D$. If $`z<D`$, then by subadditivity and the [binary estimate (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md),

~~~math
        B\le48\lceil w/n\rceil S\ll n\sqrt z\ln(e/z),
~~~

so $U\gg n/b\gg L/(\sqrt z\ln(e/z))$, which suffices.

## Entropy lost in reduction

Project orthogonally off the greatest-rank minimizer at $U$ on the full $w$ sites, using projection $P$. Let $\Gamma=P\Lambda$. Every rank-$`j`$ sublattice of $\Gamma$ has covolume at least $e^{Uj}$, by lifting it together with the minimizing lattice and testing optimality. In particular $e^{-U}\Gamma$ is weakly stable.

Fix any mask of these sites. Let $Z$ be the projection of the word of fair bits on the mask, with zeros elsewhere, and write $\mu$ for its law. Equal projections imply equal native sums at $\alpha$, because the minimizing lattice consists of native relations. The prime sum is equivalent to $Z\bmod\Gamma$. Indeed if two projections differ by the projection of a relation, subtract that relation and use the preceding implication and reduction. Thus the entropy lost from the native sum to the prime sum is at most

~~~math
 \begin{aligned}
 \mathsf H(Z\mid Z\bmod\Gamma)
    &\le \ln\sum_{g\in\Gamma}\sum_y\sqrt{\mu(y)\mu(y+g)}
       \le \ln\sum_{g\in\Gamma}e^{-\|g\|^2/2}
       \ll w\exp(-c e^{2U}).
 \end{aligned} \tag{6}
~~~

For the first inequality bound Shannon entropy by the Rényi entropy of order $1/2$ in each class, then use Jensen. For the second put $Y=Z-\mathbb E Z$. Independence gives $`\mathbb E e^{\langle a,Y\rangle}\le e^{\|a\|^2/8}`$ since $P$ is an orthogonal projection. Multiplying the two factors inside the square root by opposite exponential tilts and applying Cauchy gives, for any $a$,

~~~math
   \sum_y\sqrt{\mu(y)\mu(y+g)}
          \le e^{-\langle a,g\rangle/2}
              \left(\mathbb E e^{-\langle a,Y\rangle}
                    \mathbb E e^{\langle a,Y\rangle}\right)^{1/2}.
~~~

Take $a=2g$. The last inequality in (6) is the [weakly stable Gaussian bound (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice).

At density $z$ write $`f_m^*(z)`$ for the expected entropy at $\alpha$. For $n\le m\le w$ let $`J_m^*,J_m`$ be the respective mean informations about a forced first bit at the unit and at the prime, with the rest sampled at density $z$. By data processing $`J_m^*\ge J_m`$. The two increment identities and (6) give

~~~math
 z\sum_{m=n}^w(J_m^*-J_m)\le f_w^*(z)-f_w(z)\ll w\exp(-c e^{2U}).
~~~

Thus for some $m\in[n,w]$ the information difference is $o(D^2)$, since $U\gg L+\ln(1/z)$ and $w/n\to\infty$. The mean unmatched fractions at this length differ by $o(D)$. In fact each is the expected absolute conditional mean of the forced bit's sign. By the information chain rule and conditional Pinsker the mean square difference of these two conditional means is at most $`2(J_m^*-J_m)`$. Hence (2) gives for the native mean distance

~~~math
                           d^*\le(1+o(1))d_k .                       \tag{7}
~~~

## A contracting observation

Use the [contracting linear functional (4)](the-sharp-unmatched-fraction-at-an-endpoint.md#a-linear-observation-of-the-endpoint-sign). On powers of $\alpha$ its real weights $`w_j`$ satisfy

~~~math
 w_0=1,\qquad |w_j|\le1,\qquad
 \sum_{j\ge0}w_j^2=1/\rho,\qquad \rho=1-e^{-2H}\sim2H.
~~~

Apply this functional to the unforced sum, subtract its conditional mean given the mask, and multiply by two. The result is

~~~math
            X=\sum_{1\le j\lt m}\mathbf 1_{j\in A}w_j X_j
~~~

for independent fair signs $`X_j`$ independent of the mask. Its variance is at most $\sigma^2=z/\rho$. A translation by one of the native sum shifts $X$ by two with the mask unchanged. Consequently for every positive integer $l$,

~~~math
                  l d^*\ge\Pr\{-l\lt X\le l\}.                         \tag{8}
~~~

Indeed total variation at displacement $l$ is at most $l$ times that at one by the triangle inequality, and testing the half-line through $l$ gives the displayed probability. One may apply the test at fixed mask and then average.

We must have $\sigma\to\infty$, since bounded variance on a subsequence would give a positive lower bound in (8) for some fixed $l$ by Chebyshev. Choose any fixed $a>0$ and $l=\lfloor a\sigma\rfloor$. On a subsequence where $`\mathop{\mathrm{Var}}(X)/\sigma^2\to t\in[0,1]`$, the normalized sum $X/\sigma$ tends in distribution to a centered normal of variance $t$. For $t>0$ this follows from the triangular array central limit theorem since the independent summands are bounded by $1/\sigma$ after scaling. For $t=0$ use Chebyshev. Thus (8) yields

~~~math
          \liminf \sigma d^*\ge (2\Phi(a)-1)/a ,
~~~

where $\Phi$ is the standard normal distribution function. Let $a\downarrow0$ and apply (7). We obtain $`d_k\ge(2/\sqrt\pi-o(1))\sqrt{H/z}`$.

Finally $H\to0$, so the minimal polynomial is reciprocal by [Smyth's theorem and the two-root argument](../2026-12-16/exact-counts-on-doubling-cosets-and-the-order-divisors-of-a-slow-word.md#an-all-prime-bound-using-divisors-of-the-order). Thus $x$ and $x^{-1}$ are distinct roots modulo $p$. The nonzero resultant against $T^r-1$ is divisible by $p^2$, giving $2\ln p\le rH+d\ln2$. Since $d=o(n)$, this proves (1) on letting $\epsilon\downarrow0$.

The same argument gives an order-divisor improvement. In (1) the term $2\ln p/r$ can be multiplied by

~~~math
        \max_{a\mid r,\ \varphi(a)\le\sqrt{\ln(1/d_k)}}
                                  \frac a{\varphi(a)} .
~~~

Indeed use $`\Phi_a(T^{r/a})`$ in the resultant instead. Its log coefficient one-norm is at most $\varphi(a)\ln2$, and $d\ll n/L$ makes the total error $o(n)$ uniformly on the indicated divisors. This rules out a vanishing unmatched fraction at the corresponding short orders. The degree term in (1) still leaves the absolute exponential growth question open.
