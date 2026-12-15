# Mixing fair words and uniform distinct subset sums at the covering cap

Take a prime $p$, $n=\lceil\log_2p\rceil$ and any list $v_1,\ldots,v_n$ in $\mathbb F_p$ with a nonzero entry. Let $A$ be its set of distinct binary subset sums and $b$ the least integer with $bA=\mathbb F_p$. Use either the law $F$ of a word with independent fair bits or the uniform law $U$ on $A$. For either law $J$ write $D_J(h)=1-|\widehat J(h)|^2$ and $\gamma_J=\min_{h\ne0}D_J(h)$. All constants below are absolute.

At every frequency, including repeated generators and any multiplicities of the word sums,

~~~math
                 D_F(h)/(2n)\le D_U(h)\le C n D_F(h).                  \tag{1}
~~~

Let $T_{\rm TV}$ be the first number of independent steps at which total variation distance from the uniform measure is at most $1/4$. Let $T_\infty$ use the criterion $`\max_a|pJ^{*t}(a)-1|\le1/2`$. Then $T_{\rm TV}\le T_\infty$, and the bounds uniform in the list are

| Law | Lower bound for $T_{\rm TV}$ | Upper bound for $T_\infty$ |
| --- | --- | --- |
| Fair words | $c\max(1,b^2/n^2)$ | $C n(b+1)^2$ |
| Uniform distinct sums | $c\max(1,b^2/n^3)$ | $C n^2(b+1)^2$ |

Thus the two mixing times and both inverse spectral gaps have logarithm $2\log b+O(\log(2n))$. At any positive limiting exponent for $b$ as a power of $p$, both walks have exactly twice that mixing exponent. For arbitrary lists the bounds also apply when $b$ is too small to separate its logarithm from the error.

## Comparing the two Fourier readings

Put $\chi(a)=e^{2\pi iha/p}$, let $t_j\in[-1/2,1/2]$ represent $hv_j/p$ modulo one, and set $E=\sum_j t_j^2$. Independence gives $D_F=1-\prod_j(1-\sin^2(\pi t_j))$. In particular $D_F\ge1-e^{-4E}$, and $|\widehat F(h)|\le e^{-2E}$.

Delete site $j$ and call the remaining support $B$. Then $A=B\cup(B+v_j)$ and $|B|\ge|A|/2$. For the mean $z=\mathbb E_U\chi$,

~~~math
 |B|\,|1-\chi(v_j)|^2
 \le 2\sum_{a\in B}\big(|\chi(a)-z|^2+|\chi(a+v_j)-z|^2\big)
 \le4|A|D_U .
~~~

So $\sin^2(\pi t_j)\le2D_U$ and summing gives the first inequality in (1). In the other direction take two independent uniform elements of $A$, choosing any binary representative of each. Their difference has lifted phase of magnitude at most $\sum_j|t_j|$. The identity $D_U=\tfrac12\mathbb E|\chi(a)-\chi(a')|^2$ gives $D_U\le\min(1,2\pi^2 nE)$. Combining with $D_F\ge1-e^{-4E}$ proves (1).

There is an exact lower bound for the number of near-invariant frequencies which does not depend on the number of positions. For either law and every $0\le s\le1$,

~~~math
  \#\{h:D_J(h)\le s\}\ \ge \min\!\left(p,1+2\left\lfloor\sqrt{s/\gamma_J}\right\rfloor\right).
                                                                        \tag{2}
~~~

Indeed $\sqrt{D_J(h)}$ is $1/\sqrt2$ times the $L^2$ norm of $\chi_h(a-a')-1$ for two independent steps. The triangle inequality shows subadditivity in $h$. Integer multiples of one minimizing frequency therefore give (2), since it generates the prime group. This estimate concerns the population at multiples of the actual spectral gap and does not presume a source field.

## Covering and mixing at the original width

Let $`\Lambda=\{w\in\mathbb Z^n:\sum w_jv_j=0\pmod p\}`$. Its Euclidean covering radius $\rho$ satisfies $(b-1)/2\le\rho\le\sqrt n(b+1)/2$. For the lower bound, one coset misses $[0,b-1]^n$, so its distance from the center of that cube exceeds $(b-1)/2$. For the upper bound round the coordinates of any real vector minus $(b/2,\ldots,b/2)$ to an integer vector $w$. Some point of $[0,b]^n\cap\mathbb Z^n$ represents the negative of the class of $w$. Adding that point to $w$ gives the required nearby lattice point.

Banaszczyk's Euclidean transference theorem gives a nonzero vector of $`\Lambda^*`$ with norm at most $n/(2\rho)$. The dual is the union of integer translates of the phase vectors $`(t_j(h))_j`$. If $b>2n+1$ the vector is nonintegral, so represents a nontrivial frequency with $E\le n^2/(b-1)^2$ after centering. Hence $\gamma_F\ll n^2/b^2$ and $\gamma_U\ll n^3/b^2$, also for smaller $b$ by $D_J\le1$. Conversely, for every nonzero frequency the farthest residue from zero must be reached from $bA$, giving $b\sum_j|t_j|\ge\lfloor p/2\rfloor/p\ge1/3$. Thus $\gamma_F\gg1/(nb^2)$ and (1) gives $\gamma_U\gg1/(n^2b^2)$. Since total variation is at least $|\widehat J(h)|^t/2$, the claimed lower time bounds follow, using $T_{\rm TV}\ge1$ for large defects. [Banaszczyk, Euclidean transference](https://doi.org/10.1007/BF01445125)

For the upper bounds periodize the Gaussian $`e^{-\|z\|^2/(2\sigma^2)}`$ on $\Lambda$ and call its sum $K_\sigma(z)$. By translating to the nearest lattice point and pairing $v$ with $-v$, one obtains $K_\sigma(z)\ge e^{-\rho^2/(2\sigma^2)}K_\sigma(0)$ using $\cosh u\ge1$. Averaging over one period and applying the Gaussian Poisson formula gives

~~~math
       \sum_{u\in\Lambda^*\setminus\{0\}}
            e^{-2\pi^2\sigma^2\|u\|^2}
          \le e^{\rho^2/(2\sigma^2)}-1 .
~~~

The centered vectors of the nonzero frequencies are distinct nonzero dual vectors. For fair words $\sum_{h\ne0}|\widehat F(h)|^t$ is at most this theta tail when $2t\ge2\pi^2\sigma^2$. Taking $\sigma^2=4\rho^2$ gives an upper bound below $1/4$. For the uniform law, (1) gives $|\widehat U(h)|^t\le e^{-ct\min(E,1)/n}$. On $E\le1$ the same theta estimate applies as soon as $t\ge C n\rho^2$. The remaining frequencies contribute at most $p e^{-ct/n}\le1/4$ for $t\ge C n\log(4p)$. Fourier inversion now proves the table, since $\log p\le n\log 2$.

For the geometric list $v_j=x^{j-1}$, suppose $`\mathop{\mathrm{ord}}_p(x)\ge n`$ and set $g=\log|A|/n$. The all-prime cap estimate yields for either law, at $n\ge256$,

~~~math
 \frac{\log T_\infty}{\log p}
 \le 2\max\!\left(8e^{-g^{-1/3}},
                4\sqrt{\frac{\log(8n)}{\log p}}\right)
               +O\!\left(\frac{\log n}{\log p}\right).
~~~

In particular both laws mix in $p^{o(1)}$ steps on every sequence with $g\to0$. A lower bound on either mixing time by $p^\eta$ at the same marks, with fixed $0<\eta\le1$ and $p$ sufficiently large in terms of $\eta$, would give $g\ge[\log(32/\eta)]^{-3}$ there. The possibility of slow growth with subpower mixing time remains open. [All-prime covering bound, equation (5)](a-finite-degree-cutoff-when-capped-subset-sums-miss-one-residue.md#a-degree-cutoff-that-grows-with-the-prime)

The factor of order $n$ in the upper comparison of (1) has the right exponent even for high-order geometric lists. For a fixed Salem number $1<\alpha<\sqrt2$ of degree $d$, the near-unit eigenvalue counts give $\gamma_U/\gamma_F\asymp_\alpha n^{(d-2)/d}$ at its scalar reductions. This comes from covariance volumes $\asymp_\alpha\alpha^n n^{d-2}$ and $\asymp_\alpha\alpha^n n^{(d-2)/2}$, respectively, each entering the gap to power $2/d$. The same asymptotics apply at ceiling width, since changing the length by one preserves the embedding scales and full-width norm lifting. The signed shifts of the plastic cubic give Salem numbers in this interval of unbounded degree. For each fixed source the reductions of order less than $n$ exclude only a density-zero set of primes by the norms of the first $n$ powers minus one. Thus replacing $n$ by $O(n^{1-\epsilon})$ in the upper comparison for all these inputs would fail for any fixed $\epsilon>0$, by taking $d>2/\epsilon$. [Near-unit spectral counts for the two laws](../2026-12-09/the-near-unit-frequency-annuli-of-the-ordinary-subset-sum-cayley-graph.md) · [Plastic-seed shifts and their degree asymptotics](two-terms-for-the-gaussian-degree-sum-of-the-plastic-seed.md)

In this fixed Salem class the two mixing times satisfy

~~~math
 b\asymp_\alpha (p/|A|)^{1/d},\qquad
 T_{{\rm TV},U}\asymp_\alpha T_{\infty,U}\asymp_\alpha b^2,\qquad
 T_{{\rm TV},F}\asymp_\alpha T_{\infty,F}\asymp_\alpha n^{1-2/d}b^2 .
~~~

Indeed, after multiplying by an order unit, the native endpoint set lies in a translate of an integer cube of side $O_\alpha(|A|^{1/d})$ and contains a translate of an integer cube of side $\gg_\alpha |A|^{1/d}$. The kernel ideal $I$ of one scalar evaluation has index $p$ in the order's integral power basis. Minkowski gives a nonzero $v\in I$ of length $O_\alpha(p^{1/d})$. Its first $d$ multiples by powers of $\alpha$ remain in $I$, are a real basis, and have the same order of magnitude as an upper bound on their lengths. Rounding coefficients in that basis bounds the covering radius by $O_\alpha(p^{1/d})$. Sums of the inner lattice cube therefore give full coverage at the stated cap, while counting lattice points in the sum of the outer cubes gives the lower bound. For either law the near-unit eigenvalue count above is $O_\alpha(1+(s/\gamma_J)^{d/2})$ for $s\le c_\alpha$. At $t=C_\alpha/\gamma_J$, summing Fourier magnitudes on the bands $2^k\gamma_J\le D_J<2^{k+1}\gamma_J$ costs at most $\sum_{k\ge0}O_\alpha(2^{(k+1)d/2}e^{-C_\alpha 2^k/2})$, as small as desired. The remaining frequencies contribute at most $p e^{-c_\alpha t/2}=o(1)$, since $1/\gamma_J$ grows as a positive power of $p$ for each fixed source. Together with the single-frequency lower bound this proves the time estimates. As $d$ increases the power $1-2/d$ approaches one, showing that the factor $n$ in the universal fair-word mixing upper bound also has the right exponent.
