# The prime mean near the plastic subset-sum cutoff

Let $Y_a(x)$ count all distinct binary subset sums on the first $a$ powers of a nonzero element of the prime field, starting at one. At a prime $p$ take $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$. Count $x$ in $N_t(p)$ when its order exceeds $2(a-1)^2$, $Y_a(x)<e^{ta}$, and the full set of sums is strictly smaller than the product of the sum counts in the residue classes of positions modulo every prime $\ell<a$. Write $\mathbb E_X$ for the mean over $X<p\le2X$ and $A=\lfloor\log_2\lceil\log_2X\rceil\rfloor$. Throughout the dyad $A\le a\le A+1$. [Cardinality criterion and the interpretation of the strict comparisons](a-prime-average-using-only-cardinalities-of-subset-sums.md)

Let $\theta>1$ solve $\theta^3=\theta+1$, and put $t_0=\ln\theta$. There is an absolute $\delta_0>0$ such that, uniformly for $0\le\delta\le\delta_0$ as $X\to\infty$,

```math
  \mathbb E_X N_{t_0-\delta}(p)\ \ge  \frac{2}{t_0}\ln\frac{1}{\delta+(\ln A)^2/A}-O(1).
```

In particular the lower bound at the critical cutoff is $(2/t_0)(\ln A-2\ln\ln A)-O(1)$. At fixed $\delta>0$, the limiting prime mean is at least $(2/t_0)\ln(1/\delta)-O(1)$. For each fixed $t_0<t<\ln2$, the following stronger lower bound holds.

```math
 \liminf_{X\to\infty}\frac{\ln A}{A}\,\mathbb E_XN_t(p)
       \ \ge\ 4\min\{t-t_0,(\ln2)/3\}.
```

## A six-term return that meets every prime stride

Write $g(T)=T^3-T-1$ and $`g^*(T)=1-T^2-T^3`$. For every sufficiently large integer $m$, the signed polynomial $`W_m(T)=T^m g(T)-g^*(T)`$ has one root $\tau_m>1$ outside the closed unit disk. Indeed, take any fixed $1<c<\theta$. Then $W_m(c)<0<W_m(\theta)$ eventually. On the unit circle $`|g|=|g^*|`$ and $g$ has no zero there. Its two other roots are complex conjugates of modulus $\theta^{-1/2}$. For $0\le v<1$, Rouché's theorem gives exactly one exterior zero for $`T^m g-vg^*`$. Passage to $v=1$ leaves at most one exterior zero counted with multiplicity. The real root already found is therefore the unique one. Its minimal polynomial $f_m$ is reciprocal. Otherwise $W_m$, which is anti-reciprocal, contains both $f_m$ and its distinct reciprocal factor. Since $f_m$ is a unit polynomial with an exterior root, it also has an interior root. Its reciprocal factor would supply another exterior zero.

We have $\tau_m\uparrow\theta$ since $`W_{m+1}(\tau_m)=(\tau_m-1)g^*(\tau_m)<0`$, and the sign test at every fixed $c<\theta$ gives the limit. The mean value theorem applied to $`g(\tau_m)=\tau_m^{-m}g^*(\tau_m)`$ first gives $\theta-\tau_m=O_c(c^{-m})$. Thus $(\theta/\tau_m)^m\to1$, and a second application gives

```math
       t_0-\ln\tau_m\sim
       \frac{-g^*(\theta)}{\theta g'(\theta)}\,\theta^{-m}.
```

There is no signed two-term or three-term return at a reciprocal nontorsion unit. A two-term return would give a root of unity. A normalized three-term return $T^b+uT^c+v$ with $0<c<b$ and $`u,v\in\{-1,1\}`$ must also vanish when reversed. Subtracting its monic reversal gives $uT^c-uvT^{b-c}$. This forces torsion unless $b=2c$ and $v=1$, in which case the original trinomial itself has only roots of unity. A decomposition of the six terms of $W_m$ into minimal returns would therefore need at least eight sites. Consequently $W_m$ is a minimal return, and its adjacent positions 2 and 3 occupy different residue classes at every prime stride. The same proof applies at $-\tau_m$ to $W_m(-T)$. These two sources for every $m$ all have distinct minimal polynomials, since each polynomial has only one exterior root and these roots are distinct.

For the bound at $t>t_0$, the six terms of $`T^m g(T)+g^*(T)`$ give two further sources. This polynomial has a root $\sigma_m>\theta$, since it is negative at $\theta$ and eventually positive at each fixed point greater than $\theta$. The same circle argument gives one exterior root, a reciprocal minimal polynomial, and a minimal return certifying every stride for either sign. Evaluating the polynomial with parameter $m+1$ at $\sigma_m$ gives $`-(\sigma_m-1)g^*(\sigma_m)>0`$. Hence $\sigma_m$ decreases strictly to $\theta$. Both of its signed source polynomials are distinct from every earlier source by their unique exterior root.

## Uniform transfer and prime means

Write $r_m$ for $\tau_m$ or $\sigma_m$. The degree $d$ of either signed source is at most $m+3$, and its Mahler measure equals $r_m$. For $a\ge d$ the embedding-lattice bound gives

```math
       \ln Y_a(\pm r_m)\le a\ln r_m+d\ln(Ca)
```

with an absolute $C$. For completeness, in each conjugate coordinate the sum of any binary word and any point of the power-basis fundamental parallelepiped has modulus at most $2a\max(1,|z|)^{a-1}$. The disjoint translated cells have volume at least $2^{-d/2}$ each by the discriminant formula. The containing product of intervals and disks gives the bound.

For all $m=O(A/\ln A)$ and sufficiently large $X$, every reducing root in the dyad has exactly the native return patterns through width $a$. For a signed polynomial $Q$ of degree $<a$, a nonzero resultant with the minimal polynomial has magnitude at most $a^d r_m^{a-1}<p$. The same bound applies to every subreturn of the six-term witness. At $u\le2(a-1)^2$ the nonzero resultant with $T^u-1$ has magnitude at most $2^d r_m^u<p$, so the order test passes. Distinct source polynomials have disjoint modular root sets since their nonzero pairwise resultants have logarithms $O((m_{\max}+3)^2)<\ln p$ by the product of the root differences. Thus each source satisfying the native support test and $m+3<a$ counts all its scalar roots independently of the other sources.

Here is the uniform prime estimate used for those root counts. For any fixed $0<c_0<(\ln2)/3$, each source with $m\le c_0 A/\ln A$ has mean scalar root count $1+O(A^{-2})$ on the dyad, uniformly in $m$. Its minimal polynomial discriminant satisfies $`|\mathop{\mathrm{disc}}(f)|\le d^d r_m^{2(d-1)}`$ by Hadamard on the Vandermonde matrix. The splitting field has degree $n\le d!$ and ramifies only at primes dividing this polynomial discriminant. The local different bound gives $|\Delta|^{1/n}\le n\prod_{q\ {\rm ramified}}q$ for its absolute discriminant $|\Delta|$. Writing $d\le c_0 A/\ln A+3$ therefore gives

```math
 n,\ \ln(2|\Delta|)\le\exp((c_0+o(1))A),\qquad
 |\Delta|^{1/n}\le\exp((2c_0+o(1))A).
```

Since $\ln X=\exp((\ln2)A+O(1))$, effective Chebotarev applies at $X$ and $2X$ even after the degree and conjugacy-class costs. More explicitly, its condition $10n(\ln|\Delta|)^2\le\ln X$ holds, its normalized exponential error is bounded by a polynomial in $n,d,\ln X$ times $\exp(-c\sqrt{\ln X/n})$, and its possible real zero satisfies $1-\beta\gg1/\max(|\Delta|^{1/n},\ln(2|\Delta|))$. The normalized exceptional term is exponentially small in a positive power of $\ln X$ as well. Sum the estimates over conjugacy classes weighted by their fixed points. Their group average is exactly one by transitivity. The ordinary prime number theorem with its classical error gives the stated normalization by the number of primes in the dyad. [Effective Chebotarev and the real-zero bound, Lemma 2](https://kurlberg.github.io/eprints/FixPoint_x%5Ex.pdf#page=6) · [Local different bound](../../research/lehmer-mahler-measure/how-many-exceptional-multipliers-come-from-power-preimages.md#many-branches-at-the-same-prime)

Set $u=\delta+(\ln A)^2/A$. For every sufficiently large $m\le t_0^{-1}\ln(1/u)-C_0$ with an absolute $C_0$ large enough, the root asymptotic gives $t_0-\ln\tau_m>2\delta+2d\ln(Ca)/a$. Indeed $m=O(\ln A)$ and $\theta^{-m}\ge e^{t_0C_0}u$. This is the strict support inequality throughout the dyad. Summing the two distinct source counts over those $m$ gives the first result with absolute bounded error. For $t>t_0$ choose any $0<c_0<\min(t-t_0,(\ln2)/3)$. The same support inequality with target $t$ holds through $m\le c_0 A/\ln A$, because $d\ln(Ca)/a\le c_0+o(1)$ and $\ln r_m\to t_0$ for both families, after omitting finitely many initial parameters. The root means for all four signed sources give the claimed lower limit on letting $c_0$ increase to the displayed minimum.
