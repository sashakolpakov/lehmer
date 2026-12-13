# Disjoint one-sided representations of one in a slow power list

Let $x$ be a nonzero element of a field, and let $Y_n(x)$ be the number of sums of subsets of $1,x,\ldots,x^{n-1}$. A set of sites is dissociated if all its binary sums are distinct. Write $D_n(x)$ for the largest size of such a set, so $D_n(x)\le\log_2Y_n(x)$. For each $n\ge1$, put

```math
 k=\left\lceil n/D_n(x)\right\rceil-1.
```

There are $k$ pairwise disjoint sets $`S_1,\ldots,S_k\subset\{1,\ldots,n-1\}`$, each of size at most $D_n(x)$, and signs satisfying

```math
                1=\sum_{j\in S_a}\epsilon_{a,j}x^j
                \qquad(1\le a\le k).                                  \tag{1}
```

Each equality can be chosen primitive, meaning that the corresponding signed zero sum including the constant term has no proper nonempty zero subsum with those signs. The same assertions hold for $x^{-1}$ with the same $D_n$. This puts the common value at one and every other exponent strictly on one side of zero. All statements apply at the original finite prime width, with no restriction on the order of $x$.

## A partition of the original sites

Read the sites from $n-1$ down to zero. Assign each site to the first existing bin to which it can be added while maintaining dissociation, opening a new bin when necessary. Every bin has at most $D_n$ sites, so there are at least $k+1$ bins. Consider the site $i$ that opened the $`(k+1)`$st bin. In each earlier bin, adding $i$ causes two binary sums to agree. The previous sites of that bin were dissociated, so the two sums differ at $i$. Subtract them and divide by $x^i$ to get (1), exclusively from strictly positive offsets and with no common offset between bins. In fact a nonempty zero subsum avoiding the constant term would already contradict dissociation of the bin. A proper zero subsum containing the constant term would leave a nonempty one avoiding it. This proves primitivity. Reversal followed by multiplication by $x^{n-1}$ identifies the subsets and all binary equalities for $x^{-1}$ with those for $x$.

In particular, absence of $r$ disjoint one-sided representations of the specified unit forces $Y_n(x)\ge 2^{n/r}$. This is an implication in the direction needed for a lower bound. At a fixed Salem number $\beta$, the algebraic-integer embedding count gives $Y_n(\beta)\le C_\beta n^{\deg\beta}\beta^n$. Thus if $K(\beta)$ is the supremum of the disjoint multiplicity in (1) over widths, then

```math
  \left\lceil\frac{\log 2}{\log\beta}\right\rceil-1
  \ \le\ K(\beta)\ <\ \frac1{\beta-1}.
```

For the strict upper bound evaluate (1) at the contracting conjugate $\beta^{-1}$ and add the absolute-value bounds for all the rows. Every finite family uses only finitely many terms of $\sum_{j\ge1}\beta^{-j}$. This proves that bounding this integer uniformly on Salem inputs is equivalent to the Salem gap. For comparison, the earlier disjoint positive representations fix a common cardinality and allow the common endpoint to vary. [Positive representation counts](../2026-12-09/how-many-disjoint-positive-representations-can-share-one-value.md)

## The observed integer at every sufficiently large reducing prime

Fix a Salem number $1<\beta<2$ of degree $d$, let $p$ range over primes at which its minimal polynomial has a root $x\in\mathbb F_p$, and put $n=\lceil\log_2 p\rceil$. The largest attainable multiplicity in (1) at this actual $x$ and this actual $n$ equals $K(\beta)$ for all sufficiently large such primes, simultaneously for every choice of $x$.

Indeed a polynomial $A$ of degree less than $n$ with coefficients in $`\{-1,0,1\}`$ satisfies $|N_{\mathbb Q(\beta)/\mathbb Q}(A(\beta))|\le n^d\beta^{n-1}<p$ for all sufficiently large $p$. This follows by bounding the expanding factor by $n\beta^{n-1}$ and each other factor by $n$. If $A(x)=0$, the evaluation map from $\mathbb Z[\beta]$ to $\mathbb F_p$ puts $A(\beta)$ in an ideal of index $p$, so $p$ divides the norm and $A(\beta)=0$. The converse follows by reduction. Thus all the signed equations at this width, including any subrelations, agree with the native equations. The integer $K(\beta)$ is finite by the contracting bound, so it is attained at a finite width and persists thereafter by padding with unused sites.

If $\beta<\sqrt 2$, then every such $x$ has multiplicative order greater than $2n$ for sufficiently large $p$. Otherwise some $1\le m\le 2n$ satisfies $x^m=1$ and $p$ divides the nonzero integer $N(\beta^m-1)$ of absolute value at most $2^{d-2}\beta^{2n}<p$. Both prime thresholds here may depend on $\beta$.

## Zeros of a polynomial from the disjoint rows

Suppose $k\ge1$ rows in (1) vanish as relations at an algebraic number $\alpha$. This includes native powers and any marked lift at which these particular relations persist. Averaging the row polynomials gives a single polynomial

```math
             F(z)=1-\frac1k\sum_{j\in U}\epsilon_j z^j,
             \qquad U=\bigcup_{a=1}^k S_a .                           \tag{2}
```

It vanishes at all conjugates of $\alpha$. For $|z|<1$, its coefficient bound gives $|F(z)-1|\le |z|/[k(1-|z|)]$. More precisely any conjugate $z=\rho e^{i\theta}$ with $\rho<1$ satisfies

```math
            k\le\sum_{j=1}^{n-1}\rho^j |\cos(j\theta)|
             <\frac{\rho}{1-\rho} .                                  \tag{3}
```

Take real parts of the row equalities to see the first inequality. Only the disjointness of supports and the reality of the signs enter this refinement. Repeating the partition on the inverse controls conjugates outside the circle when the reversed relations also lift. There is no assumption that a relation holding only in a finite field lifts automatically.

For each conjugate $z$ inside the unit disk put $a_z=\log(1/|z|)$. For $s>0$, Jensen's formula followed by the mean-square bound on the circle of radius $e^{-s}$ gives

```math
 \sum_z(a_z-s)_+
 \le\frac12\log\!\left(1+\frac1{k^2(e^{2s}-1)}\right).               \tag{4}
```

Indeed, retaining all zeros of $F$ only increases the left side, $F(0)=1$, and the circle mean of $|F|^2$ is $1+k^{-2}\sum_{j\in U}e^{-2js}$. Integrating (4) on $0<s<\infty$ yields the dimension-independent estimate

```math
 \sum_z a_z^2\ \le\ \frac12\sum_{m\ge1}
      \frac{1-(1-k^{-2})^m}{m^2}
     =\frac{\log k+1/2+o(1)}{k^2}\qquad(k\to\infty).                 \tag{5}
```

For the series substitute $v=e^{-2s}$ and expand the difference of the logarithms. With $u=k^{-2}$ the series without the factor $1/2$ is $`\int_0^u[-\log t/(1-t)]\,dt=u(1-\log u)+O(u^2(1+|\log u|))`$ as $u\downarrow0$. The same estimates apply to the positive expanding logarithms by using the inverse list under the lift hypothesis above. A bound on the sum of squares does not bound the first-power sum uniformly in degree.

The hypotheses of (3) to (5) specify just $k$ disjoint relations. If one knows instead that the complete native binary support is small, the existing maximum-atom estimate already controls the sum of all expanding logarithms, hence also their sum of squares. [Full native maximum-atom bound](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

## A local annular count in each angular sector

Set $d=2/(k+2)$ and $w=(1-d)e^{i\theta}$. For the open disk with center $w$ tangent to the unit circle at $e^{i\theta}$,

```math
        \sum_{|z-w|\lt d}\log\frac d{|z-w|}\ \le\ \log 26,               \tag{6}
```

where the sum is over the conjugates of $\alpha$ there. In particular, at any $0<u\le d/2$, the number whose radial depths $1-|z|$ lie in $[u,2u]$ and whose angular distances from $\theta$ are at most $\sqrt{du/2}$ is bounded by $4(\log26)d/u$. At depths much smaller than $1/k$, (4) alone gives $O((ku)^{-2})$ even when all those conjugates lie in one such sector.

Indeed $|F(w)|\ge1/2$. On the tangent circle $z=e^{i\theta}(1-d+d e^{it})$ one has $1-|z|\ge d(1-d)(1-\cos t)$. Since $kd(1-d)\ge2/9$ for $k\ge1$, the boundary mean of $\log^+|F|$ is at most

```math
  \frac1{2\pi}\int_{-\pi}^{\pi}
         \log\!\left(1+\frac{9}{2(1-\cos t)}\right)\,dt
  \le \log 13 .
```

Here $1-\cos t\le2$ and the circle mean of $\log(1-\cos t)$ is $-\log2$. Jensen about $w$ proves (6), including possible boundary zeros by the boundary version of the polynomial formula. For a root at depth $v\in[u,2u]$ and angular difference $\delta$, direct expansion gives

```math
 d^2-|z-w|^2
     =2dv-v^2-2(1-v)(1-d)(1-\cos\delta)\ge dv/2
```

when $\delta^2\le du/2$. Its contribution to (6) is at least $v/(4d)$. Summing proves the count. The argument bounds radial and angular concentration of the common zeros. A uniform upper bound on the number of disjoint representations at all the high-order prime marks remains unproved.
