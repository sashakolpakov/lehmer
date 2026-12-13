# Mixing an affine walk by batches of consecutive powers

Let $p$ be prime, $x\in\mathbb F_p^\times$ of order $q$, and $B_i$ be independent digits with common law $\mu$ on $\mathbb F_p$. Set $\lambda=1-\sum_b\mu(b)^2>0$. Start the affine walk $X_{t+1}=xX_t+B_t$ at any point and write $T_\infty(\eta)$ for the least $t$ at which $\max_y|p\Pr(X_t=y)-1|\le\eta$, where $0<\eta<1$. Put $n=\lceil\log_2 p\rceil$ and $F(n)=(\ln n/\ln\ln n)^3$ for large $n$.

At every sufficiently large prime, for all $q\ge C\ln p$ with an absolute sufficiently large $C$,
```math
    T_\infty(\eta)\ \ll\ \frac{\ln(p/\eta)\ln p}{\lambda}
                            \left(\frac{\ln\ln p}{\ln\ln\ln p}\right)^3.     \tag{1}
```
More generally, (1) holds if $d=\varphi(q)\ge(2/3+\epsilon)\ln p/\ln\ln n$ for any fixed $\epsilon>0$, at sufficiently large primes in terms of $\epsilon$. The innovation law and accuracy can vary with $p$. At $d>n-2$ the consecutive-window bound suffices by itself. If Lehmer's conjecture holds, the factor $F(n)$ can be omitted at all those latter orders. [Consecutive-window escape and its uniform count](forcing-an-integer-recurrence-from-consecutive-unsigned-walk-windows.md)

## From unsigned escape to arbitrary innovations

The Hankel proof produces a primitive marked unit factor of degree at most $n-2$ if a nonzero frequency survives the specified consecutive windows. If this factor is cyclotomic of conductor $m$, then $q\mid m$ and $\varphi(q)\le\varphi(m)\le n-2$. Thus **$`\varphi(q)>n-2`$** suffices everywhere in the uniform upper bound. For this range take a batch of $L=n+(k-1)(n-1024)$ consecutive sites with the prescribed $k=O(F(n))$ windows. Under Lehmer one can use $k=O(1)$. For each $g\ne0$ there is an escaping window $I$ in the batch. Its sum has modulus below $n-1$, hence
```math
           \sum_{j=0}^{L-1}\left(1-\cos(2\pi g x^j/p)\right)
              \ \ge\ n-\Re\sum_{j\in I}e^{2\pi i g x^j/p}>1.                \tag{2}
```
Each summand is nonnegative. The escaping window may depend on $g$.

Let $\nu$ be the distribution of $B_0-B_1$, so $\nu(0)=1-\lambda$. The exact identities
```math
     1-|\widehat\mu(z)|^2
        =\sum_b\nu(b)\big(1-\cos(2\pi z b/p)\big),\qquad
     |\mathbb E e^{2\pi i hX_t/p}|=\prod_{j=0}^{t-1}|\widehat\mu(hx^j)|
```
follow from independence. A batch starting at $m$ applies (2) separately to $g=hbx^m$ for every $b\ne0$. After averaging over $b$, the batch sum of $1-|\widehat\mu(hx^j)|^2$ is at least $\lambda$. Since $y\le\exp(-(1-y^2)/2)$ for $0\le y\le1$, each full batch multiplies the magnitude at every $h\ne0$ by at most $e^{-\lambda/2}$. Fourier inversion now gives the explicit estimate
```math
      \max_y|p\Pr(X_t=y)-1|\le (p-1)e^{-\lambda\lfloor t/L\rfloor/2},
      \qquad
      T_\infty(\eta)\le L\left\lceil\frac{2}{\lambda}
                                    \ln\frac{p-1}{\eta}\right\rceil .           \tag{3}
```
This proves (1) for the stated large-totient range. It also bounds the total variation distance by $\eta/2$ and forces full support at that many steps. For fixed accuracy its right-hand side has order at most $(\ln p)^2F(n)/\lambda$.

## A complete cycle at smaller orders

For any $q\mid p-1$, all $g\ne0$ satisfy
```math
        \sum_{j=0}^{q-1}\|g x^j/p\|_{\mathbb R/\mathbb Z}^2
                          \ge\frac{d}{q}p^{-2/d},\qquad d=\varphi(q).          \tag{4}
```
To see this put $z_j=[g x^j]_p$ in centered integer representatives and $G(T)=\sum_{j=0}^{q-1}z_j T^j$. The primitive complex $`q`$th roots have minimal polynomial $\Phi_q$. Its reduction splits into distinct linear factors modulo $p$. At the primitive residue $y=x^{-1}$ the value of $G(y)$ is $gq\ne0$ modulo $p$, and at all other primitive residues it is zero by geometric summation. In particular $\Phi_q$ does not divide $G$ over the rationals. The integer matrix for multiplication by $G$ on $\mathbb Z[T]/(\Phi_q)$ has nonzero determinant and rank one modulo $p$. Its determinant, the product of $G$ over complex primitive $`q`$th roots, is therefore divisible by $p^{d-1}$ in absolute value. Arithmetic–geometric mean gives $\sum_{\zeta\ {\rm primitive}}|G(\zeta)/p|^2\ge d p^{-2/d}$. Summing instead over all $`q`$th roots gives $q\sum_j (z_j/p)^2$ by Parseval, proving (4).

Since $`1-\cos(2\pi v)\ge8\|v\|_{\mathbb R/\mathbb Z}^2`$, one full cycle gives a total phase deficit of at least $8(d/q)p^{-2/d}$ for every nonzero starting frequency. The proof of (3), with (4) in place of (2), yields for every $q$
```math
    T_\infty(\eta)
       \le q\left\lceil\frac{q p^{2/d}}{4d\lambda}
                             \ln\frac{p-1}{\eta}\right\rceil .                  \tag{5}
```

It remains to consider $d\le n-2$. Then $q\le2d^2$ by $\varphi(q)\ge\sqrt{q/2}$, and $q/d\ll\ln\ln n$ by the standard totient lower bound. Thus $q^2/d\ll n(\ln\ln n)^2$. If $d\ge(2/3+\epsilon)\ln p/\ln\ln n$, we have $p^{2/d}\le(\ln n)^{3-c_\epsilon}$ for some $c_\epsilon>0$. The spare factor $(\ln n)^{c_\epsilon}$ absorbs all five powers of $\ln\ln n$ when comparing (5) with (1). In particular $q\ge C\ln p$ with a sufficiently large absolute $C$ gives $d\gg q/\ln\ln n$ in this range, so it implies the degree condition, for instance with $\epsilon=1/3$. This argument uses accumulated energy on complete cycles and requires no single-window escape statement at these smaller orders.

For comparison, Breuillard and Varjú's Theorem 5, attributed there to Konyagin, Bukh, Harper, Helfgott and Lindenstrauss, bounds normalized $\ell^2$ mixing time by $C\lambda^{-1}\ln(p/\eta)\ln p(\ln\ln p)^5$ for $0<\eta<1/2$ and $q\ge C\ln p\ln\ln\ln p$. Their proof also gives pointwise Fourier decay, from which relative $\ell^\infty$ mixing follows at the same order by inversion. Formula (1) improves the displayed iterated logarithms and covers $q\ge C\ln p$. Neither bound shows uniform mixing in $O(\ln p)$ steps or exponential binary support at the original width. [Breuillard and Varjú, Theorem 5, Lemma 6 and its Fourier proof](https://ora.ox.ac.uk/objects/uuid%3Ad49495ed-7750-48f1-844e-76eb91a6910b/files/s2f75rb26g#page=7)

## Counting the nontrivial modes of a complete cycle

One can replace the logarithm in (5) by
```math
              \min\big\{\ln((p-1)/\eta),\ d\ln5+\ln(1+1/\eta)\big\}.          \tag{6}
```
In fact view the $q$ centered phase entries at each $g$ as a real vector $v(g)$ and orthogonally project onto the $d$ primitive Fourier modes of the $q$-cycle, a real subspace of dimension $d$ since primitive indices are closed under conjugation. The resultant argument for (4) gives the projected squared norm bound $\rho^2=(d/q)p^{-2/d}$. It works for any integer lift of the geometric residues before division by $p$. In particular the projections of $v(g)$ and $v(h)$ are at distance at least $\rho$ whenever $g\ne h$, by applying that argument to the difference of the two lifts. Packing disjoint open balls of radius $\rho/2$ gives at most $(1+2R/\rho)^d$ characters with $`\|v(g)\|_2\le R`$.

After $m$ full cycles a coefficient at $h\ne0$ is bounded by $`\exp(-4m\sum_{b\ne0}\nu(b)\|v(hb)\|_2^2)`$. Convexity of the exponential bounds this by the $\nu(b)/\lambda$-weighted mean of $`\exp(-4m\lambda\|v(hb)\|_2^2)`$ over $b\ne0$. Multiplication by each $b$ permutes the nonzero frequencies. Thus the sum of the coefficient bounds is at most $`\sum_{g\ne0}\exp(-4m\lambda\|v(g)\|_2^2)`$. Split into shells $`j\rho\le\|v(g)\|_2<(j+1)\rho`$, with integers $j\ge1$. There are at most $(2j+3)^d$ terms per shell. Since $\ln(2j+3)\le j^2\ln5$, the sum is at most $\sum_{j\ge1}(1+1/\eta)^{-j^2}\le\eta$ once $4m\lambda\rho^2\ge d\ln5+\ln(1+1/\eta)$. This proves (6).

For a fixed order $q$ and fair binary digits, (6) gives $T_\infty(\eta)\asymp_{q,\eta}p^{2/\varphi(q)}$ at every fixed accuracy $0<\eta<1$ along primes with $q\mid p-1$. For the lower bound lift the random sum to $\mathbb Z[\zeta_q]$ using a fixed primitive complex $`q`$th root. The $q$ possible digit directions have bounded coordinates in the fixed integral power basis. Independence bounds the sum of the coordinate variances at time $t$ by $O_q(t)$. A box of side $O_q(1+\sqrt t)$ around the mean therefore contains at least three quarters of the mass, and its reduction has at most $O_q((1+\sqrt t)^d)$ points. Relative pointwise error at most $\eta$ would require this set to contain at least $3p/[4(1+\eta)]$ points. This gives the matching lower bound.
