# A mean-square bound for collision polynomials in a thin annulus

A family of signed collisions gives a lower bound on the logarithmic Mahler measure of their common factor when the signed correlations between positions cancel in mean square. The bound counts clustered conjugates with full multiplicity and works in every signature.

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit, $d=\deg P$ and $H=\ln M(P)$. Take any nonempty family of nonzero complex multiples $f_j$ of $P$ of degrees at most $m$. Normalize each coefficient vector to have Euclidean norm one. Choose arbitrary weights $w_j\ge0$ summing to one and form the Laurent polynomial

```math
 K(Z)=\sum_j w_j f_j(Z)\overline{f_j(1/\overline Z)}
      =1+\sum_{0<|k|\le m} c_k Z^k,\qquad
 V=\sum_{k\ne0}|c_k|^2.
```

The bar on the second factor conjugates its value. On the circle $V$ is the mean-square deviation of the weighted sum of $|f_j|^2$ from one. Put $C=2\cdot10^6$. Then for every $T>0$,

```math
 H\ \ge\ \frac{T}{2}\left(\frac{d}{m}
                -\frac C2(1+T)^3 e^{2T} V\right).                 \tag{1}
```

For instance, $V\le d/[8e^2 C m]$ implies $H\ge d/(4m)$. The sizes and positions of the supports and the separation between conjugates are unrestricted. The earlier correlation estimate used the sum of the absolute values of the correlations and applies over a different range. [Coefficient correlation estimate](../../research/lehmer-mahler-measure/a-coefficient-correlation-bound-for-every-multiple-of-a-small-measure-factor.md)

## Counting every zero in the annulus

In fact any Laurent polynomial $K$ as displayed, with constant coefficient one and unrelated to a power list, has at most

```math
 N_T\le C(1+T)^3e^{2T}mV                                           \tag{2}
```

zeros in $e^{-T/m}\le |Z|\le e^{T/m}$, counting multiplicity. The exponential dependence has the correct exponent. For $K(Z)=1-e^{-T}Z^m$ all $m$ roots lie on the outer boundary and $V=e^{-2T}$. If $T>m$ and there is any root in the annulus, Cauchy–Schwarz at that root gives $1\le2m e^{2T}V$. The degree bound $N_T\le 2m$ now implies (2). Hence suppose $0<T\le m$.

Write $B(w)=K(e^w)-1$ on the logarithmic cylinder, with period $2\pi i$. Let $s=\max(1,\lfloor m/(1+T)\rfloor)$ and $n=m+s$. Then $m/s\le2(1+T)$, $n\le2m$ and $nT/m\le T+1$. Use the Fejér kernel in the form

```math
 F_j(w)=\sum_{|k|\lt j}(1-|k|/j)e^{kw}
       =\frac{\sinh^2(jw/2)}{j\sinh^2(w/2)}.
```

The kernel $D=(nF_n-mF_m)/s$ has Fourier multiplier one on $|k|\le m$. For real $t,\phi$, the Fourier series and the hyperbolic sine formula give respectively

```math
 |F_j(t+i\phi)|\le e^{j|t|}
          \min\left(j,\frac1{j\sin^2(\phi/2)}\right).
```

Indeed $|\sinh(j(t+i\phi)/2)|^2\le\cosh^2(jt/2)\le e^{j|t|}$. Put $W(\phi)=m/(1+m^2\sin^2(\phi/2))$. Since $m\le j\le2m$ for the two kernels, their bounds give $|D(t+i\phi)|\le10(m/s)e^{n|t|}W(\phi)$. The circle average of $W$ is $m/\sqrt{1+m^2}\le1$, by the substitution $u=\tan(\phi/2)$. Define

```math
 A(\theta)=10(m/s)\int_0^{2\pi} W(\theta-\phi)|B(i\phi)|\,\frac{d\phi}{2\pi}.
```

With normalized circle norms, $`\|A\|_2^2\le100(m/s)^2 V`$ by the convolution inequality and Parseval. The elementary bound $W(\psi+\delta)\le(1+m|\delta|/2)^2W(\psi)$ follows from the triangle inequality on the vectors $(1,m\sin(\psi/2))$ and the Lipschitz bound for sine. Reproducing $B$ with $D$ therefore gives, for every $t,\theta,\delta$,

```math
 |B(t+i(\theta+\delta))|
       \le A(\theta) e^{n|t|}(1+m|\delta|/2)^2.                   \tag{3}
```

Set $b=e^{-nT/m}/3$ and call the open set $A(\theta)>b$ the bad angles. Its normalized length is at most $3600(1+T)^2 e^{2T+2}V$. If all angles are bad, (2) follows from $N_T\le2m$. Otherwise, (3) shows that a root in the annulus has every angle within distance $1/m$ of its argument bad. A good angle this close would give $|B|\le3/4$ at a point where $B=-1$. Thus each component of bad angles containing the argument of such a root has length $\ell\ge2/m$, in radians.

Choose a good endpoint $\theta_0$ of this component. Lift its arc to the real angle line and set $R=\ell+T/m$. The log representatives of all its annular roots lie in the disk of radius $R$ centered at $i\theta_0$. At the center $|K(e^{i\theta_0})|\ge1-b$. On the disk of radius $2R$, (3) gives $|K(e^w)|\le1+b e^{6mR}$. Jensen's formula on this larger disk bounds the number of zeros in the smaller disk, with multiplicity, by

```math
 \frac{\ln[(1+b e^{6mR})/(1-b)]}{\ln2}
     \le 1+6mR/\ln2\le10(1+T)m\ell.
```

Periodic copies, if present, only enlarge this disk count. Summing over the components and using their total length at most $2\pi$ times the bad fraction proves (2), since $20\pi\cdot3600 e^2<2\cdot10^6$.

## From the zeros to a fraction of the original positions

Write $`P^*(Z)=Z^d\overline{P(1/\overline Z)}`$. After multiplying $K$ by $Z^m$, the resulting polynomial is divisible by $`P P^*`$, including when these two factors coincide. If $\beta$ runs through the roots of $P$, the absolute logarithmic radii of the $2d$ roots of $`PP^*`$ sum to $4H$, since $P$ is a monic unit polynomial. At least $2d-4mH/T$ of them lie in the annulus. Together with (2) this proves (1).

For a finite version, take $R_0$ signed relations on the same marked unit with exponent spans at most $m$. Remove initial monomials. Let $L$ be the largest number of times any fixed positive distance occurs as a pair of positions, counted over all the relations, including repetitions within a support. For equal weights,

```math
                             V\le L/R_0.                             \tag{4}
```

Indeed a pair from a relation with $t$ sites contributes $\pm1/(R_0t)$ to its positive correlation coefficient. Cauchy–Schwarz at that distance costs at most $L$. Sum over distances and both signs of the frequency. Since $2\binom t2/t^2\le1$, the total is at most $L/R_0$. Cancellations can improve on (4), and the value of $V$ itself is rational for signed relations and rational weights.

There is an independent constraint for Salem inputs. If $P$ has $d_0$ roots on the unit circle, the count already at arbitrarily small positive $T$ gives $2d_0\le C mV$. Thus $R_0/L\le C m/(2d_0)$ for *every* such family. In particular a Salem factor of degree $d$ allows at most $C mL/(2(d-2))$ relations with this bound on spacing multiplicities. This obstruction also holds at positive Mahler measure. Detecting just the two real conjugates of a Salem number through a variance below that floor would require removing the compact-root contribution.

In particular, $R_0/L\ge 8 e^2 C m/d$ certifies $H\ge d/(4m)$. Whenever $m\le A d$ for fixed $A$, this gives at least $2a/(5\lceil4A\ln3\rceil)$ positions with distinct binary sums on the full original short list of length $a$. The fraction applies even if $a$ is much larger than the width used to find the relations. For widths beyond a fixed multiple of $d$, one can use (1) with $T=4hm/d$. A sufficient condition for $H\ge h$ is

```math
           V\le\frac{d}{C m(1+4hm/d)^3\exp(8hm/d)} .
```

One can also integrate the finite test over all $T$. Since $(1+T)^3\le4e^T$ for $T\ge0$, put $y=2CmV/d$. If $0<y<1$, the $2d$ roots of $`PP^*`$ have at least $2d(1-ye^{3T})$ members outside the annulus for $0\le T\le\ln(1/y)/3$. Their integrated outside count is $4mH$. Hence
```math
                    H\ge \frac{d}{6m}\big(\ln(1/y)-1+y\big).
```
The order $mV$ at a fixed annular width is sharp even for pools of signed polynomials. For $j=1,\ldots,k$, take the equally weighted polynomials $(1-Z^{hj})/\sqrt2$ at bandwidth $m=hk$. Now $V=1/(2k)$ and each $`h`$th root of unity is at least a double zero. This gives $N_T\ge4mV$. These inputs demonstrate the zero-counting estimate with cyclotomic factors.

## Selecting sites when the correlations persist

The opposite outcome of the pool optimization has a direct combinatorial use. For a finite family of signed supports write $v_j=(c_{j,k})_{k\ne0}$ for the nonconstant correlation vector of its individually normalized polynomial, using both positive and negative distances. Assume $`\|v_j\|_2^2\le J_0`$ for all members. For example $J_0=1$ suffices for Sidon supports. Define $`V_*`$ as the minimum of $V$ over probability weights on this family. One can select a fraction $`V_*/(3J_0)`$ of the weight of any set of positions and avoid every translate of every support in the family. This estimate has no restriction on the support spans.

Indeed let $c$ be a point of least norm in the convex hull of the $v_j$. If $`V_*>0`$, differentiation toward each $v_j$ gives $`\mathop{\mathrm{Re}}\langle v_j,c\rangle\ge V_*`$. Cauchy–Schwarz shows that the probability weights $`\mu_k=|c_k|^2/V_*`$ assign at least $`V_*/J_0`$ to the nonzero coordinates of each $v_j$. Every such coordinate is a distance with a sign, so its absolute value occurs between two occupied positions. Put $`\delta=V_*/(3J_0)\le1/3`$. Averaging over uniform $\theta$ modulo one gives some $\theta$ for which the $\mu$-mass of $`\|k\theta\|<\delta`$ is at most $2\delta$. Keep sites $i$ with $i\theta$ in a single half-open arc of length $\delta$, placing it by averaging over its initial point. All distances in the selection satisfy the strict arc inequality, so a complete supported translate would require mass at least $3\delta$ in a set of mass at most $2\delta$. If $`V_*=0`$ the asserted bound is trivial. For signed words sharing a nonzero common root, the finite convex hull actually has $`V_*>0`$, since $K=1$ cannot vanish there. For a Sidon set of size $t$, each of the $t(t-1)$ ordered nonzero differences contributes only $\pm1/t$, giving the stated $J_0$.

Thus a lower bound on $`V_*/J_0`$ suffices for this selection, while an upper bound on $`V_*`$ at a controlled span can instead give a measure bound via (1). Proving that these tests cover all relevant widths and supports is open.

## An exact pool of primitive signed returns in unbounded degree

Let $\varphi=(1+\sqrt5)/2$, and let $h$ be any power of two, including one. The minimal polynomial of $\varphi^{1/h}$ is $P_h(X)=X^{2h}-X^h-1$. Indeed the case $h=1$ is quadratic. At each stage the power already obtained has norm $-1$, so it is not a square in its field. Adjoining its square root doubles the degree. The true log measure is $H=\ln\varphi$, since the roots are the $`h`$th roots of $\varphi$ and of $-1/\varphi$.

Put $Z=X^h$ and $f(Z)=1+Z-Z^2$. For every $j\ge1$ the polynomial
```math
  f_j(Z)=f(Z)\sum_{k=0}^{j-1} Z^{2k}
         =1+\sum_{k=0}^{j-1} Z^{2k+1}-Z^{2j}
```
is a signed return. At $\varphi$ it has one negative term and all its other terms are positive. Any proper nonempty subsum omits either the negative term or at least one positive term, so each signing is primitive. All of these supports have repeated short spacings.

Fix $J\ge1$. Define $b_J=0$, $b_{J-1}=1$ and $b_{i-1}=3b_i-b_{i+1}$ down to $i=1$. Use positive integer multipliers $v_J=1$ and $v_j=b_j$ for $1\le j<J$. Then the normalized pool at bandwidth $m=2Jh$ is exactly
```math
 K(X)=\frac{\sum_{j=1}^{J} v_j |f_j(X^h)|^2}{\sum_{j=1}^{J} v_j(j+2)}
     =1-\frac{X^{2Jh}+X^{-2Jh}}{L_{2J}},\qquad
 V=\frac{2}{L_{2J}^2},\qquad L_{2J}=\varphi^{2J}+\varphi^{-2J}.
```
Here the squared moduli stand for their Laurent extensions from the circle. To verify the identity write $u=Z^2$. The coefficient of $u^k$ for $0\le k<J$ in the pooled squared geometric sums is $\sum_{j>k}(j-k)v_j=b_k$, by second differences and the terminal conditions. Multiplying by $|f|^2=3-u-u^{-1}$ cancels every intermediate coefficient. The two outer coefficients are $-1$ and the constant is $3b_0-2b_1$, taking $b_1=0$ when $J=1$. Evaluating at $Z=\varphi$ identifies this constant with $L_{2J}$.

Already $J=12$ gives $L_{24}=103682$ and $2/L_{24}^2<1/(8e^2 C J)$. Consequently the signed-pool test certifies $H\ge1/48$ and at least $2a/265$ original positions with distinct binary sums for any eligible list with this lift, independently of $h$. As $J$ grows, take $T=2J\ln\varphi-3\ln J$ in (1). The variance term inside parentheses is $O(J^{-3})$ and $d/m=1/J$, so the certified lower bound tends to the exact value $\ln\varphi$ with error $O(\ln J/J)$, uniformly in $h$.

On the prescribed finite input, $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor\ge6$ and $`\mathop{\mathrm{ord}}_p(x)\ge\lceil\log_2p\rceil`$. The short-list lift identifies all signed collisions through width $a$ with those of a single nontorsion unit whenever any collision occurs. Thus signed words taken from the input satisfy the common-factor hypothesis. The height-to-selection estimate acts on the original positions. [Exact short-list lift](../2026-12-13/a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md#a-choice-of-prefix-that-works-at-every-prime) · [All-width estimate](../2026-12-13/a-joint-modulo-two-and-three-certificate-for-the-third-growth-threshold.md#a-positive-fraction-of-the-original-powers)

The sufficient tests allow large doubling and unbounded numbers of terms. Proving a uniform positive fraction still requires handling inputs for which the necessary collections of relations or sufficiently small mean-square correlations have not been established.
