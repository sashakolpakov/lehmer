# A width-independent drop from a hyperbolic character orbit

## The bound

Let $p$ be an $n$-bit prime, with $x$ of order at least $n$ modulo $p$. Sample a uniform ordered pair of disjoint $h$-subsets of $[0,n)$. Let $D_h$ be the probability that the sums of the corresponding powers of $x$ agree. Suppose $1\le h=o(n)$ and $D_h\ge4^{-h}$. Write $k=2h$ and $s=k/n$.

Suppose a nontorsion algebraic unit $\alpha$ reducing to $x$ has degree $d$, sufficiently small log Mahler measure $H$, and **no conjugate on the unit circle**. All estimates use absolute constants. Along every such sequence,

~~~math
 \boxed{\displaystyle
   1-\frac{D_{h+1}}{D_h}
        \gg \frac1{d^2\ln^2(2d)}
               \exp\left(-C\frac{s}{H}d\ln(2d)\right).}               \tag{1}
~~~

In particular, at a sparse first crossing with $d\ln(3n)=o(nH)$ the right hand side is at least $\exp(-C'd\ln(2d))$. Indeed the [crossing upper bound (8)](the-first-size-at-which-disjoint-equal-sums-beat-four-to-the-minus-size.md#locating-the-first-crossing) and the [norm packing bound (8)](one-coefficient-of-the-cayley-distance-polynomial-at-linear-radius.md#the-exact-limiting-exponent) give $s/H=O(1)$ there. The log support tends to infinity by distinctness, and it is $o(n)$ at a sparse crossing by the [support estimate](a-strict-drop-at-every-sparse-crossing-of-disjoint-equal-sums.md#choosing-the-dimension-before-counting).

The bound can be combined by taking the maximum with the [rank saving (2)](a-strict-drop-at-every-sparse-crossing-of-disjoint-equal-sums.md#the-upper-bound-on-the-next-size). For example, if $d\ln(2d)=o(\ln n)$ at a sparse first crossing, (1) gives a deficit at least $n^{-o(1)}$ in this signature. Indeed $H^{-1}\ll\ln^3(2d)$ by the [angular estimate (1)](../2026-12-18/ordinary-binary-growth-before-the-angular-energy-can-be-cancelled.md), so the preceding small-degree condition holds. The argument does not provide a constant independent of the degree or apply to Salem units.

Here is a more precise quantity replacing $d\ln(2d)/H$ in (1). Let $U,V$ be the sets of roots outside and inside the circle, respectively, of the minimal polynomial $P$ of $\alpha$. Put

~~~math
 \begin{aligned}
 A&=\prod_{z\in U,\ w\in V}|z-w|,\qquad Q=A^{-4/d},
 \\ B&=1+\min_{a\ge0}\left(a+dQ e^{-2aH/d}\right)
   =1+\begin{cases}
       dQ & 2HQ\le 1,
       \\ \dfrac d{2H}(1+\ln(2HQ)) & 2HQ>1 .
      \end{cases}
 \end{aligned}                                                       \tag{2}
~~~

We obtain the lower bound $(d\ln(2d))^{-2}\exp(-CsB)$ up to an absolute factor. In particular $B\ll d(1+\rho)/H$ for
$`\rho=\tfrac12\ln d-\tfrac1{2d}\ln|\mathop{\mathrm{disc}}P|+H`$.

## A lattice of two tails

By [the elementary reciprocal criterion](../2026-12-19/asymmetric-widths-for-a-signed-ratio.md#the-entire-original-prime-width), $P$ is reciprocal for sufficiently small $H$. Thus $|U|=|V|=d/2$ and inversion exchanges the sets. Let $\Delta,\Delta_U,\Delta_V$ denote the Vandermonde determinants on all the roots and on the two subsets. Then $|\Delta|=A|\Delta_U\Delta_V|$. By Hadamard,

~~~math
  |\Delta_U\Delta_V|\le (d/2)^{d/2} e^{(d/2-1)H},\qquad
                      \ln(1/A)\le d\rho .
~~~

Also $\rho\ge0$ by the same bound on the full Vandermonde, and $\rho\le\tfrac12\ln d+H$ by integrality of the nonzero discriminant. Taking $a=2d\rho/H$ in (2) proves the stated estimates for $B$.

For an integer $m\ge0$, let $\beta$ range over the trace dual of $\mathbb Z[\alpha]$, and write $\beta_z$ for its embedding at $z$. Consider the real square-summable list

~~~math
  \left(\sum_{z\in U}\beta_z z^j\right)_{j<-m}
             \ \oplus
  \ \left(\sum_{w\in V}\beta_w w^j\right)_{j\ge0}.
~~~

This lattice has rank $d$ and covolume in its span exactly

~~~math
                            e^{-mH}A^{-2}.                             \tag{3}
~~~

Indeed, in the basis trace-dual to $1,\alpha,\ldots,\alpha^{d-1}$ the matrix of all embeddings has determinant of absolute value $1/|\Delta|$ by the trace pairing. The lists of powers in the two tails have independent columns by Vandermonde. Their column Gram matrices at $m=0$ have entries $(z\overline{z'}-1)^{-1}$ on $U$ and $(1-w\overline{w'})^{-1}$ on $V$. By the Cauchy determinant formula their determinants are

~~~math
 \frac{|\Delta_U|^2}{\prod_{z,z'\in U}|z\overline{z'}-1|},
       \qquad
 \frac{|\Delta_V|^2}{\prod_{w,w'\in V}|1-w\overline{w'}|}.
~~~

Factoring the second variable in each denominator and using inversion gives denominators $e^{dH/2}A$ and $e^{-dH/2}A$. Moving the first tail back $m$ steps scales its column volume by $e^{-mH}$. Multiplying the square root of the two determinants by the embedding determinant and this scale proves (3). The Hermitian Gram calculation is valid for real volume since the resulting lists on the trace-dual basis are real.

Minkowski's theorem on a cube in orthonormal coordinates gives a nonzero $\beta$ with squared tail norm at most $d Q e^{-2mH/d}$. Choose $m$ by rounding up a minimizer in (2). The phases in turns

~~~math
                 u_j=\sum_{z\in U}\beta_z z^j\bmod1
                            \qquad(j\in\mathbb Z)
~~~

form a character orbit on $\mathbb Z[\alpha]$, by evaluating the same linear combination of embeddings on ring elements. The trace of $\beta\alpha^j$ is integral also for negative $j$, since $\alpha$ is a unit. Thus on the positive tail we may use the negative of the second list. Write $v_j$ for the centered representatives. Bounding the intervening $m$ terms separately gives

~~~math
                         \sum_{j\in\mathbb Z} v_j^2\le B.              \tag{4}
~~~

This orbit is nonzero. Otherwise the first tail would be integral and eventually zero, contrary to Vandermonde independence.

There is a site with $|v_j|\gg1/(d\ln(2d))$. To see this, take $L=\lceil C_0 d\ln(2d)\rceil$ for a sufficiently large absolute $C_0$. The [native packing estimate](one-coefficient-of-the-cayley-distance-polynomial-at-linear-radius.md#the-exact-limiting-exponent) gives fewer than $2^L$ binary sums since $LH+d\ln(3L)<L\ln2$. A collision gives a nonzero signed polynomial $F$ of width $L$ with $F(\alpha)=0$. For the bilateral shift $S$, the entries of $F(S)v$ are integral. They cannot all vanish, since multiplication by the nonzero polynomial on the Fourier side is injective on $L^2$ and $v$ is nonzero in $\ell^2$. A nonzero entry proves the claim. This use of a binary relation avoids an exponential loss from the coefficient size of $P$.

## Curvature at an exact subset size

Let $F_j(c)$ be the degree-$`j`$ elementary symmetric polynomial on $n$ real entries $c_i\in[-1,1]$, divided by $\binom nj$. In this section use lists of mean at least $3/4$. For $c_i=\cos\theta_i$ in radians we claim the operator norm bound

~~~math
                 \|\nabla_\theta^2\ln F_k(c)\|_{\rm op}\ll s.         \tag{5}
~~~

We include details because a bound independent of $s$ would charge too much for the orbit.

For a pool $J$ use the same normalization at its own size and write $R_j^J=F_j^J/F_{j-1}^J$. For all $j\ge1$ with $j+n-|J|\le k+1$, these ratios lie in $[1/2,1]$ for sufficiently small $s$, by the [deletion induction (6)](a-strict-drop-at-every-sparse-crossing-of-disjoint-equal-sums.md#an-elementary-symmetric-polynomial-at-adjacent-degrees). Indeed each remaining mean is at least $3/4-O(s)$ and the one-site deletion ratios are $1+O(s)$. We also have $|R_{j+1}^J-R_j^J|\ll1/n$ in the allowed range. For $b=|J|$ use

~~~math
      R_{j+1}^J=\frac1b\sum_{i\in J}
               \frac{c_i}{1-j/b+(j/b)c_i/R_j^{J\setminus\{i\}}}.
~~~

At $j=1$ comparison to the mean costs $O(1/n)$. Subtracting the formula with $j-1$ bounds the difference by $C/n$ plus $Cs$ times the largest preceding difference on a one-site deletion, since the denominators stay bounded below. This proves the estimate by induction.

For the full pool write $R_j=F_j/F_{j-1}$ and use $-i$ for deletion of $i$. Differentiating in $c_i$ gives

~~~math
        \partial_i\ln F_j
              =\frac{j/n}{(1-j/n)R_j^{-i}+(j/n)c_i}.
~~~

Hence the gradient entries at $k$ are $O(s)$ and their differences from those at $k-1$ are $O(1/n)$. All entries of the Hessian in $c$ are nonpositive. The diagonal case follows by linearity in each variable. For distinct $i,l$ the sign is that of $e_{k-2}e_k-e_{k-1}^2$, where $e_j$ denotes the unnormalized polynomial after deleting both sites. This is nonpositive by the real-rootedness of $\prod_{a\ne i,l}(1+c_a z)$. In detail its derivative of order $k-2$ has nonpositive log absolute second derivative at zero wherever nonzero, giving $k e_{k-2}e_k\le(k-1)e_{k-1}^2$. Zeros follow by continuity.

The sum of absolute values in row $i$ of this Hessian is therefore

~~~math
       -\partial_i\sum_l\partial_l\ln F_k
         =-\partial_i(k/R_k)
         =\frac{k}{R_k}(\partial_i\ln F_k-\partial_i\ln F_{k-1})
         \ll s .
~~~

This bounds its operator norm. Composing with the cosines multiplies by diagonal contractions on each side and adds a diagonal matrix of norm $O(s)$ by the gradient bound, proving (5).

## Translating the characters at every position

Use the [strict drop theorem](a-strict-drop-at-every-sparse-crossing-of-disjoint-equal-sums.md#the-upper-bound-on-the-next-size) to retain the unconditional bound $1-D_{h+1}/D_h\gg1/k$. If $d\ln n+nH\ge\ln p$, then $d\gg n/\ln n$ since $H$ is sufficiently small, so this already implies the claimed estimate with $B$. Otherwise every signed return agrees at $\alpha$ and $x$, by the nonzero algebraic norm bound. If $B\ge c_1 n$ for any fixed small absolute $c_1>0$, then $e^{-CsB}\le e^{-Cc_1 k}$ and again the unconditional bound suffices.

We may thus work on the character torus of $\mathbb Z[\alpha]$ with an independent balance phase. For a Haar character $y$ expressed in turns and uniform $\phi$ modulo one, put $\theta_i=2\pi(y(\alpha^i)+\phi)$ and $c_i=\cos\theta_i$. Write $v=|n^{-1}\sum_i c_i|$, $w=1-v$ and $\bar c_i$ for the list oriented by a common sign to have nonnegative mean. Use the probability $\mu$ proportional to $F_k(c)$ on $v\ge e^{-12}$. The [two-character integral and one-step identity (13)](a-strict-drop-at-every-sparse-crossing-of-disjoint-equal-sums.md#passing-the-saving-to-one-step) apply since $k$ is even and all signed returns agree, giving

~~~math
           1-\frac{D_{h+1}}{D_h}\ge c_*\mathbb E_\mu w-C_*/k.          \tag{6}
~~~

The unconditional $1/k$ bound absorbs this error up to an absolute change of constants.

If $\mu(v\ge7/8)<1/2$ then (6) suffices. Otherwise fix a position $i$. Translate the orbit from (4) to place its large entry at $i$, writing $\psi_j=2\pi v_{j+b}$ for the resulting list of $n$ angles. This is translation by one character since multiplication by $\alpha^b$ acts on the ring for every integer $b$. We have

~~~math
        \sum_{j\lt n}\psi_j^2\le4\pi^2 B,\qquad
        |\psi_i|\gg1/(d\ln(2d)),\qquad |\psi_i|\le\pi .
~~~

From any starting point with $v\ge7/8$, keep its orientation by adding $\pi$ to all angles if needed. Along both paths $\theta\pm t\psi$, $0\le t\le1$, the oriented mean stays at least $3/4$ by Cauchy–Schwarz and $B<c_1n$ with $c_1$ sufficiently small. The intermediate path only needs to be a list of real angles. Both endpoints are genuine torus translates. By (5) and Taylor's formula the average of the two endpoint log densities is at least the starting log density minus $CsB$. Thus at least one translate has density at least $e^{-CsB}F_k(c)$.

If the oriented starting angle at $i$ is at distance at least $|\psi_i|/2$ from zero modulo $2\pi$, then $1-\bar c_i\gg\psi_i^2$ already. Otherwise both translated angles have this property by the circle triangle inequality. Integrate over the starting region $v\ge7/8$, bounding the three integrals of density times coordinate deficit by the same full integral using translation invariance. It follows that

~~~math
                  \mathbb E_\mu(1-\bar c_i)
                    \gg (d\ln(2d))^{-2} e^{-CsB}.
~~~

Average over $i$ and use (6). This proves the sharper version with (2), and hence (1).

A nonzero bilateral square-summable character was essential here. If $P$ has a unit-circle zero, the integer carry $P(S)v$ of such an orbit would have finite support. Its Fourier polynomial would have to vanish at the unit-circle zero for the quotient by $P$ to be square integrable. Irreducibility and monicity then force an integral Laurent polynomial quotient, so the centered orbit is zero.
