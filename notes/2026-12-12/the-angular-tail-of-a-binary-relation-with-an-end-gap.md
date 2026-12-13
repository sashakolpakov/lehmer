# The angular tail required of a binary relation with an end gap

Let $F$ be an integer polynomial of degree $D$ with leading coefficient one. Read its coefficients backwards, starting with the leading one, and write
```math
       T^D F(T^{-1})=1+T^G B(T),\qquad G\ge1,\quad B(0)\ne0 .
```
Here $G$ measures the distance to the next occupied position. Let $P$ be any irreducible noncyclotomic unit factor of $F$, of degree $d$ and positive logarithmic Mahler measure $H$. Write $U(\theta)=\log(1+|B(e^{i\theta})|)$ and use normalized circle measure. For every $a\ge2$,
```math
 \frac Gd(1-3H)_+^2\le 20\left(aH+e^{-a/2}
                 +4\int_{U>a/2}U^2\,\frac{d\theta}{2\pi}\right).      \tag{1}
```
Consequently, if $H\to0$ and $G/d\ge\eta>0$, the square logarithms of the residual polynomials cannot be uniformly integrable. In fact putting $a=G/(100dH)$ gives, for sufficiently small $H$ depending only on $\eta$,
```math
       \int_{U>G/(200dH)} U^2\,\frac{d\theta}{2\pi}
                         \ge \frac{G}{200d}.                             \tag{2}
```
Both bounds concern the particular factor $P$ even if the measures of all other factors are large. No bound on the coefficient count of $B$ is needed.

## Passing from the factor to the integral

For each monic $Q$ let $J_Q(t)=\sum_{Q(z)=0}(\log|z|-t)_+$ for $t\ge0$, omitting zero roots. Each root is counted with multiplicity. Jensen's formula gives $J_F(t)$ as the circular mean of $\log|1+e^{-Gt+iG\theta}B(e^{-t+i\theta})|$. The circular mean of $\log(1+c|B|)$ on the smaller circle is bounded by the unit-circle mean for every $c>0$, by subharmonicity. Thus
```math
       J_P(t)\le\min\left(H,\int \log(1+e^{-Gt}|B(e^{i\theta})|)
                              \,\frac{d\theta}{2\pi}\right).
```
The quadratic inequality for the conjugate logarithms gives $`(1-3H)_+^2\le 10d\sum_{P(z)=0}(\log^+|z|)^2=20d\int_0^\infty J_P(t)\,dt`$. Integrate the first upper bound to $a/G$ and then use the second bound. For $U\le a/2$ the remaining integral after the change of variables $v=Gt$ is at most $\int_a^\infty e^{U-v}dv\le e^{-a/2}$. For $U>a/2\ge1$ bound it by $\int_0^\infty\log(1+e^{U-v})dv\le U^2/2+U\log 2+1\le4U^2$. This proves (1). For (2), $aH=G/(100d)$ and $e^{-a/2}=o_\eta(G/d)$, whereas $(1-3H)_+^2\to1$. [Quadratic bound on the positive conjugate logarithms](../../solved-conjectures/research/lehmer-mahler-measure/a-quadratic-lehmer-bound-from-the-capacity-of-a-disk-and-radial-slits.md)

## Long signed arithmetic progressions and their products

Suppose the remaining coefficient polynomial has an expression as the sum of at most $k\ge1$ signed translates of products of at most $r\ge1$ finite geometric series. Each summand is of the form
```math
       \pm T^v\prod_{i=1}^{r'}\left(\sum_{j=0}^{L_i-1}
                                     (\epsilon_i T^{q_i})^j\right),
 \qquad r'\le r,\quad L_i,q_i\ge1,\quad \epsilon_i\in\{-1,1\}.
```
The lengths and steps can vary with $D$. The summands may overlap. The estimates below apply in particular when their sum is a signed binary difference. Put $s=1/(2r)$. Then
```math
      \int |B(e^{i\theta})|^s\,\frac{d\theta}{2\pi}\le 3k .
```
Indeed each factor has modulus at most $2/|1-\epsilon_i e^{iq_i\theta}|$ almost everywhere. By $|1-\rho e^{it}|\ge |\sin t|$ for $\rho\in[0,1]$ and the elementary sine bound on $[0,\pi/2]$, the circle mean of $|1-e^{it}|^{-1/2}$ is at most two. Rotation and integer dilation preserve this mean. Hölder with $r$ factors, padding with factors one, bounds the mean of the product to power $s$ by $2\sqrt2<3$. Subadditivity in power $s$ handles the sum.

Using $\log(1+u)\le u^s/s$ in the preceding Jensen estimate gives
```math
       \frac Gd(1-3H)_+^2\le
         40r H\left(1+\log^+\!\frac{6kr}{H}\right).                  \tag{3}
```
Here the integral of $\min(H,(3k/s)e^{-sGt})$ is at most $H(1+\log^+(3k/(sH)))/(sG)$. In particular if $G\ge\eta D$ with $0<\eta\le1$ then
```math
                H\ge \frac{c\eta}{r\log(2kr^2/\eta)}                   \tag{4}
```
for an absolute $c>0$. This follows from $d\le D$ in (3) and monotonicity of $H(1+\log^+(6kr/H))$. For instance, inserting the right side of (4) with sufficiently small $c$ into (3) makes its right side less than $\eta/4$, whereas $H\le1/6$ gives a left side at least $\eta/4$. When $H>1/6$ (4) holds directly after decreasing $c$.

## Ordinary subset sums at the same prime

Take $n=\lfloor\log_2 p\rfloor$, let $x$ have multiplicative order at least $\kappa n$ in the prime field, and set $u=n^{-1}\log|S_n(x)|$ for the ordinary binary subset sums of $1,x,\ldots,x^{n-1}$. Suppose a signed difference $F$ of two ordinary words of span $D<n$ vanishes at $x$, has an extreme gap $G\ge\eta D$, and has the above expression for the residual block from that end. Require the exponent range of each displayed summand to lie in the residual window; arbitrary overlaps there are allowed. Then at every sufficiently large prime
```math
    u\gg_\kappa\min\left(\frac1{kr},\frac{\eta}{r\log(2kr^2/\eta)}\right).
                                                                          \tag{5}
```
In particular, with $k,r,\eta,\kappa$ fixed this gives exponential growth at the original word width, even when the lengths of the individual progressions grow with the prime.

To prove (5), normalize the sign and trim initial zero coefficients. When the gap is at the bottom, reverse the entire polynomial and use $x^{-1}$, which has the same order and the same support size by reversing all $n$ input bits and scaling. Suppose $u$ is small. The inverse bound for an observed small support supplies a nontorsion algebraic unit $\alpha$ with minimal polynomial vanishing at $x$ and with $d\le C_\kappa n u$, $H\le C_\kappa u$. The norm of $F(\alpha)$ alone can contain a log-length cost depending on the prime. Instead multiply the reciprocal expression $1+T^G B$ by the product of the denominators $1-\epsilon_i T^{q_i}$ in all its summands, omitting factors of length one. The product uses at most $kr$ binomials of total degree at most $kD$, since $\sum_i q_i\le\sum_i (L_i-1)q_i\le D$ in each summand after omitting length one. Each denominator cancelled in its own summand is replaced by a binomial numerator. The cleared polynomial has coefficient sum in absolute value at most $(k+1)2^{kr}$ and degree at most $(k+1)D$. It vanishes modulo $p$ at $x^{-1}$. Evaluated at $\alpha^{-1}$, a nonzero value would have absolute norm divisible by $p$ with logarithm at most
```math
 d\big(\log(k+1)+kr\log2\big)+(k+1)DH\ll_\kappa n u kr .
```
This is smaller than $\log p$ if $u<c_\kappa/(kr)$. Every cleared denominator is nonzero at this nontorsion unit. Therefore $F(\alpha)=0$, and (4) gives (5). This proof requires one modular collision of the indicated shape. A lower bound uniform over all eligible multipliers would require treating multipliers without such a collision. [Every-prime degree and height bound from the ordinary binary sum](../2026-12-11/how-many-high-order-multipliers-have-a-small-binary-set-at-one-prime.md#the-degree-and-height-of-a-factor-at-a-slow-multiplier)

At the deterministic minimizing marks, every ordinary signed collision through width $n$ already lifts to one factor. Equation (2) therefore applies to each such collision without a hypothesis on its lengths, number of terms, or presentation by progressions. If the original growth exponents tend to zero, this common factor has $H\to0$ by the binary atom lower bound at the lifted partition. [Exact partition at the minimizing multipliers](one-ordinary-multiplier-per-width-with-half-the-bits-in-each-block.md) · [Native binary atom bound](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)
