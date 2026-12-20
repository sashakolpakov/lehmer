# Doubling a tilted character to bound the degree

Let $j\ge4096$, $n\ge j^2$, $p$ an $n$-bit prime and $x$ of order at least $n$ modulo $p$. Use distance to the nearest integer. At weight one put

~~~math
     U_s=\frac1p\sum_{a\bmod p}
                 \exp\left(-\sum_{i\lt s}\|a x^i/p\|\right),
     \qquad u=\ln(U_j/U_{j+1}),\qquad v=u+2^{1-j/16}.
~~~

Write $h_2(z)=-z\ln z-(1-z)\ln(1-z)$ with the continuous endpoint values.

## The degree and the log measure at weight one

Suppose $1536v<(\ln2)/4$. There is a nontorsion algebraic unit $\alpha$ reducing to $x$, with degree $d$ and log Mahler measure $H$, such that

~~~math
      \boxed{\displaystyle
          d\big(\ln2-h_2(8v)\big)\le jv,\qquad H\le1536v .}            \tag{1}
~~~

Along any sequence with $j\to\infty$ and $u\to0$, the same units satisfy

~~~math
      \boxed{\displaystyle
                d\le(1+o(1))\,\frac{ju}{\ln2},
                \qquad H\le(1+o(1))u .}                              \tag{2}
~~~

We also obtain simultaneous approximations in every finite quotient by $\alpha^L-1$ or $\alpha^L+1$ with $L\ge j$. In each quotient there is a law on its characters of entropy within $Lv$ of the maximum, under which the mean distance in turns from zero at **every** power is at most $2v$. This gives a bound on the size of direct sums in these quotients.

## The lifted law

Take the polynomial $P$ from the [local inverse at weight one (10)](a-degree-j-certificate-from-one-phase-ratio-with-exponentially-small-error.md#a-local-inverse-bound-at-weight-one). Its root $\alpha$ has $d\le j$ and $H\le1536v$. Let $R=\mathbb Z[\alpha]$. Its additive character group $X$ is a torus of dimension $d$. Write characters additively with values in $\mathbb R/\mathbb Z$. Any $d$ consecutive powers of $\alpha$ are an integral basis, since multiplication by $\alpha$ is unimodular.

With Haar probability $m$ on $X$ put

~~~math
   c_i(y)=\|y(\alpha^i)\|,\qquad S_s(y)=\sum_{0\le i\lt s}c_i(y),
   \qquad F_s(b)=-\ln\int_X e^{-bS_s(y)}\,dm(y).
~~~

Write $Q_s(b)$ for the probability with density $e^{F_s(b)-bS_s}$. Use $F_s$ without a weight for $F_s(1)$ and set $g=F_{j+1}-F_j$. The [transfer (6)](a-degree-j-certificate-from-one-phase-ratio-with-exponentially-small-error.md#transfer-to-one-polynomial) at weight one gives $|g-u|\le 2^{1-j/16}$, hence $g\le v$. Indeed Fourier expansion and Haar integration count exact returns at $\alpha$.

The [two-copy covariance proof](the-optimal-rate-from-one-new-power-on-an-arbitrarily-short-prefix.md#diminishing-increments-on-the-prime-cycle) applies on $X$. The change $(y,z)\mapsto(y+z,y-z)$ preserves Haar probability because it is a surjective homomorphism. The same expansion into squares gives nonnegative covariance of any two costs $c_i,c_k$ with arbitrary nonnegative site weights. Thus increasing a site weight can only decrease each mean cost. Shift invariance gives nonincreasing increments of $F_s$ as in that proof. In particular

~~~math
              F_N-F_j\le (N-j)g\qquad(N\ge j).                       \tag{3}
~~~

For every $N\ge2j$ we have the individual estimates

~~~math
                 \mathbb E_{Q_N(1)}c_i\le g\qquad(0\le i\lt N).          \tag{4}
~~~

Indeed position $i$ is an endpoint of some subinterval of length $j+1$. Keep only the weights in that interval. Varying the endpoint weight from zero to one increases the negative log integral by $g$ since the other $j$ positions are consecutive. The derivative at one is the endpoint mean and is at most this secant by concavity in the weight.

## Entropy of a finite fiber

For $f\in\mathbb Z[T]$ with $f(\alpha)\ne0$, put

~~~math
     (A_f y)(z)=y(f(\alpha)z),\qquad K_f=\ker A_f,\qquad
     D_f=|K_f|=|R/f(\alpha)R|=|\mathop{\mathrm{Res}}(P,f)|.
~~~

The integer matrix of multiplication has determinant equal to the norm of $f(\alpha)$. Thus $A_f$ is a surjective torus endomorphism with the indicated finite fibers. The subgroup $K_f$ is the character group of the displayed quotient.

Let $Y$ have a positive bounded density relative to $m$, and write $\mathcal D$ for relative entropy and $\mathsf H$ for discrete entropy. The entropy chain rule gives

~~~math
      \mathcal D(Y\Vert m)-\mathcal D(A_fY\Vert m)
                   =\ln D_f-\mathsf H(Y\mid A_fY).                   \tag{5}
~~~

Here the last term averages the entropy of the conditional probabilities on the finite fibers. Under $m$ the image has law $m$ and the conditional law on each fiber is uniform. Also

~~~math
      \mathcal D(A_fY\Vert m)\ge F_j-\mathbb E S_j(A_fY)
~~~

by nonnegativity of relative entropy to $Q_j(1)$. Consequently for $Y\sim Q_N(b)$,

~~~math
        \ln D_f-\mathsf H(Y\mid A_fY)
          \le F_N(b)-F_j+\mathbb E\big(S_j(A_fY)-b S_N(Y)\big).       \tag{6}
~~~

## Doubling

Take $f=2$, $N=j$ and $b=2$. Then $D_f=2^d$ and $S_j(2Y)\le2S_j(Y)$. By Cauchy–Schwarz on the two length-$`j`$ halves of the word, the integral defining $F_{2j}$ is at most the integral defining $F_j(2)$. Thus

~~~math
          d\ln2-\mathsf H(Y\mid2Y)
                    \le F_j(2)-F_j\le F_{2j}-F_j\le jg.               \tag{7}
~~~

By concavity in the weight, $\mathbb E S_j(Y)\le F_j(2)-F_j\le jg$. Divide the word into $\lfloor j/d\rfloor$ disjoint consecutive blocks of size $d$, ignoring the remainder. One block has average expected cost at most $2g$ since these blocks cover at least $j/2$ sites.

Use this block as torus coordinates. Given $2Y$, the two possible values in coordinate $i$ are distinguished by the bit indicating $c_i(Y)\ge1/4$, apart from a null set. The average probability of a one over the block is at most $8g$. By entropy subadditivity and concavity of $h_2$,

~~~math
               \mathsf H(Y\mid2Y)\le d\,h_2(8g)\le d\,h_2(8v).
~~~

This proves (1). If $j\to\infty$ and $u\to0$ then $jv\ge d(\ln2-o(1))$ and hence $v/u\to1$.

## The coefficient of the log measure

The [single-phase Gaussian estimate (4)–(5)](the-fixed-weight-phase-cost-with-an-exponential-error-in-the-reciprocal.md#returning-to-the-integral-at-the-algebraic-unit) gives $g\ge H-O(\sqrt H e^{-1/(4H)})$. Together with (1) and $v/u\to1$ this proves (2).

## Characters in finite quotients

For any $N\ge2j$ and $f=\sum_k f_k T^k$ of degree at most $N-j$ with $f(\alpha)\ne0$, put

~~~math
        w_i=\sum_{k:\,0\le i-k\lt j}|f_k|,\qquad
        B_f=\left(N-j+\sum_{i=0}^{N-1}(w_i-1)_+\right)g .
~~~

There is a probability $\nu$ on $K_f$ with

~~~math
       \boxed{\displaystyle
          \ln D_f-\mathsf H(\nu)\le B_f,\qquad
          \mathbb E_\nu c_i\le2g\quad(0\le i\lt N).}                    \tag{8}
~~~

Indeed use $Y\sim Q_N(1)$. The triangle inequality gives $S_j(A_fY)\le\sum_i w_i c_i(Y)$. Equations (3), (4) and (6) bound $\ln D_f-\mathsf H(Y\mid A_fY)$ by $B_f$. Draw $Y'$ independently of $Y$ conditional on their common image, with the same conditional law. Then $Z=Y-Y'$ belongs to $K_f$. Given the image and $Y'$, its conditional entropy is that of $Y$ given the image. Removing the conditioning can only increase entropy. Its mean costs satisfy (8) by (4) and the triangle inequality.

Take $f=T^L-1$ or $T^L+1$, $L\ge j$, and $N=L+j$. The two weight intervals are disjoint, so $B_f=Lg$. On $K_f$ the costs are periodic with period $L$ even in the plus case. Thus (8) holds at every integer power. In particular for any finitely supported nonnegative weights $a_i$,

~~~math
  -\ln\left(\frac1{D_f}\sum_{y\in K_f}
                     \exp\left(-\sum_i a_i c_i(y)\right)\right)
      \le Lg+2g\sum_i a_i .                                           \tag{9}
~~~

This follows by testing the finite Gibbs distribution against $\nu$ in relative entropy. For $0<\rho<1$ and $\sum_i a_i=1$, at least

~~~math
                       D_f\exp\left(-\frac{Lg+\ln2}{1-\rho}\right)
~~~

characters satisfy $\sum_i a_i c_i\le 2g/\rho$. Indeed their $\nu$-probability is at least $1-\rho$ by Markov, and restricting relative entropy to this event and its complement gives the count. It includes the zero character, so a separate lower bound on $D_f$ is needed to ensure a nonzero one.

## Direct sums of sparse words in the quotient

Keep either sign and $L\ge j$. For each of finitely many sets $E_r$ of size $m_r\ge2$ in $R/f(\alpha)R$, suppose every entry can be represented by a signed sum of at most $s$ powers of $\alpha$, allowing repetitions. Let $C$ be the collision probability of the sum of independent uniform choices, one per set. For $\eta=8\pi s g\le1/2$,

~~~math
    \boxed{\displaystyle
       -\ln C\le Lg+\sum_r\big(h_2(\eta)+\eta\ln(m_r-1)\big).}        \tag{10}
~~~

In particular if all the choices give different sums and $sv\to0$, then

~~~math
                          \sum_r\ln m_r\le(1+o(1))Lv .
~~~

This includes every dissociated set of such words by taking the two choices zero and the given word at each step.

To prove (10) put $a_r(y)=|m_r^{-1}\sum_{z\in E_r}e^{2\pi i y(z)}|^2$. By (8) the expectation of $`\|y(z)\|`$ under $\nu$ is at most $2sg$. Expanding the square and using $`1-\cos(2\pi t)\le 2\pi\|t\|`$ gives $\mathbb E_\nu(1-a_r)\le\eta$.

The uniform mean on $K_f$ of $\prod_{r\in I}a_r$ is the collision probability on the indicated sublist. It is at most $C\prod_{r\notin I}m_r$, since the two choices on every omitted set can be required to agree independently. For $0<\delta_r\le1$ put $W=\prod_r(\delta_r+(1-\delta_r)a_r)$. Expanding the product gives

~~~math
       \mathbb E_{\rm unif} W\le C\prod_r(1+\delta_r(m_r-1)),
       \qquad \mathbb E_\nu\ln W\ge\eta\sum_r\ln\delta_r .
~~~

The second inequality uses concavity of the logarithm in each factor. Apply $\ln\mathbb E_{\rm unif} W\ge\mathbb E_\nu\ln W-Lg$ from (8), and set $\delta_r=\eta/((1-\eta)(m_r-1))$, using a limit if $\eta=0$. This proves (10). For distinct sums $C=\prod_r m_r^{-1}$ and $\sum_r\ln m_r$ absorbs the error since each $m_r\ge2$.

These estimates constrain all the indicated quotients at one small measured increment. They leave open a uniform positive lower bound for that increment.
