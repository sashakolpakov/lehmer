# The Mahler cost of perturbing the two neighbours of the middle

Write $m(R)=\ln M(R)$ for logarithmic Mahler measure. Use normalized arc length $d\mu$ on the unit circle. Suppose $P$ runs through minimal polynomials of nontorsion algebraic units $\alpha$ with $H=m(P)\to0$. Assume no quotient of distinct conjugates is a root of unity. This includes [strict degree records](the-prime-power-images-of-a-degree-record.md#strict-records-and-ordinary-binary-sums).

If $P$ is reciprocal of degree $2b$, put $G=X^{b+1}-X^{b-1}$ and $q=\lceil1/H\rceil$. Then

~~~math
  \boxed{\displaystyle
     M(qP+G)-q\longrightarrow\infty.}                              \tag{1}
~~~

The same holds for $M(qP+iX^b)-q$. Both conclusions hold if $q$ is changed to any positive integer with $qH$ bounded above and bounded away from zero.

Thus **a bounded additive increase** for the two-coefficient perturbation in (1) along a subsequence of any putative reciprocal records with $H\to0$ would exclude those records. This is a sufficient estimate to seek. The argument below proves the necessity of divergence under the small-measure hypothesis. It gives no uniform upper bound on (1).

## An integral with a moving threshold

For any integer polynomial $G$ with $G(\alpha)\ne0$ and any product $C$ of cyclotomic polynomials, including $C=1$, we have

~~~math
   \boxed{\displaystyle
        \frac1H\int \ln\!\left(1+H^2\left|\frac{G}{PC}\right|^2\right)
                    \,d\mu\longrightarrow\infty.}                  \tag{2}
~~~

The polynomials $G,C$ may depend on $P$, with no restrictions on their sizes. To deduce (1), $z^{-b}P(z)$ is real on the circle and $z^{-b}G(z)$ is purely imaginary for the specified two terms. Hence

~~~math
    m(qP+G)-\ln q
      = H+\tfrac12\int \ln\!\left(1+q^{-2}|G/P|^2\right)\,d\mu.
~~~

Apply (2) and $\ln(1+cu)\ge\min(1,c)\ln(1+u)$ for $c,u\ge0$. The imaginary perturbation uses (2) with the integer numerator $X^b$. Exponentiating proves the claimed additive divergence.

For $`R=|G/(PC)|`$ the expression in (2) equals

~~~math
           \int_0^\infty \frac{2Ht}{1+H^2t^2}\,\mu\{R>t\}\,dt
~~~

by integration of the nonnegative derivative. In particular a uniform weak $L^1$ bound $`t\mu\{R>t\}\le K`$ would bound it by $\pi K$. It suffices to obtain that bound above $1/H$ and $`\int_{R\le 1/H}R^2\,d\mu=O(1/H)`$ below it, by splitting the original integral at this threshold.

## Fixed polynomial and moving scale

There is an exact average on the logarithmic scale. With $`B(t)=t\mu\{R>t\}`$ put

~~~math
      J(s)=\frac1s\int\ln(1+s^2R^2)\,d\mu
           =\int_{\mathbb R}\frac{B(e^x/s)}{\cosh x}\,dx.
~~~

This is the preceding integral under $t=e^x/s$. The uniform converse follows from $J(1/t)\ge(\ln2)B(t)$. More precisely, for any $`s_0>0`$,

~~~math
  \sup_{0\lt s\le s_0} J(s)
   \asymp
     s_0\int_{R\le 1/s_0} R^2\,d\mu
       +\sup_{t\ge 1/s_0} B(t)
~~~

with absolute constants. For the first lower bound use $\ln(1+u)\ge u/2$ for $0\le u\le1$ at $`s=s_0`$. For the upper bound split $R$ at $`1/s_0`$. Below the threshold use $\ln(1+u)\le u$. Above it the restricted tail $`t\mu\{R>1/s_0,\ R>t\}`$ is bounded at every $t$ by the displayed supremum of $B$, and the kernel has integral $\pi$.

For $C=1$ and each fixed $P,G$ one has

~~~math
          \lim_{s\downarrow0} J(s)
          =\sum_{P(\zeta)=0,\ |\zeta|=1}\frac{|G(\zeta)|}{|P'(\zeta)|}.
~~~

Indeed $P$ has simple roots and $G$ is nonzero at each of them by irreducibility. Near $\zeta$ the function $R(\zeta e^{iu})$ is asymptotic to $`|G(\zeta)/P'(\zeta)|/|u|`$, and $R$ is bounded on the complement of these neighborhoods. Thus $B(t)$ is bounded and converges as $t\to\infty$ to the indicated sum divided by $\pi$. Apply dominated convergence. In (2) the scale moves with the polynomial, so this fixed-polynomial limit alone does not control the required average.

## Predicting integer coefficients

Here is a general consequence of [the sparse entropy theorem](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#statement). It exploits the shift structure in an [integer description of the powers](the-large-minor-in-every-integer-description-of-the-powers.md). Suppose $qH\asymp1$ and there are a nonzero scalar $g$ and integer polynomials $`F_a`$ with

~~~math
    \alpha^{-a}=g F_a(\alpha^q)\quad(0\le a\lt q),\qquad
    W(z)=\sum_{a=0}^{q-1}|F_a(z)|^2.
~~~

Then

~~~math
       \boxed{\displaystyle
              \frac1q\exp\!\left(\int \ln W\,d\mu\right)
                      \longrightarrow\infty.}                     \tag{3}
~~~

To prove this take independent Bernoulli digits $`B_{aj}`$ of mean $p=\lambda H$ for any fixed $\lambda>0$. Let $`X_i`$ be the integer coefficients of

~~~math
          \sum_{a=0}^{q-1} F_a(T)\sum_{j=0}^{N-1} B_{aj}T^j .
~~~

Evaluation at $\alpha^q$ and multiplication by $g$ give one reading of $qN$ consecutive powers. Thus $`\mathsf H((X_i)_i)\ge (1-o(1))qNH`$ in nats, uniformly in $N$.

Let $`D(T)=1+\sum_{k=1}^u c_k T^k`$ be any real polynomial. Predict the centered $`X_i`$ by the negative of the corresponding linear combination of earlier centered coefficients. Use zeros outside the coefficient range. The error has variance at most

~~~math
      v=p(1-p)\int |D|^2 W\,d\mu.
~~~

Indeed the error is the $`i`$th coefficient after multiplying the centered random polynomial by $D$. Independence gives a partial sum of squared coefficients of the $`DF_a`$, times $p(1-p)$. Parseval gives the stated bound.

Consequently the mean conditional variance given the past is at most $v$. Take a conditionally independent copy $`X_i'`$ given that past. Their difference has second moment at most $2v$, and for every $s>0$,

~~~math
 \mathsf H(X_i\mid X_{\lt i})
    \le \mathsf H(X_i-X_i')
    \le 2sv + \ln\!\sum_{j\in\mathbb Z} e^{-s j^2}.
~~~

The first inequality follows by conditioning the difference on the past and $`X_i'`$. The second uses relative entropy against the indicated discrete Gaussian. There are at most $`N+\max_a\deg F_a`$ coefficients, so summing and sending $N\to\infty$ at each fixed input gives

~~~math
       (1-o(1))qH\le 2sv+\ln\!\sum_{j\in\mathbb Z}e^{-s j^2}.
~~~

For completeness $`\inf_D\int|D|^2W\,d\mu=\exp\int\ln W\,d\mu`$. Factor $`W=|Q|^2`$ on the circle with $Q$ real and zero-free inside the open disk. Indeed the nonzero roots of the real symmetric Laurent polynomial come in reciprocal and conjugate sets, and circle zeros have even order by nonnegativity. Choose the outside roots and half of each circle multiplicity, then scale by a positive constant. Jensen's formula gives $`Q(0)^2=\exp\int\ln W\,d\mu`$. The constant coefficient of $DQ$ gives the lower bound by Parseval. For the upper bound use Taylor truncations of $Q(0)/Q(rT)$ at fixed $`0<r<1`$, followed by $r\uparrow1$. Each factor $`|1-w|/|1-rw|`$ for $`|w|\le1`$ is at most two and tends to one except at $w=1$, so dominated convergence applies.

If (3) were bounded on a subsequence, the infimum of $v$ would be $O(\lambda qH)$ there. Choose $s$ large and then $\lambda$ small, both fixed, contradicting the last entropy bound. This proves (3).

## Taking sections

Take $q=\lceil1/H\rceil$, $A=PC$ and define

~~~math
        L(T)=\prod_{z^q=T}A(z),\qquad
        F(X)=G(X)\frac{L(X^q)}{A(X)}
             =\sum_{a=0}^{q-1}X^aF_a(X^q).
~~~

The product is an integer polynomial by symmetry in the roots of $X^q-T$. Since $A$ is monic and $`L(X^q)=\prod_{\zeta^q=1}A(\zeta X)`$, the quotient is integral as well. Also $m(L)=qH$ by integration. The assumption on conjugates and the nontorsion of $\alpha$ give $F(\alpha)\ne0$ and $F(\zeta\alpha)=0$ for every nonidentity $`q`$th root $\zeta$. Fourier inversion gives $`\alpha^aF_a(\alpha^q)=F(\alpha)/q`$, exactly the common description in (3).

By finite Fourier Parseval, for almost every $T$ on the circle,

~~~math
     \frac{W(T)}q= |L(T)|^2
           \left(\frac1{q^2}\sum_{z^q=T}|G(z)/A(z)|^2\right).
~~~

Since $m(L)$ stays bounded, (3) implies that the integral of the logarithm of the parenthesis tends to positive infinity. This logarithm is at most

~~~math
      \sum_{z^q=T} \ln\!\left(1+H^2|G(z)/A(z)|^2\right)
~~~

by $q^{-1}\le H$ and the expansion of a product of nonnegative terms. Integrating gives $q$ times the integral in (2). Since $qH\to1$ this proves (2).
