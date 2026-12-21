# An upper bound for the logarithm of the residual spectrum

Let $\theta$ be a nontorsion algebraic unit, $H=\ln M(\theta)$ and $X_i$, $i\in\mathbb Z$, independent fair signs. For a finite interval $J$ let $\mathcal F_J$ record all signs off $J$ and the sum $\sum_{i\in J}X_i\theta^i$. The sum has the same fibers as the binary reading by an invertible affine change. Use the [bilateral prediction symbol](the-entropy-deficit-and-the-spectrum-of-individual-bit-predictions.md#the-prediction-symbol-and-the-abel-limit) $p$ for

~~~math
        \mathcal G=\bigcap_{n\ge1}\mathcal F_{[-n,n]},\qquad
        M_i=\mathbb E[X_i\mid\mathcal G],\qquad Z_i=X_i-M_i .
~~~

With Haar probability $dz$ on the unit circle, the spectrum of $Z$ is $1-p$. Indeed for any finitely supported complex coefficients $a_j$,

~~~math
        \mathbb E\left|\sum_j a_j Z_j\right|^2
            =\int\left|\sum_j a_j z^j\right|^2(1-p(z))\,dz .
~~~

Let $v$ be the limiting mean square of the first sign's posterior given the sum of a word starting at that sign. For $v<1$ we prove

~~~math
 \boxed{\displaystyle
   \mathcal L(1):=\sum_{j\ge1}\frac1j\int p(z)^j\,dz
          =\int\ln\frac1{1-p(z)}\,dz
          \le \ln\frac1{1-v}-2H .}                                    \tag{1}
~~~

In particular for $0<H\le1/4$,

~~~math
                 \boxed{\mathcal L(1)\le144H^3.}                      \tag{2}
~~~

Thus $p<1$ almost everywhere in this range, including for units with conjugates on the unit circle. The subtraction of $2H$ in (1) comes from zeros of a single analytic function at all the strictly contracting conjugates.

## An orthogonal family from one-sided observations

Complete the fields and put

~~~math
     \mathcal D_i=\bigcap_{N\ge1}\mathcal F_{[i,i+N)},\qquad
     U_i=\mathbb E[X_i\mid\mathcal D_i],\qquad R_i=X_i-U_i .
~~~

Enlarging an interval decreases its field, since the extra terms were known separately. Thus $\mathcal G\subseteq\mathcal D_i\subseteq\mathcal D_{i+1}$. The reverse martingale limit gives $\mathbb E U_i^2=v$, since at each finite length the outside signs are independent of the word. The joint processes are stationary by shifting the indices and rescaling the sum.

The variable $R_i$ is measurable in $\mathcal D_{i+1}$, which knows $X_i$, and orthogonal to $L^2(\mathcal D_i)$. Consequently the $R_i$ are mutually orthogonal with squared norms $1-v$, and all are orthogonal to every $M_j$. Set

~~~math
     q_k=\mathbb E[X_k R_0]=\mathbb E[Z_k R_0],\qquad
     Q(z)=\sum_{k\ge0}q_k z^k .
~~~

Here $q_k=0$ for $k<0$ because those signs belong to $\mathcal D_0$, and $q_0=1-v$. The coefficients are square summable by Bessel's inequality against the $X_k$, so $Q$ is analytic in the disk with an $L^2$ boundary function, also denoted by $Q$.

Apply Bessel's inequality against $R_i/\sqrt{1-v}$ to $\sum_j a_j Z_j$. By stationarity and Parseval,

~~~math
   \int\left|\sum_j a_j z^j\right|^2 |Q(z)|^2\,dz
       =\sum_i\left|\sum_j a_j q_{j-i}\right|^2
       \le (1-v)\int\left|\sum_j a_j z^j\right|^2(1-p(z))\,dz .
~~~

Taking translated Fejér kernels as the squared polynomials and passing to Lebesgue points gives

~~~math
                         |Q(z)|^2\le(1-v)(1-p(z))                     \tag{3}
~~~

almost everywhere. In particular $|Q|\le1$ on the boundary, hence also inside the disk by Poisson integration.

## The zeros and the logarithm

For a conjugate $\gamma$ with $|\gamma|<1$, the convergent sum $\sum_{k\ge0}X_k\gamma^k$ belongs to $\mathcal D_0$. Indeed every field $\mathcal F_{[0,N)}$ gives its first $N$ terms as a sum by applying the embedding to the observed total, and the remaining signs separately. Orthogonality to $R_0$ gives $Q(\gamma)=0$.

Apply Jensen's formula on circles of radius $r<1$ containing all these zeros and avoiding zeros on the circle itself. Keeping only the known zeros gives

~~~math
     \int\ln|Q(rz)|\,dz
          \ge \ln(1-v)+\sum_{|\gamma|<1}\ln(r/|\gamma|).
~~~

All conjugates are distinct. Since $\theta$ is a unit, the sum tends to $H$ as $r$ tends to one. Along a sequence of such radii the boundary convergence holds almost everywhere by $L^2$ convergence. Fatou's lemma applied to $-\ln|Q(rz)|\ge0$ now gives $`\int\ln|Q(z)|\,dz\ge\ln(1-v)+H`$. Integrating (3) after taking logarithms proves the inequality in (1). The series identity follows by monotone convergence.

## The cubic remainder

Here are details giving the constant in (2). Use the [linear predictor from the contracting conjugates](../2026-12-15/how-often-the-two-first-bit-counts-can-be-exactly-equal.md#a-finite-width-comparison-at-an-algebraic-unit) with $b^2=1-e^{-2H}$. Its coefficients $c_j$ satisfy

~~~math
    c_0=b^2,\qquad \max_j |c_j|\le b^2,\qquad
    \sum_{j\ge0} c_j^2=b^2 .
~~~

The series $W=\sum_{j\ge0}c_jX_j$ is known in $\mathcal D_0$ by the same embedding argument, since the coefficients are a real linear combination of the contracting coordinates. Thus $\mathbb E[U_0W]=\mathbb E[X_0W]=b^2$ and $\delta=\mathbb E(U_0-W)^2=v-b^2$.

The same first-sign estimate gives

~~~math
               H\ge v/2+\mathbb E U_0^4/12 .
~~~

Indeed the first-sign information is bounded by the word entropy per site since the entropy increments decrease, and the embedding count bounds the latter by $H+o(1)$. Pass to the reverse martingale limit in the lower bound $u^2/2+u^4/12$ for the binary divergence at posterior mean $u$.

By the fourth-moment formula and the sixth-moment pairing bound,

~~~math
     \mathbb E W^4=3b^4-2\sum_j c_j^4\ge 3b^4-2b^6,\qquad
     \mathbb E W^6\le15b^6.
~~~

The tangent inequality at $W$ and Cauchy–Schwarz give $\mathbb E U_0^4\ge3b^4-2b^6-4\sqrt{15b^6\delta}$. Since $2H=-\ln(1-b^2)$,

~~~math
        \delta\le \frac{b^6}3\left(1+\frac1{1-b^2}\right)
                         +\frac{2\sqrt{15}}{3}\,b^3\sqrt\delta .
~~~

For $H\le1/4$ the first term is at most $b^6$. Solving the quadratic in $\sqrt\delta/b^3$ gives $\delta\le9b^6$. Finally $v\le2H\le1/2$, so (1) gives

~~~math
       \mathcal L(1)\le\ln\frac{1-b^2}{1-v}
                       \le\frac{\delta}{1-v}\le18b^6\le144H^3 .
~~~

This proves finiteness with an absolute bound in terms of $H$. Whether $\mathcal L(1)$ is bounded by an absolute constant times $`\int p(z)\,dz`$ remains open here.
