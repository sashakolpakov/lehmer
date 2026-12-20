# The two signs of a shifted frequency pair

Draw two independent frequencies and angles from a positive polynomial weight. Shift the second list of phases cyclically. Compare the cosine sum of their phase differences with the cosine sum of their phase sums.

At a prescribed mean length, a fixed gap below one for a correlation of these two sums would give a uniform linear upper bound on the length variance. We prove the comparison for the finite polynomial itself. The key spectral calculation identifies the largest eigenvalue of the averaged sine correlation matrix exactly, including the effect of truncation.

## The two sums and the bound

At an odd $n$-bit prime $p$, take a multiplier $x$ of order at least $n$. Under the uniform law, $\chi=(\xi,\phi)$ consists of an independent uniform frequency modulo $p$ and uniform angle modulo $2\pi$ in radians. Put

~~~math
   \theta_i(\chi)=2\pi\xi x^i/p+\phi,\qquad
   c_i=\cos\theta_i,\qquad s_i=\sin\theta_i,\qquad
   C=\sum_{i=0}^{n-1}c_i .
~~~

Take $N=2\lfloor n/2\rfloor$. For even $m$ define

~~~math
     E_m(y)=\sum_{r=0}^m\frac{y^r}{r!},\qquad
     P_m(t)=\mathbb E_{\rm unif} E_m(t C)
           =\sum_{0\le 2h\le m}\frac{A_h}{(h!)^2}(t/2)^{2h},
~~~

where $A_h$ counts pairs of ordered lists of $h$ positions with equal sums of the powers, allowing repetitions. This expansion follows by integrating first in the angle and then in the frequency. In particular $P_N$ is the [finite polynomial in the prescribed-mean test](the-length-variance-at-a-prescribed-mean-on-the-prime-cycle.md#the-finite-test). Under its normalized summands let $L$ have value $2h$. For $t>0$ write

~~~math
       \mu=\mathbb E L=\frac{t P_N'(t)}{P_N(t)},\qquad
       \mu_+=\frac{t P_{N+2}'(t)}{P_N(t)},\qquad
       \bar u=\frac{\mu}{nt}.
~~~

Both denominators here use $P_N$.

Use the density $E_N(tC)/P_N(t)$ relative to the uniform law of $\chi$, writing $\mathbb E_t$ for expectation. The density is positive. Indeed $E_N$ is positive for nonnegative arguments, and exceeds the exponential at negative arguments by Taylor's formula with remainder.

Draw independent $\chi,\psi$ from this density. At each $0\le h<n$ put

~~~math
      C_h^\pm=\sum_{i=0}^{n-1}
          \cos\big(\theta_i(\chi)\pm\theta_{(i+h)\bmod n}(\psi)\big).
~~~

These use only the original $n$ sites. To compute the sums, write $\psi=(\zeta,\gamma)$ and let $C_m(a,b)$ denote the first $m$ cosines at frequency $a$ and angle $b$, with $C_0=0$. The multiplicative structure gives

~~~math
     C_h^\pm=C_{n-h}(\xi\pm x^h\zeta,\phi\pm\gamma)
                +C_h(x^{n-h}\xi\pm\zeta,\phi\pm\gamma).              \tag{1}
~~~

The second term accounts for the wrap. There is no assumption that $x^n=1$.

The two signs have the same distribution for each fixed shift by negating $\psi$. Define

~~~math
  A=\frac1n\sum_{h=0}^{n-1}\mathop{\mathrm{Var}}_t C_h^+,\qquad
  B=\frac1n\sum_{h=0}^{n-1}\mathop{\mathrm{Cov}}_t(C_h^+,C_h^-),
          \qquad g=1-\frac BA .
~~~

Here the variance and covariance are computed **before** averaging over shifts. Equivalently, $B/A$ is a correlation after centering each sum at its own mean for that shift.

**Theorem.** We have $A>0$, $0<g\le2$ and

~~~math
   \boxed{\displaystyle
         \frac{\mathop{\mathrm{Var}} L}{\mu}
           \le 1+\frac{2-g}{4g\,\bar u^2}\frac{\mu_+}{\mu}.}          \tag{2}
~~~

In particular let $q$ be the first positive integer $h\le n/2$ with $(2h)^{2h}D_h\ge(2h)!$, where $D_h$ is the probability of equality for two uniform ordered disjoint $h$-sets of positions. Choose $t$ by $\mu=q$. At all sufficiently large eligible inputs with $q\le n/4096$,

~~~math
          \bar u\ge1/32,\qquad
          \frac{\mu_+}{\mu}=1+O(e^{-2n}),\qquad
                 \mathop{\mathrm{Var}} L\le (1+C_0/g)q              \tag{3}
~~~

for an absolute constant $C_0$. Thus a fixed positive lower bound for $g$ at these arguments, even after decreasing the allowed fraction $1/4096$, would prove uniform exponential growth of ordinary binary sums by the [prescribed-mean theorem (1)](the-length-variance-at-a-prescribed-mean-on-the-prime-cycle.md#the-finite-test). Conversely the sequence forced by failure of growth must have $B/A\to1$. We do not establish a fixed gap in this correlation.

## The averaged sine matrix

Use column vectors $c=(c_i)$, $s=(s_i)$ and define

~~~math
       u=\mathbb E_t c,\qquad
       K=\mathop{\mathrm{Cov}}_t c,\qquad
       S=\mathbb E_t ss^{\mathsf T}.
~~~

Negation of $\chi$ gives $\mathbb E_t s=0$ and $\mathbb E_t cs^{\mathsf T}=0$. Write $\mathbf1$ for the all-ones vector. The mean of the entries of $u$ is $\bar u$. Indeed $\mathbb E_t C=P_N'(t)/P_N(t)$ because the extra term involving $C^{N+1}$ integrates to zero by shifting $\phi$ by $\pi$. We also have

~~~math
 \begin{aligned}
        V:=\mathbf1^{\mathsf T}K\mathbf1
            &=\frac{P_{N+2}''(t)}{P_N(t)}-\frac{\mu^2}{t^2},
     \\ \mathop{\mathrm{Var}} L
            &=\mu+t^2 V-(N+1)(\mu_+-\mu)\le\mu+t^2 V .
 \end{aligned}                                                       \tag{4}
~~~

The first identity uses $C^2 E_N(tC)$ in the integral. The second follows by differentiating the length probabilities and subtracting the one extra term of degree $N+2$.

For the cyclic shift matrix $R_h$ with $`(R_h v)_i=v_{(i+h)\bmod n}`$ put

~~~math
       \bar S=\frac1n\sum_h R_h S R_h^{\mathsf T},\qquad
       \bar K=\frac1n\sum_h R_h K R_h^{\mathsf T}.
~~~

These matrices are positive semidefinite and circulant. The sine matrix satisfies

~~~math
   \boxed{\displaystyle
        \bar S\mathbf1=\frac{\mu_+}{nt^2}\mathbf1,\qquad
           0\preceq\bar S\preceq\frac{\mu_+}{nt^2}\mathrm{Id},
           \qquad
           \mathrm{tr}(\bar S^2)\le\frac{\mu_+}{2t^2}.}              \tag{5}
~~~

Here $\preceq$ is the quadratic form order.

To prove this, perturb the phases in the polynomial of degree $N+2$,

~~~math
          Q(y)=\mathbb E_{\rm unif} E_{N+2}
                     \left(t\sum_i\cos(\theta_i+y_i)\right).
~~~

This trigonometric polynomial has nonnegative Fourier coefficients in $y$. In expanding the cosines the uniform average of each product of characters is zero or one. Thus $Q$ has a maximum at $y=0$. Also $Q(y+b\mathbf1)=Q(y)$ for every real $b$ by translation in $\phi$.

The negative Hessian at zero divided by $P_N(t)$ equals

~~~math
       \mathrm{diag}(d_i)-t^2 S,\qquad
       d_i=\frac{t}{P_N(t)}\mathbb E_{\rm unif}
                                  c_i E_{N+1}(tC) .
~~~

For this formula use the same Taylor sum definition for the odd index $N+1$. Differentiating twice leaves precisely $E_N$ in the term with two sines. The matrix is positive semidefinite and annihilates $\mathbf1$, and $\sum_i d_i=\mu_+$. Average its cyclic conjugates. The diagonal becomes the scalar $\mu_+/n$ and the constant vector remains in the kernel. This proves the first two assertions of (5).

Finally $S_{ii}=(1-\mathbb E_t\cos(2\theta_i))/2\le1/2$, again by nonnegative character expansion. Therefore $\mathrm{tr}\bar S\le n/2$. Multiply this trace bound by the largest eigenvalue to finish (5).

## Separating the two signs

Writing primes for the second sample, the common and opposite terms are

~~~math
             C_h^\pm=c^{\mathsf T} R_h c'
                                  \mp s^{\mathsf T} R_h s'.
~~~

They have zero covariance because the mixed sine-cosine expectations vanish. The sine term has mean zero and second moment $\mathrm{tr}(S R_h S R_h^{\mathsf T})$. Subtract the mean from each copy of $c$ in the cosine term. The two terms linear in a centered copy and the term bilinear in the centered copies are mutually uncorrelated by independence. Hence

~~~math
 \begin{aligned}
     \mathop{\mathrm{Var}}_t(c^{\mathsf T}R_h c')
       &=u^{\mathsf T}R_h K R_h^{\mathsf T}u
          +u^{\mathsf T}R_h^{\mathsf T}K R_h u
          +\mathrm{tr}(K R_h K R_h^{\mathsf T}).
 \end{aligned}
~~~

Cyclic averaging is an orthogonal projection for the matrix inner product $\mathrm{tr}(X^{\mathsf T}Y)$. In particular $\mathrm{tr}(K\bar K)=\mathrm{tr}(\bar K^2)$, and likewise for $S$. Averaging the preceding formulas gives

~~~math
 \begin{aligned}
              (A+B)/2&=2u^{\mathsf T}\bar K u+\mathrm{tr}(\bar K^2),
      \\      (A-B)/2&=\mathrm{tr}(\bar S^2).
 \end{aligned}                                                       \tag{6}
~~~

The second line is strictly positive by the constant mode in (5). This also proves the asserted ranges for $A,g$.

The constant vector is an eigenvector of $\bar K$ with eigenvalue $V/n$, since $\mathbf1^{\mathsf T}\bar K\mathbf1=V$. Its contribution to $u^{\mathsf T}\bar K u$ is $\bar u^2 V$ and all other contributions are nonnegative. Thus

~~~math
              2\bar u^2 V
                 \le \frac{2-g}{g}\mathrm{tr}(\bar S^2)
                 \le \frac{2-g}{2g}\frac{\mu_+}{t^2}.
~~~

Together with (4) this gives (2).

## Locating the finite argument

Let $m=2q$ and take $t_0=16m/n$. At $t_0$ the summand of $P_N$ at length $m$ is at least

~~~math
     \frac{t_0^m}{m!}(n)_m\,2^{-m}\binom m{m/2} D_q
            \ge 16^m\frac{(n)_m}{n^m}\,2^{-m}\binom m{m/2},
~~~

where $(n)_m=n(n-1)\cdots(n-m+1)$. The first inequality keeps the ordered lists with distinct positions in the full sign expansion. The second is the crossing condition. Since $m/n\le1/2048$, the log of this lower bound is at least

~~~math
                     m\ln16-m^2/n-\ln(m+1).
~~~

Here $\ln(1-y)\ge-2y$ for $0\le y\le1/2$. The total contribution of lengths at most $3m/5$ is at most

~~~math
          \sum_{r\le 3m/5}\frac{(16m)^r}{r!}
                  \le \exp\big((3m/5)(1+\ln(80/3))\big).
~~~

Use $|C|\le n$ and multiply the terms by $(3/80)^{r-3m/5}\ge1$. The last exponent per $m$ is below $2.58$, whereas $\ln16>2.77$. Moreover $q\to\infty$ uniformly, since at any bounded size exposing all but one of the disjoint positions leaves at most one possible completion. Therefore the probability of lengths above $3m/5$ tends to one at $t_0$, and the mean exceeds $m/2=q$ eventually.

The mean increases strictly from zero to $N$ as $t$ runs from zero to infinity, its derivative in $\ln t$ being the positive variance. Thus the required solution exists and satisfies $t\le t_0\le1/128$, proving $\bar u\ge1/32$. Finally

~~~math
        0\le\mu_+-\mu
          \le (N+2)\frac{(nt)^{N+2}}{(N+2)!}
          \le (N+2)(e/128)^{N+2}=O(e^{-2n}).
~~~

Use $P_N(t)\ge1$ and $N+2\ge n$. This proves (3).
