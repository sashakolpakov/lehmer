# Counting eigenvalues near one at the first Cayley return crossing

## The part of the trace close to one

Use the [positive Cayley walk](the-first-crossing-of-a-positive-cayley-walk-and-disjoint-equal-sums.md#one-ordinary-graph) on the prime cycle. The prime $p$ has $n$ bits, the multiplier $x$ has order at least $n$, and a step is the difference of two independent uniform powers from the first $n$ positions. Write

~~~math
     \lambda_a=\left|\frac1n\sum_{i\lt n}e^{2\pi\mathrm i a x^i/p}\right|^2,
         \qquad M_j=\frac1p\sum_a\lambda_a^j,\qquad
         r=\min\{j\ge1:4^jM_j\ge1\}.
~~~

Assume $r=o(n)$ along any sequence. Weight each eigenvalue by its contribution to the return at time $r$, giving probability $\nu_r(a)=\lambda_a^r/(pM_r)$. Let $d$ be the codimension of the original-width relation lattice chosen at the [first threshold for one third of the positions](the-full-rank-at-the-first-relation-threshold-of-one-third-of-the-word.md#a-bound-at-the-original-width). Then for absolute constants $c,C>0$ and all sufficiently large inputs,

~~~math
   \boxed{\begin{aligned}
       \exp\left(c(n/r)^{1/3}\ln(n/r)\right)&\le d\le Cr,
       \\ \nu_r\{1-\lambda_a\le z d/r\}
                     &\le(Cz)^{(d-1)/2}\qquad (r/n\le z\le1).
   \end{aligned}}                                                      \tag{1}
~~~

The bound includes the constant eigenvalue. For $z d/r\le1/2$ it gives an ordinary count with multiplicity,

~~~math
      \#\{a:1-\lambda_a\le z d/r\}
              \le p M_r\,e^{2zd}(Cz)^{(d-1)/2}.                        \tag{2}
~~~

Thus all but an exponentially small fraction in $d$ of the weighted trace lies at distance at least $c d/r$ from one. In particular,

~~~math
             \boxed{\displaystyle
                  1-\frac{M_{r+1}}{M_r}\gg d/r .}                     \tag{3}
~~~

If $C_{\rm bin}$ denotes minus the log of the collision probability of two independent fair binary sums, we also get

~~~math
          C_{\rm bin}\ge -\ln M_r+\frac{d-1}{2}\ln(n/r)-O(d).           \tag{4}
~~~

The coefficient of $\ln(n/r)$ loses just one dimension. Since $M_r\le M_{r-1}<4^{1-r}$, the first term is at least $(r-1)\ln4$. A fixed positive lower bound in (3) remains open. Failure of uniform growth would require $d=o(r/\ln(n/r))$ on a sequence with $r\sim S/\ln4$, where $S\ge C_{\rm bin}$ is the log number of ordinary sums.

## The quotient and the Poisson integral

Let $\Lambda$ be the lattice of integer relations on the given powers. For clarity, put $b=\lfloor n/3\rfloor$ and let $T$ be the least value of $`\ln\det A/\mathop{\mathrm{rank}} A`$ for nonzero sublattices of relations on the first $b$ powers, using covolumes. At width $n$ take a largest-rank minimizer $M\subseteq\Lambda$ of

~~~math
               (n-\mathop{\mathrm{rank}}M)T+\ln\det M .
~~~

By the [comparison of first crossings (1)](the-first-crossing-of-a-positive-cayley-walk-and-disjoint-equal-sums.md#one-ordinary-graph), the first disjoint crossing $l$ satisfies $l\sim r$. The [short block argument (3)](the-full-rank-at-the-first-relation-threshold-of-one-third-of-the-word.md#short-blocks-generate-the-quotient) therefore gives the following properties.

* $M$ is saturated in $\mathbb Z^n$, with codimension $d\to\infty$. The quotient is free. Let $v_i\in\mathbb Z^d$ be the images of the coordinate vectors in some identification with $\mathbb Z^d$.
* Every consecutive block of $D$ of these vectors contains a basis modulo two, for one $d\le D\ll r$.
* For projection $\pi$ off the span of $M$, all sublattices of $\pi\Lambda$ have covolume at least one.

The same argument shows that $d$ dominates the dimension in the [degree lower bound (5)](a-strict-drop-at-every-sparse-crossing-of-disjoint-equal-sums.md#choosing-the-dimension-before-counting), proving the first line of (1).

Let $J(t)$ be minus the log probability of returning to zero after a Poisson number of mean $tn$ of the given steps. Let $P(t)$ be the same quantity for differences of the $v_i$. Fourier inversion gives

~~~math
    e^{-J(t)}=\mathbb E_a e^{-tn(1-\lambda_a)},\qquad
    e^{-P(t)}=\mathbb E_Y e^{-tU(Y)},\quad
    U(Y)=\frac1n\sum_{i,j}(1-\cos(2\pi Y\cdot(v_i-v_j))),
~~~

with $Y$ uniform on the $d$-torus.

For $0\le t\le1$ we have

~~~math
                           J(t)\le P(t)\le J(t)+C_0d.                   \tag{5}
~~~

The quotient return implies the original return. For the other direction record the total signed usage $W\in\mathbb Z^n$ of the positions, positive for the first choice and negative for the second in each step. Given the original return, $\pi W$ belongs to $\pi\Lambda$ and $\pi W=0$ is precisely the quotient return by saturation. Zero has maximum conditional probability, since inserting arbitrary phases on the sites into the integral for the original return leaves a nonnegative exponential. Thus the conditional characteristic function for $\pi W$ is nonnegative and Fourier inversion on its lattice gives the assertion.

For any real vector $v$ the second moment of $v\cdot W$ given the original return is at most $`2t\|v\|^2`$. Indeed insert the phases $\tau v_i$ in radians and take the negative second derivative at zero. With angles $\theta_i=2\pi a x^i/p$, the multiplier of the integrand is bounded above by

~~~math
         \frac tn\sum_{i,j}(v_i-v_j)^2\cos(\theta_i-\theta_j)
                \le 2t\|v\|^2 ,
~~~

since the other term is a negative square. Divide by the return probability. Summing over an orthonormal basis of the projection gives conditional second moment at most $2td$ for $\pi W$. By the [Gaussian comparison for a projected return](the-covariance-of-an-exact-size-signed-return.md#the-entropy-of-projected-returns), using Gaussian parameter one and the covolume bound, the conditional entropy is at most $2td-d\ln(1-e^{-1/(2\pi e)})$. This bounds the negative log probability at zero, proving (5).

## The increase on doubling the Poisson parameter

Write $q=\lfloor n/D\rfloor$. For any $t,u>0$,

~~~math
     P(2t+u)-P(t)\ge
        \frac{d-1}{2}\ln2-\frac d2\ln(1+e^{-4uq}).                    \tag{6}
~~~

To prove this use two independent characters $Y,Z$ as in the [Poisson sign argument](the-degree-of-the-common-real-recurrence-from-the-poisson-return-probability.md#the-increase-for-a-fixed-polynomial). The pair $Y+Z,Y-Z$ is Haar distributed on the product. The cosine addition formula on each difference gives

~~~math
             U(Y+Z)+U(Y-Z)\le2(U(Y)+U(Z)).
~~~

In $e^{-2P(2t+u)}$ use this on the part with coefficient $2t$. Given the output choose any preimage. The other preimages add a common uniform half-period to the two characters. Thus the cosines at the pair $i,j$ acquire the sign $\sigma_i\sigma_j$, with $\sigma_i=(-1)^{\epsilon\cdot v_i}$ for uniform $\epsilon\in\mathbb F_2^d$. If $w_{ij}$ denotes the sum of the two cosines at the chosen preimage, the remaining conditional integral is

~~~math
 \begin{aligned}
       e^{-2un}\mathbb E_\epsilon
          \exp\left(\frac un\sum_{i,j}w_{ij}\sigma_i\sigma_j\right)
        &\le\mathbb E_\epsilon e^{-2un(1-\overline\sigma^2)}
         \le\mathbb E_\epsilon(e^{-4uN_+}+e^{-4uN_-})
        \\ &\le2\left(\frac{1+e^{-4uq}}{2}\right)^d ,
 \end{aligned}
~~~

where $\overline\sigma=n^{-1}\sum_i\sigma_i$ and $N_\pm$ count the two signs. For the first inequality expand the exponential. Products of signs have expectation zero or one and $|w_{ij}|\le2$, so replacing every coefficient by two is an upper bound. For the second, $n(1-\overline\sigma^2)=4N_+N_-/n\ge2\min(N_+,N_-)$. For the last, keep just one basis in each of $q$ disjoint blocks, and apply Hölder with exponent $q$ across blocks. On each basis the signs are independent and fair. Integrating the output pair and taking logarithms gives (6).

Start at $t_0=4r/n$ and put $t_{j+1}=2t_j+(j+1)D/n$. We have

~~~math
          2^j\,4r/n\le t_j\le 2^j(4r+2D)/n .
~~~

Since $q\ge n/(2D)$, the error terms from (6) sum to $O(d)$ over all steps. For $4r/n\le t\le1$, sum up to the largest $j$ with $t_j\le t$, using monotonicity of $P$ and $D\ll r$. By (5),

~~~math
         J(t)\ge J(4r/n)+\frac{d-1}{2}\ln(nt/r)-O(d).                 \tag{7}
~~~

## From the integral to the eigenvalue count

We have $J(4r/n)\ge-\ln M_r-o(1)$. Indeed for $\lambda\ge1/4$, $-\ln\lambda\le4(1-\lambda)$ so the integrand is at most $\lambda^r$. The part below $1/4$ contributes at most $e^{-3r}=o(M_r)$ by the crossing.

For $r/n\le z\le1/4$ apply (7) at $t=r/(nz)$. On $1-\lambda_a\le zd/r$ the integrand is at least $e^{-d}$, so

~~~math
          \nu_r\{1-\lambda_a\le zd/r\}
            \le e^d e^{-J(t)}/M_r
            \le e^{O(d)} z^{(d-1)/2} .
~~~

This proves (1) since $d\to\infty$, enlarging $C$ to cover $z>1/4$. The count (2) follows since each included weight before normalization is at least $e^{-2zd}$. Choose a sufficiently small fixed $z$ in (1) and take the expectation of $1-\lambda_a$ to get (3).

Finally, at $t=1/4$ the integrand is at least the binary collision integrand. Indeed put $\mu=n^{-1}\sum_i e^{2\pi\mathrm i a x^i/p}$. Then $1-|\mu|^2\le2(1-\mathop{\mathrm{Re}}\mu)$ and

~~~math
           e^{-(n/4)(1-\lambda_a)}
              \ge \prod_i e^{-(1-\cos\theta_i)/2}
              \ge \prod_i(1+\cos\theta_i)/2^n .
~~~

Thus $C_{\rm bin}\ge J(1/4)$, proving (4) by (7).
