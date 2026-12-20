# A truncated Gaussian bound for each new phase and ordinary binary atoms

For $s\ge0$ write $`J(s)=\int_{-1/2}^{1/2}e^{-s t^2}\,dt`$. For $c>0$ define

~~~math
   \Phi_c(r)=\ln\frac{J(c/(e^{2r}-1))}{J(c/(e^{2r}-1)+c)}
                          \quad(0\lt r<\infty),
   \qquad \Phi_c(0)=0,\quad\Phi_c(\infty)=-\ln J(c).
~~~

As $r$ increases, the centered truncated Gaussian with density proportional to $\exp(-ct^2/(e^{2r}-1))$ spreads out in absolute value, so its mean of $e^{-ct^2}$ decreases. Thus $\Phi_c$ increases. This also follows by differentiation and nonpositive covariance between $t^2$ and $e^{-ct^2}$.

## A bound for every ordering of an integer list

Let $v_1,\ldots,v_N\in\mathbb Z^d$ be column vectors. Put $G_i=\sum_{a\le i}v_av_a^{\mathsf T}$. Set $r_i=\infty$ if $v_i$ increases the rank. Otherwise put

~~~math
             r_i=\frac12\ln(1+v_i^{\mathsf T}G_{i-1}^+ v_i)
~~~

using the inverse on the old span and zero on its orthogonal complement. Equivalently this is half the log determinant increase on that span. Use Haar probability on $\mathbb T^d$ and distance to the nearest integer. Define

~~~math
        Z_i(c)=\int_{\mathbb T^d}
                \exp\left(-c\sum_{a\le i}\|v_a^{\mathsf T}y\|^2\right)dy .
~~~

Then

~~~math
               \boxed{\displaystyle
                  \ln\frac{Z_{i-1}(c)}{Z_i(c)}\ge\Phi_c(r_i).}         \tag{1}
~~~

For independent fair bits $B_i$ and $Y=\sum_{i=1}^N B_i v_i$ this gives

~~~math
   \boxed{\begin{aligned}
       -\ln\max_z\Pr(Y=z)&\ge\sum_{i=1}^N\Phi_{\pi^2/2}(r_i),
       \\ -\ln\sum_z\Pr(Y=z)^2&\ge\sum_{i=1}^N\Phi_{\pi^2}(r_i).
   \end{aligned}}                                                    \tag{2}
~~~

Indeed Fourier inversion and the triangle inequality bound each atom by the integral of the product of the absolute cosines of $\pi v_i^{\mathsf T}y$. For a collision use the product of the squares. On the centered interval $\cos(\pi t)\le e^{-\pi^2t^2/2}$ by integrating the tangent inequality. This proves (2) from (1), with no dimension loss. The ordering may be chosen separately for either bound.

## The one-dimensional comparison

If $v_i=0$ the claim is immediate. Otherwise abbreviate $v=v_i$, $G=G_{i-1}$. Choose a real vector $u$ minimizing $u^{\mathsf T}Gu$ subject to $v^{\mathsf T}u=1$. The minimum $a$ is zero at a rank increase and $1/(v^{\mathsf T}G^+v)$ otherwise, by Cauchy–Schwarz on the old span.

Let $K$ be the full kernel of $y\mapsto v^{\mathsf T}y$ from $\mathbb T^d$ onto $\mathbb T$. Use its Haar probability even when $K$ has several components. The density of the new phase under the old unnormalized integrand is

~~~math
     f(t)=\int_K\exp\left(-c\sum_{l\lt i}
                         \|v_l^{\mathsf T}(z+tu)\|^2\right)dz .
~~~

Indeed averaging over $t$ in a unit interval and $z$ in $K$ gives Haar measure by translation invariance. This formula is even in $t$ by reflection.

For each $z$, multiplication of the integrand by $\exp(ca t^2)$ makes it convex on the entire real line. To see this choose any lift of $z$. The resulting function is the supremum over $m\in\mathbb Z^{i-1}$ of

~~~math
        \exp\left(ca t^2-c\sum_{l\lt i}
                    (v_l^{\mathsf T}z-m_l+t v_l^{\mathsf T}u)^2\right).
~~~

The quadratic terms cancel exactly, leaving exponentials of affine functions. This argument includes every change of nearest integer. Integration preserves convexity, so $f(t)e^{ca t^2}$ is even and nondecreasing in $|t|$.

On $[-1/2,1/2]$ the new phase law thus has increasing density ratio in absolute value relative to the density $e^{-ca t^2}/J(ca)$. The additional factor $e^{-ct^2}$ is decreasing in absolute value. Nonpositive covariance for oppositely ordered functions gives

~~~math
         \frac{Z_i(c)}{Z_{i-1}(c)}
           =\frac{\int_{-1/2}^{1/2}e^{-ct^2} f(t)\,dt}
                   {\int_{-1/2}^{1/2} f(t)\,dt}
           \le\frac{J(ca+c)}{J(ca)} .
~~~

This proves (1). The same comparison applies to any bounded decreasing function of the absolute new phase.

## How much the truncation costs

Write $s=c/(e^{2r}-1)$ for finite positive $r$. By scaling the integrals,

~~~math
       0\le r-\Phi_c(r)
          =\ln\frac{\mathop{\rm erf}(\sqrt{s+c}/2)}
                        {\mathop{\rm erf}(\sqrt s/2)}
          =\int_s^{s+c}
            \frac{e^{-v/4}}{2\sqrt{\pi v}\,\mathop{\rm erf}(\sqrt v/2)}
                                                                   \,dv. \tag{3}
~~~

Here $\mathop{\rm erf}(x)=(2/\sqrt\pi)\int_0^x e^{-t^2}dt$. In particular for $s\ge1$,

~~~math
       r-\Phi_c(r)\ll \frac{\min(c,1)}{\sqrt s}\,e^{-s/4}.
~~~

For fixed $c$, as $r\downarrow0$ this is $O_c(\sqrt r\exp(-c/(8r)))$, since $1/(e^{2r}-1)=1/(2r)-1/2+O(r)$.

## Ordinary powers and their largest fiber

Take the power-basis columns of an algebraic integer $\alpha$ of degree $d$, with log Mahler measure $H$. The first $d$ columns are independent, and every remaining charge satisfies $r_i\ge H$. In fact $\sqrt{\det G_i}$ for $i\ge d$ is the volume of the first $i-d$ coefficient shifts of the monic minimal polynomial by [complementary volumes (7)](the-volume-gained-by-appending-a-short-block-of-powers.md#bounding-both-parameters-by-one-gram-increment). Only monicity is needed for that identity. Each successive orthogonal length is the coefficient norm of a monic multiple, at least $e^H$ by Jensen and Parseval.

For every $N$, every fiber of the ordinary binary sum on the first $N$ powers consequently has at most

~~~math
           2^N\exp\left(-N\Phi_{\pi^2/2}(H)
                 -\min(N,d)(\Phi_{\pi^2/2}(\infty)-\Phi_{\pi^2/2}(H))
               \right)                                               \tag{4}
~~~

words. The negative log collision probability is at least $N\Phi_{\pi^2}(H)$, and so is the log support size. In particular the rate lower bounds as $H\downarrow0$ for the largest atom and the collision probability are respectively

~~~math
     H-O(\sqrt H e^{-\pi^2/(16H)}),\qquad
     H-O(\sqrt H e^{-\pi^2/(8H)}).
~~~

Equations (1)–(2) retain the individual excesses $r_i-H$ as well. No positivity estimate for the infimum of $H$ is used.
