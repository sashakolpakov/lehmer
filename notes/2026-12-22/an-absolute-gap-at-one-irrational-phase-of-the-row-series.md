# An absolute gap at one irrational phase of the row series

Use the [finite coefficients and series](a-theta-series-from-square-numbers-of-rows-in-one-prime-cycle.md#finite-coefficients) for either statistic. Each $`b_n`$ is zero or one, determined by finite groups alone. For $L\ge2$ an integer, set

~~~math
   T_L(s)=s^{1/4}\left|1+2\sum_{n\ge1} b_n
                  e^{\pi i n\sqrt2-\pi n s}\right|,\qquad
   U_{L,j}=T_L(2^{-j}).
~~~

The real Abel limit $1/\sqrt t$ can be arbitrarily small for a late first crossing $t+1$. The phase $\sqrt2$ removes this loss. A single sequence of scales, fixed independently of $L$ and $t$, sees every finite crossing with an absolute margin.

## The gap

When $t=\infty$, $`T_L(s)=O_L(s^{1/4})`$ as $s\downarrow0$. When $`t<\infty`$, write $u=t\sqrt2$ and $`\theta(z)=\sum_{m\in\mathbb Z}e^{\pi i m^2 z}`$. Then

~~~math
   \boxed{\displaystyle
   \limsup_{j\to\infty}U_{L,j}
     =\limsup_{s\downarrow0} T_L(s)
     =2^{1/8}\theta(iu)>2^{1/8}.}                                    \tag{1}
~~~

Moreover

~~~math
   \boxed{\displaystyle
         \limsup_{j\to\infty}(U_{L,j}-U_{L,j+1})>1/20 .}              \tag{2}
~~~

Thus **any one** of the following estimates at a single fixed $L$ suffices for uniform exponential growth of ordinary binary sums. Conversely that growth implies all three estimates for all sufficiently large $L$.

* The dyadic limsup in (1) is at most $2^{1/8}$.
* The limsup in (2) is at most $1/20$.
* For $`\lambda_0=3+2\sqrt2`$ and $`s_j=2\sqrt2\,\lambda_0^{-2j!}`$ one has $`\liminf_j T_L(s_j)\le 2^{1/8}`$.

The last test uses only a lower limit along an explicit sequence. The [equivalence with ordinary sums](a-theta-series-from-square-numbers-of-rows-in-one-prime-cycle.md#what-an-abel-estimate-would-prove) supplies the two directions since increasing $L$ preserves absence of a crossing. The needed upper estimate remains open. In particular the unconditional bound

~~~math
     \limsup_{s\downarrow0}T_L(s)
            \le 2^{1/8}\left(1+\frac{2}{e^{\pi L\sqrt2}-1}\right)
~~~

from (1) and $t\ge L$ does not settle the question for any finite $L$.

## A closed semicircle under modular transformations

The [theta identity (3)](a-theta-series-from-square-numbers-of-rows-in-one-prime-cycle.md#finite-coefficients) immediately gives the infinite case. For finite $t$ it gives

~~~math
    T_L(s)=t^{-1/4}V(u+i t s)+O_L(s^{1/4}),\qquad
             V(z)=(\Im z)^{1/4}|\theta(z)|.
~~~

We use the [Jacobi transformations](https://dlmf.nist.gov/20.7.viii), equations (20.7.26)–(20.7.33) at zero argument. Under the modular generators $z\mapsto-1/z$ and $z\mapsto z+1$, the three functions of this form from the theta constants $`\theta_2,\theta_3,\theta_4`$ are permuted, with $`\theta=\theta_3`$. Inversion exchanges 2 and 4, translation exchanges 3 and 4. Thus $V$ is invariant under $\Gamma(2)$. Indeed these permutations are the action on the three points of the projective line modulo two, labelling $0,1,\infty$ by $4,3,2$ respectively.

Choose $\lambda=a+cu>1$ with $a,c$ positive integers, $a$ odd, $c$ even, and $a^2-u^2c^2=1$. Such a choice is a power $`\lambda_0^h`$ congruent to one modulo $2t$ in $\mathbb Z[\sqrt2]$, by finiteness of the unit group in that quotient. For

~~~math
      \gamma=\begin{pmatrix}a& u^2c\\ c&a\end{pmatrix}\in\Gamma(2),
              \qquad w(z)=\frac{z-u}{z+u},
~~~

one has $w(\gamma z)=\lambda^{-2}w(z)$. The upper semicircle $`|z|=u`$ maps to the positive imaginary axis, so its quotient by this transformation is a closed geodesic. Also

~~~math
                 w(u+i t s)=i s/(2\sqrt2)+O(s^2).                  \tag{3}
~~~

Apply an inverse power of $\gamma$ to scale the modulus of (3) into $[1,\lambda^2]$. Every limit point in this coordinate is on the positive imaginary axis in a compact subinterval. Thus the limsup of $`T_L`$ is bounded by $t^{-1/4}$ times the maximum of $V$ on that semicircle.

At $`s=s_j`$ the inverse power $j!/h$ is integral for large $j$. The transformed coordinate tends to $i$, corresponding to $z=iu$. In particular,

~~~math
                    \lim_j T_L(s_j)=2^{1/8}\theta(iu).              \tag{4}
~~~

For dyadic $s$ the same point can be approached because $\ln2/(2\ln\lambda)$ is irrational. A rational relation would equate positive powers of $2$ and $\lambda$, impossible by taking norms in $\mathbb Q(\sqrt2)$. By density of irrational rotations one can choose increasing $j$ with $(j+3/2)\ln2$ tending to zero modulo $2\ln\lambda$. Equation (3) then tends to $i$ after multiplication by suitable powers of $\lambda^2$.

Even the dyadic subsequence can be chosen independently of $t$. For each $m$ choose $j$ larger than its predecessor with $(j+3/2)\ln2$ within $1/m$ of a multiple of $`2m!\ln\lambda_0`$. Irrationality gives such a $j$, and eventually $h$ divides $m!$ for every fixed $t$.

## The maximum and the next scale

For $z=x+iy$ on the semicircle, every integral modular transform with bottom row $(c,d)$ has height at most $u$. In fact

~~~math
       |cz+d|^4-\frac{(c^2u^2-d^2)^2 y^2}{u^2}
           =\left((c^2u^2+d^2)x/u+2cdu\right)^2 .
~~~

Here $c^2u^2-d^2$ is a nonzero integer since $u^2=2t^2$ is a nonsquare integer. Thus $`y/|cz+d|^2\le u`$. Choose a transform of greatest height $Y$, which exists by discreteness of $`\{cz+d:c,d\in\mathbb Z\}`$. Translating to real part at most $1/2$ in absolute value, inversion cannot increase height, so $Y\ge\sqrt3/2$.

By the permutation law, $V(z)\le Y^{1/4}\theta(iY)$. For $`\theta_3,\theta_4`$ this follows by absolute values. For $`\theta_2`$ the absolute sum is $`\theta_2(0\mid iY)=Y^{-1/2}\theta_4(0\mid i/Y)\le\theta(iY)`$ by inversion.

The function $Y^{1/4}\theta(iY)$ is invariant under $Y\mapsto1/Y$ and increases for $Y\ge1$. To see this, differentiate twice in $\ln Y$. Each summand acquires the factor

~~~math
           v^2-\tfrac32v+\tfrac1{16},\qquad v=\pi m^2 Y,
~~~

positive for $v=0$ or $v\ge\pi$. The first derivative vanishes at one by symmetry. Termwise differentiation holds on compact positive intervals. Since $1/u\le\sqrt3/2\le Y\le u$, the maximum is attained at $z=iu$. This proves (1) together with the dyadic subsequence.

For the next dyadic scale along the same subsequence, apply the **same** inverse power of $\gamma$. The coordinate now tends to $i/2$, corresponding to $z=u(3+4i)/5$. Thus the next value tends to at most

~~~math
                2^{1/8}(4/5)^{1/4}\theta(4iu/5).
~~~

Since $t\ge2$, we have $4\pi u/5>7$, so $`\theta(4iu/5)\le 1+2/(e^7-1)<1.002`$. Also $`(4/5)^{1/4}<0.946`$. The difference from the value in (1) exceeds $2^{1/8}(1-0.946\cdot1.002)>1/20$. This proves (2).
