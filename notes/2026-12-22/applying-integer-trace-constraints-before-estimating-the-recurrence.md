# Applying integer trace constraints before estimating the recurrence

## A bound without logarithms

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit with conjugates $`z_i`$, arguments $`\theta_i`$ in turns, and $H=\ln M(P)$. On the circle with normalized Lebesgue measure, put

~~~math
 F(x)=\#\{i:\theta_i\le x\}-dx,\qquad
 D_2=\left\|F-\int_0^1 F\right\|_2,\qquad
 B_2=\left\|\ln|P(e^{2\pi\mathrm i x})|-H\right\|_2 ,
~~~

where $d=\deg P$ and the arguments are taken in $[0,1)$.

**Theorem.** For sufficiently small $H$, with an absolute constant,

~~~math
                      \boxed{\min(D_2,B_2)\gg H^{-1/2}.}             \tag{1}
~~~

Consequently $`H\gg D_2^{-2}`$ for all nontorsion algebraic units, since $`D_2\ge1/\sqrt{12}`$ by [the displacement identity (3)](forcing-mean-square-displacement-of-the-actual-angles.md#transport-to-the-empirical-angles). The theorem removes all iterated logarithms from [the integer trace estimate](integer-traces-and-displacement-of-the-angles.md#two-mean-square-bounds). The number of conjugates carrying the expansion can grow arbitrarily. An upper bound for either discrepancy that would force a uniform gap remains open.

The main step is a pointwise inequality for integer traces on every finite cyclic group. It lets us charge a linear term at a multiple of an index to a quadratic term at that index. The recurrence for a finite Blaschke product controls all the resulting multiples at once.

## An integer trace inequality

Let $`\lambda_d`$ be arbitrary integers and put

~~~math
            A(m)=\sum_{d\mid m}d\lambda_d,\qquad f_m=A(m)/m .
~~~

Then at every positive integer $m$,

~~~math
                \boxed{\displaystyle
        |f_m|\le\sum_{a\mid m}\frac{\varphi(a)}{a^2}|f_{m/a}|^2 .} \tag{2}
~~~

Indeed the function $j\mapsto A(\gcd(j,m))$ on $\mathbb Z/m\mathbb Z$ has integer Fourier coefficients with the normalized counting measure convention. It is a sum with integer weights $`\lambda_d`$ of the functions

~~~math
       d\mathbf1_{d\mid j}=\sum_{b=0}^{d-1} e^{2\pi\mathrm i bj/d}
                                     \qquad(d\mid m).
~~~

At $j=0$ its value is $A(m)$. This is the sum of its integer Fourier coefficients, whose absolute value is at most the sum of their squares. By Parseval,

~~~math
       |A(m)|\le \frac1m\sum_{j=0}^{m-1}|A(\gcd(j,m))|^2
                =\frac1m\sum_{a\mid m}\varphi(a)|A(m/a)|^2 .
~~~

Divide by $m$ to get (2).

## The recurrence on multiples of an index

Take $`t_n=\sum_i z_i^n`$. Take $`v_n`$ to be the sum of the $`n`$th powers after moving every conjugate to the unit circle along its ray, or after replacing just the expanding conjugates $z$ by $1/\bar z$. Write

~~~math
     y_n=v_n/n,\qquad R_n=(t_n-v_n)/n,\qquad Y=\|y\|_2 .
~~~

By [the two trace identities and the integral Euler factorization](integer-traces-and-displacement-of-the-angles.md#the-two-trace-sequences), $Y$ equals $`\sqrt{2}\pi D_2`$ or $`\sqrt{2} B_2`$, respectively, and

~~~math
             f_n=\frac{t_n}n=y_n+R_n=\sum_{a\mid n}\lambda_{n/a}/a
~~~

for integers $`\lambda_d`$. The [Blaschke product recurrence and the Fejér estimate](integer-traces-and-displacement-of-the-angles.md#no-large-jump-in-the-error-sequence) give, for both choices,

~~~math
 R_m=-b_m-\sum_{j+k=m}\frac{k}{m}b_j R_k+\epsilon_m,\qquad
             \|b\|_2\ll\sqrt H,\qquad |\epsilon_m|\ll H.            \tag{3}
~~~

Here $j,k$ are positive. For the second choice $`\epsilon_m=0`$. For the first it is the sum of $`-\rho_m`$ and $`-\sum_{j+k=m}(k/m)b_j\rho_k`$ in the notation there. In both cases $R$ is unbounded.

We claim that for every positive integer $q$ and prefix length $N$,

~~~math
       \sum_{a\le N/q}\frac{|R_{aq}-\epsilon_{aq}|}{a}
                 \ll\sqrt H\left(1+\|R_{\le N}\|_2\right).          \tag{4}
~~~

The linear term $b$ in (3) costs at most $`\|b\|_2(\sum_{a\ge1}a^{-2})^{1/2}`$. For the other term drop $k/m\le1$. It remains to bound

~~~math
          \sum_{\substack{j,k\ge1,\ j+k\le N\\q\mid j+k}}
                      \frac q{j+k}|b_j R_k| .
~~~

Split $j,k$ into complementary residue classes modulo $q$, using representatives $r,s$ in $`\{1,\ldots,q\}`$ with $q\mid r+s$. Write $j=r+uq$, $k=s+vq$. Now $q/(j+k)\le1/(1+u+v)$ for nonnegative $u,v$. This last matrix is bounded on $\ell^2$ with an absolute constant. Indeed for $`w_v=(1+v)^{-1/2}`$ one has

~~~math
              \sum_{v\ge0}\frac{w_v}{1+u+v}\ll w_u
~~~

by splitting at $v=u$. By symmetry the same bound holds for columns. Cauchy–Schwarz with the factors $`\sqrt{w_v/w_u}`$ and $`\sqrt{w_u/w_v}`$ gives the claimed norm estimate. Hence each class pair costs at most an absolute constant times the product of the two corresponding sequence norms up to $N$. The residue pairing is a bijection, so Cauchy–Schwarz over classes gives $`O(\|b\|_2\|R_{\le N}\|_2)`$. This proves (4).

The pointwise bound on $`\epsilon_m`$ suffices even when $N$ is arbitrarily large. For $a\le1/H$ its contribution to the weighted sum is $O(H(1+\ln(1/H)))=O(\sqrt H)$. For $a>1/H$ estimate the original sequence directly, using

~~~math
        \sum_{1/H\lt a\le N/q}\frac{|R_{aq}|}a
             \le \|R_{\le N}\|_2
                  \left(\sum_{a>1/H}a^{-2}\right)^{1/2}
             \ll \sqrt H\,\|R_{\le N}\|_2 .
~~~

Together with (4), this gives for either sequence

~~~math
      \sup_{q\ge1}\sum_{a\le N/q}\frac{|R_{aq}|}a
                   \ll\sqrt H\left(1+\|R_{\le N}\|_2\right).          \tag{5}
~~~

## Absorption on the first large prefix

Fix a sufficiently small absolute $c>0$. Set $r=c/\sqrt H$ and take the first $N$ with $`\|R_{\le N}\|_2\ge r`$. This exists by unboundedness. Below all sequence norms are on that prefix except $Y$. By (3) and Cauchy–Schwarz, $`|R_N|\ll\sqrt H(1+r)+H`$, so $`r\le\|R\|_2\le2r`$ for sufficiently small $H$ depending on $c$.

By (2) and (5),

~~~math
 \begin{aligned}
       \sum_{m\le N}|f_m R_m|
           &\le\sum_{q\le N}|f_q|^2
                     \sum_{a\le N/q}\frac{|R_{aq}|}a

           \\ &\ll \sqrt H(1+\|R\|_2)\|f\|_2^2\ll c\|f\|_2^2 .
 \end{aligned}                                                      \tag{6}
~~~

Here we used $\varphi(a)\le a$. Thus $`\|f\|_2^2\le Y\|f\|_2+C c\|f\|_2^2`$ by $f=y+R$. Taking $c$ small gives $`\|f\|_2\le 2Y`$, whence $`r\le\|R\|_2\le3Y`$. This proves (1) for both choices of $`v_n`$.
