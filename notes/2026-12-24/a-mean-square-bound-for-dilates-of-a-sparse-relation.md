# A mean square bound for dilates of a sparse relation

## The bound for the whole interval

Let $\alpha$ be a nontorsion algebraic unit and $h$ the absolute logarithmic Weil height. Fix $C>0$. For $k\ge2$ let

~~~math
              F(X)=\sum_{a\in A} c_a X^a,\quad
              A\subseteq\{0,\ldots,M\},\quad |A|=k,\qquad
              M h(\alpha)\le C/k.
~~~

For each embedding $\sigma$ of $\mathbb Q(\alpha)$ in $\mathbb C$ put $`z_\sigma=\sigma\alpha`$ and let $`\mathbb E_\sigma`$ be the uniform average. For every real $P\ge k$ we have

~~~math
  \boxed{\displaystyle
      \sum_{1\le n\le 2P}\mathbb E_\sigma
        \frac{|F(z_\sigma^n)|^2}{\max(1,|z_\sigma|)^{2Mn}}
         \ll_C P\left(\sum_a|c_a|^2
             +\frac{\ln^2(2k)}{\sqrt k}\Big(\sum_a|c_a|\Big)^2\right).}
                                                                      \tag{1}
~~~

In particular for $`|c_a|\le C`$ this is $`O_C(P k^{3/2}\ln^2(2k))`$, hence $`O_C(P k^{2-\delta})`$ for every fixed $`\delta<1/2`$ with a constant also depending on $\delta$. One can use $P\asymp k\ln(2k)$ as $k$ tends to infinity. The estimate holds with arbitrary complex coefficients and does not need the condition $F(\alpha)=0$.

## Angular concentration for a single difference

Take $a,b\in A$ with $a>b$. Write $\beta=\alpha^{a-b}$, with distinct conjugates $`z_i`$ for $1\le i\le d$. Thus $\beta$ is a nontorsion unit of height $`h_\beta\le C/k`$, and

~~~math
             \frac1d\sum_i \ln^+|z_i|=h_\beta,\qquad
             \frac1d\sum_i \big|\ln|z_i|\big|=2h_\beta .
~~~

We will use

~~~math
                         1/d\ll_C \ln^3(2k)/k .                        \tag{2}
~~~

Indeed for $d\ge k$ this is immediate. Otherwise the [one-variable measure bound](../2026-12-22/a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md) gives $`d h_\beta\gg 1/\ln^3(3d)`$, proving (2). This applies even when powering $\alpha$ has reduced the degree.

Write $`z_i=|z_i|e(x_i)`$ with $e(x)=\exp(2\pi\mathrm i x)$ and put

~~~math
                \gamma_i=\frac{z_i}{\max(1,|z_i|)^2}
                         =\exp(-|\ln|z_i||)\,e(x_i).
~~~

These points in the closed unit disk satisfy

~~~math
            \frac{|z_i-z_j|}{\max(1,|z_i|)\max(1,|z_j|)}
                      \le |1-\gamma_i\overline{\gamma_j}|.
~~~

When the radii lie on opposite sides of one, equality holds. On the same side the left side equals $`|\gamma_i-\gamma_j|`$, and the difference of the squared right and left sides is $`(1-|\gamma_i|^2)(1-|\gamma_j|^2)\ge0`$.

For $`0<r<1`$ put $`u_m=d^{-1}\sum_i\gamma_i^m`$. The logarithm series gives

~~~math
   \begin{aligned}
       \sum_{m\ge1}\frac{r^m}{m}|u_m|^2
         &=-\frac1{d^2}\sum_{i,j}\ln|1-r\gamma_i\overline{\gamma_j}|
         \\ &\le 2 h_\beta +\frac{\ln(1/(1-r))}{d}
                                         +\tfrac12\ln(1/r).
   \end{aligned}                                                       \tag{3}
~~~

The diagonal costs at most the middle term. For $i\ne j$ use $`|1-rw|^2\ge r|1-w|^2`$ for $`|w|\le1`$ and the previous inequality. The product of $`|z_i-z_j|`$ over ordered distinct pairs is the absolute discriminant of a monic integral minimal polynomial, hence is at least one. This leaves the two height contributions and the last term.

Take $r=\exp(-1/k)$ and $H=\lfloor\sqrt k\rfloor$. By (2), (3) and Cauchy–Schwarz,

~~~math
     \sum_{m=1}^H |u_m|
          \le\left(\sum_{m=1}^H m r^{-m}\right)^{1/2}
             \left(\sum_{m\ge1}\frac{r^m}{m}|u_m|^2\right)^{1/2}
          \ll_C H\,\frac{\ln^2(2k)}{\sqrt k}.
~~~

For the circle averages $`v_m=d^{-1}\sum_i e(m x_i)`$ we have $`|v_m-u_m|\le 2m h_\beta`$, since $1-e^{-y}\le y$ for nonnegative $y$. Thus the sum of $`|v_m|`$ through $H$ satisfies the same bound. Use the Fejér kernel

~~~math
        K_H(x)=\frac1H\left|\sum_{j=0}^{H-1}e(jx)\right|^2
             =1+2\Re\sum_{m=1}^{H-1}(1-m/H)e(mx).
~~~

On $`\|x\|_{\mathbb R/\mathbb Z}\le1/(2H)`$ we have $`K_H(x)\ge4H/\pi^2`$ by the sine formula. The bound for the $`v_m`$ now gives

~~~math
       \frac1d\#\{i:\|x_i\|_{\mathbb R/\mathbb Z}\le1/(2H)\}
                        \ll_C\frac{\ln^2(2k)}{\sqrt k}.               \tag{4}
~~~

## Restoring the radial weights

Expand the square in (1). Each diagonal sum before multiplying by $`|c_a|^2`$ is at most $2P$. For $a>b$ and each embedding the sum belonging to the pair before multiplication by $`c_a\overline{c_b}`$ is

~~~math
         \sum_{1\le n\le2P}\rho_\sigma^n e(n x_i),
               \qquad \rho_\sigma=
           \frac{|z_\sigma|^{a+b}}{\max(1,|z_\sigma|)^{2M}}\le1 ,
               \qquad z_i=z_\sigma^{a-b}.
~~~

The weights are nonnegative and decreasing. By Abel summation the modulus is bounded by the largest modulus of an unweighted initial sum, thus by $`\min(2P,1/(2\|x_i\|_{\mathbb R/\mathbb Z}))`$ with the second term infinite at zero. All $`z_i`$ occur equally often under $`\mathbb E_\sigma`$ by field extension. Use $2P$ on the arc in (4) and $H$ outside it. The average modulus is at most

~~~math
                    O_C\left(P\frac{\ln^2(2k)}{\sqrt k}+H\right)
                       \ll_C P\frac{\ln^2(2k)}{\sqrt k}
~~~

since $P\ge k$. Conjugation gives the reversed pair as well. Summing with the absolute coefficient weights proves (1).

## Coefficient concentration at a relation

Under the assumptions of (1) suppose also $F(\alpha)=0$ and the coefficients are rational, or more generally that $`F(z_\sigma)=0`$ for every embedding. Write $`\|F\|_1=\sum_a|c_a|`$. Then

~~~math
   \boxed{\displaystyle
         \max_{a\in A}|c_a|\ll_C
                 \frac{\ln^2(2k)}{\sqrt k}\|F\|_1,\qquad
         \sum_{1\le n\le2P}\mathbb E_\sigma
             \frac{|F(z_\sigma^n)|^2}{\max(1,|z_\sigma|)^{2Mn}}
                  \ll_C P\frac{\ln^2(2k)}{\sqrt k}\|F\|_1^2 .}         \tag{5}
~~~

For each $a$ take the column $`w_a(\sigma)=z_\sigma^a/\max(1,|z_\sigma|)^M`$ and use the inner product given by the uniform average. For $a>b$ the entry $`\mathbb E_\sigma w_a\overline{w_b}`$ equals $`\mathbb E_\sigma \rho_\sigma e(x_i)`$ in the notation above. Its difference from $`v_1`$ in modulus is bounded by

~~~math
          \mathbb E_\sigma(1-\rho_\sigma)
           \le 2M\mathbb E_\sigma\big|\ln|z_\sigma|\big|
           =4M h(\alpha)\le 4C/k .
~~~

By the $m=1$ term of (3) with $r=\exp(-1/k)$ and (2), we have $`|u_1|\ll_C\ln^2(2k)/\sqrt k`$. Since $`|v_1-u_1|\le2 h_\beta`$, each off-diagonal entry has the same bound. Each diagonal entry is at least $1-4C/k$ by the same radial estimate. For $k\ge 8C$ take the inner product of $`\sum_a c_a w_a=0`$ with each column to obtain the first bound of (5). Smaller $k$ are covered by the trivial bound $`\max_a|c_a|\le\|F\|_1`$ after increasing the constant. Finally $`\sum_a|c_a|^2\le\max_a|c_a|\|F\|_1`$, so (1) proves the second assertion.
