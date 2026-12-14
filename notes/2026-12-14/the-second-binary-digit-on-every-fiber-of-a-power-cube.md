# The second binary digit on every fiber of a power cube

Let $A$ be an integer $d\times n$ matrix and $B=A\bmod2$. Assume $B$ has rank $d$. Given $p\in\mathbb F_2^d$, choose $X$ uniformly among binary words with $BX=p$. Identify $p$ with its coordinatewise zero-one lift and put $Z=(AX-p)/2\bmod2$. Its support counts the distinct lifts of that particular $p$ in the marked binary cube modulo four.

If the columns of $B$ contain $L\ge2$ disjoint bases, then for every $p$,

```math
        |\mathop{\mathrm{supp}}Z|\ \ge
                     \left(\frac{2}{1+2^{2-L}}\right)^d .             \tag{1}
```

The collision entropy of $Z$ has the same lower bound after taking logarithms. In particular six consecutive basis blocks produce at least $(32/17)^d$ distinct high digits above every low digit. The hypotheses apply to consecutive powers of every degree-$`d`$ algebraic unit in its integral power basis, since multiplication by a unit preserves that basis property. They also apply to more general lists of marked integer columns.

## The alternating form of one character

Write $K=\ker B$. Choose a binary word $x_0$ over $p$, so that $X=x_0\oplus u$ for uniform $u\in K$, with coordinatewise addition modulo two. For $\lambda\in\mathbb F_2^d$ the phase $Q(u)=\lambda\cdot Z$ has alternating polar form

```math
      Q(u+v)-Q(u)-Q(v)+Q(0)
                =\sum_j (\lambda\cdot B_j)u_jv_j .                   \tag{2}
```

In one coordinate the second difference of the integer bit $x_{0,j}\oplus u_j$ is zero unless $u_j=v_j=1$, in which case it is $\pm2$. Taking the half and reducing modulo two gives (2). The diagonal vanishes because $Bu=0$.

Put $`W=\mathop{\mathrm{supp}}(B^\top\lambda)`$, $w=|W|$, and let $U$ be the projection of $K$ on those coordinates. In $\mathbb F_2^W$, $U^\perp$ consists exactly of the restrictions of row-space vectors of $B$ supported on $W$. Hence

```math
    h=\dim U^\perp=d-\mathop{\mathrm{rank}}B_{W^c},\qquad
    r_\lambda=w-2h+\mathop{\mathrm{rank}}
              (\langle\,,\,\rangle|_{U^\perp}).                     \tag{3}
```

Indeed $r_\lambda$ is the rank of the dot product restricted to $U$. Its radical is $U\cap U^\perp$, also the radical of the dot product on $U^\perp$, proving the second formula. Every one of the $L$ bases has at least $h$ sites in $W$. Thus $r_\lambda\ge (1-2/L)w$.

For uniform $u\in K$ the squared bias of $(-1)^{Q(u)}$ is either zero or $2^{-r_\lambda}$. To see this, square the mean and change the second variable to $u+v$. Averaging in $u$ annihilates all $v$ outside the radical of (2). On the radical $Q(v)-Q(0)$ is linear, so its character sum is either zero or the radical's size. This proves the assertion, including affine phases and arbitrary lifts $A$.

## Summing all directions

Let $w_i(\lambda)$ count the sites of $W$ in the $`i`$th basis, so $\sum_i w_i\le w$. Parseval and the squared-bias estimate imply

```math
 \sum_z\Pr(Z=z)^2\le
    2^{-d}\sum_\lambda 2^{-r_\lambda}
    \le 2^{-d}(1+2^{2-L})^d .
```

For the last inequality apply Hölder with exponent $L$ to the $L$ factors $2^{-(1-2/L)w_i(\lambda)}$. On each one basis the evaluation vector runs bijectively over $\mathbb F_2^d$ as $\lambda$ varies. Its sum after raising that factor to the $`L`$th power is $(1+2^{2-L})^d$. Cauchy–Schwarz now gives (1).

The ordinary bias estimate similarly yields full support above every $p$ if $(1+2^{1-L/2})^d<2$. Indeed the sum of absolute biases over nonzero $\lambda$ is at most $(1+2^{1-L/2})^d-1<1$, and Fourier inversion gives positive probability at every $z$. For an individual matrix the sharper finite sufficient test is $\sum_{\lambda\ne0}2^{-r_\lambda/2}<1$ using the ranks in (3).

The calculation gives a uniform gain at one specified binary digit. Extending it through a number of digits proportional to $d$ within a quadratic width would require control of the higher congruence fibers. The bound (1) is also valid for a finite-order integral matrix whose consecutive columns form bases, so by itself it does not characterize native exponential growth. [The first-extra-equality condition at growing depth](../2026-12-13/the-first-extra-binary-equality-modulo-an-integer.md#bounds-at-every-modulus)
