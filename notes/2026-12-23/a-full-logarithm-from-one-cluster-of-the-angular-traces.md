# A full logarithm from one cluster of the angular traces

The first crossing of the radial error forces a full logarithmic factor in the Dirichlet energy, uniformly over corrections of arbitrary degree. The argument tests one group of roots close in argument. Its squared modulus varies slowly enough that ordinary averages of divisor counts suffice.

## The estimate

Let $P$ be the minimal polynomial of a nontorsion algebraic unit of degree $d$. Write

~~~math
 H=\ln M(P),\qquad L=\max_{P(z)=0}\ln|z|,\qquad
 Y=1/H,\qquad X=\ln Y,\qquad U=H/L .
~~~

Use either $`w(z)=z/|z|`$ or $`w(z)=z/\max(1,|z|)^2`$ and put $`s_m=\sum_{P(z)=0}w(z)^m`$. Let $`u_m`$ be the power sums of any quotient of cyclotomic products, counting poles negatively. Set $`y_m=(s_m-u_m)/m`$, and let $b$ be the number of roots with $`\ln|z|>L/2`$. Thus $1\le b\le 2U$.

For sufficiently small $H$ and $U\le X^{2/3}$,

~~~math
       \boxed{\displaystyle
           \sum_{m\le3X/(2L)}m|y_m|^2
                       \gg Y^2 X\left(\frac{U}{b}\right)^2 .}           \tag{1}
~~~

This removes the loss in the [first crossing estimate (12)](simultaneous-frobenius-differences-of-the-angular-traces.md#a-nearly-full-logarithm-for-a-single-polynomial). For $U>X^{2/3}$ the [simultaneous bound (2)](simultaneous-frobenius-differences-of-the-angular-traces.md#two-finite-estimates) with $\epsilon=1/10$ already gives the full logarithm, since $\min(UX,Y^2)\ge X^{5/3}$. Hence for an absolute $C$ and **every** $U$,

~~~math
       \boxed{\displaystyle
       \sum_{m\le Y\lceil C d\ln(2d)/L\rceil}m|y_m|^2
                          \gg H^{-2}\ln(1/H).}                       \tag{2}
~~~

The constants in both estimates are absolute. A positive lower bound on $H$ independent of degree remains open.

## Short sequences and their shifts

Assume $U\le X^{2/3}$. List the $b$ roots as $`z_1,\ldots,z_b`$ and put

~~~math
          r_m=\frac{\sum_{P(z)=0} z^m-s_m}{m},\qquad
          S_m=\sum_{i=1}^b z_i^m,\qquad T=\lfloor1/L\rfloor .
~~~

By [the first crossing argument (14)–(16)](simultaneous-frobenius-differences-of-the-angular-traces.md#locating-the-first-crossing) the first $J$ such that $`|r_J|\ge1/8`$ satisfies $`0.9 X/L<J\le1.5 X/L`$. Thus $J\asymp TX$ and $T\asymp UY$. On $`I=\{J-T,\ldots,J-1\}`$ write $`v_m=S_m/J`$, also using this formula at $J$. The same radial estimates give

~~~math
          |v_J|\ge1/9,\qquad |v_m|\le |r_m|+O(Y^{-1/4})
                                      \quad(m\in I).                  \tag{3}
~~~

Let $`\lambda_i=z_i^{-1}`$. For a set of $a$ of these distinct numbers work in the space of sequences $`f(k)=\sum_i c_i\lambda_i^k`$ with the Euclidean norm on $1\le k\le T$. For all such choices, with no separation assumption, we have

~~~math
  |f(0)|^2+|f(1)|^2+|f(T+1)|^2
                  \ll \frac{a^2}T\|f\|^2,\qquad
          \|R^*R-I_a\|\ll a^2/T,\quad (Rf)(k)=f(k+1).                \tag{4}
~~~

Indeed [the endpoint estimate (18)](simultaneous-frobenius-differences-of-the-angular-traces.md#energy-just-before-the-crossing) applies to $a$ distinct ratios with moduli in $[e^{-L},1]$. Its proof uses just the modulus bounds and $TL\le1$, with an absolute change of constants also at length $T+1$. To bound $f(0)$ apply it on $0,\ldots,T$ and absorb the endpoint on the right since $a^2/T=o(1)$. To bound $f(T+1)$ apply it to $e^{-Lk} f(T+1-k)$ for $0\le k\le T$ and absorb again. These ratios are $`e^{-L}/\lambda_i`$ and the weights do not increase the other samples. The estimate for $f(1)$ follows by shifting. Finally the difference of the two squared norms in the shift is $`|f(T+1)|^2-|f(1)|^2`$.

In any orthonormal Schur basis of this space the shift is upper triangular with the selected eigenvalues on its diagonal. By (4) its inverse is bounded and $`\|R^*-R^{-1}\|\ll a^2/T`$. Since $R^{-1}$ is upper triangular too, every strictly upper triangular entry of $R$ has modulus $O(a^2/T)$. Thus its distance in operator norm from the diagonal part is $O(a^3/T)$ by the Frobenius norm.

## Choosing a cluster

Put $\Delta=X^{12}$. Join two ratios when the angular distance on the circle in radians is at most $\Delta/T$, and take connected components $C$. Write $`E_C`$ for the corresponding sequence space above. For different components,

~~~math
             |\langle f,g\rangle|
                 \ll (b^4/\Delta)\|f\|\|g\|
                  \qquad(f\in E_C,\ g\in E_{C'},\ C\ne C').          \tag{5}
~~~

To see this take unit Schur basis vectors $f,g$ from the two spaces. They satisfy $`Rf=\lambda_i f+O(b^3/T)`$ and $`Rg=\lambda_j g+O(b^3/T)`$ in norm. The estimate (4) for the whole space gives $`|\langle Rf,Rg\rangle-\langle f,g\rangle|\ll b^2/T`$. The angular gap gives $`|1-\bar\lambda_i\lambda_j|\gg\Delta/T`$. Hence the inner product is $O(b^3/\Delta)$. Expanding arbitrary vectors in the two bases costs at most a further factor $b$ by Cauchy–Schwarz.

Decompose $`v=\sum_C v^{(C)}`$ by these groups of roots. With $k=J-m$, $v^{(C)}$ belongs to $`E_C`$. Take a component of largest squared norm and write $`w_m=v_m^{(C)}`$, $`W=\sum_{m\in I}|w_m|^2`$. Then

~~~math
         W\gg T/b^2,\qquad
              \left|\sum_{m\in I}v_m\bar w_m\right|
                                      \ge (1-o(1))W .                 \tag{6}
~~~

In fact (3) and (4) give $`1/9\le\sum_C |v_J^{(C)}|\ll\sum_C |C|\sqrt{W/T}=b\sqrt{W/T}`$. The total cross term in the second estimate is $O(b^5 W/\Delta)=o(W)$ by (5).

All angles in the chosen cluster are within $b\Delta/T$ of one of them, say $\theta$. Their moduli are within $L\le1/T$ of one. The Schur estimate after (4) therefore gives $`\|R-e^{i\theta}I\|\ll b\Delta/T`$ on this space. Taking differences of squared moduli and applying Cauchy–Schwarz gives

~~~math
       \sum_{m=J-T}^{J-2}\big||w_{m+1}|^2-|w_m|^2\big|
                         \ll (b\Delta/T)W .                           \tag{7}
~~~

## Averaging the divisor counts

Let $\tau(m)$ count positive divisors and let $`\sigma_1(m)`$ be their sum. We claim

~~~math
     \sum_{m\in I}|w_m|^2\tau(m)\ll WX,\qquad
     \sum_{m\in I}|w_m|^2\,\sigma_1(m)/m\ll W.                         \tag{8}
~~~

Partition $I$ into consecutive blocks of length between $N=\lfloor T^{2/3}\rfloor$ and $2N$. On any such block $B$,

~~~math
    \sum_{m\in B}\tau(m)
       \le 2\sum_{a\le\sqrt J}(|B|/a+1)\ll |B|X,\qquad
    \sum_{m\in B}\frac{\sigma_1(m)}m
       \le \sum_{a\le J}(|B|/a+1)/a\ll |B|.
~~~

Here $N\gg\sqrt J$ and $\ln J\asymp X$. Weight each estimate by the largest squared modulus on its block. The weighted block lengths sum to at most $W$ plus $2N$ times the variation in (7), hence at most $(1+o(1))W$ since $N b\Delta/T=o(1)$. This proves (8).

## The integral test on this cluster

By [integer inversion (3)](simultaneous-frobenius-differences-of-the-angular-traces.md#the-integral-coordinates-that-remain-after-division) at $q=1$,

~~~math
          \sum_{a\mid m}\mu(a)(y_{m/a}+r_{m/a})/a\in\mathbb Z
~~~

with $\mu$ the Möbius function. For $m\in I$ we have $`|r_m|<1/8`$, and the terms from proper divisors with $a>1$ cost $O(XY^{-1/4})$ in the radial part since $`|r_{m/a}|\le2He^{mL/2}`$. Taking distance to the nearest integer and using (3) gives

~~~math
             |v_m|\le \sum_{a\mid m}|y_{m/a}|/a+O(XY^{-1/4}).
~~~

Multiply by $`|w_m|`$ and sum. By (6) the left side is at least $(1-o(1))W$ and the error is $O(XY^{-1/4}\sqrt{TW})=o(W)$. Two applications of Cauchy–Schwarz give

~~~math
 \begin{aligned}
   W^2
    &\ll \left(\sum_{k\le J} k|y_k|^2\right)
       \sum_{k\le J} k
            \left(\sum_{m\in I,\ k\mid m}|w_m|/m\right)^2
    \\ &\le \left(\sum_{k\le J} k|y_k|^2\right)
       \frac{O(1)}{J^2}\sum_{m\in I}|w_m|^2
                               \big(\sigma_1(m)+T\tau(m)\big)
    \\ &\ll \left(\sum_{k\le J} k|y_k|^2\right)\frac WJ .
 \end{aligned}
~~~

The last step uses (8) and $J\asymp TX$. Thus the energy through $J$ is at least a constant times $JW\gg XT^2/b^2$, proving (1).
