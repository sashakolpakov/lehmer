# Local orbits at the row collision transition

At the [row collision transition](the-circle-of-zeros-of-the-row-collision-polynomial.md#a-finite-experiment) there is a restriction on the individual phases inside a row. Under the Fourier weight defining the polynomial, almost every row either aligns at zero or has short windows with joint Haar statistics. The same partition works for many tests. We give a finite exponential moment bound including the error terms.

## The two types of rows

Let $N=qL\le n$, let $p$ be an $n$-bit prime and take $x$ of order at least $n$ modulo $p$. Use the notation

~~~math
   e_p(y)=\exp(2\pi\mathrm i y/p),\qquad
   z_{a,j}=e_p(\xi x^{a+jq}),\qquad 0\le a\lt q,\quad 0\le j\lt L ,
~~~

where $\xi$ is a frequency modulo $p$. Set

~~~math
 \begin{aligned}
   S_a&=\frac14\sum_{j\lt L}|1-z_{a,j}|^2,\qquad
   u_a=\prod_{j\lt L}\frac{1+\Re z_{a,j}}2,\qquad
   A=A(\xi)=\{a:S_a\le1\},
   \\ Z(t)&=\mathbb E_\xi\prod_{a\lt q}(1+t u_a),\qquad
   \nu_t(\xi)=\frac{\prod_{a\lt q}(1+t u_a)}{pZ(t)} .
 \end{aligned}
~~~

The expectation in $Z$ is uniform. By [Fourier inversion (6)](the-circle-of-zeros-of-the-row-collision-polynomial.md#the-shift-that-fixes-the-center) this is the original collision polynomial. Call $A$ the active rows.

For the asymptotic theorem take the long lifts used [at the critical point](the-circle-of-zeros-of-the-row-collision-polynomial.md#a-bound-at-the-critical-point). Thus $x$ is a reduction of a nontorsion algebraic unit $\alpha$ of degree $d$ and log Mahler measure $H\to0$, with

~~~math
             N\sim n,\qquad d\ln(6n)=o(nH),\qquad
             LH\to\ln R,\quad R>1\ \text{fixed}.                    \tag{1}
~~~

We require no divisibility of $q$. Let $t$ range over a sufficiently small fixed neighborhood of $R-1$ in the positive reals. With probability tending to one under $`\nu_t`$,

~~~math
       \frac1q\left(\sum_{a\in A}S_a+
                  \#\{a\notin A:S_a<\delta L\}\right)=o(1)            \tag{2}
~~~

for a constant $\delta>0$ depending only on $R$. In particular on all but $o(q)$ rows the full product $`u_a`$ is either $1-o(1)$ or at most $e^{-\delta L}$.

Choose any $r\to\infty$, $w\ge0$ integral with $r+w=o(L)$. For an integer vector $`c=(c_0,\ldots,c_w)`$ and $0\le j\le L-r-w$ put

~~~math
         U_{a,j}(c)=\frac1r\sum_{k=0}^{r-1}
                          \prod_{b=0}^{w}z_{a,j+k+b}^{c_b}.
~~~

For a constant $\kappa>0$ depending only on $R$ we have, with probability tending to one,

~~~math
 \boxed{\displaystyle
      \sup_{0<\|c\|_1\le\kappa\sqrt L}
      \frac1{qL}\sum_{a\lt q}\sum_{j=0}^{L-r-w}
            |U_{a,j}(c)-\mathbf1_A(a)|^2=o(1).}                      \tag{3}
~~~

For every fixed positive tolerance in (2) or (3), the failure probability is $\exp(-\Omega(q))$. The assertions are uniform in $t$ in the indicated neighborhood.

One can also take the supremum in (3) simultaneously over **all** subsets $E\subseteq[0,r)$ of size at least $`r_0`$ for any $`r_0\to\infty`$ with $`r_0\le r`$, replacing the average over $k$ by the average over $E$. A common choice of $E$ may depend on the frequency.

Here is the joint Haar consequence. Fix $k$ and take any distinct offsets $`b_1,\ldots,b_k`$ in $[0,w]$. Outside $o(qL)$ pairs $(a,j)$ the empirical measure

~~~math
       \frac1r\sum_{h=0}^{r-1}
          \delta_{(z_{a,j+h+b_1},\ldots,z_{a,j+h+b_k})}
~~~

is close in the weak topology to the point mass at $(1,\ldots,1)$ if $a\in A$ and to product Haar measure on the $k$ circles otherwise. Indeed (3) tests each nonconstant Fourier monomial. Use a fixed finite number of these tests for any fixed weak tolerance, by trigonometric approximation and compactness, then decrease the tolerance slowly. Equivalently all but $o(q)$ rows satisfy the conclusion outside $o(L)$ starting points each. The offsets may be chosen after seeing the frequency, with one choice common to the rows. The exceptional pairs may depend on that choice. The normalization is by $qL$, so the assertion about a type of row gives relative control when that type has positive density.

## A finite exponential moment

For this estimate only, $H$ can be any positive number with $\ell=LH$ close enough to $\ln R$. Define

~~~math
  \psi=\ln\mathbb E_\xi\exp\left(H\sum_{i\lt N}\Re e_p(\xi x^i)\right),
  \qquad B=-\ln\mathbb E_\xi\prod_{a\lt q}u_a,\qquad \tau=\ln(1+t).
~~~

The parameters $r,w$ may be arbitrary with $r\ge1$, $w\ge0$, $r+w\le L$. Suppose $`0<\|c\|_1\le\kappa\sqrt L`$ and

~~~math
                  D=\sum_{b=0}^{w}c_b x^{qb}\ne0\bmod p .
~~~

Use the unnormalized loss

~~~math
 J_c=\sum_{a\in A}S_a+
         \#\{a\notin A:S_a<\delta L\}
       +\frac1L\sum_{a\lt q}\sum_{j=0}^{L-r-w}
                   |U_{a,j}(c)-\mathbf1_A(a)|^2 .
~~~

There are constants $\gamma,\delta,\kappa,C>0$ depending only on $R$ such that for all sufficiently large $L$ and $\ell,\tau$ sufficiently close to $\ln R$,

~~~math
 \boxed{\begin{aligned}
 &\ln\mathbb E_{\nu_t}\exp\left(
       \gamma J_c+(\ell-\tau)_+|A|+(\tau-\ell)_+(q-|A|)\right)
 \\ &\hspace{15mm}\le \psi+(B-q\ell)_+
              +Cq\left(\frac1r+\frac{r+w}{L}\right).
 \end{aligned}}                                                       \tag{4}
~~~

### Averaging at a nonzero multiplier

Extend the phases using all nonnegative indices. For any nonzero multiplier $D$ write

~~~math
     W_{D,a}=\sum_{j=0}^{L-1}
       \left|\frac1r\sum_{k\lt r} e_p(D\xi x^{a+(j+k)q})\right|^2,
           \qquad W_D=\sum_{a\lt q}W_{D,a}.
~~~

The full range of starting positions, including those extending past the rectangle, gives

~~~math
                    \ln\mathbb E_\xi e^{H W_D}
                             \le\psi+q\ell/r.                        \tag{5}
~~~

Indeed the diagonal in $`W_D`$ contributes $N/r$. The remaining part is the sum over ordered pairs $k\ne k'$ with weight $1/r^2$ of

~~~math
                  \sum_{i\lt N}\Re e_p\big(
                      D(x^{kq}-x^{k'q})\xi x^i\big).
~~~

Each multiplier is nonzero by the order hypothesis. Its exponential average at $H$ is exactly $e^\psi$ by permutation of $\xi$. Jensen with the unused weight $1/r$ placed at zero proves (5), as $\psi\ge0$. By convexity the same bound holds if $`W_D`$ in the exponent is replaced by $`(1-\rho)W_1+\rho W_D`$ for $0\le\rho\le1$.

### The pointwise cost inside one row

For the specified $D$ and for starts through $L-r-w$ the inner average in $`W_{D,a}`$ equals $`U_{a,j}(c)`$. Telescoping products of unit complex numbers, then using Cauchy–Schwarz with weights $`|c_b|`$, gives

~~~math
       \sum_{j=0}^{L-r-w}\frac1r\sum_{k\lt r}
            \left|1-\prod_b z_{a,j+k+b}^{c_b}\right|^2
                        \le 4\|c\|_1^2 S_a .                        \tag{6}
~~~

This bounds the sum of $`|1-U_{a,j}(c)|^2`$ on the same starts. It also bounds the sum of $`1-|U_{a,j}(c)|^2`$ since the mean minimizes squared distance. In particular

~~~math
  W_{D,a}\ge L-r-w-4\|c\|_1^2 S_a,\qquad
  W_{1,a}\ge L-r-4S_a .
~~~

Write $`P_a=\ln(1+t u_a)`$. Since $`u_a\le e^{-S_a}`$, there is a fixed $b>0$ with

~~~math
                P_a\le\tau-b\min(S_a,1).
~~~

For instance use the minimum of $te^{-1}/(1+te^{-1})$ in the prescribed compact range of $t$. Shrink the neighborhoods so $`|\ell-\tau|\le b/8`$. Choose $\rho>0$ small and then $\delta>0$ small enough that $\ell(1-\rho)(1-4\delta)\ge\ell-b/4$ throughout the range. Set $`V_a=(1-\rho)W_{1,a}+\rho W_{D,a}`$.

On active rows, choosing $\kappa$ small enough and $L$ large gives

~~~math
           P_a-HV_a\le\tau-\ell-\tfrac b2 S_a+
                                        C(r+w)/L .
~~~

Indeed the coefficient of $`S_a`$ lost in the two lower estimates for $`HV_a`$ is at most $4\ell(1/L+\kappa^2)$. By (6), decreasing the constant in the saving pays for the active part of the last term in $`J_c`$ as well.

On $`1<S_a<\delta L`$, the estimate for $`W_{1,a}`$ alone gives

~~~math
         P_a-HV_a\le-b/2+C r/L-\rho H W_{D,a}.
~~~

On $`S_a\ge\delta L`$ we have $`P_a-HV_a\le t e^{-\delta L}-\rho H W_{D,a}`$. In both cases the term involving $`W_{D,a}`$ pays for the corresponding part of $`J_c`$. Thus for some fixed $\gamma>0$,

~~~math
          \sum_{a\lt q}P_a+\gamma J_c
             \le (\tau-\ell)|A|+H\sum_{a\lt q}V_a+Cq(r+w)/L .
~~~

Adding the two remaining terms on the left of (4) replaces $`(\tau-\ell)|A|`$ on the right by $`q(\tau-\ell)_+`$. Apply (5) and divide by $Z(t)$. Since every row subproduct has expectation at least $e^{-B}$, we have $`\ln Z(t)\ge(q\tau-B)_+`$. This proves (4).

For the variant using $E$, replace the averages over $k$ in $`W_{D,a}`$ and (6) by averages over $E$ throughout, including for $D=1$. Only the diagonal cost changes, replacing $1/r$ in (4) by $`1/|E|`$. The boundary allowance $(r+w)/L$ stays the same.

## Verifying the error for the long lifts

Under (1) we have

~~~math
               \psi=o(q),\qquad B\le NH+d\ln(6n)=q\ell+o(q).
~~~

The second estimate follows from the [embedding count](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget) and Cauchy–Schwarz. For the first, replace the uniform frequency by a Haar character of $\mathbb Z[\alpha]$ evaluated on the same powers. The logarithm of the resulting exponential average is at most $`N\mathcal P_\alpha(H)=o(NH)`$ by the [critical pressure theorem (1)](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement).

To pass back to the prime, expand the exponential of the sum of cosines into characters. Every word with at most $n$ signed terms gives the same zero test in the two groups. In fact a nonzero algebraic value has absolute norm at most $`n^d e^{NH}<p`$ by (1). The entire omitted tail is bounded by $`\sum_{k>n}(NH)^k/k!=o(1)`$ since $NH=o(n)$. This proves the first estimate, since both averages are at least one.

Every nonzero $c$ in (3) gives a nonzero $D$. Group the conjugates of $\alpha$ by equality modulo roots of unity. If the number of classes is $`d_0`$, the [class product identity (2)](../2026-12-19/short-multiplicative-relations-and-injective-binary-readings-between-minimizers.md#orbit-counting-and-small-dimensional-subsets) gives a unit of degree $`d_0`$ with log measure $H$. Hence $`d_0\to\infty`$ and $`L\ll 1/H\ll(\ln(3d_0))^3`$ by the [degree bound](the-next-term-in-the-prime-cycle-growth-bound.md#the-bound-at-every-prime). Conjugates from different classes remain distinct under powering, so $`\deg(\alpha^q)\ge d_0>L`$ eventually. This rules out the relation at $\alpha^q$, and the preceding norm argument rules it out modulo $p$.

Finally there are at most $\exp(O(\sqrt L\ln(2L)))$ vectors in (3), by recording the signed occurrences separately. Even after multiplying by $2^r$ choices of $E$, this is $\exp(o(q))$ since $q\gg d\ln(6n)$ and $`d\ge d_0`$. Apply (4), Markov's inequality and a union bound to obtain the stated exponential estimates.

## What the jump would require

Let $b(t)=t Z'(t)/(qZ(t))$. Differentiation gives

~~~math
      b(t)=\frac1q\mathbb E_{\nu_t}\sum_a\frac{t u_a}{1+t u_a}
           =\frac{t}{1+t}\,\mathbb E_{\nu_t}\frac{|A|}{q}+o(1) .     \tag{7}
~~~

For the last step use $`1-u_a\le S_a`$ on active rows and (2) on the others. For $R=2$ on the inputs of the [conditional jump (10)](the-circle-of-zeros-of-the-row-collision-polynomial.md#counting-in-a-shrinking-disk-and-a-real-test), take $`t_\pm=1\pm1/\sqrt{\ln L}`$. Then (7) gives $`|A|/q\to0`$ in probability under $`\nu_{t_-}`$ and $`|A|/q\to1`$ under $`\nu_{t_+}`$. At any intermediate choice with $b(t)=1/4$ the expected active fraction tends to $1/2$. Such a choice exists by continuity.

Thus the jump would change the local phase statistics from product Haar to alignment at zero. The estimates do not decide whether the intermediate mean comes from two types of frequencies or from two regions of a single orbit. They leave open a uniform upper bound on the jump.
