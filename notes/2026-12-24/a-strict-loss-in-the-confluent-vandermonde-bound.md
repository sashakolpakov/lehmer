# A strict loss in the confluent Vandermonde bound

## A positive distance from the trace field bound

Use $`g,t,Z,W,\rho_*,C_{\rm tr}`$ from [the unit circle estimate](the-unit-circle-at-the-finite-prime-bound.md#the-bound-for-an-ordinary-binary-word) and the **same** finite maximum $F(t)$ from [the degree correction (1)](the-degree-correction-in-the-finite-prime-bound.md#a-lower-bound-at-every-multiplier). In particular for an odd prime $p$, $`1\le n\le\lceil\log_2 p\rceil`$ and a multiplier $x$ of order at least $n$,

~~~math
     g=\frac1n\ln\left|\sum_{i=0}^{n-1}\{0,x^i\}\right|,\qquad
     t=\ln n,\quad Z=t/\ln t,\quad W=Z^{-3},\quad \rho_*=\frac{4t}{27W}.
~~~

**Theorem.** There is an absolute $`\delta_0>0`$ such that, uniformly as $n\to\infty$,

~~~math
       \boxed{\displaystyle
          g\ge F(t)+\frac{C_{\rm tr}+\delta_0-o(1)}{\rho_*},
                      \qquad C_{\rm tr}=\ln(4\pi)+\gamma_{\rm E}+1 .} \tag{1}
~~~

Here $`\gamma_{\rm E}`$ is Euler's constant. The other binary counts in the unit circle estimate, including minus the log largest atom per bit, and the versions for algebraic units satisfy the same inequality. This excludes the equality case of that estimate. The right side still tends to zero.

The improvement comes from comparing the spaces spanned by Taylor rows at two nodes. Each space contains many vectors very close to the other space. The loss in the determinant survives passage from integral multiplicities to real weights.

## Two blocks of Taylor rows

Use columns $k=0,\ldots,N-1$ in the confluent Vandermonde matrix at unit nodes, with total multiplicity $N$. At the node $e^{i\theta}$ of multiplicity $b$ its rows are $\binom{k}{j}e^{i(k-j)\theta}$ for $`0\le j<b`$. Their complex span is

~~~math
      V(\theta,b)=\left\{(e^{ik\theta}f(k/N))_{k=0}^{N-1}:
                                 \deg f\lt b\right\}.
~~~

Fix $C\ge1$ and consider two nodes of multiplicities at least $m$, with angular distance at most $Cm/N$ in radians. Let $m\to\infty$ with $N/m$ bounded. We claim there are constants $\epsilon,\sigma>0$ depending only on $C$ and a subspace of dimension $\lfloor\epsilon m\rfloor$ of the first space such that

~~~math
                \mathrm{dist}(v,V_{\rm second})
                            \le e^{-\sigma m}\|v\|_2                 \tag{2}
~~~

for every vector in the subspace. The threshold for $m$ may depend on the bound for $N/m$.

Divide each column by the phase of the second block, so that the first phase is $e^{ik\theta}$ with $`|N\theta|\le Cm`$. Choose a sufficiently small $`0<\gamma<1/8`$, then $\epsilon>0$, with

~~~math
  \delta=\frac{\gamma}{16eC},\quad
  2\gamma\ln(eC/\gamma)<\frac{\sqrt\delta}{32},\quad
  \epsilon<\delta/16,\quad
  \epsilon\ln(16e/\delta)<\frac{\sqrt\delta}{32}.
~~~

This is possible since $\gamma\ln(1/\gamma)=o(\sqrt\gamma)$. Write $r=\lfloor\epsilon m\rfloor$ and use the first block vectors defined by

~~~math
       f(y)=T_{\lfloor m/2\rfloor}
                 \left(\frac{1+\delta-2y}{1-\delta}\right) h(y),
             \qquad \deg h\lt r,\qquad T_l(\cos v)=\cos(lv).
~~~

The dimension is $r$ by polynomial interpolation. Write $`\|f\|`$ for the Euclidean norm on the samples $y=k/N$.

For $\delta\le y\le1$ the Chebyshev factor has modulus at most one. For $0\le y\le\delta/2$ its argument is at least $1+\delta$. Since $\cosh\sqrt\delta\le1+\delta$, the factor is at least $\exp(m\sqrt\delta/4)$ for large $m$. Take $r$ samples in this latter interval with spacing at least $\delta/(4r)$, using indices that are successive multiples starting at zero of $\lfloor\delta N/(2r)\rfloor$. Then

~~~math
       \sup_{[0,1]}|h|\le
          (16e/\delta)^r e^{-m\sqrt\delta/4}\|f\| .
~~~

Indeed the sum of absolute values of the Lagrange polynomials on $[0,1]$ is at most

~~~math
        \sum_{j=0}^{r-1}\frac{(4r/\delta)^{r-1}}{j!(r-1-j)!}
                  =\frac{(8r/\delta)^{r-1}}{(r-1)!}
                    \le (16e/\delta)^r .
~~~

Let $R$ be the Taylor polynomial at zero of degree $l=\lfloor\gamma m\rfloor$ for $e^{iN\theta y}$. On $[0,\delta]$ the integral remainder has modulus at most

~~~math
           \frac{(Cm\delta)^{l+1}}{(l+1)!}
                       \le16^{-\gamma m}.
~~~

On all of $[0,1]$ we have $`|R|\le(l+1)(Cm)^l/l!\le\exp(2\gamma m\ln(eC/\gamma))`$ for large $m$. Thus on $[\delta,1]$ each error $`|(e^{iN\theta y}-R(y))f(y)|`$ is at most $`e^{-m\sqrt\delta/8}\|f\|`$. On $[0,\delta]$ use the remainder bound directly in Euclidean norm. As $`\deg(Rf)<m`$, the samples of $Rf$ are in the second space. Combining the errors gives (2), for example with $\sigma=\tfrac12\min(\gamma\ln16,\sqrt\delta/8)$ since $\sqrt N$ grows at most polynomially in $m$.

For each node factor out the Euclidean volume of its own block of rows, leaving orthonormal rows within the block. For a pair as above order the second block first, then start the first block with an orthonormal basis of the subspace in (2). In Gram–Schmidt the lengths of these $r$ rows are at most $e^{-\sigma m}$ and all other lengths are at most one. The log **squared** determinant is therefore bounded by the sum of the log squared block volumes less

~~~math
                     2\sigma m r\ge \epsilon\sigma m^2 .              \tag{3}
~~~

This saving applies simultaneously to any disjoint collection of such pairs. Earlier rows can only reduce the lengths further.

## Passing to the prime weights

Take maximizing weights in $F(t)$, with $B,S,\rho,\lambda$ as in the degree estimate. Use the reduced polynomial $P$ of degree $`d_0`$ and log measure $H$ and the fraction $\eta$ of roots off the circle as in [the reciprocal pair argument](the-unit-circle-at-the-finite-prime-bound.md#reciprocal-pairs-and-the-trace-field). The nodes are the $`j`$th powers of the roots of $P$, each of weight $`u_j`$, where $j=1$ or a prime of positive weight. The total weight is $`d_0B`$ and $`u_1=1`$.

We strengthen the bound on the normalized distances $`D_{ih}`$ from [the real weight argument (3)](the-unit-circle-at-the-finite-prime-bound.md#combining-charges-at-nearby-nodes). We allow any of its choices of representatives for combining pairs among the **original** roots, with weights added inside each pair. This preserves the total weight and leaves the prime lists untouched. Write $`w_i`$ for the resulting weights.

Put $Y=4Z^2\ln Z/3$. By the [weight estimate following (8)](the-degree-correction-in-the-finite-prime-bound.md#further-restrictions-at-bounded-scaled-difference), all but $o(Z^2)$ primes in $[Y/4,Y/2]$ have $`u_q\ge1/(2Z)`$. This property of the maximizing weights follows from the limiting moments in (6) there, independently of the input to the binary reading. The interval contains $(1/6+o(1))Z^2$ primes. Thus there are at least $`L\ge d_0 Z^2/7`$ nodes from those lists with the indicated lower bound on their weight.

Fix this input and let the scale $M\to\infty$. Use multiplicities $`\lfloor Mw_i\rfloor`$ and write $N$ for their sum and $m=\lfloor M/(2Z)\rfloor$. Then $`N/m\to 2Zd_0B`$. In particular $N/m$ stays bounded at this fixed input, and for sufficiently large inputs and then sufficiently large $M$,

~~~math
                 N/m\le 2d_0 Z^2
~~~

since $B\sim Z/2$. The [folding argument](the-degree-correction-in-the-finite-prime-bound.md#the-determinant-with-real-weights) bounds the weighted product of the normalized distances by its maximum on the unit circle. We can choose the pairs of blocks **after** folding, as the following estimate holds for every arrangement on the circle.

Divide the circle into $\lfloor L/2\rfloor$ equal arcs. Pair within each arc as many as possible of these $L$ nodes. There are at least $L/4$ disjoint pairs. Their angular distances are at most $`6\pi/L\le42\pi/(d_0Z^2)\le400m/N`$. Take $C=400$ in (2). Use the [Chebyshev row bound](the-degree-correction-in-the-finite-prime-bound.md#the-determinant-with-real-weights) separately for the volume of each block, then (3) between blocks. On dividing by $M^2$ and letting $M\to\infty$, the total saving is at least

~~~math
              \frac{\epsilon\sigma L}{16Z^2}
                     \ge \frac{\epsilon\sigma}{112}d_0 .
~~~

Hence, with $c=3/2-\ln4$,

~~~math
    \sum_{i\ne h} w_i w_h\ln D_{ih}
        \le\sum_i w_i^2\big(\ln(d_0B/w_i)+c\big)
                               -\frac{\epsilon\sigma}{112}d_0 .
~~~

The last term is uniform over the choices of representatives. Taking the same expectation as in the reciprocal pair argument preserves this term **in addition** to its pair saving. Since $S\to3/2$, division by $`d_0 S`$ gives for sufficiently large inputs, with $`\delta_0=\epsilon\sigma/224`$,

~~~math
   \ln d_0-\frac{\ln|\mathop{\mathrm{disc}}P|}{d_0}
       \ge\lambda-\rho H+\frac{\eta}{S}
            \ln_+\frac{e^{-c}\eta}{BH}+\delta_0 .                    \tag{4}
~~~

Here $`\ln_+v=\max(0,\ln v)`$ and (4) uses reciprocity of $P$.

To prove (1) it suffices to consider sequences with $`\rho_*(g-F(t))`$ bounded above. On these sequences $g\le(9/4+o(1))W$ and all the [steps (5)–(7)](the-unit-circle-at-the-finite-prime-bound.md#reciprocal-pairs-and-the-trace-field) apply. In particular $P$ is eventually reciprocal, $\eta\to0$ and $`\rho/\rho_*\to1`$. Replacing the determinant estimate there by (4) gives $`\rho(g-F(t))\ge C_{\rm tr}+\delta_0-o(1)`$, proving (1).
