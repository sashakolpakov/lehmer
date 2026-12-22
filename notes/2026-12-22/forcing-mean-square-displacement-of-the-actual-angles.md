# Forcing mean square displacement of the actual angles

## Two bounds in turns

Let $`z_1,\ldots,z_d`$ be the conjugates of a nontorsion algebraic unit, with $H=\ln M$ its log Mahler measure. Count all arguments $`\theta_i`$ in turns on $\mathbb R/\mathbb Z$, including repeats. For a cut of the circle, use angles in $[0,1)$ and put

~~~math
 F(x)=\#\{i:\theta_i\le x\}-dx,\qquad
 D_2=\left(\int_0^1\left|F(x)-\int_0^1 F\right|^2dx\right)^{1/2}.
~~~

The count discrepancy is unnormalized. Changing the cut translates $F$ on the circle and adds a constant almost everywhere.

**Theorem.** With an absolute constant,

~~~math
                     \boxed{H\gg D_2^{-3}.}                           \tag{1}
~~~

For instance, if the angles can be matched to the points of a rotated regular $d$-gon with total squared circular displacement $O(1/d)$, there is a positive gap. More generally, $`D_2=O((\ln d)^{1-\epsilon})`$ for a fixed $`0<\epsilon<1`$ gives $H\gg(\ln d)^{-3+3\epsilon}$. We do not know such an upper bound for all small units.

The scale of clustering is also constrained. Write

~~~math
 Z=(9/(4H))^{1/3},\qquad L=\ln Z,\qquad D=1+D_2,\qquad
 N_i(w)=\#\{j\ne i:\|\theta_i-\theta_j\|_{\mathbb R/\mathbb Z}\le w\}.
~~~

There are absolute $`c_0,c_1,c_2>0`$ such that for all sufficiently small $H$,

~~~math
 D\le c_0 ZL\quad\Longrightarrow\quad
 \boxed{\displaystyle
 \frac1d\#\left\{i:N_i\left(\frac Dd e^{-c_1 ZL/D}\right)\ge c_2 Z\right\}
                \ge c_2\left(\frac ZD\right)^2.}                     \tag{2}
~~~

In particular, if $`D_2=O(Z)`$, a positive fraction of the angles each have $\gg Z$ other angles within $Z^{1-\eta}/d$ turns for some fixed $\eta>0$. This uses no equality hypothesis on a trace estimate. The [closer clusters at the first angular scale](a-tauberian-bound-and-rigidity-at-the-first-angular-scale.md#clustering-well-above-the-equality-value) use a specific upper bound for an Abel sum and obtain a smaller radius.

## Transport to the empirical angles

Choose a cut away from the arguments such that the resulting $F$ has mean zero. Indeed the original $F$ has slope $-d$ between upward jumps. There is a downward crossing of its mean strictly between jumps, and we cut there. After sorting the angles in these coordinates, set $`y_i=(i-1/2)/d`$ for $1\le i\le d$. Then

~~~math
          D_2^2=\frac1{12}+d\sum_i(\theta_i-y_i)^2.                  \tag{3}
~~~

Expanding the integral of $F^2$ gives $`d^2/3-\sum_i(2i-1)\theta_i+d\sum_i\theta_i^2`$, which gives (3).

To check the sufficient matching condition following (1), let $`a_i`$ be the matched grid points and choose the shortest signed displacements from $`a_i`$ to $`\theta_i`$. Assign to each $`a_i`$ its surrounding arc of length $1/d$ and send every $y$ there to $`\theta_i`$ along a shortest path. For any smooth periodic $f$ and the maximal function $\mathcal M$ over all arcs containing each point, integration along these paths and Cauchy–Schwarz give

~~~math
 \left|\sum_i f(\theta_i)-d\int f\right|
 \le d\left(\frac2d\sum_i\|\theta_i-a_i\|^2+\frac1{6d^2}\right)^{1/2}
                               \|\mathcal M |f'|\|_2 .
~~~

The maximal function is bounded on $L^2$ as recalled below. Integration by parts gives $-\int f' F$ on the left before taking absolute values. The supremum over $`\|f'\|_2\le1`$ is $`D_2`$ by density of smooth mean-zero functions. This proves the claim.

For the sharper estimates use the monotone transport on the interval sending $y\in((i-1)/d,i/d)$ to $`\theta_i`$. At almost every $x$ the total mass crossing $x$ from the measure $`d\,dy`$, in either direction combined, is $`|F(x)|`$. Indeed there is no simultaneous traffic in opposite directions, and the signed difference of the masses on the left is $F(x)$.

## Comparing angular energy to displacement

Write $`u_i=|\ln|z_i||`$ and

~~~math
 s_j=\sum_i e^{-j u_i}e^{2\pi\mathrm i j\theta_i},\qquad
 E(K)=\frac1d\sum_{1\le j\le K}\frac{|s_j|^2}{j}.
~~~

For every integer $K\ge1$ we have

~~~math
          \boxed{\sqrt{d E(K)}\le \sqrt{d H}+C\sqrt K\,D_2.}           \tag{4}
~~~

The use of $H$ here allows arbitrarily different radii and arbitrary dependence between the radii and arguments.

Let $`P_t`$ be Poisson averaging on the circle, with multiplier $`e^{-t|j|}`$ at frequency $j$ and $`P_0`$ the identity. We use $`\|\sup_{t\ge0}|P_t f|\|_2\ll\|f\|_2`$. In fact the kernel for $`0<t\le1`$ is $`O(t/(t^2+\|x\|^2))`$, so summing over distances up to $t$ and then dyadic annuli bounds the supremum by a constant times $`\mathcal M |f|`$. The kernels for $t\ge1$ are bounded. For the $L^2$ maximal inequality, the arc covering proof gives $`|\{\mathcal M g>\lambda\}|\le3\|g\|_1/\lambda`$ for nonnegative $g$. Cover compact subsets by finitely many arcs of average above $\lambda$, retaining disjoint arcs in decreasing order of length. The triples of the retained arcs cover the original union. Apply this estimate to $`g\mathbf1_{g>\lambda/2}`$ at level $\lambda/2$ and integrate against $`2\lambda\,d\lambda`$.

Take $`f(x)=\sum_{j=1}^K c_j e^{2\pi\mathrm i jx}/\sqrt j`$ with $`\sum_j|c_j|^2=1`$. We bound $`\sum_i P_{u_i} f(\theta_i)`$. First replace every endpoint value by the average of $`P_{u_i} f(y)`$ over the starting interval of its transport. The total change has absolute value at most

~~~math
       \int_0^1 |F(x)|\sup_{t\ge0}|P_t f'(x)|\,dx
                        \ll D_2\|f'\|_2\ll\sqrt K\,D_2
~~~

by integrating the derivative along each path. It remains to bound $`d\int P_{u(y)} f(y)\,dy`$ with $`u(y)=u_i`$ on the $`i`$th interval. Since $\int f=0$, integrate the time derivative from zero to $u(y)$ and apply Cauchy–Schwarz on this region. The upper bound is

~~~math
 d\left(\int_0^1u(y)\,dy\right)^{1/2}
       \left(\int_0^\infty\sum_{j=1}^K j e^{-2tj}|c_j|^2\,dt\right)^{1/2}
       =d\sqrt{2H/d}\sqrt{1/2}=\sqrt{dH}.
~~~

Taking the supremum over the coefficients proves (4).

For $H\to0$ the [short angular cutoff (1)](a-tauberian-bound-and-rigidity-at-the-first-angular-scale.md#the-lower-bound) gives $E(K)\gg Z$ at $K=2\lfloor d/(4^{-1/3}Z)\rfloor$. In particular this width tends to infinity. Formula (4) gives $`D_2\gg Z`$. This proves (1) at small $H$, and (3) supplies $`D_2\ge1/\sqrt{12}`$ for the remaining range.

## What the higher frequency bands require

For an integer $Y\ge1$ partition the circle into $Y$ equal half-open arcs $I$ and let $`n_I`$ count the angles in each. We claim

~~~math
 \begin{aligned}
 \frac1d\sum_{Y\le j<2Y}\frac{|s_j|^2}{j}
                 &\ll \frac1d\sum_I n_I^2 ,
 \\ \frac1d\sum_I n_I^3 &\ll D_2^2+(1+d/Y)^2 .
 \end{aligned} \tag{5}
~~~

For the first bound take a trigonometric polynomial $f$ supported on this band with $`\|f\|_2=1`$. On each arc the supremum of $`|P_t f|`$ over all points and all $t\ge0$ is bounded by the average of $`\sup_t|P_t f|`$ there plus the integral there of $`\sup_t |P_t f'|`$. The sum of the squares of these bounds is

~~~math
                  \ll Y\|f\|_2^2+Y^{-1}\|f'\|_2^2\ll Y
~~~

by the maximal inequality. Thus $`|\sum_i P_{u_i}f(\theta_i)|^2\ll Y\sum_I n_I^2`$ by Cauchy–Schwarz. Duality and $j\ge Y$ prove the first bound.

For the second, if $`n_I\ge4(1+d/Y)`$, at most $`d/Y+n_I/4+1\le n_I/2`$ of the grid points $`y_i`$ lie within $`n_I/(8d)`$ of this arc. Hence the angles there contribute at least $`n_I^3/(128d^2)`$ to the squared displacement in (3). Sum over such arcs and use $`\sum n_I=d`$ for the other arcs.

For $Y\ge d/D$, (5) bounds each band by $O(D)$, using $`\sum n_I^2\le(\sum n_I^3\sum n_I)^{1/2}`$. We also have

~~~math
            \frac1d\sum_i(1+N_i(1/Y))^2\ll D^2.                      \tag{6}
~~~

Indeed an angle sees at most the total count in its arc and the two neighboring arcs. Sum the squares with weights $`n_I`$ and use $`n_I n_{I'}^2\le(n_I^3+2n_{I'}^3)/3`$.

Now put $R=d Z^3 L^2$. The [two-width constraint (4)](a-tauberian-bound-and-rigidity-at-the-first-angular-scale.md#arithmetic-input-at-two-widths) gives $E(R)\ge(1-o(1))ZL$. Indeed along any sequence where $\tau=E(R)/(ZL)$ stays bounded it gives $\tau^3\ge(E(d)/(ZL))^2\tau\ge1-o(1)$.

Assume $`D\le c_0 ZL`$. Put $`Y_0=\lceil d/D\rceil`$, so $`Y_0\sim d/D`$ by the [degree bound (1)](the-next-term-in-the-prime-cycle-growth-bound.md#the-bound-at-every-prime). By (4) we have $`E(Y_0)\ll D`$. Split the frequencies from $`Y_0`$ up to $R$ into bands starting at $`Y=2^jY_0`$, allowing the last band to extend beyond $R$. There are $O(L)$ bands since $`R/Y_0\le Z^3L^2 D`$. Those with $`Y<Y_0\exp(c_1 ZL/D)`$ cost in total $`O(D+c_1 ZL)`$ by (5). Choosing $`c_0,c_1`$ sufficiently small, the remaining bands must account for at least $ZL/2$. In particular one such band has $`\sum_I n_I^2/d\gg Z`$.

Put $`w=(D/d)e^{-c_1 ZL/D}`$. For this band $1/Y\le w$, so $`d^{-1}\sum_i(1+N_i(w))\gg Z`$. To bound the second moment use (6) with $Y=\lfloor 1/w\rfloor$. We can ensure $Y\ge d/D$ since $`1/w\ge(d/D)e^{c_1/c_0}`$ and $d/D\to\infty$. The indices with $`N_i(w)<c_2 Z`$ supply at most $`1+c_2 Z`$ to the average. Cauchy–Schwarz on the rest proves (2) on reducing $`c_2`$ if needed.
