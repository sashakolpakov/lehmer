# High moments of rows at the binary collision transition

## A narrow transition for one sum in the prime cycle

For an $n$-bit prime $p$ and $x$ of order at least $n$ use $q$ rows $`R_a=a+q[0,L)`$ with $`0\le a<q`$, $qL\le n$. Write $c(A)$ for the probability that two independent uniform binary words on the union of rows $a\in A$ have the same sum of powers of $x$. Use the [row polynomial](the-circle-of-zeros-of-the-row-collision-polynomial.md#a-finite-experiment) and the normalized mean

~~~math
      Z(t)=\sum_{A\subseteq[0,q)} c(A)t^{|A|},\qquad
      P(t)=\frac1q\ln Z(t),\qquad
      b(t)=\frac{t Z'(t)}{q Z(t)} .
~~~

Here $b(t)$ is the mean fraction of selected rows when we select independently with probability $t/(1+t)$ and condition on equality of the sums. This is a single equality across all $L$ blocks.

Suppose the binary equality partition on the rectangle agrees with the one at a nontorsion unit $\alpha$ of log measure $H$. Let $L\to\infty$, take $\theta=LH$ in a fixed compact subinterval of $(0,\infty)$, and let $h\mid q$ with $\deg(\alpha^h)=\deg\alpha$. Assume for fixed $`0<c_0<c_1<1/2`$,

~~~math
                     c_0\ln L\le hH\le c_1\ln L.
~~~

In particular $h\asymp L\ln L$. In the estimates below $t$ varies in any fixed compact subinterval of $(0,\infty)$, and $s=\ln(1+t)-\theta$.

**Theorem.** For some $\gamma>0$ and all sufficiently large $L$,

~~~math
 \boxed{\begin{aligned}
    \max\{\ln(1+t 2^{-L}),\,s-\mathcal E\}&\le P(t),
    \\ P(t)&\le \frac1h\ln\left(
             1+ht 2^{-L}(1+\delta)+e^{hs}(1+\delta)\right),
    \\ \mathcal E&=\frac{d\ln(6qL)}q,\qquad d=\deg\alpha,\qquad
                     \delta=\exp(-L^\gamma).
 \end{aligned}}                                                       \tag{1}
~~~

The second line is finite and uses just the degree condition at $h$ and the equality partition. Even a large degree causes no loss in this line.

If uniform exponential growth fails, we may impose these hypotheses **at every sufficiently large bit length** with $\mathcal E\le e^{-L^2}$, $`\mathop{\mathrm{ord}}_p x>p^{1/3}`$ and $qL\sim n$, and with $\theta$ within $O(1/L)$ of any prescribed positive constant. On such inputs,

* At any fixed distance below the transition, say $`s\le-\epsilon<0`$, both $P(t)$ and $b(t)$ are $(1+o(1))t2^{-L}$. This is the leading term contributed by identical pairs of words alone.
* At $s\ge\epsilon>0$ we have $P(t)=s+O(\exp(-L^{\gamma'}))$ and $b(t)=t/(1+t)+O(\exp(-L^{\gamma'}))$ for some $\gamma'>0$.
* For **any** $w\to\infty$ with $w=o(h)$, the mean goes from $o(1)$ to $1-e^{-\theta}+o(1)$ between the points $s=-w/h$ and $s=w/h$. At some intermediate point the conditional variance of the number of selected rows is $\gg qh/w$.

This improves the [earlier window](the-circle-of-zeros-of-the-row-collision-polynomial.md#counting-in-a-shrinking-disk-and-a-real-test) of order $1/\sqrt{\ln L}$ when the center is allowed to move by $O(1/L)$. The proof also gives a test at fixed multiples of $1/(L\ln L)$ below.

## Comparing unequal Fourier moments

We give the needed lattice estimate. Let $`g_i`$, $1\le i\le m$, be weights in a discrete abelian group and let $\Lambda$ be the integer lattice of relations among them. Assume that every rank-$`j`$ sublattice of $\Lambda$ has Euclidean covolume at least $\exp(Bj)$. For $\chi$ a Haar character, use phases $`y_i`$ in turns at the weights. Put

~~~math
      \rho_j=4^{-j}\binom{2j}j .
~~~

There is an absolute increasing convex function $\Psi$ on the line with

~~~math
  \Psi(x)=x_++O\left(\exp(-c\exp(2|x|))\right)                       \tag{2}
~~~

for some absolute $c>0$. For any positive integers $`j_i`$ we have

~~~math
      \mathbb E_\chi\prod_i\cos^{2j_i}(\pi y_i)
                           \le\prod_i M_B(j_i),                       \tag{3}
~~~

where at **each position separately** we may use either of the following bounds, or their minimum,

~~~math
 \begin{aligned}
  M_B(j)&=\rho_j\exp\Psi\left(\ln\sqrt{2\pi j}-B\right),
  \\ M_B(j)&=(\pi j)^{-1/2}\exp\Psi\left(\ln\sqrt{\pi j}-B\right).
 \end{aligned}
~~~

The first retains the exact central probability at small moment orders. The second retains the coefficient one in front of $e^{-B}$ at high orders. An absolute factor raised to the number of positions would lose the transition.

### Gaussian sums with different scales

For a lattice $D$ write $`\rho(D)=\sum_{x\in D}\exp(-\pi\|x\|^2)`$. We claim that for arbitrary $`t_i>0`$,

~~~math
       \ln\rho\left(\mathop{\mathrm{diag}}(t_i^{-1})\Lambda\right)
                     \le\sum_i\Psi(\ln t_i-B).                        \tag{4}
~~~

We use the [weakly stable Gaussian estimate (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice). For a determinant-one rank-$`r`$ lattice $U$ with all subdeterminants at least one, it gives, with an absolute $c>0$,

~~~math
       r^{-1}\ln\rho(e^{-x} U)\le
          g(x)=-\ln(1-\exp(-c e^{-2x})).
~~~

The dual has the same stability property by the complementary determinant identity. Poisson summation therefore also gives the bound $x+g(-x)$. The function $g$ is convex and increasing, with derivative $2y/(e^y-1)$ at $y=c e^{-2x}$. Choose a sufficiently large absolute $A$ with $`g'(-A)<1/2`$ and $A/2>g(0)$. Define $\Psi$ by $g(x)$ for $x\le-A$, by $x+g(-x)$ for $x\ge A$, and by the linear segment joining these values on $[-A,A]$. That segment has slope $1/2$. It dominates $g$ on $[-A,0]$ by convexity and $x+g(-x)$ on $[0,A]$ by reflection. This proves (2) and the required majorization on stable lattices of determinant one.

To treat $`D=\mathop{\mathrm{diag}}(t_i^{-1})\Lambda`$, take a sublattice minimizing log covolume per rank, pass to the orthogonal quotient and repeat until the rank is exhausted. Minima exist by discreteness of exterior powers and the chosen sublattices are primitive. Every subsequent minimum is at least the preceding one by lifting and multiplying determinants. Write the negatives of these minimum values, each repeated for the rank removed, as $`x_1\ge\cdots\ge x_r`$, $`r=\mathop{\mathrm{rank}}\Lambda`$. Each removed piece with value $x$ is $e^{-x}$ times a stable lattice of determinant one. The Gaussian sum is bounded by the product on the pieces by summing over cosets and using maximality at the centered coset. Hence its log is at most $`\sum_{i=1}^r\Psi(x_i)`$.

Sort $`t_i`$ in decreasing order. At each cumulative rank $k$ of the pieces there is a sublattice of $D$ of log covolume $`-\sum_{i\le k}x_i`$. Its preimage in $\Lambda$ has log covolume at least $kB$. By Cauchy–Binet the scaling can decrease log covolume by at most $`\sum_{i\le k}\ln t_i`$. Thus

~~~math
                \sum_{i\le k}x_i\le\sum_{i\le k}(\ln t_i-B)
                            \quad(0\le k\le r).
~~~

Between cumulative ranks the left side interpolates linearly and the right side is concave, proving the intermediate inequalities. Maximizing after subtracting $ku$ gives the same comparison for sums of positive parts above any level $u$. Piecewise linear approximation gives it for the increasing convex function $\Psi$. The remaining $m-r$ terms on the right of (4) are nonnegative, proving (4).

### Two ways to bound a binomial digit

The Fourier coefficients of $\cos^{2j}(\pi y)$ are $4^{-j}\binom{2j}{j+k}$. Their ratios to the peak are at most $\exp(-k^2/(2j))$. For $`0<k\le j`$ multiply the successive ratios $(j-i+1)/(j+i)$, using $j+i\le2j$, and then use symmetry. This gives the first bound in (3) by comparison of coefficients with a Gaussian of scale $`t_i=\sqrt{2\pi j_i}`$.

For the second bound first majorize the factor pointwise by the characteristic function of the discrete Gaussian with masses proportional to $\exp(-k^2/j)$. This follows from the [normalized comparison (5)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#choosing-a-sublattice-of-the-kernel), or directly from $`\cos^{2j}(\pi y)\le e^{-j\pi^2\|y\|^2}`$ and pairing opposite terms in Poisson summation. The normalizing sum is at least $\sqrt{\pi j}$. This gives scale $`t_i=\sqrt{\pi j_i}`$. To mix the two choices, first make all the pointwise replacements. All factors are nonnegative. Now expand the product and integrate, retaining precisely the terms in $\Lambda$. All Fourier coefficients are nonnegative, so the remaining coefficient comparisons apply, and (4) gives (3).

## Bounding the row polynomial

Work at the unit, since only binary equality probabilities enter $Z$. On the character torus write $`u_a=\prod_{i\in R_a}\cos^2(\pi y_i)`$ with $`y_i`$ the phase at $\alpha^i$. Then $`Z(t)=\mathbb E\prod_a(1+t u_a)`$. Partition the offsets into the $h$ classes modulo $h$. Hölder gives

~~~math
          Z(t)\le
          \prod_G\left(\mathbb E\prod_{a\in G}(1+t u_a)^h\right)^{1/h}.
~~~

Each class uses powers of $\alpha^h$ times a common scalar. Every subset satisfies the sublattice assumption in (3) with $B=hH$ by the [echelon and Jensen bound (9)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#all-masked-strides-from-one-unit), since the degree is preserved. In the binomial expansion omit rows of moment zero. Apply (3) on the remaining rows, using the same $j$ at all $L$ positions of a row. We get the finite comparison

~~~math
          \boxed{\displaystyle Z(t)\le
            \left(1+\sum_{j=1}^h\binom hj t^j M_B(j)^L
                                      \right)^{q/h}.}                \tag{5}
~~~

All moment calculations take place **after** lifting the binary partition. We need no assumption about preservation of sums with larger digits in the prime field.

Split the sum at $`J_0=\lfloor e^B\rfloor`$ and $`J_1=\lceil h/\sqrt{\ln L}\rceil`$.

* For $`j\le J_0`$, (2) and the first choice in (3) give $`M_B(j)\le\rho_j\exp(O(\exp(-c'e^B)))`$. Here and below $c'>0$ can decrease. At $j=1$ we obtain $ht2^{-L}(1+O(L\exp(-c'e^B)))$. Since $`\rho_j\le3/8`$ for $j\ge2$ and $`J_0\ln h=o(L)`$, the remaining terms here contribute at most $(3/8)^L e^{o(L)}$.
* For $`J_0<j<J_1`$, use the second choice and the bounded difference $`\Psi(x)-x_+`$. This gives $`M_B(j)\ll e^{-B/2}`$. The sum of the binomial weights through $`J_1`$ has log $o(h)$ by $`J_1/h\to0`$. Thus this range contributes at most $\exp(-LB/2+o(h))=\exp(-\Omega(h))$.
* For $`j\ge J_1`$ the second choice gives $`M_B(j)\le e^{-B}\exp(O(\exp(-c' J_1 e^{-2B})))`$. Here $`J_1 e^{-2B}\gg L^{1-2c_1}\sqrt{\ln L}`$. The contribution is at most
  $`(1+t)^h e^{-LB}(1+O(L\exp(-c' J_1 e^{-2B})))`$.

Take $`0<\gamma<\min(c_0,1-2c_1)`$ and use $LB=h\theta$. This proves the upper bound in (1). For the lower bounds, identical pairs of words contribute $(1+t2^{-L})^q$. Every mask has at most $\exp(qLH+d\ln(6qL))$ sums by padding and the [embedding count](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget). Cauchy–Schwarz now gives the second lower bound.

## The inputs and the mean

Under failure of uniform growth take [reduced units](../2026-12-19/short-multiplicative-relations-and-injective-binary-readings-between-minimizers.md#orbit-counting-and-small-dimensional-subsets) with $H\to0$, so every power preserves degree. Choose $L$ nearest to $`\theta_0/H`$ for the prescribed $`\theta_0>0`$, and $h$ nearest to $\lambda\ln L/H$ where $`c_0<\lambda<c_1`$. For each fixed unit use the [long reductions of order greater than the cube root of the prime](sparse-sums-exclude-binary-matroids-on-every-positive-fraction-of-the-powers.md#proof-of-the-equivalence) at every sufficiently large bit length $n$. Round $n/L$ down to a multiple $q$ of $h$. Increase the starting bit length for this unit until $\mathcal E\le\exp(-L^2)$ and $h L/n\le 1/L$ hold thereafter. Taking successively later starting lengths gives the asserted sequence. In particular there is no need to prescribe how rapidly $L$ grows with $n$.

For $s\le-\epsilon$ the term $e^{hs}$ in (1) is $o(2^{-L})$, even on a small fixed neighborhood in $\ln t$. Hence $P(t)=(1+o(1))t2^{-L}$. The functions $P(e^v)$ are convex in $v$, with derivative $b(e^v)$. Bound that derivative by left and right secants, first for a fixed small length and then let that length tend to zero. This proves the claim about $b$ in this range. For $s\ge\epsilon$ the same comparison gives errors $O(\exp(-L^{\gamma''}))$ in the value for any $`0<\gamma''<\gamma`$, so the secants with step $\exp(-L^{\gamma''}/2)$ give the claimed derivative estimate for $`0<\gamma'<\gamma''`$.

At $s=\pm w/h$, use secants with step $w/(2h)$ in $v$. Throughout either secant interval the error relative to $`s_+`$ is at most

~~~math
          O\left(\mathcal E+2^{-L}
                   +(\delta+\exp(-w/2))/h\right)=o(w/h)
~~~

because $`0<ds/dv<1`$. This proves the limits for the mean. The second derivative in $v$ is the conditional variance divided by $q$, proving the variance assertion by integration.

## An explicit obstruction at probability one half

Let $\mathcal V(v)$ be the variance of $`|A|`$ for the above conditional law at $t=e^v$. If uniform growth fails then for every $`\kappa<1/(64(\ln 2)^2)`$, at **every** sufficiently large bit length there are inputs of order greater than $p^{1/3}$ and $qL\sim n$, with $L\to\infty$, for which

~~~math
               \boxed{\displaystyle
                 \max_{|v|\le 2/L} \mathcal V(v)
                              \ge\kappa qL\ln L .}                     \tag{6}
~~~

To prove this use $`\theta_0=\ln2`$ and $`v_0=\ln(e^\theta-1)`$. Then $`|v_0|\le (\ln2+o(1))/L`$ by rounding $L$. At $`v_0`$ the pressure is at most $(\ln2+o(1))/h$. At $`v_0-a`$ it is nonnegative and at $`v_0+a`$ it is at least $r a-\mathcal E$ for $a>0$, where $r=1-e^{-\theta}$, by the tangent to $\ln(1+e^v)$. Take $a=4\ln2/(rh)$, which is $o(1/L)$. Integration against the triangular kernel yields

~~~math
   \frac{a^2}{q}\max_{|v-v_0|\le a}\mathcal V(v)
      \ \ge\ P(e^{v_0+a})+P(e^{v_0-a})-2P(e^{v_0})
      \ \ge\ r a-\frac{2\ln2+o(1)}h .
~~~

The maximum is therefore at least $(1-o(1))q r^2 h/(8\ln2)$. Since $r\to1/2$ and $h\sim \lambda L\ln L/\ln2$, one can take any fixed $`\lambda<1/2`$ sufficiently close to $1/2$ to obtain (6).

A uniform upper bound below this constant would suffice for the growth conjecture. The step needed is to control the variance **after** conditioning on the equality. The unconditioned variance is at most $q/4$.

## Two evaluations determined by the full count

Here is a criterion with fixed numerical thresholds. At an $n$-bit prime take $x$ of order greater than $p^{1/3}$ and a rectangle with $n/2\le qL\le n$. Use just the collision probability on all the rows to set

~~~math
          v_*=\ln\big(c([0,q))^{-1/q}-1\big),
          \qquad a=\frac{8}{L\ln L},\qquad t_\pm=e^{v_*\pm a}.
~~~

All quantities are defined for $L>1$. For the experiment at $`t_\pm`$, include the rows independently with probability $`t_\pm/(1+t_\pm)`$ and condition on equality of the two sums. As before $`b(t_\pm)`$ is the mean fraction of rows after conditioning.

**Uniform exponential growth is equivalent to the following assertion** for all sufficiently large $L$ and all such inputs,

~~~math
             \boxed{\displaystyle
             |v_*|\le 1/L\quad\Longrightarrow\quad
                    b(t_+)-b(t_-)\le 1/4 .}                         \tag{7}
~~~

Under uniform growth the premise is impossible for large $L$ by the [dissociated subset bound](the-circle-of-zeros-of-the-row-collision-polynomial.md#why-growth-sends-the-zeros-away), since then $-\ln c([0,q))\gg qL$. For the reverse implication use the inputs in (6) with $`\theta_0=\ln2`$ and $\lambda=49/100$. The embedding lower bound for $c([0,q))$ gives $-q^{-1}\ln c([0,q))\le\theta+\mathcal E$. The reverse bound to error $o(1/h)$ follows from (1) at any fixed $s>0$. Indeed $Z(t)\ge c([0,q))(1+t)^q$ by monotonicity of the collision probability under adding independent terms, and $P(t)\le s+o(1/h)$ there. Thus $`v_*=v_0+o(1/h)`$, so $`|v_*|\le 1/L`$ and $`P(e^{v_*})\le(\ln2+o(1))/h`$ by (1).

For a convex function the difference of its endpoint derivatives dominates the difference between the right and left secant slopes at the midpoint. Hence

~~~math
 \begin{aligned}
     b(t_+)-b(t_-)
         &\ge \frac{P(t_+)+P(t_-)-2P(e^{v_*})}{a}
         \\ &\ge \frac12-\frac{2\ln2}{ha}-o(1)
         \\ &=\frac12-\frac{(\ln2)^2}{4\lambda}-o(1)>\frac14 .
 \end{aligned}
~~~

Here we used the same tangent as in (6) and $ha\to8\lambda/\ln2$. Thus failure contradicts (7) at every sufficiently large bit length. The unresolved direction is a uniform upper bound on the change of the conditional mean.
