# The information in a prefix of an agreeing triple

Choose a uniform ordered list of $j$ different sites from $n$ and an independent fair bit at each listed site. Sum the labels at the sites with bit one, in any abelian group. Write $P$ for the sum law, $T_j=\sum_y P(y)^3$, $K_j=-\frac12\ln T_j$, and $\pi=P^3/T_j$. In three independent experiments conditioned on equality of the sums, the common value has law $\pi$. The probability that a uniform slot in each list has bit zero on all three sides is $B_j=T_{j-1}/(8T_j)$.

The question is how to use an estimate on many remaining slots to bound the conditional bias at **one** slot. Deleting a prefix changes the population from which the remaining sites are drawn. We keep that change inside the estimate.

## A finite inequality with no square root

Let $J(y)$ be the relative entropy of the first slot (site and bit) given sum $y$, from the uniform law on $2n$ outcomes. For $1\le h\le j$ let $A$ be a uniform $h$-set of sites. Write $T_{j-h}^{(-A)}$ for the triple agreement probability on the remaining $n-h$ sites with $j-h$ offers. All three lists use the same remaining population. Then

~~~math
 \boxed{\displaystyle
 h\,\mathbb E_\pi J(Y)
      \le \frac12\ln\frac{\mathbb E_A T_{j-h}^{(-A)}}{T_j}.}           \tag{1}
~~~

In particular, for $\delta=j/n$,

~~~math
 \left|B_j-\frac18\right|
       \ll\frac{1}{\delta^2\ln(e/\delta)}
          \frac{1}{2h}\ln\frac{\mathbb E_A T_{j-h}^{(-A)}}{T_j}.         \tag{2}
~~~

For the proof, let $a$ record the first $h$ sites in order with their bits, $U$ its original law and $R_a$ the conditional law of the **whole** sum after this prefix. Thus $P=\mathbb E_U R_a$. Given $Y=y$ the prefix has density $R_a(y)/P(y)$ relative to $U$. Its entropy cost is at least $hJ(y)$. In detail, take the product over the prefix of the likelihood ratios of the one-slot conditional law to the uniform law. Its expected logarithm given $y$ is $hJ(y)$ by exchangeability. Its original expectation is at most one. Indeed, averaging first over bits gives the mean product of $h$ entries sampled without replacement from a nonnegative list of mean one. This is at most one by the elementary symmetric mean inequality, proved by averaging a largest and smallest entry repeatedly. The relative entropy inequality proves the cost bound.

Draw $y$ from $\pi$ and the prefix from its conditional law given $y$, writing $Q$ for this joint distribution. Jensen's inequality gives

~~~math
 \begin{aligned}
  2h\mathbb E_\pi J(Y)
    &\le 2\mathbb E_Q\ln\frac{R_a(Y)}{P(Y)}
      \le\ln\mathbb E_Q\left(\frac{R_a(Y)}{P(Y)}\right)^2
   \\ &=\ln\left(\frac1{T_j}\mathbb E_U\sum_y R_a(y)^3\right).
 \end{aligned}
~~~

The last equality uses $Q(a,y)=U(a)P(y)^2R_a(y)/T_j$ and the support inclusion for $R_a$. Translation by the sum of the prefix does not change the third moment. This proves (1). The [one-slot calculation](the-two-sided-cost-of-an-unused-mark-in-translation-energy.md#a-linear-upper-estimate-from-one-slot-relative-entropy) gives $|B_j-1/8|\ll\mathbb E_\pi J(Y)/(\delta^2\ln(e/\delta))$, proving (2). In particular the right side of (1) is always nonnegative, even if the individual labels have no structure.

## Averaging the deleted population on the Fourier side

Use the first $n$ powers of a nontorsion algebraic integer, starting at one, in power-basis coordinates. Put $H=\ln M$ for its log Mahler measure. For $0\lt\delta\le1/3$ and $1\le h\lt j$ set

~~~math
 \eta=\frac hn,\qquad \tau=\frac{j-h}{n-h},\qquad
 b=-4\ln(1-\tau),\qquad c=-3\ln\big(\eta+(1-\eta)e^{-b/2}\big).
~~~

Then $c>0$. With the [truncated Gaussian function](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#a-bound-for-every-ordering-of-an-integer-list) $\Phi_c$, we have

~~~math
 \boxed{\displaystyle
 h\,\mathbb E_\pi J(Y)
       \le K_j-n\Phi_c(H).}                         \tag{3}
~~~

The main term on the right involves **all** $n$ positions, including the $h$ deleted ones.

Let $\theta_i(y)$ be the centered turn of the character $y$ on the $`i`$th power, using Haar probability on the dual torus. For the law $R$ on the complement of $A$ the modulus of the Fourier transform is bounded by the mean of products of $|\cos(\pi\theta_i(y))|$ over uniform $(j-h)$-sets there. For numbers $0\le a_i\le1$ on this population, expand the product on such a set $V$ as $`\prod_i(a_i+(1-a_i)\mathbf1_{\{i\notin V\}})`$. All coefficients are nonnegative and the probability of avoiding a prescribed $k$-set is at most $(1-\tau)^k$ by sampling without replacement. Thus the expectation is bounded above by that for independent offers of probability $\tau$. Hence

~~~math
  |\widehat R(y)|\le
     \prod_{i\notin A}(1-\tau+\tau\cos(\pi\theta_i(y))).
~~~

On $|u|\le1/2$ we have

~~~math
                (1-\tau+\tau\cos(\pi u))\le e^{-b u^2}.          \tag{4}
~~~

Indeed $-\ln(1-\tau+\tau\cos v)$ is concave in $v^2$ for $0\le v\le\pi/2$ and $\tau\le1/3$. The derivative test reduces to
$(1-\tau)(\sin v-v\cos v)\ge\tau(v-\sin v\cos v)$. Twice the first parenthesis involving trigonometric functions minus the last has derivative $2\sin v(v-\sin v)\ge0$ and vanishes at zero. The chord between the two endpoints proves (4).

By orthogonality $\sum R^3$ is the double integral of $\widehat R(y)\widehat R(z)\widehat R(-y-z)$. Take absolute values. Write $w_i=\theta_i(y)^2+\theta_i(z)^2+\theta_i(-y-z)^2$. This is at most $1/2$. Indeed the three centered turns are in $[-1/2,1/2]$ and sum to an integer. On each such plane the maximum of the sum of squares is attained at a vertex with two coordinates of absolute value $1/2$ and the third zero. For each pair the average absolute integrand after (4) is bounded by

~~~math
 \begin{aligned}
 e^{-b\sum_i w_i}\,\mathbb E_A\prod_{i\in A}e^{b w_i}
  &\le \prod_i\big(\eta+(1-\eta)e^{-bw_i}\big)
   \\ &\le e^{-(2c/3)\sum_i w_i}.
 \end{aligned}
~~~

For the first inequality expand $`\prod_i(1+(e^{b w_i}-1)\mathbf1_{\{i\in A\}})`$ and use that a prescribed $k$-set lies in $A$ with probability at most $\eta^k$. The second follows from the chord bound for the concave function $-\ln(\eta+(1-\eta)e^{-bw})$ on $[0,1/2]$.

Put $f(y)=\exp(-c\sum_i\theta_i(y)^2)$. The last integrand is the geometric mean of $f(y)f(z)$, $f(z)f(-y-z)$ and $f(-y-z)f(y)$. Each pair of arguments is independent and uniform. Hölder bounds the integral by $(\int f)^2$. By the [Gaussian comparison for powers](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#ordinary-powers-and-their-largest-fiber), the integral of $f$ is at most $\exp(-n\Phi_c(H))$. Substitution into (1) proves (3).

For $h=0$ the same argument gives

~~~math
             K_j\ge n\Phi_{-6\ln(1-\delta)}(H).      \tag{5}
~~~

Both (3) and (5) only require preserving equalities among ordinary binary sums if we pass to a finite group. The estimates do not require locating the largest Fourier coefficients in that group.
