# The cost of a short arc at every prime

A frequency putting a fraction $\rho$ of its phases in a short arc costs at least a constant times $\rho$ times the log binary support, at any fixed polynomial resolution. This gives a positive lower bound proportional to the **square** of the binary rate in the [one extra step test](one-extra-step-and-the-atomic-mass-of-the-phase-distribution.md#a-rational-statistic-in-the-prime-cycle) using only the first $n$ multiples. The earlier all-prime bound allowed exponentially many multiples.

## Finite bounds

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$, $x\in\mathbb F_p^\times$, and write

~~~math
  M=\ln\#\left\{\sum_{i=0}^{n-1} b_i x^i:b_i\in\{0,1\}\right\},
  \qquad h=M/n,\quad \theta_i=\xi x^i/p\pmod 1 .
~~~

Use any law $\nu$ on frequencies $\xi$ and put $D=D(\nu\Vert U)$ for its relative entropy in nats against the uniform law. Fix any centers $u_i\in\mathbb R/\mathbb Z$ before sampling. For every integer $2\le B\le n$ put

~~~math
   W_B(y)=\left|\frac1B\sum_{a=0}^{B-1}e^{2\pi\mathrm i a y}\right|^2,
   \qquad \delta_B=\frac{\ln B}{\ln n},\qquad K=2^{15}.
~~~

Then

~~~math
     \boxed{\displaystyle
     \mathbb E_\nu\frac1n\sum_{i=0}^{n-1}W_B(\theta_i-u_i)
           \le \frac{K D}{\delta_B M}+\frac{40}{\sqrt B\ln B}.}       \tag{1}
~~~

In particular, for $\rho\ge200/(\sqrt B\ln B)$,

~~~math
 U\left\{\#\{i:\|\theta_i-u_i\|_{\mathbb R/\mathbb Z}
                       \le 1/(2B)\}\ge\rho n\right\}
                   \le \exp\left(-\frac{\delta_B\rho M}{5K}\right).    \tag{2}
~~~

Indeed $W_B\ge4/\pi^2$ on this arc. Condition the uniform law on the event if it has positive probability.

Assume also $`\mathop{\mathrm{ord}}_p(x)\ge n`$. Use the [rational statistic](one-extra-step-and-the-atomic-mass-of-the-phase-distribution.md#a-rational-statistic-in-the-prime-cycle) $V_n(B)$, with $B$ denoting the number of allowed multiples, and write $n\mu$ for the collision entropy of the ordinary fair reading. Set $a=\delta_B/(8K)$. We obtain

~~~math
      \boxed{\displaystyle
        V_n(B)\ge\frac{a^2\mu^2}{64}
               \quad\text{if}\quad a\mu\sqrt B\ln B\ge1280.}           \tag{3}
~~~

In particular for every $0<\delta\le1$ and all sufficiently large eligible inputs depending on $\delta$,

~~~math
             V_n(B)\gg\delta^2 h^2
                      \qquad (n^\delta\le B\le n),                    \tag{4}
~~~

with an absolute implied constant. Indeed $h/96\le\mu\le h$ by the [collision entropy comparison](a-rational-sum-for-the-width-of-the-return-transition.md#the-rational-sum) and $h\gg (\ln n)^{-3}$ by the [all-prime mask bound applied to the whole word](the-same-exponent-for-near-maximal-frequencies-and-the-entire-digit-support.md#a-lower-bound-needed-for-the-error-terms). The same estimates verify the cutoff in (3) even at $B=\lceil(\ln n)^8\rceil$, where the resulting bound is $V_n(B)\gg h^2(\ln\ln n/\ln n)^2$.

## How to charge relative entropy

For a set of positions $J$ suppose on every $I\subseteq J$ we have

~~~math
                \mathbb E_U\prod_{i\in I} W_B(\theta_i-u_i)
                                       \le (20/B)^{|I|}.             \tag{5}
~~~

Take $v=(\ln B)/2$. Since $0\le W_B\le1$, each exponential $e^{vW_B}$ is at most $1+(e^v-1)W_B$. Expanding the product and using (5) bounds the log exponential moment of the sum times $v$ by $20|J|/\sqrt B$. Comparison with the exponentially weighted law gives

~~~math
         \sum_{i\in J}\mathbb E_\nu W_B(\theta_i-u_i)
                \le \frac{2D}{\ln B}+\frac{40|J|}{\sqrt B\ln B}.       \tag{6}
~~~

We will construct sets $J$ satisfying (5) with enough total coverage to sum (6). Each Fourier coefficient of $W_B$ has magnitude at most $1/B$ and vanishes outside $(-B,B)$. Hence (5) follows if the number of integer relations on the sites of $I$ with coefficients of magnitude below $B$ is at most $20^{|I|}$. This latter criterion is preserved by translating all exponents by any integer and by taking subsets.

## Where to find the sets of sites

For $1\le w\le n$ let $\Lambda_w$ be the integer relation lattice of $1,x,\ldots,x^{w-1}$ in the prime. Use the threshold $T=2\ln n$ and put

~~~math
       b_w=\min_{L\subseteq\Lambda_w}
           \big((w-\mathop{\mathrm{rank}}L)T+\ln\det L\big),
       \quad k_w=w-\mathop{\mathrm{rank}}L_w,
       \quad R=\frac{M}{4096\ln n},
~~~

where $L_w$ is a greatest-rank minimizer and determinants are covolumes in the real spans. We use two properties of the [minimizing spans](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans).

* Every relation vector of Euclidean norm at most $e^T$ lies in $L_w$. Otherwise adjoining that vector to the minimizer either enlarges its rank at no additional cost or violates primitivity in the kernel.
* Once $L_w$ is nonzero, the codimensions are nonincreasing with width. If $k_w=k_{w+1}$ and $b_w<\ln p$, the lattice $L_w$ consists of all fitting integer multiples of a primitive polynomial $G$ of degree $k_w$ with $G(x)=0$ modulo $p$.

Also $b_n\ge M/2$ by the [projected cube bound](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#counting-the-projected-cube), since $T\ge\ln\sqrt2$. With $b_0=0$ we have $0\le b_{w+1}-b_w\le T$. Padding gives the upper bound. Intersecting with the hyperplane of vanishing final coordinate gives the lower bound, since a rank drop costs an orthogonal length at least one by integrality.

**If some $k_w\ge R$,** take $k_w$ coordinate vectors independent modulo the real span of $L_w$, and let $J$ be their sites. No nonzero relation on $J$ has coefficients smaller than $B$ in magnitude, since its norm would be at most $B\sqrt n\le e^T$. Apply (6) to all translates of $J$ intersected with $[0,n)$, discarding empty sets. There are at most $2n$ such translates and each position appears $k_w$ times. The coefficient of $D$ in the resulting bound on the mean is at most $4/(k_w\ln B)\le K/(\delta_B M)$. This proves (1) in this case.

**Suppose now that every $k_w<R$.** For $n\le 6$ the last term of (1) suffices, so take $n\ge7$. Then $p>2^{n-1}>n^2$ gives $k_1=1$, hence $R>1$. Let $w_0$ be the first width with $b_{w_0}\ge M/8$. Then $w_0\ge M/(8T)>R$, so $L_{w_0}\ne0$. Through width $w_0+\lceil R\rceil$ the cost is at most $M/8+3RT<M/4$. These widths fit since $b_n\ge M/2$ and the increments are at most $T$. There must be $w_0\le w<w_0+\lceil R\rceil$ with $k_w=k_{w+1}$. Here $b_w<\ln p$ since $M\le\ln p$.

Take the polynomial $G$ above and a primitive irreducible factor $P$ vanishing at $x$ modulo $p$. Write $d=\deg P<R$, let $\beta$ be a root and put $H=\ln M(P)$ for its log Mahler measure. Every modular relation on these $w$ sites with coefficient magnitudes below $B$ vanishes at $\beta$ by the Euclidean norm threshold. Crucially,

~~~math
                M/8\le b_w\le dT+(w-1)H+(d/2)\ln w,
                   \qquad wH\ge M/10 .                               \tag{7}
~~~

For the upper bound try the lattice of the $w-d$ fitting shifts of $P$. Here is the volume calculation including a possible leading coefficient $A\ne1$. Form the matrix with rows $(1,z,\ldots,z^{w-1})$ for the distinct roots $z$ of $P$. Its maximal minors are proportional up to signs to the complementary minors of the shift matrix, since the row spaces annihilate one another. Comparing the first $d$ columns with the last $w-d$ columns of the shift matrix gives the factor from evaluation minors to shift minors as $|A|^{w-d}/|\prod_{i<j}(z_i-z_j)|$ in modulus. This is at most $|A|^{w-1}$ by the nonzero integer discriminant. Cauchy–Binet and Hadamard on the evaluation rows give the claimed volume upper bound $w^{d/2}e^{(w-1)H}$. The last inequality in (7) follows from $d<R$.

## Grouping the progressions

Use the [progression argument for phase distributions](the-information-dimension-of-tilted-phase-distributions.md#the-cost-of-prescribing-phase-intervals) at this width. Put

~~~math
      r=\lceil(\ln B)/H\rceil,\qquad
      \ell=r f,\qquad f=[\mathbb Q(\beta):\mathbb Q(\beta^\ell)] .
~~~

Start $\ell$ at $r$ and iterate the right side. Each term divides the next by field inclusion and the tower law, so it stabilizes by $rd$. By (7) and $w\ge M/(8T)$ we have $r/w\le26\ln n/M$, so $\ell\le rd<w$. The minimal primitive polynomial of $\beta^\ell$ has log measure $\ell H/f=rH\ge\ln B$ even when $P$ is nonmonic. Indeed $`\mathop{\mathrm{Res}}_X(P(X),Y-X^\ell)`$ is up to sign the $f$-th power of that polynomial. It has the required roots with multiplicity and is primitive since modulo every prime the reduction of $P$ is nonzero and has no common root with $Y-X^\ell$ over the rational function field. Its leading coefficient has modulus $|A|^\ell$.

Partition the $\ell$ classes modulo $\ell$ into $r$ groups of $f$ consecutive classes. For each group $J$ and every $I\subseteq J$ the modular relations counted in (5) must vanish at $\beta$. After division by the initial power, independence of $1,\ldots,\beta^{f-1}$ over $\mathbb Q(\beta^\ell)$ gives separate vanishing within each class.

Within one class, pad by zeros at missing sites. A basis of the native relation lattice on the retained sites, in echelon order of strictly increasing last nonzero index, has all Gram–Schmidt lengths at least $e^{rH}$. Indeed the basis polynomials are divisible over the integers by the primitive polynomial of $\beta^\ell$ by Gauss's lemma. Subtracting earlier rows preserves the nonzero integer leading coefficient of the quotient. Its measure is therefore at least one, and Jensen and Parseval give the length bound. The classes have disjoint coordinates, so the same bound works on their direct sum. Summing a Gaussian of width $B$ over this lattice bounds the number of eligible relations by

~~~math
             e^{|I|/2}\left(\sum_{z\in\mathbb Z}e^{-z^2/2}\right)^{|I|}
                             \le20^{|I|}.
~~~

Here each shifted Gaussian sum is largest when centered by Poisson summation, and we sum in basis order. This proves (5). Cover the $n$ sites by consecutive intervals of length $w$ with the last truncated. Each supplies at most $r$ such groups by translation and restriction. Summing (6) and dividing by $n$ gives the coefficient of $D$ at most $4r/(w\ln B)\le K/(\delta_B M)$. This completes (1).

## One extra step

Use the [frequency law and survival function](one-extra-step-and-the-atomic-mass-of-the-phase-distribution.md#proof-at-all-primes). At $t\ge0$ put $c_i=\cos(2\pi\theta_i)$, $X=n^{-1}\sum_i c_i$ and let $\nu_t$ be proportional to $\prod_i(1+c_i\tanh t)$ against $U$. Write $m_l=\mathbb E_{\nu_t}X(l\xi)$. The normalization is at least one by Fourier positivity, so

~~~math
                 D(\nu_t\Vert U)\le n\tanh(t)m_1\le nt m_1 .
~~~

At centers zero the Fourier expansion of $W_B$ gives a convex combination of the first $B-1$ cosines after removing its constant coefficient $1/B$ and renormalizing. This combination is pointwise at most $W_B$ since $W_B\le1$. Hence for $a\mu\le t\le2a\mu$, (1) gives

~~~math
           \min_{1\le l\le B}m_l
                 \le \frac{Kt}{\delta_B h}m_1+\frac{40}{\sqrt B\ln B}
                 \le\frac14 m_1+\frac{40}{\sqrt B\ln B}.
~~~

In this interval $m_1\ge\tanh(t)/4\ge a\mu/8$ and $f(t)\ge\gamma\mu/2$ by the [fixed-time estimate](one-extra-step-and-the-atomic-mass-of-the-phase-distribution.md#proof-at-all-primes), with $\gamma=(1-e^{-2})/192$ and $2a\le\gamma/2$. Indeed $f(t)\ge F(1)-F(t)\ge\gamma\mu-t$ throughout this range. The cutoff in (3) makes the error at most $a\mu/32$. It follows that $`\min\{f(t),m_1-\min_{l\le B}m_l\}\ge a\mu/16`$. The grid $t=-\ln(j/n)$ contributes at least $na\mu/2-1\ge na\mu/4$ points here, since $e^{-2a\mu}\ge1/2$ and (3) ensures $na\mu\ge4$. Each weight is at least $1/n$, proving (3).

This reduces the range of extra steps needed for the positive estimate. The right side of (4) can still tend to zero with $h$, leaving uniform growth open.
