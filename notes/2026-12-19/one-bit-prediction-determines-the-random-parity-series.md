# One-bit prediction determines the random parity series

The [random parity test](an-exact-radius-test-using-random-parities-on-unrevealed-sites.md) uses a parity on about $\log_2 n$ sites of a binary word. We prove that its coefficient can be replaced by a moment of the **one-bit** score with a relative error exponentially small in the series index. In particular the difference series has strictly larger radius whenever the original radius is finite.

The point is to control high moments even when the parity score is much smaller than the probability that two sampled sites coincide. The proof uses two independent posterior samples and weak binary observations of all hidden bits in the first half.

## Statement

Take independent fair bits $B_i$ on $[0,2n)$, signs $X_i=(-1)^{B_i}$ and any sum $Z=\sum_i B_i a_i$ with coefficients in an abelian group. Independently retain each position with probability $u$. The observation $\mathcal O$ gives the total, the mask $M$ of retained sites, and every bit outside $M$. Define

~~~math
 \begin{aligned}
 q(u)&=\frac1n\sum_{i\lt n}\mathbb E\left[
         1_{\{i\in M\}}\mathbb E(X_i\mid\mathcal O)^2\right],
             &q_*&=\max_{0\le u\le1}q(u),
 \\ D_t(u)&=\binom nt^{-1}\sum_{\substack{S\subseteq[0,n)\\ |S|=t}}
       \mathbb E\left[1_{\{S\subseteq M\}}
           \mathbb E\left(\prod_{i\in S}X_i\ \middle|\ \mathcal O\right)^2\right],
             &D_t&=\int_0^1 D_t(u)\,du .
 \end{aligned}
~~~

Thus $q=D_1$. Both are polynomials in $u$ with rational coefficients. All logarithms and entropies below use nats.

**Theorem.** Let $t$ be even with $\ln n\le t\le 2\ln n$. Suppose $`q_*\ge n^{-1/40}`$. Uniformly for sufficiently large $n$,

~~~math
 \boxed{\displaystyle
        D_t=(1+O(n^{-1/60}))\int_0^1 q(u)^t\,du .}                      \tag{1}
~~~

There is no condition on the group or on the coefficients beyond the displayed one-bit bound. In particular the rate of change of $q(u)$ near a transition may grow with $n$.

### Application to ordinary subset sums

Take $n=2^j$, $t_j=2\lceil j/2\rceil$, and use the minimizing prime and multiplier of the [radius criterion](an-exact-radius-test-using-random-parities-on-unrevealed-sites.md#the-radius-criterion). Use subscripts $j$ to distinguish their one-bit functions. Put

~~~math
           \mathcal B(z)=\sum_{j\ge16} z^j
                   \int_0^1 q_j(u)^{t_j}\,du .
~~~

At these pairs $`q_{*,j}\gg (\ln j)^2/j^3`$. Indeed the [overlap lower bound](an-exact-radius-test-using-random-parities-on-unrevealed-sites.md#positive-overlap-on-an-interval-of-mask-densities) gives $`q_{*,j}\gg\rho`$, the fractional size of a largest set in the left half with distinct binary sums. The support comparison there gives $\rho\gg b/(1+\ln(1/b))$ and the [minimum rate bound](an-abel-test-counting-runs-of-missing-short-fibers.md#what-one-success-controls) gives $b\gg(\ln j/j)^3$. Thus (1) applies.

The series $\mathcal G$ of the radius criterion and $\mathcal B$ have the same radius $R$. When $R<\infty$ their difference is analytic in $|z|<2^{1/60}R$. This follows by the root test applied to the coefficient error. In particular they have the same singularities on the circle of convergence. Also

~~~math
             R^{-1}=\limsup_{j\to\infty} q_{*,j}.                     \tag{2}
~~~

Indeed $q(u)/u$ is nonincreasing for $u>0$. For each tested bit force it to be hidden. Increasing retention of the other bits removes information from the observer, decreasing the squared norm of the conditional expectation. This proves the assertion by coupling nested masks. In particular $q(u)\le u$. Integrating to the left of a maximizer $`u_*`$ gives

~~~math
                q_*^t\frac{q_*}{t+1}
                  \le q_*^t\frac{u_*}{t+1}
                  \le\int_0^1q(u)^t\,du\le q_*^t.                      \tag{3}
~~~

Use the polynomial lower bound in $j$ and $t_j/j\to1$ to deduce (2). Uniform exponential growth is equivalent to finiteness of $R$ by the cited criterion. We have not proved $R<\infty$.

## Weak observations and a one-sided moment bound

Given $\mathcal O$ draw independent posterior copies $X,X'$ of the signs and let

~~~math
          Q=\frac1n\sum_{i\lt n}1_{\{i\in M\}} X_iX'_i ,
                  \qquad \mathbb E Q=q(u).
~~~

For $0<s\le1/4$, and $0<v\le s/8$, we first show

~~~math
     \boxed{\displaystyle
       \ln\mathbb E\exp(v n Q)
            \le nv\left(q((1-s)u)/(1-s)+C s+C v/s^2\right).}          \tag{4}
~~~

Give an additional noisy observation $G_i$ of each retained left sign, independently with $`\Pr(G_i=g\mid X_i)=(1+\sqrt s\, gX_i)/2`$ for $g=\pm1$. Conditional on the mask alone these signs $G_i$ are independent and fair. Given $\mathcal O$ their density with respect to the uniform cube is

~~~math
        L_s(g)=\mathbb E\left[\prod_{i\lt n,\ i\in M}
                      (1+\sqrt s\,g_i X_i)\ \middle|\ \mathcal O\right].
~~~

Write $J=\ln L_s(G)$ under the actual joint law. We need two estimates,

~~~math
  \mathbb E J \le \frac{ns}2\left(q((1-s)u)/(1-s)+Cs\right),
       \qquad
  \ln\mathbb E e^{a(J-\mathbb E J)}\le Cna^2
                      \quad (|a|\le1/4).                              \tag{5}
~~~

First see why these suffice. Use $\mathbb E_g$ for uniform cube average. The [cube noise inequality (3)](an-exact-radius-test-using-random-parities-on-unrevealed-sites.md#upper-bound-by-the-cube-noise-inequality) applied to $L_s$ at $r=v/s$ gives

~~~math
     \mathbb E_g L_v^2
           \le (\mathbb E_g L_s^{1+r})^{2/(1+r)}
           \le \mathbb E_g L_s^{1+2r}.
~~~

Indeed multiplying each Walsh coefficient by $r^{|S|/2}$ turns $L_s$ into $L_v$. For the last inequality use $\mathbb E_g L_s^{1+r}\ge1$ and Cauchy–Schwarz under the density $L_s$. Averaging the right side over $\mathcal O$ gives $\mathbb E e^{2rJ}$.

On the other hand, with $k$ retained left sites,

~~~math
  \mathbb E(e^{vnQ}\mid\mathcal O)
   =(\cosh v)^k\mathbb E_g L_{\tanh v}^2
   \le e^{nv^2/2}\mathbb E_g L_v^2 .
~~~

Expand over two posterior copies to get the equality. The last mean square is a polynomial in $v$ with nonnegative coefficients by Parseval. Combining with (5) proves (4). We also obtain $\mathbb E e^{-vnQ}\le\mathbb E e^{vnQ}$ by the same expansion, since the terms of odd degree change sign.

### Mean of the log density

Expose the additional signs successively. Their relative entropy from uniform given $\mathcal O$, averaged over the observation, equals $\mathbb E J$. The contribution of a retained site with sign mean $z$ given the observation and earlier noisy signs is

~~~math
     \tfrac12(1+\sqrt s\,z)\ln(1+\sqrt s\,z)
          +\tfrac12(1-\sqrt s\,z)\ln(1-\sqrt s\,z)
                    \le \tfrac12 s z^2+Cs^2 .
~~~

Here $`|\sqrt s\,z|\le1/2`$, so the estimate follows by Taylor expansion.

To upper bound the mean square of $z$, replace each earlier noisy observation by independently revealing its sign with probability $s$. For any target $V$, sign $X$ of mean $a$ and fresh such noisy observation $G$, the gains in squared prediction for the two experiments are

~~~math
       \frac{s\,\mathrm{Cov}(V,X)^2}{1-s a^2}
                    \ \le
       \ \frac{s\,\mathrm{Cov}(V,X)^2}{1-a^2}.
~~~

This is binary regression, taking both gains zero for constant $X$. The comparison holds conditionally on all other data since this channel uses independent randomness. Replace one sign at a time, then allow these extra reveals at **every** other retained site, also on the right.

The resulting data are equivalent for prediction to retention $(1-s)u$ on every site except the tested one. Knowing which reveal mechanism was used adds no information conditional on the resulting mask and the exposed bits. The tested site was retained with probability $u$, so the sum of the mean squares including the indicators is at most $n q((1-s)u)/(1-s)$. This proves the first estimate of (5).

### Concentration of the log density

We give details because the weak observations make the bits biased. If $Y$ is a sum of $k$ independent binary choices in a group with both probabilities at least $1/4$, let $I=-\ln\mu(Y)$ for its law $\mu$. Then

~~~math
                 \ln\mathbb E e^{a(I-\mathbb E I)}
                           \le C k a^2 \qquad(|a|\le1/2).              \tag{6}
~~~

Here is the [entropy tensorization argument](../2026-12-17/shannon-scale-exponential-tails-for-a-fair-binary-sum.md#entropy-conditional-on-an-endpoint) at these probabilities. In coordinate $i$ remove its summand, denoting the resulting information by $I_{-i}$. Put $V=e^{aI}$ and $\Delta_i=I-I_{-i}$. Tensorization and the one-coordinate comparison with $e^{aI_{-i}}$ give

~~~math
     \mathbb E[V\ln V]-\mathbb E V\ln\mathbb E V
                \le\sum_i\mathbb E[V(a\Delta_i-1+e^{-a\Delta_i})].
~~~

Given $Y$, $\Delta_i$ takes the values $\ln(q_b/p_b)$ with probabilities $q_b$, where $p_b$ are the prior and $q_b$ the posterior probabilities of that bit. This follows from Bayes' formula. Each bracket has conditional mean at most $Ca^2$, since $e^x-1-x\le x^2e^{|x|}/2$ and $q^{1/2}(1+|\ln q|^2)$ is bounded for $0<q\le1$.

For $K(a)=\ln\mathbb E e^{aI}$ this gives $(K(a)/a)'\le Ck$ off zero. Integrate from zero for positive $a$ and towards zero for negative $a$, using the limit $\mathbb E I$ at zero. This gives (6).

Now $J=I_0-I_1$, where $I_0$ is the information of the actual total given the mask and exposed bits, and $I_1$ also conditions on $G$. This identity is Bayes' formula since before learning the total $G$ is uniform at fixed mask and exposed values. In both cases condition on the indicated data. The hidden summands are independent binary choices, with both probabilities at least $1/4$, and the exposed sites add a fixed translation. Thus (6) bounds fluctuations around the conditional mean.

The conditional means themselves are entropies of sums depending on independent data at each site. Changing one site's data changes each entropy by at most $\ln2$, since including either site's variable adds between zero and $\ln2$ to the entropy without it. Revealing the data successively therefore gives centered exponential moments at most $\exp(Cna^2)$ for these means by applying the bounded exponential moment estimate to each martingale increment. Combining with (6) and then Cauchy–Schwarz for $I_0-I_1$ proves the second assertion of (5).

## Recovering the coefficient with relative error

Take

~~~math
      s=n^{-1/5},\qquad a=n^{-1/20},\qquad
      p(u)=\frac{q((1-s)u)}{1-s},\qquad w=\max(a,p(u)).
~~~

We have $p(u)\ge q(u)$ by monotonicity of $q(u)/u$, and $`\int_0^1(p-q)\,du\le Cs`$ by substitution. The set on which $p(u)-q(u)>n^{-1/10}$ therefore has length $O(n^{-1/10})$.

For $v=t/(nw)$ both $v,2v$ are at most $s/8$ for large $n$. By (4) and the comparison with negative arguments,

~~~math
           \mathbb E\exp(\pm k vnQ)\le \exp(kt+O(n^{-1/10}))
                       \qquad(k=1,2).                                \tag{7}
~~~

Indeed $nv s\le t n^{-3/20}$ and $nv^2/s^2\le t^2 n^{-1/2}$. Using $x^t\le (w/\mathrm e)^t\exp(vnx)$ for $x\ge0$ on both signs gives $\mathbb E|Q|^t\le 3w^t$.

Consider a density with $p(u)\ge a$ and $p(u)-q(u)\le n^{-1/10}$. Then $vn q(u)\ge t-O(n^{-1/25})$. With $Y=vn(Q-q(u))$ we have $\mathbb E Y=0$ and by (7),

~~~math
                     \mathbb E(e^Y-1-Y)\ll n^{-1/25}.
~~~

On $Q<0$ the nonnegative integrand is at least one for large $n$. Hence $\Pr(Q<0)\ll n^{-1/25}$. Apply the same power bound to the positive part of $Q$ and use Cauchy–Schwarz on the negative part with (7) at $k=2$. This gives

~~~math
       q(u)^t\le \mathbb E|Q|^t
           \le (1+O(n^{-1/50}))w^t
           \le (1+O(n^{-1/50}))q(u)^t.                               \tag{8}
~~~

The lower bound is Jensen's inequality.

### Sampling distinct sites

Let $k$ be the number of retained left sites, $J_0=nQ$ and $P_l$ the [polynomials for sampling without replacement](an-exact-radius-test-using-random-parities-on-unrevealed-sites.md#two-words-from-one-observed-class). Thus $P_0=1,P_1=J_0$ and

~~~math
              P_{l+1}=J_0 P_l-l(k-l+1)P_{l-1},\qquad
                 (n)_t D_t(u)=\mathbb E P_t .
~~~

For $k\ge t$, $P_t$ is the characteristic polynomial at $J_0$ of a symmetric tridiagonal matrix of size $t$ with diagonal zero and successive off-diagonal entries $\sqrt{l(k-l+1)}$, by expanding along the last row. All roots have magnitude at most $2\sqrt{tn}$ by the maximum absolute row sum. Subtracting the product with all roots set to zero one factor at a time gives, with $\delta=2\sqrt{t/n}$,

~~~math
             |n^{-t}P_t-Q^t|\le t\delta (|Q|+\delta)^{t-1}.
~~~

This also holds for $k<t$ since $P_t=0$ there and $|Q|\le t/n\le\delta$. From $\mathbb E|Q|^t\le3w^t$ and Minkowski the mean right side is $O(t\delta w^{t-1})$, using $t\delta/w=o(1)$. Also $(n)_t/n^t=1+O(t^2/n)$. Thus $D_t(u)=\mathbb E|Q|^t+O(n^{-1/3}w^t)$ uniformly. This estimate keeps the factor $w^t$ even when it is extremely small.

Finally integrate. On the densities in (8) the relative error is $O(n^{-1/50})$. On $p(u)<a$ the two integrals each cost $O(a^t)$, negligible compared to (3) since $`a/q_*\le n^{-1/40}`$. On the remaining exceptional set the combined cost is at most

~~~math
           C n^{-1/10}(q_* /(1-s))^t
                         \ll n^{-1/10}q_*^t.
~~~

By (3) this has relative size $`O(n^{-1/10}(t+1)/q_*)=O(n^{-1/60})`$. This completes (1).

The error control uses independent additive summands to concentrate the log density. Without that step, rare masks or totals could affect the high moments even when the first moment is well controlled.
