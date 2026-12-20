# Retaining all congruences in the Gaussian approximation to binary collisions

A short lattice of relations can leave additional congruences on the projected word. Keeping them changes the Gaussian approximation by an explicit theta factor. We prove one side for arbitrary lists and the other when the relation lattice used for projection comes from an early recurrence. Neither assertion requires a lower bound on the length of the shortest projected relation.

## The Gaussian quantity

Let $\Lambda\subseteq\mathbb Z^n$ be the relations of a list in an abelian group. Take a sublattice $T\subseteq\Lambda$. Put

~~~math
 D=(\mathrm{span}\,T)^\perp,\quad d=\dim D,\qquad
 \Pi=\mathrm{proj}_D,\quad \lambda_i=\|\Pi e_i\|^2,\quad
 \lambda_*=\max_i\lambda_i,\qquad \Gamma=\Pi\Lambda .
~~~

Use covolumes in spans, and determinant one in dimension zero. Define

~~~math
     \mathcal G(T,\Lambda)
       =\frac{1}{\pi^{d/2}\det T}
                         \sum_{\gamma\in\Gamma}e^{-\|\gamma\|^2}.
~~~

When $T$ is saturated in $\mathbb Z^n$, the projection of $\mathbb Z^n$ is a lattice in $D$ of determinant $1/\det T$, by basis completion. Its dual is $R=D\cap\mathbb Z^n$. If also $\Lambda$ has full rank, Poisson summation gives

~~~math
 \boxed{\displaystyle
     \mathcal G(T,\Lambda)=
      \frac{1}{[\mathbb Z^n:\Lambda]}
           \sum_{y\in D\cap\Lambda^*} e^{-\pi^2\|y\|^2}.}             \tag{1}
~~~

Indeed $\ker(\Pi|_{\mathbb Z^n})=T$, so $\det\Gamma=[\mathbb Z^n:\Lambda]/\det T$, and $`\Gamma^*=D\cap\Lambda^*`$ in $D$.

Take independent uniform binary words $X,X'$ of length $n$. Write $C=\Pr(X-X'\in\Lambda)$. For every such pair of lattices,

~~~math
              \boxed{\displaystyle
        C\ge\mathcal G(T,\Lambda)\exp\left(-O\left(\sum_i\lambda_i^2\right)\right).}         \tag{2}
~~~

The implied constant is absolute. The [central section bound](a-sharp-lattice-upper-bound-for-ordinary-binary-collision-entropy.md#any-list-in-an-abelian-group) gives this with just the zero term of the sum over $\Gamma$.

## Matching two Gaussian samples in the same boxes

First suppose $T$ is saturated in $\mathbb Z^n$. Put $`E=D\cap(\mathrm{span}\,\Gamma)^\perp`$ and take the dual $`\Gamma^*`$ in the span of $\Gamma$. The group of periods for the projected relations is

~~~math
      D'=\{y\in D:\langle y,\gamma\rangle\in\mathbb Z
                    \text{ for all }\gamma\in\Gamma\}=E\oplus\Gamma^* .
~~~

On $D'$ take the product measure $\mu$ of Lebesgue measure on $E$ and counting measure on $`\Gamma^*`$. Then $R\subseteq D'$ and the volume $V$ of $D'/R$ is $\det R\cdot\det\Gamma$. Indeed the projection of $R$ onto $`\mathrm{span}\,\Gamma`$ is a full-rank sublattice of $`\Gamma^*`$. Its index there times $\det(R\cap E)$ gives $V$, and its determinant times $\det(R\cap E)$ gives $\det R$. Thus Poisson summation on $`\Gamma^*`$ and $\det R=\det T$ give

~~~math
          \frac1V\int_{D'}e^{-\pi^2\|y\|^2}\,d\mu(y)
                    =\mathcal G(T,\Lambda).                           \tag{3}
~~~

The probability $C$ is the Haar probability average of $\prod_i\cos^2(\pi y_i)$ on $D'/R$. Indeed the integral of the character of a projected difference is one exactly for differences projecting into $\Gamma$ and zero otherwise. The projection condition is equivalent to membership in $\Lambda$ since its integer kernel is $T\subseteq\Lambda$.

Let $U,W$ be independent samples on $D'$ with density proportional to $`e^{-\pi^2\|y\|^2}`$ relative to $\mu$. The part of $D'$ with all $|y_i|\le1/4$ injects into $D'/R$, since $R$ is integral. On this interval $\cos^2(\pi u)\ge\exp(-\pi^2 u^2-C_0u^4)$ for an absolute $C_0$ by Taylor's formula. With $F(y)=\sum_i y_i^4$, restriction to this box and (3) yield

~~~math
        \frac{C}{\mathcal G(T,\Lambda)}
            \ge \mathbb E\left[\mathbf1_{\{\|U\|_\infty\le1/4\}}
                                         e^{-C_0 F(U)}\right].
~~~

To estimate the restricted expectation set $A=U+W$ and $B=W-U$. They belong to the same coset $J$ modulo $2D'$. **Given $J$ they are independent and identically distributed.** In fact the map $(U,W)\mapsto(A,B)$ is a bijection onto pairs in a common coset, with constant Jacobian on the continuous part. The parallelogram identity gives density proportional to $`e^{-\pi^2(\|A\|^2+\|B\|^2)/2}`$ on these pairs. This reasoning includes the case where the coset is trivial.

For a vector $y$ put $\kappa_i(y)=\lfloor 2y_i+1/2\rfloor$ and let $\kappa(y)$ collect the indices. Since $U=(A-B)/2$, matching boxes $\kappa(A)=\kappa(B)$ imply $`\|U\|_\infty\le1/4`$. Also $F(U)\le(F(A)+F(B))/2$ by convexity and evenness.

Write $p_j(a)=\Pr(\kappa(A)=a\mid J=j)$ and $m_j(a)=\mathbb E[e^{-C_0 F(A)/2}\mid J=j,\kappa(A)=a]$ on positive-mass boxes. Conditional independence, followed by Jensen's inequality for the logarithm, gives

~~~math
 \begin{aligned}
       \frac{C}{\mathcal G(T,\Lambda)}
          &\ge \mathbb E_J\sum_a p_J(a)^2m_J(a)^2
           =\mathbb E\left[p_J(\kappa(A))m_J(\kappa(A))^2\right]
       \\ &\ge \exp\left(-\mathsf H(\kappa(A)\mid J)
                                    -C_0\mathbb E F(A)\right),
 \end{aligned} \tag{4}
~~~

where $\mathsf H$ is Shannon entropy with natural logarithms.

Finally, completing the square gives $\mathbb E e^{uU_i}\le e^{u^2\lambda_i/(4\pi^2)}$ for every real $u$. Indeed the shift is in the direction $\Pi e_i$, and the Gaussian integral over $D'$ is maximized at zero shift by Poisson summation with nonnegative Fourier coefficients on the lattice factor. Thus $\Pr(|A_i|\ge v)\le2e^{-c v^2/\lambda_i}$ for $\lambda_i>0$, giving $\mathbb E A_i^4\ll\lambda_i^2$. For $k\ge1$ the event $|\kappa_i(A)|\ge k$ requires $|A_i|\ge k/4$, so $\mathbb E|\kappa_i(A)|\ll e^{-c_1/\lambda_i}$. Comparing its integer law to the probability proportional to $e^{-|k|/\lambda_i}$ by nonnegativity of relative entropy gives

~~~math
     \mathsf H(\kappa_i(A))
         \le \ln\sum_{k\in\mathbb Z}e^{-|k|/\lambda_i}
                      +\lambda_i^{-1}\mathbb E|\kappa_i(A)|
         \ll e^{-c_2/\lambda_i}\ll\lambda_i^2 .
~~~

When $\lambda_i=0$ the coordinate vanishes identically. Summing and using $\mathsf H(\kappa(A)\mid J)\le\sum_i\mathsf H(\kappa_i(A))$ proves (2) for saturated $T$.

For general $T$ put $`T_0=\mathbb Z^n\cap\mathrm{span}\,T`$ and $\Lambda_0=\Lambda+T_0$. These replacements preserve $D$, the $\lambda_i$ and $\Gamma$. Each coset modulo $\Lambda_0$ splits into $[\Lambda_0:\Lambda]\le[T_0:T]$ cosets modulo $\Lambda$. By Cauchy–Schwarz on the probabilities of these cosets the original collision probability is at least the one for $\Lambda_0$ divided by $[T_0:T]$. The identity $\det T=[T_0:T]\det T_0$ gives (2) in full.

## An upper bound from an early recurrence

Suppose the list consists of the first $n$ powers of an invertible multiplier, starting at one. Let $Q$ be a monic integer polynomial of degree $d\ge1$ with constant term $\pm1$ that vanishes at the multiplier in the given reading. At each width $j\ge d$ let $T_j$ be the integral lattice of the $j-d$ fitting shifts of $Q$. This lattice is saturated by monic division. Use $T=T_n$ in the definitions above.

Suppose that at some $d\lt m\lt n$ and sufficiently small $\lambda>0$ we have

* every rank-$`l`$ sublattice of the dual $`T_m^*`$ in its span has determinant at least $e^{-\lambda l}$,
* $\ln(\det T_{m+1}/\det T_m)\le\lambda$.

These properties hold if $T_j$ attains the minimum of $`\ln\det L+\lambda(j-\mathrm{rank}\,L)`$ over sublattices of the relations for $j=m,m+1$. Indeed the first property follows by comparing with the kernel of each orthogonal quotient, as in the [dual lattice calculation](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#choosing-a-sublattice-of-the-kernel). The second follows by padding $T_m$ with zero.

For $q$ sufficiently large and $qm/n\le1/4$, we prove with absolute constants

~~~math
 \boxed{\displaystyle
    \ln\frac{C}{\mathcal G(T_n,\Lambda)}
      \le O\left(d(\lambda+qm/n)+m e^{-c q}+n e^{-c/\lambda}\right).} \tag{5}
~~~

The opposite estimate from (2) is $\ln(C/\mathcal G)\ge-O(d\lambda)$. In fact $`\lambda_*\le1-e^{-2\lambda}\le2\lambda`$. For an endpoint in a block of $m+1$ sites the diagonal entry of the projection off $T_{m+1}$ is $1-(\det T_m/\det T_{m+1})^2$, by deleting the endpoint in the Gram matrix of the remainder columns described below. Each site is such an endpoint since $n\ge2m+1$, and the full projection only decreases this entry.

The bound keeps the theta sum even when the minimizing polynomial changes at a later width. The proof uses the [averaging of the starting block](../2026-12-19/averaging-the-start-of-a-gaussian-block-in-the-binary-word.md#paying-for-a-consecutive-block-by-averaging). The extra ingredients are a displacement-dependent Fourier estimate and a weighted determinant calculation.

## The probability at a prescribed displacement

Let $V$ be the matrix of the remainder columns $v_i$ of $X^i$ modulo $Q$ in the power basis, $0\le i\lt n$, using $X$ here as the polynomial variable. On any consecutive $j\ge d$ columns, the Gram matrix (sum of column outer products) has determinant $(\det T_j)^2$. This is the [complementary volume identity](the-volume-gained-by-appending-a-short-block-of-powers.md#bounding-both-parameters-by-one-gram-increment), or follows by unimodular completion using the first $d$ powers. Translation multiplies by a unimodular matrix since the constant term is a unit. The row space of $V$ is $D$.

Return to the independent binary words $X,X'$. For $\gamma\in\Gamma$ put $p_\gamma=\Pr(\Pi(X-X')=\gamma)$. This is also the probability that $V(X-X')=V\gamma$. In particular $C=\sum_{\gamma\in\Gamma}p_\gamma$. We show

~~~math
 p_\gamma\le
  \frac{\exp\left(-(1-O(\lambda))\|\gamma\|^2+
              O(dqm/n+m e^{-c q}+n e^{-c/\lambda})\right)}
                 {\pi^{d/2}\det T_n}.                               \tag{6}
~~~

Tilt the difference word by $e^{2\langle\gamma,X-X'\rangle}$, which equals $`e^{2\|\gamma\|^2}`$ on the specified event. Fourier inversion in the integer remainder coordinates followed by absolute values gives, with Haar probability on $\mathbb T^d$,

~~~math
     p_\gamma\le e^{-2\|\gamma\|^2}
         \int\prod_i\left(\cos^2(\pi v_i^{\mathsf T}y)
                                      +\sinh^2\gamma_i\right)dy .
~~~

Indeed the one-site transform is the square of a complex hyperbolic cosine. For $|u|\le\pi/2$ and $a\in\mathbb R$,

~~~math
        \cos^2 u+\sinh^2 a\le e^{a^2-w(a)u^2},\qquad
        c_0\le w(a)\le1,\qquad 1-w(a)\le10a^2                         \tag{7}
~~~

for an absolute $c_0>0$. When $a^2\le1/10$ use $\cos^2 u\le e^{-u^2}$ to bound the left side by

~~~math
      e^{-u^2}\cosh^2 a\big(1+(e^{u^2}-1)\tanh^2 a\big)
          \le\exp(a^2-u^2+5a^2u^2).
~~~

For larger $|a|$ use $\cosh^2 a$ and the positive increasing function $a^2-2\ln\cosh a$ of $|a|>0$ to choose a fixed small $w(a)=c_0$.

Thus it suffices to bound the integral of $`\exp(-\pi^2\sum_i w_i\|v_i^{\mathsf T}y\|^2)`$, where $w_i=w(\gamma_i)$ and scalar norms denote distances to integers. The remaining prefactor is $`e^{-\|\gamma\|^2}`$.

## Extending the initial Gaussian integral

Let $\eta=2qm/n$. For each interval $I$ of $m$ consecutive positions use weights $a_i=c_0 q$ on $I$ and $a_i=(1-\eta)w_i$ elsewhere. At each position the average of $a_i$ over $I$ is at most $w_i$, since the chance of inclusion is at most $2m/n$. The integral just obtained is therefore at most the geometric mean of the integrals with these weights, by Hölder.

Fix $I$ and add its neighbors in any order that keeps the current set an interval. Write $G_j$ for the sum of $a_i v_i v_i^{\mathsf T}$ over its first $j$ sites in this order, starting with all of $I$. Let $Z_j$ be the Gaussian integral at those sites. Initially,

~~~math
    Z_m\le\frac{\exp(O(m e^{-c q}))}
                         {\pi^{d/2}\sqrt{\det G_m}} .                 \tag{8}
~~~

To see this, dominate $`e^{-\pi^2 c_0 q\|v\|^2}`$ by the characteristic function of a discrete Gaussian with masses proportional to $e^{-k^2/(c_0 q)}$ at $k\in\mathbb Z$. This follows by pairing opposite shifts after Poisson summation. The integral of the product is then the probability that the discrete Gaussian vector belongs to $T_m$. Applying Poisson summation on $T_m$ and bounding the one-dimensional normalizer below by $\sqrt{\pi c_0 q}$ gives an upper bound

~~~math
        \frac{\sum_{\xi\in T_m^*}e^{-\pi^2 c_0 q\|\xi\|^2}}
                        {(\pi c_0 q)^{d/2}\det T_m}.
~~~

The numerator is at most $\exp(O(m e^{-c q}))$ by the [weakly stable Gaussian bound (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) on $`e^\lambda T_m^*`$. The Gram identity gives (8).

For a new site $i$ after $j$ sites put

~~~math
     v=v_i,\qquad
     r=\tfrac12\ln(1+a_i v^{\mathsf T}G_j^{-1}v)
                     =\tfrac12\ln(\det G_{j+1}/\det G_j).
~~~

We have $r\ll\lambda$. Compare the old matrix with $c_0/2$ times the unweighted matrix on the $m$ old sites closest to the added endpoint. The unweighted quadratic form at $v$ with the inverse of that matrix before scaling is at most $e^{2\lambda}-1$ by the second hypothesis and the Gram identity.

The [truncated Gaussian comparison](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#the-one-dimensional-comparison) gives

~~~math
       -\ln(Z_{j+1}/Z_j)\ge\Phi_{\pi^2 a_i}(r)
                                   \ge r-O(e^{-c/\lambda}).
~~~

For the weighted form, on the fiber of the new phase move at velocity $G_j^{-1}v/(v^{\mathsf T}G_j^{-1}v)$. Multiplying the old density by $\exp(\pi^2 t^2/(v^{\mathsf T}G_j^{-1}v))$ in the new phase $t$ cancels the full quadratic term of every affine lift. This gives the same even convex factor as in the unweighted proof. The old comparison parameter is $\pi^2 a_i/(e^{2r}-1)$ and the added one is $\pi^2 a_i$. The error estimate is uniform since $c_0/2\le a_i\le1$ at the new sites.

Telescoping and (8) give

~~~math
           Z_n\le\frac{\exp(O(m e^{-c q}+n e^{-c/\lambda}))}
                              {\pi^{d/2}\sqrt{\det G_n}} .
~~~

It remains to pay for the change in weights. By Cauchy–Binet $\det G_n/\det(VV^{\mathsf T})$ is the mean of $\prod_{i\in J} a_i$ on $d$-sets $J$ sampled proportionally to squared minors of $V$. The inclusion probability of $i$ is $v_i^{\mathsf T}(VV^{\mathsf T})^{-1}v_i=\lambda_i$, by differentiating in a single weight at one. Thus by Jensen and (7),

~~~math
 \begin{aligned}
     \ln\frac{\det G_n}{(\det T_n)^2}
          &\ge\sum_i\lambda_i\ln a_i
           \ge -O(\eta d+\sum_i\lambda_i\gamma_i^2)
           \ge -O(\eta d+\lambda\|\gamma\|^2).
 \end{aligned}
~~~

Indeed $c_0q\ge1$ for large $q$, and $-\ln w_i\ll 1-w_i$ since $w_i\ge c_0$. These uniform estimates prove (6). To sum over $\Gamma$, for $0<b\le1$ Poisson summation in its span gives

~~~math
       \sum_{\gamma\in\Gamma}e^{-b\|\gamma\|^2}
         \le b^{-\mathrm{rank}(\Gamma)/2}
                         \sum_{\gamma\in\Gamma}e^{-\|\gamma\|^2}.
~~~

At $b=1-O(\lambda)$ this costs at most $\exp(O(d\lambda))$. This proves (5).
