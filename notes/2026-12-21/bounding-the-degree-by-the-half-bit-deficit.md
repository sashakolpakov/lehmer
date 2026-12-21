# Bounding the degree by the half-bit deficit

## An additive loss in the collision comparison

Use the [half-bit experiment](a-sharp-half-bit-bound-for-the-ratio-of-two-collision-counts.md#one-number-at-each-sample-size). Take $k\le n\le k^2$ with $n$ even, an $n$-bit prime $p$ and $x\bmod p$ of order greater than $p^{1/3}$. Write $q=k/n$. Each list $D$ consists of independent uniform positions in $[0,n)$ with replacement. Given the list, take a fair independent bit at each draw. Denote the collision entropy in bits of the sum of those bits times the corresponding powers of $y$ by $H_y(D)$. Put

~~~math
             \Delta=\frac12-\frac1k
                 \mathbb E\big[H_{x^2}(D)-H_x(D)\big]
                       \qquad (|D|=k).
~~~

Write $\Lambda$ for the integral relations on the full $n$ positions at $x$. For $t=(\ln2)/4$ take the greatest-rank minimizer $U$ over all sublattices of $\Lambda$ of

~~~math
          \ln\det U + t(n-\mathop{\mathrm{rank}}U),
                     \qquad b=n-\mathop{\mathrm{rank}}U .
~~~

Determinants of lattices mean covolumes in their spans. Let $B$ have binomial law with parameters $k,1/2$ and put $V=\min(B,k-B)$.

**Theorem.** Along any sequence with $k\to\infty$ and $\Delta\to0$ we have $q\to0$. There is a nontorsion algebraic unit $\theta$ of degree $d$ and log Mahler measure $H$ whose minimal polynomial vanishes at $x$ modulo $p$, with

~~~math
      \boxed{\begin{aligned}
          d&\le b,\qquad H\le(\tfrac12\ln2+o(1))q,
          \\ k\Delta&\ge \mathbb E|B-k/2|
                 +\left(\frac{\log_2(3/2)}4-o(1)\right)kq+c b .
      \end{aligned}}                                                   \tag{1}
~~~

One may take $c=2^{-27}$. In particular $d\ll k\Delta$ for a lift of the **given multiplier**. Also $\theta^2$ has degree $d$. The degree term is additional to the repeat loss and the fluctuation in the two half sizes. When $\Delta=O(q)$ this gives $d=O(kq)$, improving the [degree cutoff via powered classes](the-degree-and-measure-forced-by-one-large-sampling-probability.md#the-inverse-estimate) in this regime.

The new bound concerns the whole codimension $b$. We compare the logarithm of a mean collision probability at two sample sizes. At the smaller size the half-bit argument still ensures near saturation on one half of the squared list. At the larger size, integration by parts on the group of characters that annihilate $U$ forces an increase proportional to $b$.

## The lift and a bound on every coordinate projection

The [small deficit argument](a-sharp-half-bit-bound-for-the-ratio-of-two-collision-counts.md#how-a-small-deficit-forces-a-small-measure) gives $q\to0$ and the asserted measure estimate for the unit supplied by the common lift construction. Let $r$ be the greatest number of positions with distinct binary sums at $x$. In fact $r<16k$ eventually. Otherwise the exponential moment estimate there gives

~~~math
      (\tfrac12-\Delta) k\ln2
              \le\ln\mathbb E\,2^{k-H_x(D)}
              \le 4k^2/r\le k/4 ,
~~~

a contradiction. The left inequality uses $H_{x^2}\le k$ and Jensen. Thus the full log binary support is $o(n)$ by shattering. The [common lift proof](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#one-factor-for-every-selection) uses a greatest-rank minimizer at a threshold tending to infinity, all of whose rows vanish at $\theta$. By [nesting of minimizers](../2026-12-19/sampling-powers-by-successive-lattice-costs.md#lattice-comparisons) this holds for $U$ as well. The space of multiples of the minimal polynomial below degree $n$ has dimension $n-d$, so $d\le b$.

Let $E$ be the real orthogonal complement of $U$ in $\mathbb R^n$ and $\Pi$ the projection onto $E$. Set $p_i=\Pi e_i$ for the unit coordinate vectors, and $`\ell_i=\|p_i\|^2`$. We have

~~~math
              \sum_i\ell_i=b,\qquad
              \max_i\ell_i\le 2^{19}q                                  \tag{2}
~~~

eventually. Here is a direct application of the [dual sampling weights (2)](../2026-12-19/a-linear-error-on-the-initial-block-by-dual-sampling.md#a-weight-budget-from-sampling-a-dual-family). Their threshold $s$ is our $t$. Use one-based indexing in this paragraph and put $L=8192r\le n/4$ eventually. There are weights $a_j\ge0$ of sum at most $L$ such that for any $i>L$ and any vector $z$ perpendicular to the minimizer on the first $i$ positions,

~~~math
                           z_i^2\le\sum_{j\lt i}a_j z_j^2 .
~~~

For $y\in E$ and $i\ge n/2$, apply this estimate to the restrictions of $y$ to $h+1,\ldots,i$ for $0\le h<i-L$. They are eligible since the translated minimizer, padded with zeros, lies in $U$ by inclusion and multiplication by $x^h$. Averaging, each $y_j^2$ on the right gets weight at most $L/(i-L)$. Hence $`y_i^2\le 4L\|y\|^2/n`$. Reverse the list to handle the other half, since reversal up to scaling gives powers of $x^{-1}$ with the same $r$. Maximizing over unit vectors in $E$ proves (2).

## The collision comparison on the quotient by the minimizing lattice

Let $H_U(D)$ be the collision entropy in bits for the same fair bits, now summing the corresponding coordinate vectors modulo $U$. There is a homomorphism to the original reading, so $H_U(D)\ge H_x(D)$. We claim

~~~math
          0\le (\ln2)\,\mathbb E[H_U(D)-H_x(D)]\le o(b)
                             \qquad(|D|=k).                            \tag{3}
~~~

The relative error tends to zero as $q\to0$. This uses the actual multiplicities of the draws.

The lattice $U$ is primitive in $\Lambda$, since enlarging it in the same span would decrease its determinant. Put $\Gamma=\Pi\Lambda$. This lattice has rank $b$ and each rank-$`j`$ sublattice has determinant at least $e^{tj}$ by lifting its basis, adjoining $U$ and using optimality. In particular $e^{-t}\Gamma$ is weakly stable.

Fix the list, let $N_i$ be the multiplicities and put

~~~math
              A=\sum_i N_i p_i p_i^{\mathsf T}
                               \quad\text{on } E.
~~~

Let $Z$ be the difference of two independent bit sums in $\mathbb Z^n$. For $w\in\Lambda$, $\gamma=\Pi w$ and $v\in E$ we have

~~~math
 e^{\langle v,\gamma\rangle}\Pr(Z\in w+U)
          \le\Pr(Z\in U)\prod_i\cosh(v_i)^{N_i}
          \le\Pr(Z\in U)\exp(v^{\mathsf T}Av/2).
~~~

Indeed use the [one-displacement calculation (1)](../2026-12-20/ordinary-collision-probabilities-on-both-sides-of-a-prime-reduction.md#a-bound-for-a-single-displacement) with one factor for every draw. At coordinate angle $z_i$ in radians the absolute tilted factor is $\cos^2(z_i/2)+\sinh^2(v_i/2)$. After expansion, a term omitting $j$ cosine factors has remaining integral at most $2^j\Pr(Z\in U)$ since the omitted bit differences are independently zero with probability $2^{-j}$. This gives the first inequality. For the second use $\cosh u\le e^{u^2/2}$ and $v_i=\langle v,p_i\rangle$.

Take $`v=(s\,\mathrm{Id}+A)^{-1}\gamma`$ for $s>0$ and sum over cosets, which correspond bijectively to $\gamma\in\Gamma$. Then

~~~math
 \begin{aligned}
   2^{H_U(D)-H_x(D)}
      &\le\sum_{\gamma\in\Gamma}
             \exp\left(-\tfrac12\gamma^{\mathsf T}
                                  (s\,\mathrm{Id}+A)^{-1}\gamma\right)
      \\ &\le\det(\mathrm{Id}+A/s)^{1/2}
                   \sum_{\gamma\in\Gamma} e^{-\|\gamma\|^2/(2s)} .
 \end{aligned}
~~~

For the last inequality use Poisson summation on $E$. The prefactor relative to the isotropic Gaussian is the displayed determinant and every dual term is smaller or equal because $A$ is positive semidefinite. The [weakly stable Gaussian estimate (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) bounds the log of the last sum by $-b\ln(1-\exp(-e^{2t}/(4\pi\mathrm e s)))$. The expected log determinant is at most $`\mathbb E\mathop{\mathrm{tr}}(A)/s=qb/s`$ by (2). Take $s=\sqrt q$ to obtain (3).

Since all rows of $U$ vanish at $\theta$, (3) implies
$\mathbb E H_\theta(D)\le\mathbb E H_x(D)+o(b)$.
If $\theta^2$ had smaller degree, the degree ratio would be two. The even and odd parts of the sum at $\theta$ would give separate readings at $\theta^2$, by independence of $1,\theta$ over $\mathbb Q(\theta^2)$. Conditional on the list, their collision entropies would add. Their sublists have exactly the same marginal laws as the two halves of a uniform list at $\theta^2$ after translating back to zero. Combining those two halves can only decrease their joint collision entropy. This gives
$\mathbb E H_\theta(D)\ge\mathbb E H_{\theta^2}(D)\ge\mathbb E H_{x^2}(D)$.
But $b\le 2^{19}k$ by (2), contradicting the deficit hypothesis.

## The lower bound for the increase at the last draw

Use Haar probability on the annihilator of $U$ in the torus of $n$ angles in radians. With $z=(z_i)$ on this group put

~~~math
       W(z)=\frac1{2n}\sum_i(1+\cos z_i),\qquad
       Z_j=\int W(z)^j\,dz,\qquad \Phi(j)=-\ln Z_j.
~~~

Fourier orthogonality gives $Z_j=\mathbb E_{j,n}2^{-H_U(D)}$. Each bit difference has transform $(1+\cos z_i)/2$ and the draws are independent. The function $\Phi$ is concave on the nonnegative integers by Cauchy–Schwarz. Denote expectation under density $W^k/Z_k$ by $`\mathbb E_*`$. Every vector in $E$ generates translations preserving the Haar law. Integrating the divergence of $W^k\Pi\nabla W$ along $E$ gives

~~~math
   \sum_i \ell_i\mathbb E_*\cos z_i
    =\frac{k}{2n}\mathbb E_*
           \frac{\|\Pi(\sin z_i)_i\|^2}{W}
    \le 2k\mathbb E_*\frac{1-W}{W}.                                   \tag{4}
~~~

Indeed the trace on $E$ of the Hessian of $W$ is $-\sum_i\ell_i\cos z_i/(2n)$, and $\sum_i\sin^2 z_i\le2\sum_i(1-\cos z_i)=4n(1-W)$. This differentiation works on every component of the annihilator, regardless of torsion. Terms divided by $W$ are integrated after multiplying by $W^k$, with $k\ge2$.

The left side of (4) is at least $`b-2n\max_i\ell_i\,\mathbb E_*(1-W)`$. Since $0\le W\le1$, (2) gives

~~~math
        b\le 2(1+2^{19})k
              \left(\frac{Z_{k-1}}{Z_k}-1\right).
~~~

Using $b\le 2^{19}k$ again and $\ln(1+u)\ge u/2$ for $0\le u\le1$ yields

~~~math
    \Phi(k)-\Phi(k-1)\ge 2^{-22} b/k,\qquad
    \Phi(k)-\Phi(\lfloor0.8k\rfloor)\ge 2^{-25} b .                     \tag{5}
~~~

The second inequality uses concavity.

## Comparison with the two halves

Put $j=\lfloor0.8k\rfloor$ and $f(s)=\mathbb E_{s,n/2}H_{x^2}$. The [one-coordinate inequality (5)](a-sharp-half-bit-bound-for-the-ratio-of-two-collision-counts.md#a-one-coordinate-inequality) applied at the prime with retention $0.7<1/(2\ln2)$ gives

~~~math
       \frac{\Phi(j)}{\ln2}
          \ge-\log_2\mathbb E_{j,n}2^{-H_x(D)}
          \ge \mathbb E f(U'),\qquad U'\sim\mathrm{Bin}(j,0.7).
~~~

The first inequality holds by reduction for every list. To see the second, apply the Fourier comparison to the two parity classes, then iterate the one-coordinate inequality on the list of length $j$ in width $n/2$. The additive cost $(1-0.7)j$ in normalized log collision cancels the expected number of discarded positions upon reverting to collision entropy.

Split the $k$ draws at the square between the two half intervals. As in the [imbalance estimate](a-sharp-half-bit-bound-for-the-ratio-of-two-collision-counts.md#a-saving-even-at-arbitrarily-large-widths), we have

~~~math
          \mathbb E H_{x^2}(D)\le\mathbb E[f(V)+f(k-V)] .
~~~

Taking $U'$ independent of $B$, the event $U'<k-V$ has probability $O(e^{-c_0 k})$ for some absolute $c_0>0$, by binomial tails at $0.53k$. Since $f$ is nondecreasing and bounded above by its argument,

~~~math
          \mathbb E H_{x^2}(D)-\Phi(j)/\ln2
                   \le\mathbb E f(V)+O(k e^{-c_0 k}).
~~~

Finally (3), Jensen and (5) give

~~~math
     \mathbb E H_x(D)
         \ge \big(\Phi(j)+2^{-25} b-o(b)\big)/\ln2 .
~~~

Consequently $k\Delta\ge k/2-\mathbb E f(V)+c b$ eventually, for example with $c=2^{-27}$ since $b\ge d\ge1$.

On a list of length $V$ in width $n/2$, each position used exactly twice contributes at least $\log_2(3/2)$ to the deficit from $V$ bits. This follows by forming collisions separately on each such pair and on the remaining positions. Given $V$ the expected number of double positions is

~~~math
                \frac{\binom V2}{n/2}(1-2/n)^{V-2}
~~~

for $V\ge2$, and zero otherwise. Its mean is $(1/4+o(1))kq$ since $V/k\to1/2$ in probability, $V\le k/2$ and $q\to0$. This gives (1).

Let $h(m)$ denote the least log measure among nontorsion units of degree at most $m$. Using $q\ge (2/\ln2-o(1))H$ in (1) and $d\le b\le k$ eventually gives

~~~math
       \Delta\ge \frac{\mathbb E|B-k/2|}{k}
          + \min_{2\le m\le k}
             \left\{\left(\frac{\log_2(3/2)}{2\ln 2}-o(1)\right)h(m)
                          +\frac{c m}{k}\right\}.
~~~

Here the error is independent of the variable $m$ in the minimum. This charges the degree and measure of the same unit. The possibility of vanishing deficit with $d=o(k)$ and $q\to0$ remains open.
