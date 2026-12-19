# The median half list from initial angular moments

For the [list of guesses for the first half](the-list-size-beyond-the-injective-digit-block-in-one-prime-cycle.md) one can replace the term $(d/2)\ln n$ by $(d/2)\ln(n/d)$ and two explicit sums through the first $d$ angular frequencies. This estimate has no inverse discriminant or minimum separation term. We bound the list size directly, including when the degree is much smaller than $\sqrt n$.

The same frequency estimate also gives a necessary condition on the root directions. For every fixed $0<\epsilon<1/3$, the first $\lceil d H^\epsilon\rceil$ moments must carry energy $\gg_\epsilon d H^{-1/3}\ln(1/H)$ as $H=\ln M(P)\to0$. The extra logarithm compared with the cutoff at order $d H^{1/3}$ in the [earlier moment estimate](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#a-necessary-signal-below-the-degree) comes from counting energy on multiple scales. The bounds hold for the directions alone as well as for the folded roots.

## The finite upper bound

Let $P$ be the monic irreducible polynomial of a nontorsion algebraic unit $\alpha$, of degree $d$ and $H\le1$. Use its $d$ roots $z_i$ and either choice

~~~math
    x_i=\frac{z_i}{|z_i|}
       \qquad\text{or}\qquad
    x_i=\frac{z_i}{|z_i|}\exp(-|\ln|z_i||).
~~~

At every integer $K\ge1$ put

~~~math
   s_l=\sum_{i=1}^d x_i^l,\qquad
   A_K=\sum_{l=1}^K\frac{|s_l|^2}{l},\qquad
   B_K=d^2+2\sum_{l=1}^{K-1}(1-l/K)|s_l|^2 .
~~~

Take independent length-$`n`$ fair binary sums $U,V$ at consecutive positions, with $n\ge d$. The readings are at $\alpha$, or in a prime cycle when the full binary partition agrees with that at $\alpha$. Write $Z=U+V$, $T=\mathsf H(U\mid Z)$ and let $L$ be the least number of guesses per total for success on at least half the words. Agreement of the full partition suffices because it also identifies the two half partitions by holding the other half fixed.

**Theorem.** Simultaneously for $1\le K\le n$,

~~~math
    \boxed{\displaystyle
        \max(T,\ln L)\le C d+\frac12 A_K
           +\frac{B_K}{2K}\left(1-\ln(1-e^{-2K/n})\right).}           \tag{1}
~~~

For example at $K=d$ this gives

~~~math
    \max(T,\ln L)\le
       \frac d2\ln(n/d)+C d+\frac12 A_d
          +\frac{\ln(n/d)+C}{d}
                    \sum_{l=1}^{d-1}(1-l/d)|s_l|^2.                  \tag{2}
~~~

Only the second angular sum carries the factor $\ln(n/d)$. For example if $\sum_{1\le l<d}|s_l|^2=O(d^2)$ and $A_d=O(d\ln(2n/d))$, the entire bound is $O(d\ln(2n/d))$. If $s_l=O(1)$ through $d$ and $\ln(n/d)=O(d)$, the upper bound is $(d/2)\ln(n/d)+O(d)$.

At the prime-cycle minima let $k,m,E_j$ be as in the [finite list test](the-list-size-beyond-the-injective-digit-block-in-one-prime-cycle.md#the-statistic). In the small-rate regime $k\ge d$ eventually. The estimate for the excess is

~~~math
  E_j\le\left[
     \frac d2\ln\frac{n}{dm^2}-(k-d)\ln m+C d
       +\frac12 A_d+
       \frac{\ln(n/d)+C}{d}\sum_{l=1}^{d-1}(1-l/d)|s_l|^2
              \right]_+.                                            \tag{3}
~~~

We can equally subtract $k\ln m$ from the minimum over $K$ of (1) before taking the positive part. The angular terms still need control at the minimizers.

## An ellipsoid giving the list directly

Divide the sums by $\alpha^n$ to put the cut at zero. In the integral power basis write $v_j$ for the column of $\alpha^j$. Set

~~~math
      M=\sum_{j=-n}^{-1} v_jv_j^{\mathsf T},\qquad
      N=\sum_{j=0}^{n-1} v_jv_j^{\mathsf T},\qquad
      C_*=(M^{-1}+N^{-1})^{-1},\qquad J=I+3 C_*.
~~~

The [affine predictor at this cut](the-covariance-bound-after-revealing-an-integer-coset.md) is

~~~math
            \widehat U=\mathbb E U+ M(M+N)^{-1}(Z-\mathbb E Z).
~~~

Here and below $U,V,Z$ use the rescaled coordinates. The residual $Y=U-\widehat U$ has mean zero and covariance $`C_*/4`$, since $`M-M(M+N)^{-1}M=C_*`$. It follows that

~~~math
            \mathbb E\,Y^{\mathsf T}J^{-1}Y
                  =\frac14\mathop{\mathrm{tr}}(J^{-1}C_*)\le d/12 .
~~~

For each total, list the attainable integer vectors $u$ such that

~~~math
        (u-\widehat U)^{\mathsf T}J^{-1}(u-\widehat U)\le d/6.
~~~

This succeeds on at least half the words by Markov's inequality. To count a nonempty list of size $l$ choose a uniform vector on it and add an independent uniform point of $[-1/2,1/2)^d$. The resulting differential entropy is $\ln l$ since the unit cells are disjoint up to boundaries. The expected squared distance to $\widehat U$ in the metric $J^{-1}$ is at most $d/6+\mathop{\mathrm{tr}}(J^{-1})/12\le d/4$. Transform by $J^{-1/2}$ and apply the Gaussian entropy bound at this trace. Thus

~~~math
       \ln L\le\frac12\ln\det J+\frac d2\ln(\pi\mathrm e/2).
~~~

The same inequality holds for $T$, with $\pi\mathrm e/6$ in place of $\pi\mathrm e/2$, by the cited covariance bound at modulus one. For median lists conditioned on a coordinate residue class modulo $m$ the same argument works with $`I+3 C_*/m^2`$, by dividing the residual and the lattice spacing by $m$ in that class. The success probability is averaged over all totals and classes.

### From the ellipsoid to the shifts

Let $D(a)$ be the logarithmic volume of the first $a$ coefficient shifts of $P$, with $D(0)=0$. For $w\ge d$ the sum of outer products on any $w$ consecutive powers has determinant $\exp(2D(w-d))$ by the [two Gram matrices](../2026-12-18/a-gram-determinant-upper-bound-on-the-first-bit-loss.md#the-two-gram-matrices) and unimodularity of a change of starting power. Since $N\succeq I$,

~~~math
 \begin{aligned}
      \det J
        &=\det C_*\,\det(3I+M^{-1}+N^{-1})
        \\ &\le4^d\frac{\det M\,\det N}{\det(M+N)}
                                  \det(I+M^{-1})
        \\ &=4^d\frac{\det(M+I)\det N}{\det(M+N)} .
 \end{aligned}
~~~

Adding $I$ to $M$ appends precisely the next $d$ columns. Thus

~~~math
     \frac12\ln\det J
          \le d\ln2 + D(n)+D(n-d)-D(2n-d)
          \le d\ln2+2D(n)-D(2n).                                   \tag{4}
~~~

For the last inequality the increments of $D$ decrease, since the exponential of the $a$-th increment is the minimum coefficient norm of $P$ times a real monic polynomial of degree $a-1$, and one can shift a minimizing polynomial. The increments are at least $H$ by Jensen and Parseval. Consequently $2D(n)-D(2n)\le D(n)-nH$. The direct list estimate uses the original disjoint blocks.

## A positive partition of the tail frequencies

For either choice of the $x_i$,

~~~math
       D(n)-nH\le d/2+dH+\frac12
                  \sum_{l=1}^{\infty}e^{-2l/n}|s_l|^2/l .            \tag{5}
~~~

This is the [angular Gram bound (7)](../2026-12-18/a-gram-determinant-upper-bound-on-the-first-bit-loss.md#an-abel-sum-of-the-conjugate-powers) with $n$ shifts and contraction $e^{-1/n}$. Briefly, after factoring out $e^H$ on the unit circle, the symbol uses the folded roots. Contracting all folded roots by $\rho=e^{-1/n}$ costs at most $d/2$ in log volume by $|1-\rho w|^2\ge\rho |1-w|^2$ for $|w|\le1$. The Cauchy determinant bound for the contracted symbol gives the sum on the right with folded moments. For directions, expand the sum as a sum of negative logarithms over ordered pairs. Undoing the radial contractions in those moments gives an upper bound with extra cost at most $dH$ by the same scalar inequality and $\sum_i|\ln|z_i||=2H$.

For $l\in\mathbb Z$ let $a_l=|s_{|l|}|^2$, including $a_0=d^2$. These are the Fourier coefficients of a positive measure. Indeed take the sum of Poisson probability measures at the $x_i$, with boundary points interpreted as atoms, and convolve with its reflection. With $w(l)=(1-|l|/K)_+$, positivity of the Fejér kernel gives, for every integer $h$,

~~~math
          \sum_{l\in\mathbb Z} w(l-h)a_l
                   \le\sum_{l\in\mathbb Z} w(l)a_l=B_K.             \tag{6}
~~~

The left side is an integral of that kernel times a character against this measure. Taking absolute values proves the claim.

For $l>K$, the translates $w(l-jK)$ for $j\ge1$ sum to one. In the first translate, bound $e^{-2l/n}/l$ by $1/K$. In each translate $j\ge2$ use the value at $(j-1)K$. By (6),

~~~math
        \sum_{l>K}\frac{e^{-2l/n}}{l}a_l
           \le\frac{B_K}{K}\left(1+
                      \sum_{j\ge1}\frac{e^{-2jK/n}}j\right)
           =\frac{B_K}{K}\left(1-\ln(1-e^{-2K/n})\right).
~~~

The initial part costs at most $A_K$, proving (1) by (4) and (5). Since $1-e^{-2u}\ge(1-e^{-2})u$ for $0\le u\le1$, this also gives (2) and (3).

## What a small log measure forces below the degree

Put $U=H^{-1/3}$ and suppose $H$ is sufficiently small. There is an absolute $C_0$ such that with $K_0=\lceil C_0d/U\rceil$, for either set of moments and **every** $K_0\le K\le d$,

~~~math
      \boxed{\displaystyle
              A_K\gg d U\big(1+\ln(K/K_0)\big).}                    \tag{7}
~~~

In fact, either $A_K\gg dU\ln U$, or at every $K_0\le h\le K$,

~~~math
                 \sum_{l\lt h,\ l\ge1}|s_l|^2\gg h d U .                \tag{8}
~~~

This uses $B_h$ in (6) with its diagonal term separated. At $K=\lceil d H^\epsilon\rceil$ for $0<\epsilon<1/3$ we have $\ln(K/K_0)\gg_\epsilon\ln U$, giving the claimed gain in energy.

**Proof.** Use $N=\lfloor c d U^4\ln U\rfloor$ with a sufficiently small fixed absolute $c>0$. The [degree-uniform fourth-root estimate (2)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) gives

~~~math
        D(N)+d\gg d(N/d)^{1/4}(\ln(N/d))^{3/4}
                   \gg c^{1/4}d U\ln U.
~~~

Since $NH\le c d U\ln U$, we obtain $D(N)-NH\gg dU\ln U$. The preceding proof of (1), starting at (5), now shows at every $1\le h\le d$ that

~~~math
      c_1 dU\ln U\le
       A_h+\frac{B_h}h\big(1-\ln(1-e^{-2h/N})\big)                  \tag{9}
~~~

for a fixed absolute $c_1>0$. The range in (7) is nonempty and $d/U\to\infty$ by [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4).

Fix $K$ in that range. If $A_K\ge(c_1/2)dU\ln U$, this proves (7) since $K/K_0\le U$. Otherwise for every $h$ between $K_0$ and $K$ the logarithmic factor on the right of (9) is $O(\ln U)$ and $A_h\le A_K$. We must have $B_h/h\ge c_2dU$ for an absolute $c_2>0$. Choose $C_0\ge2/c_2$, so the term $d^2/h$ accounts for at most half of this lower bound. The remaining term is at most $(2/h)\sum_{1\le l<h}|s_l|^2$, proving (8).

Finally write $F(h)=\sum_{l=1}^h|s_l|^2$. Partial summation gives

~~~math
            A_K=\frac{F(K)}K+
                       \sum_{h=1}^{K-1}\frac{F(h)}{h(h+1)}.
~~~

Applying (8) to the first term and to every $h\ge K_0$ in the sum proves (7).

At the selected multipliers of the list test, let $b$ be the binary entropy per position at length $2n$. If $b\to0$ then the partition lift and the [one-site collision bound (2)](../2026-12-18/a-width-independent-collision-ratio-for-a-fixed-number-of-binary-words.md) give $H\ll b$, since Shannon entropy dominates negative log collision probability. Thus for each fixed $0<\epsilon<1/3$,

~~~math
      A_{\lceil d b^\epsilon\rceil}
                     \gg_\epsilon d b^{-1/3}\ln(1/b) .               \tag{10}
~~~

Indeed $d b^\epsilon/K_0\gg b^{\epsilon-1/3}$ for large degrees. In particular a little-oh upper bound relative to the right side along an unbounded subsequence of the selected pairs would suffice for uniform exponential ordinary growth. The convergence $b\to0$ is forced under failure by the [minimum entropy criterion](a-tauberian-test-after-revealing-the-low-digits-of-the-first-half.md#one-experiment-at-each-dyadic-width). We have no unconditional upper bound excluding (10).
