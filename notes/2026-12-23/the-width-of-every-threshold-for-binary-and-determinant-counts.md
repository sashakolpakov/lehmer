# The width of every threshold for binary and determinant counts

## Two finite minima

Let $`S_P(n)`$ be the natural logarithm of the number of binary remainders in $n$ places modulo a monic irreducible polynomial $P$ of a nontorsion algebraic unit. For a monic integral polynomial $G$ with unit constant term put

~~~math
    D_G=\deg G,\qquad H_G=\ln M(G),\qquad
    f_G(n)=\tfrac12\ln\det\mathrm{Gram}(G,TG,\ldots,T^{n-1}G),
    \qquad E_G(n)=f_G(n)-nH_G .
~~~

Use coefficient vectors and write $M(G)$ for Mahler measure. At every integer width $n\ge2$ take

~~~math
   s(n)=\min_P S_P(n)/n,\qquad
   t(n)=\min_{\substack{D_G\le n\\ G\ \mathrm{has\ a\ nontorsion\ root}}}
                         f_G(n)/n .
~~~

The first minimum is attained by integrality of the counts. At all sufficiently large widths it also gives the [binary minimum](the-relative-drops-carried-by-two-ordinary-readings.md#finding-a-short-interval-with-little-decrease) on primes of bit length $`n^3`$ with multiplier order at least $`n^3`$. The [second minimum](../2026-12-22/a-summable-degree-cost-at-the-minimum-shift-determinant.md#a-finite-minimization-at-each-width) is attained by a finite search using the coefficient bound from any upper bound on the log measure. One can use the shift cost per position of a fixed eligible quadratic. Jensen on the orthogonalized monic shifts gives $`H_G\le f_G(n)/n`$. Each $`E_G`$ is nonnegative, nondecreasing and concave from zero since translating a test for one shift makes it available at the next one. In particular $t(n)$ is nonincreasing.

For $`y>0`$ put

~~~math
      N_s(y)=\min\{n\ge2:s(n)\le y\},\qquad
      N_t(y)=\min\{n\ge2:t(n)\le y\},
~~~

using infinity for an empty set.

**Theorem.** There are absolute $`C>0`$ and $`0<\delta<1`$ such that at every sufficiently small positive $y$ the two widths are either both infinite or both finite, with

~~~math
     \boxed{\displaystyle
       (1-Cy^\delta)\,N_t(y)\ \le\ N_s(y)
                \ \le (2+Cy^\delta)\,N_t(y).}                          \tag{1}
~~~

In fact if $s(n)\le y$, then $t(m)\le y$ for **every** integer $`m\ge(1+Cy^\delta)n`$. If $t(n)\le y$, then $s(m)\le y$ for **every** integer $`m\ge(2+Cy^\delta)n`$. No monotonicity of $s(n)$ at adjacent integers is needed.

On the dyadic subsequence write $`n_i=2^i`$, $`s_i=s(n_i)`$, $`t_i=t(n_i)`$. The logarithmic decreases

~~~math
                 A_i=\ln(s_i/s_{i+1}),\qquad
                 B_i=\ln(t_i/t_{i+1})
~~~

are nonnegative. At all sufficiently late indices in the small-rate range we have

~~~math
   \boxed{\begin{aligned}
      t_{i+1}&\le s_i,\qquad s_{i+2}\le t_i,
      \\ (t_i-s_i)_+&\ll s_i^\delta(s_i-s_{i+1}),
      \\ (s_{i+1}-t_i)_+&\ll t_i^\delta(t_i-t_{i+1}).
   \end{aligned}}                                                     \tag{2}
~~~

In particular every determinant decrease can be split between its own index and the next one to give the binary decreases up to an absolutely summable error. There are $`0\le p_i\le B_i`$ and real $`e_i`$ such that

~~~math
   \boxed{\begin{aligned}
        A_i&=(B_i-p_i)+p_{i-1}+e_i-e_{i+1},
        \\ \sum_{i\ge J}\frac{|e_i|}{s_i^\eta}
                   &\ll_\eta s_{J-1}^{\delta-\eta}
                    \qquad (0\le\eta<\delta).
   \end{aligned}}                                                     \tag{3}
~~~

Take $J$ sufficiently large with $`s_{J-1}`$ sufficiently small. This comparison has no error depending on the number of indices a rate band occupies. It allows the series of decreases to diverge.

## From a determinant minimizer to binary counts

Write $t=t(n)$, take a minimizing $G$ and set $`D=D_G`$, $`H=H_G`$, $`Y=E_G(n)=n(t-H)`$, $\ell=\ln(1/t)$. Use small $t$. The [degree cost estimate (1)](../2026-12-22/a-summable-degree-cost-at-the-minimum-shift-determinant.md#a-finite-minimization-at-each-width) supplies an absolute $`\delta_0>0`$ such that

~~~math
       D\ell\ll t^{\delta_0}Y,\qquad
       0\lt Y\ll n(t(n)-t(2n)).                                        \tag{4}
~~~

In particular $D=o(Y)$ and $n/D\to\infty$ since $Y\le nt$. Uniformly for $n\le m\le 4n$, the [angular width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives

~~~math
             E_G(m)-Y\ll D+Y/\ln(n/D)=o(Y).                          \tag{5}
~~~

Indeed apply it to the two capped maxima, each within half the degree of its excess, with the energy bounded by twice the earlier maximum.

Let $`S_G(m)`$ also denote the log count modulo a possibly reducible $G$. We claim that on this whole interval

~~~math
           S_G(m)\ \le\ mH+2Y+O(t^{\delta_1}Y)                        \tag{6}
~~~

for some absolute $`\delta_1>0`$. We use two different estimates for the same volume.

If $\ln(n/D)\le Y/D$, the [projected cube bound](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width) gives

~~~math
 \begin{aligned}
    S_G(m)
       &\le f_G(m-D)+D\ln2+\tfrac12\ln\binom mD
       \\ &\le mH+E_G(m)+\tfrac12 D\ln(n/D)+O(D)
           \le mH+(3/2+o(1))Y .
 \end{aligned}
~~~

Here the first $D$ power columns in the remainder matrix form the identity. Disjoint unit cells over the remainders fit in twice its zonotope, and Cauchy–Schwarz compares the sum of the absolute maximal minors with their Euclidean norm. The last inequality uses (5). This leaves a fixed margin in (6).

If $`\ln(n/D)>Y/D`$, (5) gives the stronger $`E_G(m)\le Y+O(D)`$. Use the [radial volume bound (8)](../2026-12-19/the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#an-upper-bound-from-the-recurrence-space), which applies to integral monic unit polynomials with multiplicities, at width $m\ge D$. It gives

~~~math
   S_G(m)\le mH+2E_G(m-D)
               +O\!\left(D\left(1+H+\ln(1+E_G(m-D)/D)\right)\right).
~~~

Since $D\ln(1+Y/D)\ll\sqrt{DY}$, (4) proves (6) with $`\delta_1=\delta_0/2`$. This second case allows arbitrarily large $\ln(n/D)$. Using the binomial bound here would have reintroduced the logarithmic loss.

Taking any nontorsion irreducible factor of $G$ gives $`ms(m)\le S_G(m)`$. Consequently $s(m)\le t$ on $`(2+C t^{\delta_1})n\le m\le4n`$, choosing an absolute $C$ large enough. The same estimate works at every larger $m$ by applying (6) at another starting width. Indeed for $`m>4n`$ take $v=\lceil m/4\rceil\ge n$, so that $t(v)\le t$ and $`(2+C t(v)^{\delta_1})v\le m\le4v`$ for small $t$. At $m=2n$, (6) gives

~~~math
         (s(2n)-t(n))_+\ll t^{\delta_1}Y/n .
~~~

Together with (4) this gives the final inequality of (2). At the original width we also have $`(s(n)-t(n))_+\ll Y/n`$.

## From a binary minimizer to determinant counts

Fix a minimizing $P$ at $n$, write $s=s(n)$ and $S=ns$. Take $s$ small. At penalty $u=\ln\sqrt2$ let $M$ be the greatest-rank minimizer among integer sublattices of the kernel of the reading at $P$. Use

~~~math
  k=n-\mathrm{rank}\,M,\qquad B_u=\ln\det M+uk .
~~~

Here the determinant means covolume in the span. Take $G$ to be the primitive polynomial gcd of the rows of $M$, with positive leading coefficient, and put $`D=D_G`$, $`H=H_G`$, $X=S-nH$. The [ordinary minimum estimates (4)](a-summable-doubling-bound-at-every-ordinary-minimum.md#from-an-ordinary-minimizer-to-a-polynomial) give $P\mid G$, $G$ monic with unit constant term, and for some absolute $`\rho>0`$,

~~~math
    1\le D\le k\ll s^\rho X,\qquad
    0\lt X\ll n(s(n)-s(2n)),\qquad H\lt s .
~~~

The [growing penalty bound (1)](a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#a-bound-for-one-recurrence) gives $`B_u\le S+O(s^{1/20}X)`$ by monotonicity in the penalty. We need a bound with leading coefficient one on the excess. The [return to the full shift lattice](the-lattice-cost-above-the-fitted-measure.md#returning-to-the-full-shift-lattice) gives some $0\le j\le k$ with

~~~math
              E_G(n+j-D)\le B_u-nH+uk .
~~~

Since $`D\ll s^\rho X\ll ns^{1+\rho}`$, monotonicity and concavity from zero give $`E_G(n)\le (1+O(D/n))E_G(n+j-D)`$. Thus for $`\delta_2=\min(\rho,1/20)`$,

~~~math
                    E_G(n)\le X+O(s^{\delta_2}X).                    \tag{7}
~~~

This uses the binary optimizer at the original penalty throughout. The trial $G$ for $t(n)$ yields $`(t(n)-s(n))_+\ll s^{\delta_2}(s(n)-s(2n))`$.

For $0\le h\le n$ we use the [tangent bound (7) and mean estimate (6)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) on the angular maximum. They give

~~~math
             E_G(n+h)-E_G(n)\ll D+\frac{h}{n}\frac{X}{\ln(n/D)} .
~~~

Indeed the change of the maximum is bounded by $h$ times the mean potential at $n$. That mean times $n$ is at most a constant times the energy there divided by $\ln(n/D)$. The energy is $`O(E_G(n)+D)=O(X)`$, and replacing maxima by excesses costs $O(D)$. The estimates are uniform in the contraction of the roots used there, so passage to the limit is valid. The size hypothesis $n/D$ large follows from the degree bound above. We obtain

~~~math
 f_G(n+h)\le (n+h)s
       -\frac hn X\left(1-O(1/\ln(n/D))\right)
       +O(s^{\delta_2}X).
~~~

Thus $t(n+h)\le s$ for $`C s^{\delta_2}n\le h\le n`$ with $C$ sufficiently large. For larger widths use monotonicity of $t$. This proves the other half of the transfer.

## The first crossings

Decrease $\delta$ to a common positive exponent below one in the two transfers. For $s(n)\le y$ we have $n\ge(\ln2)/y$ by the two distinct constant bits. For $t(n)\le y$ we have $n\ge(\ln\sqrt2)/y$ since $`f_G(n)\ge f_G(1)\ge\ln\sqrt2`$ for every trial. Thus arbitrarily small thresholds only involve large widths. Applying the transfers at each first crossing shows that either neither occurs or both occur. Rounding a scaled width up costs a relative $O(y)$, which is absorbed into $`O(y^\delta)`$. This proves (1) and the two statements for later widths. At the dyadic widths the transfers and their positive-part estimates give (2).

For clarity, at each width with either rate sufficiently small the two rates are comparable. If $s$ is small then (7) gives small $t$ and conversely if $t$ is small then (6) at $m=n$ gives small $s$. In fact $`t\le (1+O(s^\delta))s`$ and $`s\le (2+O(t^\delta))t`$ already suffice. Also $`s_i/2\le s_{i+1}\le s_i`$ by inclusion of prefixes and concatenation after minimizing. Together these facts bound the ratios of consecutive $`t_i`$ above and below on the indicated tail.

## How the decreases move

Put $`\gamma_i=\ln(s_i/t_i)`$ and define

~~~math
          p_i=\min\{B_i,(\gamma_{i+1})_+\},\qquad
          e_i=\gamma_i-p_{i-1}.
~~~

The excess of $`\gamma_i`$ over $`B_{i-1}`$ is $`\ln(s_i/t_{i-1})`$. Consequently (2) and the ratio bounds imply

~~~math
   |e_i|=(-\gamma_i)_++(\gamma_i-B_{i-1})_+
        \ll s_i^{\delta-1}(s_i-s_{i+1})
             +t_{i-1}^{\delta-1}(t_{i-1}-t_i).
~~~

After division by $`s_i^\eta`$, compare with the integrals of $`v^{\delta-\eta-1}`$ on the successive rate intervals for each sequence. They have disjoint interiors within each sequence and $`t_{J-1}\asymp s_{J-1}`$. This proves the error estimate in (3). The identity is $`A_i=B_i+\gamma_i-\gamma_{i+1}`$.

For example, for any consecutive interval $J\le i\le K$ in this range,

~~~math
       \sum_{i=J}^{K-1} B_i-O(s_{J-1}^\delta)
            \ \le\ \sum_{i=J}^K A_i
            \ \le\ \sum_{i=J-1}^K B_i+O(s_{J-1}^\delta).               \tag{8}
~~~

This follows by allowing each nonnegative $`p_i`$ to move just one step. In particular (8) applies to an entire [binary rate band](two-sided-control-of-the-abel-sum-by-integer-indices.md#the-abel-and-tauberian-steps) or a determinant rate band regardless of its length.

There is also a direct Abel estimate. Let $`U_i`$ be either $`s_i`$ or $`t_i`$ and put $`F_U(z)=\sum_{i\ge J}\ln(U_i/U_{i+1})z^i`$ for $`|z|<1`$. Then

~~~math
 \begin{aligned}
      F_s(z)-F_t(z)
          &=\gamma_J z^J+(z-1)\sum_{i\ge J} \gamma_{i+1}z^i,
      \\ \big|F_s(z)-F_t(z)-\gamma_J z^J\big|
          &\ll_J |1-z|\ln\frac{e}{1-|z|}.
 \end{aligned}                                                        \tag{9}
~~~

Indeed $`\sum_{i=J}^K|\gamma_{i+1}|\le\ln(t_J/t_{K+1})+O(s_{J-1}^\delta)`$ by (3). This is $`O_J(\ln(K+2))`$ by the [unit degree lower bound (3)](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#the-minimum-over-units), since $`s_i\gg(\ln i/i)^3`$ in the small-rate range. Summation by parts against $`|z|^i`$ gives (9), using concavity of the logarithm on the geometric average of the partial sums.

The comparisons remove any unbounded displacement in the widths and locate the total decrease on each interval to within its boundary terms. They do not bound that total independently of the rates. Excluding divergence of the positive series is still open.
