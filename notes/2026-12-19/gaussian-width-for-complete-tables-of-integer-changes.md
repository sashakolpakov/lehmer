# Gaussian width for complete tables of integer changes

The [simultaneous matchings](simultaneous-matchings-for-all-prescribed-middle-residues.md) give all requests on almost every pair of words, keeping the number of preimages bounded. How much must the integer lifts depend on the starting words? We give a lower bound even if a proposed table of lifts has no restrictions on its dependence on the request.

## An upper bound on the common set of starts

Let $\alpha$ be an algebraic unit of degree $d\ge2$, with $H=\ln M(\alpha)\le1$. Take $N\ge d$ and pairs of binary words on $[-N-d,-d)$ and $[2d,2d+N)$. Let $E$ be a set of pairs of uniform probability $p>0$. Fix $q\ge2$ distinct integer polynomials $Z_1,\ldots,Z_q$ of degree below $d$, independently of the pair. Suppose that for each $i$ there is a map on $E$ to pairs of words on the same intervals with at most $K$ preimages per output that increases **both readings at the unit** by $Z_i(\alpha)$. Then

~~~math
       \boxed{\displaystyle
             \ln(K/p)\ \ge\ c\sqrt{\frac{d\ln q}{N\ln(2N)}} .}        \tag{1}
~~~

There is no bound on the sizes of the integer coefficients. In particular if $q$ is exponential in $d$ and $N$ is $d$ times a power of $\ln d$, the probability for any fixed table and bounded $K$ is at most $\exp(-d^{1/2-o(1)})$.

## Scaling the two blocks together

Write $z_i$ for the conjugates of $\alpha$, and put $u_i=z_i$ on $|z_i|\le1$ and $u_i=1/\bar z_i$ otherwise. We need the row sum estimate

~~~math
       \sum_{i,j}\min(N,2/|1-u_i\bar u_j|)\ll Nd\ln(2N).             \tag{2}
~~~

Interpret the minimum as $N$ at a zero denominator. For $t\ge2$ set $r=1-1/t$. We have

~~~math
  \sum_{k\ge1}\frac{r^k}{k}\left|\sum_i u_i^k\right|^2
      =-\sum_{i,j}\ln|1-r u_i\bar u_j|
      \le d\ln t+2(d-1)H+O(d^2/t).
~~~

Indeed the diagonal costs at most $d\ln t$. Off the diagonal use $|1-rv|\ge r|1-v|$ on the unit disk and

~~~math
     |z_i-z_j|\le\max(1,|z_i|)\max(1,|z_j|)|1-u_i\bar u_j|.
~~~

The product of the distances over ordered distinct pairs is the absolute discriminant and is at least one. These are the [folded root estimates](../2026-12-18/two-angular-cutoffs-for-the-correlations-between-distinct-powers.md#the-quadratic-form-at-one-cutoff).

Apply the bound with radius $\sqrt r$. Since $\sup_{k\ge1} kr^{k/2}\ll t$,

~~~math
  \sum_{i,j}\frac{1-r^2|u_i\bar u_j|^2}{|1-r u_i\bar u_j|^2}
      =d^2+2\sum_{k\ge1}r^k\left|\sum_i u_i^k\right|^2
      \ll d^2+td\ln(2t).
~~~

Each summand with $|1-u_i\bar u_j|\le1/t$ is at least $t/4$. Thus the number of such pairs is $O(d^2/t+d\ln(2t))$. Sum over dyadic $t$ from 2 through the first power of two at least $N$, weighting by $t$. The other pairs cost $O(d^2)$. Since $N\ge d$, this proves (2).

Form a complex matrix $V$ with one row for each conjugate and one column for each outside site. In row $i$ evaluate only the right block at $z_i$ when $|z_i|\le1$, and only the left block when $|z_i|>1$. Set the unused entries to zero. Then

~~~math
             |(VV^*)_{ij}|\le\min(N,2/|1-u_i\bar u_j|).
~~~

Indeed different blocks have disjoint supports and within a block the entries come from a geometric progression, possibly conjugated, with initial modulus at most one. Let $D$ be diagonal with entries $D_i$ the sums of these upper bounds in each row. The matrix $B=D^{-1/2}V$ has operator norm at most one, since $`VV^*\preceq D`$ by applying $2|a b|\le |a|^2+|b|^2$ to the cross terms. Regard its output as a real vector of real and imaginary parts.

For a uniform pair the centered output is $X=B\epsilon/2$ with independent fair signs. Any common integer change $Z$ translates it by the real form of

~~~math
                  a(Z)=(Z(z_i)/\sqrt{D_i})_{i=1}^d .
~~~

For distinct polynomials in the table their difference $F$ has nonzero algebraic norm of absolute value at least one. Hence by both arithmetic-geometric mean inequalities and (2),

~~~math
    \|a(F)\|^2\ge d\left(\prod_i |F(z_i)|^2/D_i\right)^{1/d}
       \ge \frac{d^2}{\sum_i D_i}\gg \frac d{N\ln(2N)}.              \tag{3}
~~~

## A common set of starts controls Gaussian width

Here is a real-variable estimate. Let $X=B\epsilon/2$ for any real contraction $B$, and let $\mu$ be its law. Suppose a law $\nu$ and a finite set $A$ containing zero satisfy

~~~math
          \nu(\,\cdot-a)\le e^u\mu\qquad(a\in A).
~~~

Then, for a standard Gaussian vector $g$,

~~~math
            W=\mathbb E\max_{a\in A}\langle g,a\rangle\ll u .         \tag{4}
~~~

Write $`R=\max_{a\in A}\|a\|`$ and $h(v)=\max_{a\in A}\langle v,a\rangle$. The sign moment bound gives $`\mathbb E\exp\langle v,X\rangle\le\exp(\|v\|^2/8)`$. Applying Jensen to the translated laws with $Y\sim\nu$ gives $`\|\mathbb EY+a\|\le\sqrt{u/2}`$, by optimizing $v$. Thus $R^2\le2u$.

We also have, for either sign,

~~~math
           \mathbb E h(\pm Y)
             \le c_0(W+C R\sqrt u),\qquad c_0=\sqrt{\pi/2}/2.         \tag{5}
~~~

Indeed for $t>0$ the expectation of $\exp(t h(\pm Y))$ is at most $e^u$ times the corresponding expectation at $X$. Replace the signs by independent standard Gaussians divided by their mean absolute value. Jensen conditional on their signs increases this expectation. Add independent centered Gaussian noise to complete the covariance to $c_0^2 I$, which again increases it. Finally

~~~math
            \mathbb E\exp(t(h(g)-W))\le\exp(\pi^2 t^2 R^2/8).
~~~

To see the last inequality, replace $W$ by $h(g')$ for an independent Gaussian using Jensen. Express $h(g)-h(g')$ as the integral of the derivative along $g'\cos s+g\sin s$ for $0\le s\le\pi/2$. Jensen on this interval bounds the exponential moment by the average moment of $\pi/2$ times the derivative. At each fixed $s$ the velocity is a standard Gaussian independent of the point, so the derivative conditionally has variance at most $R^2$ and mean zero. The maximum of finitely many linear forms is Lipschitz, and ties of distinct forms have Gaussian probability zero. Taking logarithms and optimizing $t$ proves (5).

Now take $T=Y+\sigma g$ independently and write $f$ for its density. The translated densities $`f(\,\cdot-a)`$ are bounded by $e^u$ times the single density obtained by smoothing $\mu$ with the same Gaussian. Thus

~~~math
    u\ge\mathbb E\ln\max_{a\in A}\frac{f(T-a)}{f(T)}
      \ge \frac{\mathbb E h(T-\mathbb E[Y\mid T])-R^2/2}{\sigma^2}.
~~~

The first inequality follows by integrating the maximum and applying Jensen. The second follows by writing each density ratio as the posterior expectation given $T$ of $`\exp((\langle T-Y,a\rangle-\|a\|^2/2)/\sigma^2)`$ and using Jensen again. By subadditivity and conditional Jensen the numerator is at least

~~~math
               \sigma W-\mathbb E h(-Y)-\mathbb E h(Y)-R^2/2 .
~~~

Taking $\sigma=4$ and using (5) and $R^2\le2u$ gives (4).

## Applying the estimate

Take $\nu$ to be the law of $X$ on $E$ and $A$ the scaled displacements together with zero. Counting preimages gives the required domination with $u=\ln(K/p)$. If the $q$ specified members have pairwise separation at least $\delta$, their Gaussian width is at least $c\delta\sqrt{\ln q}$. For completeness, compare their Gaussian linear forms with $q$ independent centered Gaussians of variance $\delta^2/2$. Interpolate between these independent vectors of forms by $`\sqrt t\,U+\sqrt{1-t}\,V`$, with $U$ the original forms and $V$ the comparison vector. For the smooth maximum $\lambda^{-1}\ln\sum_i e^{\lambda x_i}$, Gaussian integration by parts gives derivative of the expectation

~~~math
        \frac\lambda4\sum_{i,j}\mathbb E[p_i p_j]
          \left(\mathbb E(U_i-U_j)^2-\mathbb E(V_i-V_j)^2\right)
          \ge0 ,
~~~

where $p_i=e^{\lambda x_i}/\sum_j e^{\lambda x_j}$ at the interpolation point. Let $\lambda$ tend to infinity. The expected maximum of the independent variables is at least $c\delta\sqrt{\ln q}$ by the Gaussian tail bound, or by comparing half the expected range to the largest absolute difference in $\lfloor q/2\rfloor$ independent pairs. Combining this with (3) and (4) proves (1).

## Consequence for the integer corrections

Take the [entropy minimizers](simultaneous-matchings-for-all-prescribed-middle-residues.md#at-the-entropy-minimizers) at $n=2^j$, with $b=O((\ln j/j)^3)$ and lifted degree $d$. Use the outside length $N=\lceil d j^4\rceil$ for this experiment. The lifted unit has $H\ll b$ by the [prefix slope argument](longer-gaps-from-the-slope-of-a-short-prefix.md#an-upper-bound-at-every-short-prefix). At the new length its entropy rate is still $O((\ln j/j)^3)$ by the [embedding estimate](../2026-12-18/the-self-dual-theta-ratio-at-the-full-binary-width.md#one-terminal-ratio-at-the-fixed-point), since the log support is at most $NH+O(d\ln(2N))$ and $\ln N=O(j)$. Reducing at the same prime can only decrease entropy. Conversely every required equality of readings lifts, since after clearing negative powers any nonzero value has norm at most

~~~math
          \exp\big(O(d\ln(Nj)+(N+d)H)\big)\lt p_{\rm prime}
~~~

for heights polynomial in $j$, using $d\le2n$ and prime bit length $4n^2$. Thus the simultaneous matchings apply with $m=2$ and $L=\lceil C_1 j\rceil$. They give maps with at most two preimages for all $2^{d-o(d)}$ requests on the same set of starts of probability $1-o(1)$.

Fix such maps, and record for each starting pair the full table of integer lifts they use. On any one fiber of this record (1) applies with $K=2$ and $\ln q\gg d$, since the lifts are distinct modulo two on $I$. Thus the probability of every particular table is at most

~~~math
                   2\exp(-c\sqrt d/j^{5/2}).
~~~

Here $\ln d\gg j$ follows from $H\ll(\ln j/j)^3$ and the [lower bound for the discriminant loss](../2026-12-18/two-angular-cutoffs-for-the-correlations-between-distinct-powers.md#the-bound-below-the-degree) together with $\rho\le\tfrac12\ln d+H$. In particular no list of $\exp(o(\sqrt d/j^{5/2}))$ tables suffices for these maps on a positive proportion of the starts. The estimate allows arbitrary variation with the request inside each table, even on the uncontrolled edge sites. It leaves open an upper bound on how many tables are needed, and does not prove uniform growth.

The [translated box construction](simultaneous-matchings-for-all-prescribed-middle-residues.md#one-translated-integer-box-for-almost-all-entries) also applies in this example since $L^2 b=O((\ln j)^3/j)$ at the new length. Thus one can require, for each parity request, that all but $o(1)$ of starts give the requested zero and signed unit coefficients up to total absolute error $o(d)$. The bound on preimages becomes three and the factor two in the last probability estimate becomes three. The lower bound on the number of tables still holds with this sparse error condition.
