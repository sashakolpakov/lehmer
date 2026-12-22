# The angular distribution of zeros from biased binary sums

For an $n$-bit prime $p$ and a multiplier $x$ of order at least $n$ put

~~~math
       F=\{0,\ldots,n-1\},\qquad
       B=\log_2\#\left\{\sum_{i\in A}x^i\bmod p:A\subseteq F\right\},
                       \qquad b=B/n .
~~~

The [polynomial of ordinary subset counts](two-radii-and-the-zeros-of-the-polynomial-of-ordinary-subset-counts.md#one-sufficient-strict-inequality) gives two radii and an annulus between them. Here we use the very same binary sums with rational probabilities on the bits. One integer polynomial per input gives an exact limit for every fixed angular sector outside a first radius. We do not assume any equidistribution of the arguments of the zeros.

## The finite polynomial

Choose the following fixed probability law on rational biases in $(0,1/2)$. First take $j\ge1$ with probability $2^{-j}$ and then take a uniform choice from

~~~math
                \left\{\frac{2l-1}{2^{j+1}}:1\le l\le 2^{j-1}\right\}.
~~~

For each $k\ge1$ take a list of $k$ biases. Keep $\lfloor k/2^{2j-1}\rfloor$ copies of each entry at level $j$ and fill the remaining places with $1/4$. Sort in decreasing order. Only finitely many levels contribute. The empirical laws converge in total variation to the fixed law, by first retaining any fixed number of levels. Let $\nu$ be the distribution of the binary entropy **in bits** of a bias under that fixed law. It has atoms dense in $(0,1)$ and no mass at either end.

At a $k$-set $A\subseteq F$, assign the list to its positions in increasing order, allowing any cyclic shift of the list. Use independent bits of these means and read their sum with weights $x^i$ modulo $p$. Let $L(A)$ be the smallest number of residues carrying at least half the probability, minimized also over the $k$ shifts. Set $L(\varnothing)=1$. Form

~~~math
                         P(z)=\sum_{A\subseteq F} L(A)z^{|A|}.
~~~

The coefficients require only integer counts and rational comparisons. All choices concern the positions of the same $n$ powers.

## A sector test for uniform growth

Fix an arc $I$ of the unit circle of positive normalized length $\gamma$. Uniform exponential growth is equivalent to the following bound for some fixed $u>0$ and $`C<\infty`$ at infinitely many bit lengths, at every eligible input of each such length,

~~~math
   \boxed{\displaystyle
      \#\{\zeta:P(\zeta)=0,\quad |\zeta|\lt u,\quad
                  \zeta/|\zeta|\in I\}\le C B.}                      \tag{1}
~~~

All counts include multiplicity. This works even for an arc separated from the positive real axis. The upper bound remains open. Under growth it is immediate by the degree $n$.

Under failure take the [selected inputs](two-radii-and-the-zeros-of-the-polynomial-of-ordinary-subset-counts.md#the-real-argument-and-the-two-changes-of-curvature) at every sufficiently large bit length, with $B\to\infty$ and $b\to0$. Set

~~~math
     c=\ln2,\qquad t_0=\exp\left(-c\int h\,d\nu(h)\right),\qquad
     D(y)=c\int\min(1,yh)\,d\nu(h).
~~~

For $t>0$ let $y(t)$ be the unique maximizer over $y>0$ of

~~~math
                         y(1+\ln(t/y))+D(y).                         \tag{2}
~~~

Then for **every** fixed $`t_0<a<d<\infty`$ on this same sequence,

~~~math
    \boxed{\displaystyle
     \frac1B\#\{\zeta:P(\zeta)=0,\quad ab<|\zeta|\lt db,\quad
                       \zeta/|\zeta|\in I\}
          \ \longrightarrow\ \gamma\big(y(d)-y(a)\big).}             \tag{3}
~~~

We have $t\le y(t)\le 2t$. Thus for example the annulus between $b$ and $4b$ contributes at least $(2\gamma-o(1))B$ zeros in that arc. Fixing $a=1$ and taking $d$ arbitrarily large proves that the count in (1) divided by $B$ tends to infinity on the selected sequence for **every** fixed $u>0$. This proves the equivalence once we show (3).

## The number of residues carrying half the probability

Let $S$ be the sum of $k$ arbitrary independent bits times fixed elements of an abelian group. Write $\mu$ for its law. For $X=-\ln\mu(S)$ we have $\mathrm{Var}(X)=O(k)$ uniformly, including for arbitrarily small biases.

Indeed, remove bit $i$ and let $T$ be the remaining sum with law $\rho$. The exact identity at the observed bit $`A_i`$ is

~~~math
      X+\ln\rho(T)=-\ln\Pr(A_i)+\ln\Pr(A_i\mid S),
~~~

where the probabilities denote the masses at the actual outcomes. Each term on the right has bounded second moment since $u\ln^2 u$ is bounded on $[0,1]$, also after conditioning. On resampling bit $i$, $T$ stays fixed, so the mean squared change in $X$ is bounded. The variance is bounded by the sum of these mean squared changes by the independent-variable variance inequality. This also follows by exposing bits in order and using conditional Jensen on each martingale increment compared with the resampled variable.

By Chebyshev, mass at least $3/4$ lies on residues where $X$ is within $`C_0\sqrt k`$ of $\mathsf H(S)$ in nats, with $`C_0`$ absolute. There are at most $`\exp(\mathsf H(S)+C_0\sqrt k)`$ such residues. To cover half the law one must cover at least $1/4$ of its mass in this set, each atom of which has mass at most $`\exp(-\mathsf H(S)+C_0\sqrt k)`$. Thus

~~~math
                  \ln L(A)=\min_{\rm shifts}\mathsf H(S)
                                                     +O(\sqrt k).    \tag{4}
~~~

The error is deterministic and uniform in $A$.

## The limit of a real value

For uniform $k$-sets $A$ with $k/B\to y>0$,

~~~math
                  \frac1B\ln\mathbb E_k L(A)\longrightarrow D(y).     \tag{5}
~~~

For the lower bound allow all permutations. The [entropy profile theorem (7)–(9)](the-entropy-of-a-subset-chosen-after-a-sample-of-critical-size.md#unequal-entropies-assigned-after-seeing-the-sample) applies since $M=nH\sim cB$ for the lifting unit, $k/M\to y/c$ and the sorted profiles in nats converge in $L^1$. The latter follows from total variation convergence since the entropies lie in $[0,c]$ and matching in sorted order minimizes the sum of absolute distances. Thus even with all permutations the minimum entropy divided by $B$ is at least $D(y)-o(1)$ in probability.

For the reverse bound the [arc construction](the-entropy-of-a-subset-chosen-after-a-sample-of-critical-size.md#a-deterministic-upper-bound-and-all-exponential-moments) uses only a cyclic shift. In detail, let $`w=\nu\{h:yh>1\}`$. An arc of $\lceil wn\rceil$ positions in the cyclic ordering of $F$ contains at least $\lceil wk\rceil$ sampled sites, by averaging over starts. The hits are consecutive in the cyclic order on $A$. Assign the $\lceil wk\rceil$ largest entropies to the first such hits by a cyclic shift. Their sum has entropy at most $wM+o(M)$ by the embedding bound on at most two intervals. The remaining digits cost at most their total input entropy. As a fraction of $B$ the bound is $`cw+cy\int_{yh\le1}h\,d\nu(h)+o(1)=D(y)+o(1)`$, also when there is an atom at the threshold. This bound holds on every sample. Now (4) proves (5).

Consequently, locally uniformly for $t>0$,

~~~math
         \lim \frac1B\ln P(bt)
           =\Phi(\ln t),\qquad
         \Phi(v)=\max_{y>0}\{y(1+v-\ln y)+D(y)\}.                    \tag{6}
~~~

Indeed apply Stirling's formula to each layer as in [the ordinary count](two-radii-and-the-zeros-of-the-polynomial-of-ordinary-subset-counts.md#the-real-argument-and-the-two-changes-of-curvature). The bound $L(A)\le 2^k$ makes the normalized log contribution tend to minus infinity if $k/B\to\infty$ and bounds its limsup by zero when $k/B\to0$. The number of layers costs $o(B)$ in logs. Monotonicity gives local uniformity.

## Why the angular distribution is determined

The objective in (2) is strictly concave. The stationarity condition at its unique maximizer $y=y(t)$ is

~~~math
     c\int_{yh<1}h\,d\nu(h)\ \le\ \ln(y/t)
                          \ \le\ c\int_{yh\le1}h\,d\nu(h).             \tag{7}
~~~

This gives $t\le y(t)\le2t$ and $`y(t_0)=1`$. The maximizer depends continuously on $t$ by uniqueness and the bounds. Comparing the maxima at two neighboring arguments using the two optimizers gives $\Phi'(v)=y(e^v)$.

Every atom $h$ gives an interval of positive length in $v=\ln t$ where $y(t)=1/h$, by (7). The union of the interiors of these intervals is dense in $`v>\ln t_0`$. Indeed $y(e^v)$ is nondecreasing and greater than one there. In any open interval where it varies, its image contains a reciprocal atom in its interior, giving an open interval of constancy inside. If constant on an open interval, (7) requires an atom.

On each corresponding open annulus in the complex plane the function $`\Phi(\ln |z|)`$ is harmonic, since it is affine in $`\ln|z|`$. As in the [compactness argument for one annulus](two-radii-and-the-zeros-of-the-polynomial-of-ordinary-subset-counts.md#counting-the-zeros-inside-the-annulus), consider any subsequential local $L^1$ limit of $`B^{-1}\ln |P(bz)|`$ on $`|z|>t_0`$. Positivity of the coefficients and (6) bound the limit above by $`\Phi(\ln |z|)`$, with equality on the positive real radius. On each open annulus the maximum principle gives equality throughout. Those annuli are dense. Upper semicontinuity of the limit and continuity of the bound therefore give equality everywhere. This identifies the limit on the whole exterior region.

Taking distributional Laplacians and dividing by $2\pi$ gives the limiting zero measure with weight $1/B$ per zero in the rescaled coordinate $z$. In log polar coordinates $(v,\theta)$ the measure is

~~~math
                      d\big(y(e^v)\big)\,\frac{d\theta}{2\pi}.
~~~

Indeed the radial log potential $\Phi(v)$ has first derivative $y(e^v)$, and its second distributional derivative is the indicated Stieltjes measure. There is no mass on any circle since $y$ is continuous. Angular endpoints have zero mass as well, proving (3).
