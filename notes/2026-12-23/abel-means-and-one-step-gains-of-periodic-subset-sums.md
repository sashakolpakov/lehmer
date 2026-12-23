# Abel means and one-step gains of periodic subset sums

## A transition at the size of the prime cycle

Use the family of primes and multipliers in the [short-block theorem](periodic-subset-sums-of-short-blocks-at-every-spacing.md#a-finite-theorem-at-the-same-primes), under failure of uniform exponential growth. In particular $N=m\lceil\ln m\rceil$, $p$ has $N$ bits, $x$ has order at least $N$ and

~~~math
    A_l=\sum_{i=0}^{l-1}\{0,x^i\},\quad S_l=\ln|A_l|,
     \quad \eta=S_N/N\to0,\quad E_0=m\eta\sim S_m/2 .
~~~

Fix $C\ge1$ and use the absolute $\beta$ from that theorem. Choose integers

~~~math
       \eta^\beta m\le l\le m,\qquad l\le h\le Cm,\qquad
       R=\min(S_l,h\eta),\qquad T=\frac{\ln p}{R}.
~~~

We take $k$ blocks with starts $0,h,\ldots,(k-1)h$. Let

~~~math
        Z_k=\sum_{j=0}^{k-1}x^{jh}Y_j
~~~

for independent copies of either the fair binary sum on $l$ positions or the uniform law on the distinct elements of $`A_l`$. Write

~~~math
     F_k=\ln|\mathrm{supp}\,Z_k|,\quad
     L_k=\mathrm H(Z_k),\quad D_k=-\ln\Pr(Z_k=Z_k')
~~~

using Shannon entropy in nats and an independent copy $`Z_k'`$. All three start at zero. The log support counts the ordinary subset sums on the indicated positions.

**Theorem.** At each selected $m$, retain a fraction $1-o(1)$ of the primes in the construction, still $2^{(1-o(1))N}$ primes. Simultaneously at every retained prime, both laws, every allowed pair $l,h$, and **all** $k\ge0$, each of $B=F,L,D$ satisfies

~~~math
        \boxed{\displaystyle
           \frac{B_k}{\ln p}=\min(k/T,1)+o(1).}                       \tag{1}
~~~

In particular the scale $T$ tends to infinity. The error is uniform, including at the transition. This is a statement on the logarithmic scale. It does not assert small total variation distance to uniformity.

There are two ways to see the transition in one-block gains. Write $`\Delta B_j=B_j-B_{j-1}`$. For $u>0$,

~~~math
 \boxed{\displaystyle
     \frac{1-e^{-u/T}}{R}\sum_{j\ge1} e^{-u(j-1)/T}\Delta B_j
                                       \longrightarrow 1-e^{-u}.}      \tag{2}
~~~

This is an Abel mean, with convergence uniform for $u$ in compact subintervals of $(0,\infty)$. In the converse direction these Abel limits imply (1). For Shannon entropy there is a pointwise conclusion. For **every fixed** $a>0$ other than one,

~~~math
        \boxed{\displaystyle
            \frac{\Delta L_{\lceil aT\rceil}}{R}
               \longrightarrow
                  \begin{cases}1&0\lt a<1,\\0&a>1.\end{cases}}           \tag{3}
~~~

For instance at $l=h=m$ one has $R=m\eta$ for all sufficiently large selected $m$. With fair digits this is the ordinary consecutive word. Its transition occurs at a total word length asymptotic to $(\ln p)/\eta$, which is much larger than the bit length if growth fails.

## Retaining the short-block estimate indefinitely before reduction

First work in $\mathcal O=\mathbb Z[\alpha]$ at the unit used to select the primes. Place a tilde on the three counts in this ring. Its minimal polynomial has degree $d$ and log measure $H$. Put $E=mH$. We use $\eta/H=1+O(H^{200b})$ and $\beta=b/2$ from the [parameters of the short-block proof](periodic-subset-sums-of-short-blocks-at-every-spacing.md#parameters-and-short-lengths). In particular $`E_0\sim E`$, $d\ll H^{200b}E$, and $H^{-1}\ll(\ln m)^3$ by the [degree bound and block selection](the-overlap-and-every-other-block-in-one-prime-cycle.md#selecting-a-degree-and-a-length).

We have

~~~math
    R\gg \eta^\beta E,\qquad
    \lim_{k\to\infty}\frac{\widetilde D_k}{k}
              =R+O_C(\eta^{2\beta} E).                               \tag{4}
~~~

For the first bound $`S_l\ge lH-d\ln64`$ follows from the [earlier support inequality (3)](the-exact-scale-of-the-excess-for-every-integral-recurrence.md#earlier-distinct-remainders-persist) starting with one digit. For the second bound we use the estimate **at the internal endpoint** $`k_0=\lfloor H^{-b}\rfloor`$ of the interpolation proof. In that proof the log of the largest fiber at $`k_0`$ is at most $`(k_0-1)(S_l-hH)_++O_C(H^{7b}E)`$, before weakening the exponent in the theorem. On each input block the negative log collision probability is $`S_l+O(H^{150b}E)`$ by [the short-length comparison (4)](periodic-subset-sums-of-short-blocks-at-every-spacing.md#parameters-and-short-lengths). Cauchy–Schwarz on each fiber gives

~~~math
             \widetilde D_{k_0}\ge k_0 R-O_C(H^{7b}E).               \tag{5}
~~~

To go further, use the polynomial $G$ of (5) in the same proof. For the ordinary binary set $`\widetilde A_w`$ in the ring and **every** width $w\ge1$,

~~~math
     wH-O(d)\le\ln|\widetilde A_w|\le\ln|3\widetilde A_w|
        \le wH+O\left(E\left(1+
                   \frac{\ln^+(w/m)}{\ln(1/H)}\right)\right).          \tag{6}
~~~

The upper bound uses (4) there at $m$ when $`w<m`$. Otherwise apply the [angular comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) at $m,w$ and the [projection bound (5)](the-piecewise-linear-profile-before-the-block-length.md#one-lower-envelope) with $G$. The extra binomial term is at most $O((\deg G)\ln(e w/\deg G))$ and $\deg G\ll H^{150b}E$. The lower bound again uses the earlier support inequality.

Put $w=kh$. Since $h\ge l$, the two independent $k$-block sums being joined both belong to $`\widetilde A_w`$ before shifting. Every fiber of $(y,z)\mapsto y+\alpha^w z$ on their support has size at most

~~~math
                  \frac{|3\widetilde A_w|^2}{|\widetilde A_{2w}|}.
~~~

Indeed add one chosen pair from $`\widetilde A_w^2`$ for every total in $`\widetilde A_{2w}`$ to the fixed fiber. The translates are disjoint and fit in $`(2\widetilde A_w)^2`$. By Cauchy–Schwarz and (6),

~~~math
        \widetilde D_{2k}
            \ge 2\widetilde D_k-O_C\left(E\left(1+
                      \frac{\ln(2k)}{\ln(1/H)}\right)\right).          \tag{7}
~~~

On the other hand $`\widetilde D_k`$ is subadditive since matching both pieces suffices for a collision. Thus $`\widetilde D_k/k`$ tends to its infimum, by division with remainder into blocks of a fixed length. Starting at $`k_0`$, sum (7) at $`k=2^i k_0`$ after division by $2k$. The error is $`O_C(E/k_0)`$ since $`\ln k_0=O(\ln(1/H))`$. This and (5) give the lower estimate of (4). For the upper estimate use $`\widetilde D_k\le\widetilde F_k\le\min(kS_l,\ln|\widetilde A_{kh}|)`$ and (6).

In particular at every $k$ we now have

~~~math
          \widetilde D_k\ge kR(1-O_C(\eta^\beta)).                    \tag{8}
~~~

The control of the collision count here matters. Large support alone would not give the same lower bound on the entropy after reduction.

## One set of primes through the transition

Write $\mathcal P$ for the family of selected $N$-bit primes at this $m$, fixing one reducing root at each. We have $`\ln|\mathcal P|=N\ln2-o(N)`$ by the [prime count in the block theorem](the-overlap-and-every-other-block-in-one-prime-cycle.md#transfer-to-the-prime-cycle). The values $`S_l,\eta`$ and the block laws before reduction are common to the whole family. Reduction is injective on the single-block readings.

For $k\le m$ every nonzero difference $y$ of two outputs in the ring has absolute norm satisfying

~~~math
            \ln|\mathrm N(y)|\le khH+d\ln(2kl)=O_C(m^2).
~~~

Indeed it is the value at $\alpha$ of a polynomial with at most $2kl$ in coefficient one-norm and degree below $kh$. Consequently at most $`O_C(m^2)`$ distinct primes in $\mathcal P$ can kill this difference under reduction, since every such prime divides the nonzero integer norm. Averaging over the two draws and then over primes gives

~~~math
       \frac1{|\mathcal P|}\sum_{p\in\mathcal P}
                (e^{-D_k(p)}-e^{-\widetilde D_k})
                                  \ll_C m^2/|\mathcal P| .
~~~

Every summand is nonnegative. Markov's inequality with threshold $`m^8/|\mathcal P|`$ and a union bound over $`O_C(m^3)`$ triples $l,h,k$ and the two laws give one retained family of relative size $1-o(1)$. On that family,

~~~math
        D_k(p)\ge
         \min\{\widetilde D_k,\ln|\mathcal P|-8\ln m\}-\ln2
                         \qquad(1\le k\le m).                         \tag{9}
~~~

Uniformly, $`T\gg_C\ln m/\eta`$ and $T\ll\eta^{-1-\beta}\ln m=o(m)$ by the degree bound and (4). Hence (8)–(9) prove the lower bound of (1) up to $\lceil T\rceil$. For larger $k$ all three quantities are nondecreasing. For the collision count this follows from contraction of the probability two-norm by convolution. For Shannon entropy condition on the added independent summand.

For the upper bound use $`D_k\le L_k\le F_k\le\ln p`$ and $`F_k\le\widetilde F_k`$. For $k\le\lceil T\rceil$ the last expression is at most the smaller of $`kS_l`$ and the upper bound in (6) at $w=kh$. Here $`\ln(2k)=O_C(\ln\ln m)`$, making the error in (6) uniformly $o(\ln p)$, since $E/\ln p=O(H/\ln m)$. Also $H\le\eta$. This proves (1).

## The Abel and Tauberian directions

Place mass $`\Delta B_j/\ln p`$ at $j/T$ for $j\ge1$, giving a positive measure $\mu$ of total mass at most one. Its cumulative function at $a$ is $`B_{\lfloor aT\rfloor}/\ln p`$. By (1) the distribution tends to uniform measure on $[0,1]$. The left side of (2) equals

~~~math
          T(e^{u/T}-1)\int e^{-u t}\,d\mu(t).
~~~

This tends to $`u\int_0^1 e^{-u t}\,dt=1-e^{-u}`$. Uniformity on compact positive $u$-intervals follows, for example, by integrating the cumulative error against $u e^{-ut}$.

Conversely it suffices to know (2) for every **positive integer** $u$. Push the measures forward by $t\mapsto e^{-t}$ to $[0,1]$, placing any missing mass at zero. The resulting probability measures converge in every moment to the image of uniform measure on $[0,1]$. The zeroth moments are one by construction. Polynomial approximation of continuous functions gives weak convergence. The limit has a continuous cumulative function, so convergence of these functions is uniform by a finite partition into intervals of small limiting mass. Reading the masses of $[e^{-a},1]$ now gives (1), including uniformity in $k$. The proof applies along every sequence of allowed parameters.

Finally $`\Delta L_j`$ is nonincreasing. In fact $`L_{j+1}-L_j`$ is the mutual information between the first block and the full sum of $j+1$ blocks, since after disclosing the first block the remainder is a nonzero scalar times a fresh sum of $j$ blocks. Appending independent noise cannot increase this information. At $k=\lceil aT\rceil$, bound $`\Delta L_k`$ above and below by the mean gains on the preceding and following $\lfloor\epsilon T\rfloor$ steps, choosing $`0<\epsilon<\min(a,|a-1|)/2`$. Both averages divided by $R$ have the same limit by (1), proving (3).

The scale $T$ contains the unknown rate. The Abel limit determines the transition relative to this scale. It supplies no uniform positive lower bound on $\eta$.
