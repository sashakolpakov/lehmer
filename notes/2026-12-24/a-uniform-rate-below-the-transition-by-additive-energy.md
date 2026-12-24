# A uniform rate below the transition by additive energy

Let $\alpha$ be any nontorsion algebraic unit with $H=\ln M(\alpha)$ sufficiently small. Put $L=\ln(1/H)$ and $U=L/\ln L$. For a finite set $I$ of integer positions write

~~~math
   F_I(t)=\mathbb E_\chi\exp\left(t\sum_{j\in I}\Re\chi(\alpha^j)\right),
   \qquad
   Z_I(z)=\sum_{\substack{e\in\{0,\pm1\}^I\\\sum e_j\alpha^j=0}}
                     z^{|\mathop{\mathrm{supp}} e|}.
~~~

Here $\chi$ is a Haar character on the dual of the additive group $\mathbb Z[\alpha]$.

**Theorem.** For every fixed $`0<\lambda<1`$ there is $`c_\lambda>0`$ such that

~~~math
  \boxed{\displaystyle
      0\le\ln Z_I(\lambda H/2)\le\ln F_I(\lambda H)
                  \le |I| H\exp(-c_\lambda U).}                      \tag{1}
~~~

There is no degree, angular distribution or individual root hypothesis. The [previous unconditional limit](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement) gave $`o(|I|H)`$ for this whole range of $\lambda$. The new bound is smaller than $`|I|H/L^A`$ for every fixed $A$. It still falls short of a saving of a fixed power of $H$.

## The fourth moment and the size of the grid

Use all the contracting conjugates. Let $\Pi$ project in real $`\ell^2(\mathbb N_0)`$ onto the span of the real and imaginary parts of their geometric sequences. Write

~~~math
        v=\frac{\Pi e_0}{1-e^{-2H}},\qquad
        \rho=H\sum_{j\ge1}v_j^4,\qquad M=1+\ln(1/\rho).
~~~

The [projection identities](counting-possible-replacements-of-one-sparse-digit-at-once.md#a-deterministic-bound-for-a-group-of-sites) give $`v_0=1`$, $`|v_j|\le1`$ and $`\sum_{j\ge0}v_j^2=1/(1-e^{-2H})`$. Thus $`0<\rho<1`$ for small $H$. The sequence gives an additive functional on the powers of $\alpha$.

**Grid bound.** When $\rho\ge L^{-4}$, there is a conjugation-invariant selection of contracting roots of log mass $h$ and a denominator $m$ for which the [grid parameter](a-power-saving-from-any-positive-mass-on-an-angular-grid.md) satisfies

~~~math
   h\ge H\exp(-C M^7),\qquad
   \beta=\max_z\mathop{\mathrm{dist}}(m\arg z,2\pi\mathbb Z)
          +3m\max_b h_b\le\exp(-c L/M).                            \tag{2}
~~~

Here $`h_b`$ denotes the selected log mass nearest angle $2\pi b/m$ and $c,C$ are absolute.

We give the details because a fixed lower bound on $\rho$ would not suffice. Use the [Blaschke identity (3)](../2026-12-19/a-grid-piece-from-a-large-fourth-moment.md#from-the-projection-to-additive-energy). On the circle in turns, with Haar probability measure, $`F=|1-B|^2`$ for the normalized Blaschke product of the contracting roots satisfies

~~~math
        0\le F\le4,\qquad \int F\le2H,\qquad
                          \|F*F\|_2^2\gg\rho H^3 .
~~~

Take $`A=\{F\ge\tau\}`$ with $`\tau=c_0\rho`$ for sufficiently small absolute $`c_0`$. Replacing both copies of $F$ by $`F\mathbf1_A`$ costs at most $`2\|F\|_1\sqrt{\tau\|F\|_1}`$ in convolution norm. Hence $`\|\mathbf1_A*\mathbf1_A\|_2^2\gg\rho H^3`$.

Divide into $N$ equal half-open intervals with $N$ so large that $F$ varies by at most $\tau/2$ in each. Let $X\subset\mathbb Z/N\mathbb Z$ index those meeting $A$. Then

~~~math
      \rho^{1/3} H\ll |X|/N\ll H/\rho,\qquad
      E(X)\gg\rho H^3 N^3\gg\rho^4|X|^3 ,
~~~

where $E$ counts ordered pairs of pairs with equal sums. In fact the union of the bins contains $A$ and has $F\ge\tau/2$. In the convolution integral the four bin indices obey equality of pair sums up to a shift of $0,1$ or $-1$, with each shifted count at most $E(X)$ by Cauchy–Schwarz. The lower size bound follows from $`E(X)\le |X|^3`$.

By [Reiher and Schoen, Theorem 1.2](https://arxiv.org/pdf/2308.10245#page=2), find a subset $S\subset X$ with $`|S|\ge e^{-CM}|X|`$ and $`|S-S|\le e^{CM}|S|`$. Use representatives in $[0,N)$ from here on. The difference bound increases by at most two as a factor. Write $K\ge2$ for a bound on the integer difference ratio with $\ln K\ll M$.

## Finding a piece of logarithmic dimension

Apply [Sanders, Theorem 1.1](https://arxiv.org/pdf/1011.0107#page=1) in the integers to $S,-S$. The set $2S-2S$ contains a proper symmetric progression of rank $d\ll M^6$ and size at least $`e^{-CM^7}|S|`$. The finite subgroup in that theorem is trivial. We will use $`|3S-2S|\le K^5 |S|`$ and $`|3S|\le K^3|S|`$.

For these inequalities take a nonempty $Y\subseteq S$ minimizing $`K'=|Y-S|/|Y|`$. For any finite $C'$ one has $`|C'+Y-S|\le K'|C'+Y|`$. Indeed add the translates $c+Y$ in order. If $Y'\subseteq Y$ was already covered in the new translate, at most $`|Y-S|-|Y'-S|\le K'(|Y|-|Y'|)`$ points are added on the left. Iteration gives $`|Y-jS|\le K^j |Y|`$. Fix a representation $a-b$ for each difference of $3S$ and $2S$. Mapping this difference and $y\in Y$ to $(y-a,y-b)$ is injective, giving the bounds.

Write the progression as $`P_1`$ where $`P_t=\phi(tQ\cap\Lambda)`$ for a symmetric convex body $Q$, lattice $\Lambda$ and homomorphism $\phi:\Lambda\to\mathbb Z$. Initially these are a box, $\mathbb Z^d$ and the list of generators. Put $`f(P)=\max_b |S\cap(b+P)|`$. Since $`S+P_1\subseteq3S-2S`$, averaging representations of a sum gives $`f(P_1)\ge |P_1|/K^5\ge e^{-CM^7}|S|`$.

We can arrange that $\phi$ is injective on $2Q\cap\Lambda$ and $`f(P_4)\le K f(P_1)`$, retaining the lower bound on $`f(P_1)`$ and keeping $`|P_2|\le e^{CM^{13}}|S|`$. Here are the details.

* For $t\ge1$, $`|P_t|\le(2t+1)^d |P_1|`$ even without injectivity. Choose centers in $tQ\cap\Lambda$ maximal with disjoint interiors of translates of $Q/2$. Volume bounds their number, and translates of $Q$ cover all lattice points in $tQ$.
* If injectivity fails, the kernel contains a primitive lattice vector $v\in4Q$, by dividing a nonzero difference by its content and using torsion freeness. Project the body and lattice to the quotient by $\mathbb Rv$ and use the induced homomorphism. The projected lattice is a lattice since $v$ is primitive. The new $`P_1`$ contains the old one and is contained in the old $`P_3`$. Indeed a lattice point in the projected body has both a lift in $Q$ and a lattice lift. Adjust the latter by an integer multiple of $v$ to be in $Q+[-1/2,1/2]v\subseteq3Q$.
* When injectivity holds but the bound on $`f(P_4)`$ fails, replace $Q$ by $4Q$. Then $`f(P_1)`$ increases by a factor greater than $K$.

Repeat until both conditions hold. There are $O(M^6)$ dimension drops and $O(M^7)$ enlargements. Each increases the cardinality by a factor at most $9^d$, giving the stated size bound.

Take $`T=S\cap(b+P_1)`$ attaining the maximum. Choose a maximal subset $E\subseteq S$ for which the translates $`e+P_2`$ are disjoint. Then $`S\subseteq E+P_4`$, so $`|E|\ge |S|/(K|T|)`$. The translates $e+T+T$ lie disjointly in $3S$, as each lies in $`2b+e+P_2`$. This yields $`|T+T|\le K^4|T|`$.

Lift $T-b$ to $Q\cap\Lambda$. Injectivity on $2Q\cap\Lambda$ preserves its doubling. By [Gowers, Green, Manners and Tao, Theorem 1.3](https://arxiv.org/pdf/2311.05762#page=2) in lattice coordinates, a fraction at least $K^{-O(1)}$ of this lift lies in an affine space of dimension $r=O(\ln K)=O(M)$. Write $T'$ for its image translated back, so $`|T'|\ge e^{-CM^7}|X|`$. For every positive integer $k$ we have

~~~math
                      |kT'|\le(2k+1)^r |P_2| .
~~~

Indeed subtract one fixed point from the lifted piece. The differences are contained in the section of $2Q$ by their linear span. Apply the packing estimate within that span, then map by $\phi$. The undilated section maps inside $`P_2`$.

## Locating a grid and returning to the roots

Let $`B_0`$ be the union of the bins indexed by $T'$. Summing $k$ bins gives an interval of length $k/N$ on the circle, allowing wraparound. Hence

~~~math
        |B_0|\ge H e^{-O(M^7)},\qquad
        |kB_0|\le k |kT'|/N\le k(2k+1)^r H e^{O(M^{13})}.
~~~

Since $M\le1+4\ln L$, for $k=\lfloor\exp(L/(4(r+1)))\rfloor$ we get $`|kB_0|\le e^{-L/2}`$. For the probability density $`f=\mathbf1_{B_0}/|B_0|`$, Cauchy–Schwarz and Parseval give

~~~math
    \sum_{j\ne0}|\widehat f(j)|^{2k}
      =\|f^{*k}\|_2^2-1\ge e^{L/2}-1,\qquad
    \sum_j|\widehat f(j)|^2=1/|B_0|\le e^{2L}.
~~~

Consequently some integer $j\ge1$ has $`1-|\widehat f(j)|\ll L/k`$. Taking the argument of that coefficient, there is a center $y$ such that at least half of $`B_0`$ in measure satisfies $`\|jx-y\|_{\mathbb T}\ll\sqrt{L/k}`$, by the mean squared chord distance. Pigeonholing multiples of $y$ gives an integer $1\le l\le k^{1/4}$ with $`\|ly\|_{\mathbb T}\le 2k^{-1/4}`$. For $m=lj$ this half satisfies

~~~math
     \|mx\|_{\mathbb T}\ll \sqrt L\, k^{-1/4}
              \le \Delta=\exp(-c_1 L/M)
~~~

after reducing $`c_1>0`$. The integral of $F$ over the resulting grid arcs is therefore at least $H\exp(-O(M^7))$, since $F\ge\tau/2$ on $`B_0`$.

To pass to the zeros, let $s=\sqrt\Delta$ and discard cells with total log mass greater than $s/m$ within $s/m$ turns of the center. The integral lost from the arcs of radius $\Delta/m$ is at most $8Hs$. Select all roots within $s/m$ of retained centers. This respects conjugation. The [far-factor estimate (5)](../2026-12-19/a-grid-piece-from-a-large-fourth-moment.md#returning-from-the-boundary-to-the-zeros) bounds the integral of $F$ over the retained short arcs by $4h+O(Hs)$, with an absolute constant. Indeed the far product has integral of the absolute derivative of its squared distance from one at most $O(mH/s)$ on the concentric arcs of radius $s/(2m)$, by integrating the tails of the Poisson kernels. Comparing means on the two widths gives $O(Hs)$ for the far contribution. The near product has integral of its squared distance from one at most $2h$ on the whole circle.

Since $L/M$ dominates $M^7$ uniformly, the discarded and far contributions together are negligible. Also $\beta\le(2\pi+3)s$. This proves (2).

## Comparing two activities

Put $`\lambda_*=(1+\lambda)/2`$ and $`P(t)=\lim_n n^{-1}\ln F_{[0,n)}(t)`$. If $\rho\to0$, set

~~~math
                    R=\min(L,\rho^{-1/4}).
~~~

Then $R\to\infty$ and $\rho R^3\le\rho^{1/4}\to0$. The [intermediate coefficient bounds (7) and (8)](deleting-exceptional-coefficients-before-the-contour-shift.md#restoring-the-intermediate-coefficients-in-decreasing-order), applied to $v$, give

~~~math
               P(\lambda_* H)/H\ll_\lambda H+e^{-4R}.                \tag{3}
~~~

In detail, the one-circle term contributes $O(H)$ after division by $H$. The exceptional mass at $b=R^{-1/4}$ is at most $\rho R$, and $`H\sum_{\epsilon/R<|v_j|\le b}|v_j|\le\epsilon^{-3}\rho R^3=o(1)`$, as required there.

If $`\rho<L^{-4}`$, (3) already gives $`P(\lambda H)=O_\lambda(H^2)`$. Otherwise use (2). We claim that

~~~math
                    P(\lambda_* H)=o(h).                             \tag{4}
~~~

Along any subsequence where $\rho$ is bounded below, $h\gg H$ and the unconditional limit proves (4). Along one where $\rho\to0$, we have $R=\rho^{-1/4}$ and $R/M^7\to\infty$. Thus (3) gives (4) even after the loss $\exp(CM^7)$ in (2). These two possibilities suffice by subsequence extraction.

The [Fourier comparison (10)](a-power-saving-from-any-positive-mass-on-an-angular-grid.md#allowing-the-fraction-of-mass-to-tend-to-zero) now gives

~~~math
               P(\lambda H)\le H\exp(-c_\lambda L/M).
~~~

The exponent here is independent of the fraction $h/H$. Since $M\le1+4\ln L$, this proves the required pressure bound. The single-site increment bound $`\ln F_I(t)\le |I|P(t)`$ and $1+t\cos y\le e^{t\cos y}$ prove (1).
