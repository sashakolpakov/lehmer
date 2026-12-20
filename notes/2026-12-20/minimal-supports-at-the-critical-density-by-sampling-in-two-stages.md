# Minimal supports at the critical density by sampling in two stages

Let $\beta$ be a nontorsion algebraic unit, $P$ its minimal polynomial and $d$ its degree. Use $H=\ln M(P)$, $L=\ln(1/H)$ and the discriminant loss

~~~math
           \rho=H+\frac{d\ln d-\ln|\mathop{\mathrm{disc}}(P)|}{2d}.
~~~

Take $H\to0$. A support is a nonempty finite set of integer exponents carrying a signed relation $\sum_{i\in S}\pm\beta^i=0$. Call it minimal when no nonempty proper subset carries a relation **with any signs**. For a marked site $i$, call it minimal through $i$ when $i\in S$ and no proper subset containing $i$ carries a relation with any signs. Such a support has only one signing up to overall sign. Indeed with the two signs aligned at $i$, the half-sum of two different signings would give a smaller support through $i$.

Fix $0<\epsilon<1/10$. There are constants $C_\epsilon,c_\epsilon>0$ for which the following holds for all sufficiently small $H$. Use the width, gap and size cutoffs

~~~math
    m=\lceil C_\epsilon d\rho/H\rceil,\qquad
    G=\lceil 2c_\epsilon d H^{-4/3} L^{-1/3}\rceil,\qquad
    T=\left\lceil\exp\big(c_\epsilon (HL)^{-1/3}\big)\right\rceil,\qquad
    K=\lceil(1+\epsilon)mH\rceil .
~~~

In $[0,m)$ keep only supports with size in $[T,K]$ and with a gap of length at least $G$ between consecutive exponents. Let $A_s$ count the different minimal supports of size $s$ kept, up to translation. Write $A_s^\bullet$ for the count of pairs of a site and a kept support minimal through it, up to simultaneous translation.

## Two counts

For some $s$ in this window,

~~~math
             \boxed{\displaystyle A_s^\bullet
                         \ge \big((1-\epsilon)/H\big)^{s-1}.}         \tag{1}
~~~

For ordinary minimal supports we prove [a degree-independent bound in a shorter window](#ordinary-minimal-supports-in-every-degree-range) with base at least $(1-\epsilon)(\ln2)/H$. We also have

~~~math
   \boxed{\displaystyle
     \max_{T\le s\le K} A_s^{1/(s-1)}
                 \ge\frac{1-\epsilon}{H}
                     \exp\left(-\frac{\ln m}{T-1}\right).}           \tag{2}
~~~

In particular the exponential factor tends to one whenever $\ln\ln d=o((HL)^{-1/3})$. In that range this gives a necessary base $(1-o(1))/H$, allowing $\epsilon$ to decrease sufficiently slowly. The [logarithmic arity estimate](covering-a-random-mask-by-minimal-returns-at-logarithmic-arity.md#a-sufficient-inequality-on-minimal-supports-alone) gives smaller upper sizes with base $H^{-\alpha}$ for fixed $\alpha<1$. The [rooted primitive estimate](../2026-12-18/primitive-representations-through-a-prescribed-site.md#statement) gives a larger base for the weaker requirement excluding just proper subsums with the inherited signs.

The proof samples a set on which all short relations have been erased. It then samples a signed return on the retained set. The containment probabilities multiply. In particular the initial density can be large enough to retain the signed pressure while the final density in the support bound is arbitrarily close to $H$.

## First stage

Write $F=[0,m)\cap\mathbb Z$ and let $S$ be the log number of ordinary binary readings on $F$. Choose a small fixed $\delta>0$ depending on $\epsilon$, for example $\delta=\epsilon^2/1000$. The [zonotope bound (8)](covering-a-random-mask-by-minimal-returns-at-logarithmic-arity.md#a-degree-cutoff-for-the-sizes-that-need-an-upper-bound) gives

~~~math
         S\le mH+d\rho+d\ln(e(m+d)/d)\le(1+\delta^2)mH
~~~

upon increasing $C_\epsilon$. Indeed $H^{-1/3}L\ll\rho\le \tfrac12\ln d+H$ by the [discriminant loss bound](../2026-12-18/splitting-the-active-bits-in-an-overlap-of-two-binary-returns.md#the-remaining-upper-estimate), so $L+\ln\rho=o(\rho)$.

Take a large fixed $D\ge 100/\delta^2$ and let $p=DH$. Retain each site independently with probability $p$. With probability at least $9/10$ one can keep a subset $I$ of the retained sites such that

~~~math
          (1-\delta^2)mp\le |I|\le (1+\delta^2)mp                       \tag{3}
~~~

and every primitive return on $I$ crosses a gap of length at least $G$ and has size at least $T$. Here primitive means no proper vanishing subsum with the inherited signs.

To check this, take $W=\lfloor c d H^{-4/3} L^{-1/3}\rfloor$ with $c$ a sufficiently small fixed constant. Thus $W=o(m)$ by the lower bound on $\rho$. Repeat blocks of length $W$ followed by $G$ omitted sites, truncating the final period. Take $c_\epsilon$ sufficiently small compared to $c\delta^2$, so that the omitted sites cost at most $\delta^2 mp/100$ in expectation. On each retained block $J$ of length $j\le W$, the [short-interval proof](../2026-12-18/primitive-returns-beyond-an-exponential-weight-cutoff.md#locating-the-first-crossing) gives a dissociated subset of size at least $M_0 H j$ with $M_0$ any prescribed constant by taking $c$ sufficiently small. In detail the fourth-root bound on log binary count per site at $W$ is $\gg c^{-3/4}HL$. Splitting into intervals of length $j$ loses at most a factor two and binary shattering then gives the assertion. The translated dissociated set estimate in the same proof gives

~~~math
                \ln Z_J(2p)\le 16 j p^2/(M_0 H),
~~~

where $Z_J(v)$ weights signed returns by $v$ per occupied site and includes zero. The longest sampled return length $R_J$ satisfies $\mathbb E 2^{R_J}\le Z_J(2p)$ by containment probabilities. Erasing the sites of one such return makes the rest of the block dissociated. By Jensen, taking $M_0$ sufficiently large compared to $D/\delta^2$, the total expected erasures cost at most $\delta^2 mp/100$. Markov and concentration of the initial sample prove (3) with the claimed probability. Any remaining primitive return crosses a gap and its size $s$ satisfies $d\ln s\ge GH$ by the [integer norm bound](../2026-12-18/primitive-returns-beyond-an-exponential-weight-cutoff.md#keeping-almost-all-sites-and-requiring-a-large-gap). This proves the size claim. In particular it applies to supports minimal through one site, since any proper vanishing subsum or its complement would contain that site.

## Second stage

Choose $I$ deterministically from the sample on the success event of the first stage, conditioning on success. Put $z=(1+\delta)/(2D)$. Given $I$, sample a signed return $V$ on $I$ with probability $z^{|V|}/Z_I(z)$, writing $|V|$ for its size. For every prescribed set $B\subseteq I$,

~~~math
                     \Pr(B\subseteq\mathop{\mathrm{supp}}V\mid I)
                                  \le (2z)^{|B|}.
~~~

Indeed after fixing its signs the remaining target weight is bounded by the weight at zero by Fourier inversion, since $1+2z\cos\theta\ge0$. Thus in the whole experiment we have

~~~math
       \Pr(B\subseteq\mathop{\mathrm{supp}}V)
                    \le 2\,((1+\delta)H)^{|B|}\qquad(B\subseteq F).    \tag{4}
~~~

The biased binary collision inequality gives

~~~math
       \ln Z_I(z)\ge |I|\ln(1+2z)-S\ge(\delta/2)mH.
~~~

Indeed take two independent bit words of bias $b$ with $b(1-b)=z/(1+2z)$ and use Cauchy–Schwarz on their output probabilities. For the last inequality use (3), $\ln(1+2z)\ge 2z-2z^2$ and the choice of $D$.

Consequently with probability tending to one,

~~~math
                   a_\delta mH\le |V|\le K                           \tag{5}
~~~

for some fixed $a_\delta>0$. For the lower tail, the unnormalized weight of size $l\ge1$ is at most $(2ez|I|/l)^l$. Sum through $a_\delta mH$, choosing $a_\delta$ so $a_\delta\ln(4e/a_\delta)<\delta/4$, and include the empty word. For the upper tail the conditional containment bound gives $\mathbb E(e^{t|V|}\mid I)\le\exp(2z|I|(e^t-1))$ for $t>0$ by expanding over occupied sites. Here $2z|I|\le(1+2\delta)mH$, so an exponential Markov bound proves (5).

## Counting the witnesses

On (5) each occupied site belongs to a support inside $\mathop{\mathrm{supp}}V$ minimal through that site, by minimizing over all subsets and all signings. At least one ordinary minimal support also occurs. All these witnesses are kept by the first-stage conclusion. Each translated shape occurs at most $m$ times. Applying (4) and counting the marked sites, with $v=(1+\delta)H$, gives

~~~math
      (1-o(1))a_\delta mH\le 2m\sum_{s=T}^K A_s^\bullet v^s,\qquad
                    1-o(1)\le 2m\sum_{s=T}^K A_s v^s .
~~~

In the first inequality some term satisfies $A_s^\bullet\ge c_\delta v^{1-s}/s^2$ for a constant $c_\delta>0$. In the second some term satisfies $A_s\ge v^{1-s}/(4ms^2)$ since $v\to0$. Taking roots, using $s\ge T\to\infty$ and $(1+\delta)^{-1}>1-\epsilon$, proves (1) and (2).

The marked count does not automatically give the ordinary count. For instance on the list of integers $1,2,3,6$, all four sites give a support minimal through the last site, although the first three already admit a relation. The next argument gets many ordinary witnesses directly from large classes of binary words.

## Ordinary minimal supports in every degree range

There is an unconditional alternative to (2) with a smaller upper cutoff. Keep the same $m,G,T$ and put

~~~math
          M=mH,\qquad
          J(u)=1+\frac{1-u}{u}\ln(1-u),\quad J(0)=0.
~~~

For some integer $s$ we have

~~~math
 \boxed{\begin{gathered}
    T\le s\le\frac{(1+\epsilon)M}{2\ln2},
    \\ A_s^{1/(s-1)}\ge
           \frac{(1-\epsilon)\ln2}{H}
                  \exp\left(J\left(\frac{s\ln2}{M}\right)\right).
 \end{gathered}}                                                       \tag{6}
~~~

Here unconditional means within the same small-$`H`$ setting, with no comparison between $\ln\ln d$ and $H$. In particular the base is at least $(1-\epsilon)(\ln2)/H$. The correction $J$ comes from sampling without replacement. It increases from zero to $1-\ln2$ as the size runs from zero to $M/(2\ln2)$.

Choose

~~~math
       k=\left\lceil (1+10\delta)M/\ln2\right\rceil .
~~~

A uniform $k$-set $Q$ has probability at least $1/2$ of containing a set $R$ of at least $(1-\delta)k$ sites on which every primitive return has the stated gap and lower size bound. Indeed first take the Bernoulli sample of (3), then draw $k$ of its sites uniformly, using a fresh uniform $k$-set on the negligible event of too few sites. The marginal law is uniform. Intersect success of (3) with the event that the initial sample has size at most $(1+\delta^2)mp$, which loses $o(1)$ in probability by concentration. On this intersection, conditional on the first sample, the expected number of sites outside $I$ in this draw is at most $2\delta^2 k$. Apply Markov's inequality and take $R=Q\cap I$.

On this event, as long as at least $(1+3\delta)M/\ln2$ sites of $R$ remain, the binary words there have a class of at least $\exp((3\delta-\delta^2)M)$ words with the same sum. This follows from the full support bound in the first stage. In a class of $b$ words the average distance of distinct ordered pairs is at most $kb/(2(b-1))$. Indeed in each coordinate at most $b^2/2$ ordered pairs disagree. Some pair therefore differs on at most $(1+\delta)k/2$ sites for large $M$. Its difference supports a return. Choose any inclusion-minimal support inside that difference and erase it. Repeat until below the indicated threshold.

The erased supports are disjoint and cover at least $\delta M$ sites. Each is ordinary minimal and hence primitive. Its size lies between $T$ and $(1+\delta)k/2$, within the window in (6), and its gap is at least $G$. Taking expectations and writing $(a)_s=a(a-1)\cdots(a-s+1)$ gives

~~~math
          \tfrac12\delta M\le
             m\sum_{T\le s\le (1+\delta)k/2} s A_s\frac{(k)_s}{(m)_s}.
~~~

For a size in this sum we have $`A_s (k)_s/(m)_s\ge c_\delta H/s^3`$, by summability of $1/s^2$. Uniformly here

~~~math
        \ln\frac{(k)_s}{(m)_s}
             \le s\ln(k/m)-sJ(s/k)+O(1+s k/m).
~~~

This follows by integrating $\ln(1-t)$ on $[0,s/k]$ with bounded total variation and using $s/m\le k/m=o(1)$ in the denominator. Taking the $`(s-1)`$st root yields

~~~math
        A_s^{1/(s-1)}\ge
             (1-o(1))\frac{\ln2}{(1+10\delta)H}\exp(J(s/k)),
~~~

since $s\ge T\to\infty$ and $Hm/k$ stays bounded away from zero. On $[0,0.6]$ the derivative $J'(u)=(-u-\ln(1-u))/u^2$ is at most two. Replacing $s/k$ by $s\ln2/M$ thus costs at most $20\delta+o(1)$ in the log. Our choice of $\delta$ proves (6).

This also yields a sufficient estimate for a uniform gap involving only **ordinary** minimal supports. It would suffice to bound their counts strictly below (6) throughout its window for one fixed $\epsilon$ and all sufficiently small $H$. The threshold in (6) still falls short of the full base $1/H$ and this upper estimate is open.
