# Translating a character on one side of an interval

We bound the probability of large Fourier means on many windows. We use the contracting conjugates to translate a character so that the means on the right are preserved in expectation, while each prescribed phase on the left has a definite cost. The comparison is **relative to the original return probability**. There is no error term depending on the degree of the unit.

## Two bounds for the large window means

Let $\beta$ be a nontorsion algebraic unit with log Mahler measure $H$, and let $\chi$ be a Haar character of the additive group $\mathbb Z[\beta]$. For integers $4\le b\le m$ put $j=\lceil m/b\rceil$ and use the [one-pair experiment](one-pair-per-window-and-the-distribution-of-covered-positions.md#an-exact-sampling-law-and-two-lower-bounds) with the labels $\beta^i$. In particular let

~~~math
 \begin{aligned}
      z_i&=\chi(\beta^i),\qquad
      C_y=\frac1b\sum_{k=0}^{b-1}z_{(y+k)\bmod m},\qquad
      W=\frac1m\sum_{y=0}^{m-1}|C_y|^2,
      \\ D_j&=\mathbb E W^j,\qquad d\nu=\frac{W^j}{D_j}\,d\Pr,\qquad
      M_\alpha=\frac1m\sum_{y=0}^{m-1}
                         |C_y|^2\mathbf1_{|C_y|\ge\alpha}.
 \end{aligned}
~~~

Take $b\to\infty$ with $j/\sqrt b\to\infty$. Put $h=\min(H,1)$. For every fixed $\alpha\in(0,1)$, $\gamma>0$ and $u\ge\gamma/\sqrt b$,

~~~math
   \boxed{\displaystyle
       \nu(M_\alpha\ge u)
                \le \exp\left(C_\alpha j-c_\alpha hmu\right).}          \tag{1}
~~~

Here $C_\alpha,c_\alpha>0$ depend only on $\alpha$. Thus when $H\sqrt b\to\infty$, even a fixed positive multiple of $1/\sqrt b$ in these windows is exponentially unlikely in $j$.

The second bound preserves the leading constant when the window means are close to one. For every $\epsilon\in(0,1)$ there are $\delta,c_\epsilon>0$ such that for sufficiently small $H$,

~~~math
     \boxed{\displaystyle
       \nu\left(
       M_{1-\delta}\ge(1-\delta)W,\quad
       W\ge\max\left\{\frac{\epsilon}{\sqrt b},\frac{(1+\epsilon)j}{mH}\right\}
         \right)\le e^{-c_\epsilon j}.}                                \tag{2}
~~~

In particular suppose the expected fraction covered by the returning windows is asymptotic to $2/\sqrt b$. Then necessarily $\limsup H\sqrt b\le1$. The [first-hit argument](the-first-hit-and-the-cost-of-cancelled-pairs-in-windows.md#what-near-equality-forces) gives $W\sqrt b\to1$ in probability under $\nu$ and the spatial average of $\min(G_y,1-G_y)$ is $o_{\Pr}(1/\sqrt b)$, where $G_y$ is the mean of $|C_v|^2$ over $v=y-b+1,\ldots,y$ modulo $m$. By concavity the same bound holds before averaging over $v$. Hence $M_{1-\delta}/W\to1$ in probability for each fixed $\delta>0$. Apply (1) if $H$ stays away from zero and (2) if $H\to0$.

## A translation estimate at one cut

Take any integer $0\le c\le m$, any $I\subseteq[0,c)$, and any set $R$ of starts of windows entirely in $[c,m)$, so $c\le y\le m-b$ for $y\in R$. Write $W_R=m^{-1}\sum_{y\in R}|C_y|^2$. For arbitrary unit complex numbers $\omega_i$, let

~~~math
                 L_I(\chi)=\sum_{i\in I}(1-\Re(\overline{\omega_i}z_i)).
~~~

**Lemma.** For every $0<\eta<1$, all sufficiently large fixed $K$ depending on $\eta$, and all sufficiently small $H$, one has

~~~math
       \boxed{\displaystyle
          \mathbb E W_R^j e^{-KH L_I}
             \le e^{-(1-\eta)H|I|+\eta j} D_j
                   \qquad(m\ge C_\eta b^2).}                          \tag{3}
~~~

At any width the same inequality holds upon inserting $\mathbf1_{W_R\ge C_\eta b/m}$ on the left. We prove more generally, for $K>0$ and $h=\min(H,1)$,

~~~math
   \mathbb E W_R^j\mathbf1_{W_R\ge C_K b/m}\, e^{-Kh L_I}
      \le \exp\left(C_K j-(1-3K)Kh|I|\right)D_j                        \tag{4}
~~~

for a constant $C_K$ depending only on $K$. We will use (4) with small $K$.

### The Gaussian on the contracting directions

Let $V$ be the real span of the real and imaginary parts of the sequences $`(z^i)_{i\in\mathbb Z}`$ for contracting conjugates $z$ of $\beta$. Restriction to any infinite suffix is injective by the Vandermonde determinant, and $`\sum_{i\ge c} v_i^2`$ is a positive definite quadratic form on $V$. Each $v\in V$ defines a real additive functional on $\mathbb Z[\beta]$ with value $`v_i`$ at $\beta^i$, since all relations vanish at the indicated conjugates. Use the Gaussian probability measure on $V$ with density proportional to

~~~math
                    \exp\left(-2\pi^2 K h\sum_{i\ge c}v_i^2\right)
~~~

relative to Lebesgue measure. Write $\chi+v$ for the character with phases $z_i e^{2\pi\mathrm i v_i}$.

Let $\Pi$ be the orthogonal projection onto the restrictions of $V$ to $[0,\infty)$ in real $\ell^2$. By the [Blaschke identities (4)](../2026-12-19/all-orders-decay-of-the-sparse-return-pressure.md#projection-identities-at-arbitrary-multiplicity), with multiplicity one, $`p_i=\|\Pi e_i\|^2`$ decreases weakly from $p_0=1-e^{-2H}$ to zero. In particular

~~~math
 \begin{aligned}
   \mathbb E_v e^{2\pi\mathrm i v_{c+i}}&=\exp\left(-\frac{p_i}{2Kh}\right)
                                           &&(i\ge0),
   \\ \min_{d\in V:\ d_i=1}\sum_{k>i}d_k^2
       &=p_0^{-1}-1=\frac1{e^{2H}-1}        &&(i\in\mathbb Z).
 \end{aligned}                                                         \tag{5}
~~~

The first equality follows by using an orthonormal basis in the suffix norm. For the second, on the suffix starting at $i$ the norm squared of evaluation at the first site is $p_0$, by translation of $V$.

### The cost of each earlier site

We claim, uniformly in a fixed character $\psi$,

~~~math
 \begin{aligned}
  \mathbb E_v e^{-Kh L_I(\psi-v)}
     &\le e^{-(1-3K)Kh|I|},
  \\ \mathbb E_v e^{-KH L_I(\psi-v)}
     &\le e^{-(1-\eta)H|I|}
             \qquad (K\text{ sufficiently large},\ H\text{ sufficiently small}).
 \end{aligned}                                                         \tag{6}
~~~

Insert the factors in order of decreasing index. At the site $i$ being inserted let the coupling $s$ vary from zero to $Kh$. Let $f$ be the current probability density on $V$, normalized after the later factors and the partial factor at $i$. Choose a minimizing direction $d$ in (5), write $\partial$ for differentiation in that direction, and let $Y$ denote the angle at $i$ in the current factor, so $\partial Y=-2\pi$. Set $`q=\int\cos Y\,f`$. By (5) we have pointwise

~~~math
         -\partial^2\ln f\le4\pi^2 B,\qquad
         B=s+\frac{Kh}{e^{2H}-1}\le \frac{3K}{2}.
~~~

Indeed the sites on the left already inserted and the sites in the Gaussian suffix are disjoint subsets of the indices strictly after $i$. Integrating by parts gives

~~~math
              \int(\partial\ln f)^2 f=-\int(\partial^2\ln f)f
                                                            \le4\pi^2 B .
~~~

All integrations by parts are justified by the Gaussian factor. Differentiating the sine once and applying Cauchy–Schwarz gives $`q^2\le B\int\sin^2 Y\, f\le2B(1-q)`$. Differentiating the cosine twice gives $|q|\le(4\pi^2)^{-1}\int|\partial^2 f|$. Since $\partial^2 f\ge-4\pi^2 B f$ and has integral zero, this gives $|q|\le2B\le3K$.

For large $K$ and small $H$, $q^2\le K(1+2H)(1-q)$ also gives $1-q\ge(1-\eta)/K$. Indeed the contrary would imply $(1-1/K)^2<(1+2H)(1-\eta)$. Now the derivative in $s$ of the log normalizer is $q-1$. Integration on $[0,Kh]$ and multiplication over $I$ prove (6).

### Retaining the right-hand windows

Let $a_i=\mathbb E_v e^{2\pi\mathrm i v_i}$ for $i\ge c$. By (5) the numbers $a_i$ are nondecreasing and belong to $[e^{-1/K},1]$. For a start $y\in R$ we have

~~~math
  \left|\mathbb E_v C_y(\chi+v)-a_y C_y(\chi)\right|
                       \le a_{y+b-1}-a_y .
~~~

These differences sum to at most $b$ by monotonicity. Squaring and using Jensen,

~~~math
       \mathbb E_v W_R(\chi+v)\ge e^{-2/K} W_R(\chi)-2b/m.              \tag{7}
~~~

In particular for sufficiently large $K$ and $W_R\ge C_\eta b/m$ the right side is at least $e^{-\eta}W_R$. At every fixed $K>0$ it is at least $e^{-2/K}W_R/2$ when $W_R\ge 4e^{2/K} b/m$. Raise to the power $j$, use Jensen again, multiply by $e^{-Kh L_I(\chi)}$ and integrate. Changing variables $\psi=\chi+v$ by Haar invariance, we obtain the integral of $W_R(\psi)^j$ times the left side of (6), up to the factor $e^{\eta j}$ or $(2e^{2/K})^j$. This proves the truncated version of (3) and (4).

For (3) without truncation, (7) gives

~~~math
       W_R(\chi)^j\le e^{2j/K}
                        \mathbb E_v(W_R(\chi+v)+2b/m)^j .
~~~

After the same change of variables use Minkowski and $D_j^{1/j}\ge\mathbb E W=1/b$, the latter by distinctness of the powers. This gives

~~~math
        \mathbb E(W_R+2b/m)^j\le(1+2b^2/m)^j D_j.
~~~

Taking $2/K\le\eta/2$ and $m\ge4b^2/\eta$ proves (3).

## Counting disjoint windows on the left

First consider (1). We can assume $u\le1$. Discard the at most $b-1$ starts wrapping around the cycle. Cut so that on either side there is at least $u m/3$ in the sum of $|C_y|^2$ over the windows with $|C_y|\ge\alpha$ lying entirely on that side. This is possible by taking a median of that weight, since $b=o(um)$. At most $b$ additional windows straddle the cut. One side retains at least $mW/3$ of the unrestricted sum, since $W\ge u$. Make it the right side, reversing the word if necessary. Reversal gives the same setting with $\beta^{-1}$ in place of $\beta$, of the same log measure, since a common multiplication by $\beta^{m-1}$ preserves Haar probability on the dual. Thus $W_R\ge W/3$ for all the starts in this suffix.

On the left there are at least $um/3$ starts with $|C_y|\ge\alpha$. Among these take the most numerous residue class of starts modulo $b$. The windows in one such class are disjoint and the selected class contains at least $um/(3b)$ of them. For each chosen window take a direction from a fixed finite net on the circle such that the real projection of its mean in that direction is at least $\alpha/2$. Use the union of these windows for $I$, with $\omega_i$ the selected direction on each. Thus

~~~math
                 |I|\ge um/3,\qquad L_I\le(1-\alpha/2)|I|.
~~~

Fix $K=\alpha/12$. At each choice of the cut, direction of the word, residue class, selected starts in that class and net directions, (4) yields an upper bound for the $\nu$-probability of these conditions together with $W_R\ge W/3$ and $W\ge u$. It is

~~~math
              \exp\left((C_K+\ln 3)j-(\alpha/2-3K)Kh|I|\right).
~~~

The truncation in (4) is harmless as $mu/b\to\infty$. There are at most $2(m+1)b(1+N_\alpha)^j$ choices, where $N_\alpha$ is the size of the net, because the given residue class has at most $j$ starts. Since $\ln m=o(j)$ by $j/\sqrt b\to\infty$, this proves (1).

## Sharp cost when the window means approach one

For (2) choose small $t,\sigma,\eta>0$ so that

~~~math
      (1-2\eta)(1-\sigma)t(1+\epsilon)
                  >-\ln(1-t-\sigma t)+3\eta .
~~~

This is possible by first choosing $t$ small, then $\sigma$, then $\eta$. Take $K$ as in (3), and write $\zeta=\eta/K$. Choose a finite net on the circle with $N$ directions such that rounding changes a projection by at most $\zeta/2$. Fix a large integer $L$ with $\ln(1+N)/L<\eta$. All these choices precede the choice of $\delta$.

On the event in (2) take the cut at which the sum of $|C_y|^2$ over windows entirely on the left first reaches $tmW$. This cut exists and the overshoot is at most one. Discarding starts across the cut and the wraparound costs at most $2b=o(mW)$. For all the windows entirely on the right we thus have $W_R\ge(1-t-\sigma t)W$. On the left at least $(t-\delta)mW$ starts have $|C_y|\ge1-\delta$. The total squared weight of starts with $|C_y|<1-\delta$ in the whole word is at most $\delta mW$.

Partition the positions before the cut into consecutive blocks of length $Lb$, discarding the final incomplete block. Retain every full block containing some start on the left with $|C_y|\ge1-\delta$, except for blocks in which

~~~math
             \sum_{y\text{ in block}:\ |C_y|<1-\delta}|C_y|^2
                                       >\sqrt\delta\, b .
~~~

These exceptions cost at most $`L\sqrt\delta\,mW`$ positions. With $I$ the union of retained blocks we obtain $|I|\ge(1-\sigma)tmW$ by choosing $\delta$ sufficiently small and then using $Lb=o(mW)$.

On each retained block every start satisfies $|C_y|\ge1-\delta^{1/4}$ for sufficiently small fixed $\delta$ and large $b$. Otherwise, moving from a start with $|C_y|\ge1-\delta$ towards the low one, the bound $|C_{y+1}-C_y|\le2/b$ would give at least $\delta^{1/4} b/10$ starts of modulus between $1-\delta^{1/4}$ and $1-\delta^{1/4}/2$. Their squared weight exceeds $`\sqrt\delta\,b`$. This reasoning uses all starts in a block, including those whose windows extend past the block.

For such a start $y$ let $\omega_y$ be the direction of its mean. The sum of $|z_i-\omega_y|^2$ on its window is at most $2\delta^{1/4} b$. Hence directions at two starts separated by at most $b/2$ differ by $O(\delta^{1/8})$ by averaging over the overlap. The $L$ successive disjoint windows forming the block have directions within $O(L\delta^{1/8})$ of the first direction, using at most three such steps between consecutive starts. The projection of the whole block mean in this first direction is therefore at least $1-\zeta/2$ upon decreasing $\delta$ further. Rounding to the chosen net gives $L_I\le\zeta|I|$ with one direction per retained block.

For each fixed cut and specification of retained blocks and directions, apply the truncated version of (3), since $mW_R/b\to\infty$. The contribution to the probability in (2) is at most

~~~math
        \exp\left((\eta-\ln(1-t-\sigma t))j-(1-2\eta)H|I|\right).
~~~

Here $H|I|\ge(1-\sigma)t(1+\epsilon)j$ on every specification that can arise. There are at most $(m+1)(1+N)^{j/L}$ specifications. Summing and using $\ln m=o(j)$ proves (2) by our strict choice of the parameters.

The estimates restrict the log measure of any unit attaining the leading constant. They do not exclude a sequence with $H\sqrt b$ close to one, which is the remaining case for the [sharp covering threshold](the-sharp-covering-threshold-for-one-pair-per-window.md#the-two-alternatives).
