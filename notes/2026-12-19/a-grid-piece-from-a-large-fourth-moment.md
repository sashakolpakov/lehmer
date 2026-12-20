# A grid piece from a large fourth moment

A large fourth moment of one projection column forces a positive fraction of the contracting log mass onto a grid. Both the angular error and the maximum mass per cell are smaller than the grid spacing by a power of the total log mass. The proof allows arbitrary radial scales.

## Statement

Let $S$ be any nonempty finite set of distinct nonzero points in the open unit disk, closed under complex conjugation. Write

~~~math
  z=e^{-h_z+2\pi\mathrm i\theta_z},\qquad
  H=\sum_{z\in S}h_z,\qquad a=1-e^{-2H}.
~~~

Use turns $\theta_z\in\mathbb T=\mathbb R/\mathbb Z$ and distance $`\|\cdot\|_{\mathbb T}`$ to the nearest integer. In $\ell^2(\mathbb N_0)$ let $\Pi$ project onto the real span of the real and imaginary parts of $(z^j)_{j\ge0}$ for $z\in S$. Set

~~~math
        v=\Pi e_0/a,\qquad \mathcal R=H\sum_{j\ge1}v_j^4 .
~~~

**Theorem.** For every $\epsilon>0$ there are $c,\kappa>0$ depending only on $\epsilon$ such that if $H$ is sufficiently small and $\mathcal R\ge\epsilon$, there are a positive integer $m$ and a conjugation-invariant subset $S'\subseteq S$ satisfying

~~~math
 \boxed{\begin{aligned}
      h&=\sum_{z\in S'}h_z\ge cH,
      \\ \max_{z\in S'}\|m\theta_z\|_{\mathbb T}
       +m\max_{b\bmod m}\sum_{\substack{z\in S'\\ b(z)=b}} h_z
          &\ll_\epsilon H^\kappa .
 \end{aligned}}                                                     \tag{1}
~~~

Here $b(z)$ is the nearest integer to $m\theta_z$ modulo $m$. In particular the hypothesis can be tested on the remaining points after any conjugation-invariant selection has been removed, using their own projection and total mass.

When $S$ consists of contracting conjugates of a nontorsion algebraic unit $\alpha$, the parameter $\beta$ of the [moving Gaussian grid test](the-critical-pressure-from-a-moving-gaussian-covariance.md#the-grid-test) is $O_\epsilon(H^\kappa)$ on $S'$, converting angles to radians. Thus the exponential cosine pressure satisfies

~~~math
       P_\alpha(t)\le (t-h)_+
          +O_\epsilon\left(H\frac{\ln\ln(1/H)}{\ln(1/H)}\right)
                        \qquad(t\ge0).                              \tag{2}
~~~

This yields $P_\alpha(cH)=o(H)$ for fixed $\epsilon$. The constant $c$ may depend on the fourth moment lower bound. When $S$ is the full contracting set and $\mathcal R\to0$, the [small fourth moment theorem](../2026-12-18/the-full-sparse-pressure-from-a-fourth-moment-of-the-contracting-modes.md#statement) already gives $P_\alpha(H)=o(H)$.

## From the projection to additive energy

Use Haar probability on $\mathbb T$. Let $B$ be the finite Blaschke product with zeros $S$ and constant term $\gamma=e^{-H}$. On identifying sequences with Taylor coefficients, the [projection identity](../2026-12-18/the-full-sparse-pressure-from-a-fourth-moment-of-the-contracting-modes.md#a-uniform-fourth-moment-for-weighted-projections) gives $\Pi e_0=1-\gamma B$. Indeed the orthogonal complement after complexification consists of Hardy functions vanishing on $S$, hence equals $B H^2$. Put

~~~math
    F(x)=|1-B(e^{2\pi\mathrm i x})|^2
         =2-B(e^{2\pi\mathrm i x})-\overline{B(e^{2\pi\mathrm i x})}.
~~~

Thus $0\le F\le4$, $\int F=2(1-\gamma)\le2H$ and $\widehat F(j)=a v_j/\gamma$ for $j\ge1$. Parseval gives the exact identity

~~~math
   \frac{\|F*F\|_2^2}{H^3}
     =\frac{16(1-\gamma)^4}{H^3}
       +\frac{2a^4}{\gamma^4 H^4}\mathcal R .                       \tag{3}
~~~

For $\mathcal R\ge\epsilon$ the right side is bounded below by a positive constant depending only on $\epsilon$. Fix $\tau>0$ sufficiently small in terms of that constant. Take $`A=\{F\ge\tau\}`$ and $F_1=F\mathbf1_A$. By Young's inequality,

~~~math
     \|F*F-F_1*F_1\|_2
          \le 2\|F\|_1\|F-F_1\|_2
          \le 4H\sqrt{2H\tau}.
~~~

Consequently $`\|\mathbf1_A*\mathbf1_A\|_2^2\gg_\epsilon H^3`$ since $F_1\le4\mathbf1_A$. This quantity is at most $|A|^3$, and $|A|\le 2H/\tau$, so $|A|\asymp_\epsilon H$.

Choose $N$ so large that $F$ varies by at most $\tau/2$ on every arc of length $1/N$. Let $L\subseteq\mathbb Z/N\mathbb Z$ index the intervals $[j/N,(j+1)/N)$ meeting $A$, and let $U$ be their union. Then $F\ge\tau/2$ throughout $U$, giving $|L|/N\asymp_\epsilon H$. With $E(L)$ the number of ordered quadruples $i+j=k+l$ in $L$, we have

~~~math
       H^3\ll_\epsilon\|\mathbf1_U*\mathbf1_U\|_2^2
                        \le 3E(L)/N^3 .
~~~

Indeed the middle quantity counts triples $x,y,z\in U$ with $x+y-z\in U$ by Haar measure. Their four interval indices satisfy $`i+j-k-l\in\{-1,0,1\}`$ modulo $N$. For each shift the number of quadruples is at most $E(L)$ by Cauchy–Schwarz on the pair-sum counts, and each index triple has volume at most $N^{-3}$.

We may therefore apply the [cyclic energy consequence of the progression argument](a-grid-for-any-bounded-doubling-piece.md#the-grid-for-a-progression). There exist $L'\subseteq L$ of size $\gg_\epsilon |L|$ and a positive integer $m$ such that for some $\nu=\nu(\epsilon)>0$,

~~~math
    \delta=\frac mN+\max_{j\in L'}\|mj/N\|_{\mathbb T}
                      \ll_\epsilon H^\nu .
~~~

Every point of every interval indexed by $L'$ lies in the union of the arcs $I_b$ of radius $\delta/m$ centered at $b/m$. In particular

~~~math
                 \int_{\bigcup_b I_b} F\gg_\epsilon H.              \tag{4}
~~~

## Returning from the boundary to the zeros

Let $s=\sqrt\delta$, small enough that $s<1/4$. Around each $b/m$ draw the arc $K_b$ of radius $s/m$. These arcs are disjoint. Discard a cell if the zeros with angles in $K_b$ have total log mass greater than $s/m$. There are at most $mH/s$ discarded cells, so the integral of $F$ on their short arcs $I_b$ is at most $8H\delta/s=8Hs$.

Use all remaining cells, writing $I$ for the union of their short arcs. Let $S'$ consist of all zeros with angles in the remaining $K_b$. This selection respects conjugation. Factor $B=B_{\rm near}B_{\rm far}$ according to $S'$ and its complement, normalizing both constant terms to be positive. An empty product is one. With $h$ as in (1), the boundary integral satisfies

~~~math
         \int |1-B_{\rm near}|^2=2(1-e^{-h})\le2h .
~~~

We claim that $G(x)=|1-B_{\rm far}(e^{2\pi\mathrm i x})|^2$ satisfies

~~~math
                          \int_I G\ll Hs .                          \tag{5}
~~~

For each retained cell put $J_b$ equal to the arc of radius $s/(2m)$ with the same center. On their union $J$, every far zero has angular distance at least $s/(2m)$. The absolute derivative in turns of a Blaschke factor of radius $e^{-u}$ and argument $2\pi\theta$ along the unit circle is

~~~math
        2\pi\frac{\sinh u}{\cosh u-\cos(2\pi(x-\theta))}
           \ll \frac{u}{u^2+\|x-\theta\|_{\mathbb T}^2}
                   \qquad(0\lt u\le1).
~~~

All factors have modulus one there, so the product rule and integration outside distance $s/(2m)$ give $\int_J |G'|\ll mH/s$. For $x\in I_b\subset J_b$ the value $G(x)$ is at most its average over $J_b$ plus $\int_{J_b}|G'|$. Sum over the retained cells to obtain

~~~math
     \int_I G\le \frac{2\delta}{s}\int_J G
                         +\frac{2\delta}{m}\int_J |G'|
                 \ll H\delta/s ,
~~~

since $\int G=2(1-e^{-(H-h)})\le 2H$. This proves (5).

Finally $F\le2|1-B_{\rm near}|^2+2G$ on the circle. By (4) and the discarded-cell bound,

~~~math
                  H\ll_\epsilon\int_I F\le4h+O(Hs).
~~~

Thus $h\gg_\epsilon H$. The two terms on the left of the second line of (1) are each at most $s$, proving the theorem with $\kappa=\nu/2$.
