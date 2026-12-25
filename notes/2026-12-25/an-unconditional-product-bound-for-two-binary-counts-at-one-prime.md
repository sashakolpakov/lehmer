# A product bound for two binary counts at one prime

## The product bound

Take an odd prime $p>2^{N-1}$ and $x$ of order at least $N$ in $\mathbb F_p^\times$. Write

~~~math
    A_w=\sum_{i=0}^{w-1}\{0,x^i\},\qquad S_w=\ln|A_w|,\qquad
    s_w=S_w/w,\qquad T_w=2S_w-S_{2w}.
~~~

Thus $T_w$ is the log loss in the sum $A_w+x^w A_w$ relative to $|A_w|^2$. There is no restriction on whether $2w$ lies beyond the original bit length. Suppose $1\le m\le N$ and the first $m$ powers have distinct sums with digits $0,\ldots,m^4$. Put

~~~math
 t=N/m,\quad L=\ln(2t),\quad R=m t^{1/4} L^{3/4},\quad B=R/\sqrt L,
 \qquad
 \Psi(v)=\min\{v,\ R,\ B(v/B)^{1/7}\ln^{3/7}(2+v/B)\}.
~~~

**Theorem.** For large $t$, simultaneously at every integer $1\le v\le N$,

~~~math
                \boxed{ S_N S_v\gg R\,\Psi(v) . }                     \tag{1}
~~~

There is no upper bound hypothesis on either count. When $s_N$ is sufficiently small, the stronger conclusion is

~~~math
              \boxed{ \sqrt{S_N T_N}\ S_v\gg R\,\Psi(v) . }           \tag{2}
~~~

In particular, uniformly for all the inputs in (1),

~~~math
 \begin{aligned}
       S_N S_{\lceil R\rceil}&\gg R^2(\ln L/L)^{3/7},
       \\ S_N S_v&\gg R^2\qquad \left(R(L/\ln L)^3\le v\le N\right).
 \end{aligned}                                                        \tag{3}
~~~

The [earlier product estimate](../2026-12-24/two-separated-lengths-cannot-both-have-small-binary-counts.md#the-two-length-bound) required $v\ge mt^{1/4+\delta}$ with fixed $\delta>0$ for the second line. The [previous estimate at the fourth root scale](the-binary-count-at-the-fourth-root-scale-and-on-masked-layers.md#the-prefix-estimate) assumed $S_N\le K R$ with fixed $K$. The new statement also bounds how small the overlap loss can be. For instance when $s_N$ is small the second line gives $T_N\gg R^4/(S_N S_v^2)$ by (2).

For $N=\lceil\log_2 p\rceil$ one may always take the **largest** admissible $m$. The choice $m=1$ works at every input. Since $(1+m^4)^m\le p$, we have $t\to\infty$ uniformly as $N\to\infty$ (split at $m=\sqrt N$). In the references below the digit-box statements with $m\ge2$ extend to $m=1$, since the marked degree bound $d\gg m$ then follows from $d\ge1$ and the first binary position still gives two readings.

The log counts in (1) can be replaced by negative log maximum probabilities under independent fair bits by the [binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md). The same replacement works for the two factors $S_N,S_v$ in (2), keeping $T_N$ defined from support sizes.

## An estimate for both losses

Assume $s_N$ is sufficiently small. Set

~~~math
       \ell=\ln(1/s_N),\qquad Q=\sqrt{S_N T_N},\qquad
       Z=\sqrt{\frac{m\ell}{s_N T_N}}=\frac{m\sqrt{t\ell}}{Q}.
~~~

Fix $\delta>0$. Whenever $Z\ge e^{\delta\ell}$ and $s_v$ is sufficiently small, put $\lambda=\ln(1/s_v)$. We claim

~~~math
       \boxed{\displaystyle
       T_v^2 T_N\gg_\delta
          \frac{m^3\ell^3}{s_N}\min\{1,\lambda/(\ell s_v^{1/3})\}.}    \tag{4}
~~~

To see this take a marked irreducible factor $P$ of the [native polynomial at the long length](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients). It divides the native polynomial at $v$ by [nesting at the same price](../2026-12-24/two-separated-lengths-cannot-both-have-small-binary-counts.md#what-the-prime-lattice-gives-at-two-widths). Take a root $\alpha$ of $P$ and write $d=\deg P$. The [degree estimate and norm packing](../2026-12-24/a-power-gain-for-dense-blocks-and-a-spacing-law-for-sparse-ones.md#power-growth-at-one-width) give

~~~math
        d\gg m,\qquad d\ln(1/s_w)\ll s_w^{1/3} T_w
                                        \quad (w=v,N).               \tag{5}
~~~

At each width $w$ retain $b_w=\lfloor T_w/s_w\rfloor$ sites. This is at most $w$ by monotonicity of $S_w$, and comparable to $T_w/s_w$ by (5). The [whole polynomial support estimate (7)](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#choosing-the-recurrence-and-bounding-its-degree) gives

~~~math
                         S_{b_w}(\alpha)\ll T_w.                      \tag{6}
~~~

Indeed the linear part is at most $b_w s_w$, and the excess term is $O(T_w)$ already at $w$. From (5) we also have $Z\ll s_N^{-1/3}$ and $T_N\gg mZ\ell$.

If $b_v\ge b_N$, use $S_N\le\lceil N/v\rceil S_v$, so $s_v\ge s_N/2$ and $T_v\gg T_N\gg m Z\ell$. This suffices for (4). Otherwise apply the [inverse root and degree drop estimate (1a)](a-short-prefix-bound-from-inverse-roots-and-degree-drops.md#the-bound) at lengths $b_N,b_v$ to the one unit $\alpha$. Use budget $Y=C T_N$ in (6) for a large enough absolute $C$. The long parameters there satisfy

~~~math
       L'=\ln(b_N/Y)=\ell+O(1),\qquad
       Z'=\sqrt{b_N d L'}/Y\asymp Z\sqrt{d/m}\gg Z.
~~~

Thus the hypothesis for (1a) holds with $\delta/2$ once $\ell$ is large. The short rate is at most $C' s_v$ by (6), so its inverse logarithm is at least $\lambda/2$ for small $s_v$. We conclude

~~~math
     T_v\gg_\delta mZ\ell\min\{1,\sqrt{\lambda/(\ell s_v^{1/3})}\}.
~~~

Squaring and multiplying by $T_N$ proves (4).

## A threshold depending on the long count

There is a strengthening of (1) and (2). Use $Q=\sqrt{S_N T_N}$ for small $s_N$, and set $Q=S_N$ otherwise. Put $A=Q/R$. For every fixed $0\le\eta<1$,

~~~math
                        Q S_v\gg_\eta R\,\Psi(v A^\eta).              \tag{7}
~~~

In particular $Q S_v\gg_\eta R^2$ as soon as $v\ge R(L/\ln L)^3/A^\eta$. The same holds with $\eta=1$ throughout $Q\le m t^{1/2-\epsilon}$ for each fixed $\epsilon>0$, with constants depending on $\epsilon$. All these conclusions also hold with $Q=S_N$ throughout, using $A=S_N/R$. In fact $\Psi(u)/u$ is nonincreasing on $u>0$, so $\Psi(v A^\eta)/A$ is nonincreasing in $A$ for $0\le\eta\le1$.

### Uniformity over the whole range

The [one-length bound](../2026-12-24/a-power-gain-for-dense-blocks-and-a-spacing-law-for-sparse-ones.md#power-growth-at-one-width) and the first $m$ independent positions give

~~~math
      S_v\gg \begin{cases}
         v & (v\le m),
         \\ m(v/m)^{1/4} & (v>m).
      \end{cases}
~~~

First take $0\le\eta<1$ and choose $0<\epsilon<(1-\eta)/(4(4-\eta))$. In the range $Q\ge m t^{1/2-\epsilon}$ we have

~~~math
  A^{1-\eta/4}\ge
    (t^{1/4-\epsilon}L^{-3/4})^{1-\eta/4}
                            \gg_\eta (R/m)^{3/4}.
~~~

Here the positive margin in the power of $t$ absorbs the logarithms, and one can fix $\epsilon$ at half its displayed upper cutoff. Thus $A\ge1$ for large $t$. We claim $S_v\gg_\eta\min(v A^{\eta-1},R/A)$, which suffices. For $v\le m$ this is immediate. For $v\ge m$ the ratio of this target to $m(v/m)^{1/4}$ is bounded by its maximum over positive real $v$ at $v=R/A^\eta$. That maximum is $(R/m)^{3/4}/A^{1-\eta/4}$, as required.

For the remaining argument fix any $0<\epsilon<1/4$ and suppose $Q\le m t^{1/2-\epsilon}$. This forces $s_N$ small in our choice of $Q$, since a rate bounded below with $Q=S_N$ would contradict the displayed upper bound. By (5) at $N$,

~~~math
        Q^2\gg m^2 t\,\ell\, s_N^{2/3},\qquad
        \ell\asymp_\epsilon L,\qquad Z\ge t^\epsilon\sqrt\ell .
~~~

For the log comparison use $s_N^{2/3}\ll t^{-2\epsilon}$ and $S_N\ge m\ln2$. This puts us in (4) with $\delta=\epsilon/2$ for large $t$. Also $A\gg_\epsilon1$. Indeed $T_N\le S_N$ and (5) give $s_N\gg_\epsilon(L/t)^{3/4}$, which suffices in the lower bound on $Q^2$.

We prove (7) with $\eta=1$ here. This suffices for smaller $\eta$ since $A$ is bounded below, $\Psi$ is increasing and $\Psi(u)/u$ is nonincreasing. When $s_v$ is bounded below use $\Psi(vA)\le vA$. Otherwise (4) and $T_v\le S_v$ give

~~~math
             A S_v\gg_\epsilon R
                         \min\{1,\sqrt{\lambda/(L s_v^{1/3})}\}.      \tag{8}
~~~

The first entry suffices. If the second is smaller, rearranging gives

~~~math
     A S_v\gg_\epsilon B(vA/B)^{1/7}\lambda^{3/7}.
~~~

If $vA\le2B$ then $\ln(2+vA/B)\ll\lambda$. For $vA>2B$ the same holds if $A S_v\le\sqrt{vAB}$ since $s_v=A S_v/(vA)$. Otherwise $\sqrt{vAB}\gg B(vA/B)^{1/7}\ln^{3/7}(2+vA/B)$ suffices directly. This proves (7). Set $\eta=0$ for (1) and (2). Evaluating $\Psi$ gives (3).

For $S_N$ of order $R$, (1) is still compatible with a long stretch where $S_v$ stays of order $R$. The estimates leave the uniform bound $S_N\gg N$ open.
