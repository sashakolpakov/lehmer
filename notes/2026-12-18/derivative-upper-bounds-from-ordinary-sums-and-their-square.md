# Derivative upper bounds from ordinary sums and their square

For an odd prime $p$, let $n=\lceil\log_2p\rceil$ and $x\ne0\bmod p$. Denote by $U_j(y)$ the set of ordinary subset sums of the first $j$ powers of $y$ starting at $1$. Use natural logarithms and put

~~~math
       S=\ln|U_n(x)|,\qquad a=S/n,\qquad
       R=2S-\ln|U_n(x^2)|,\qquad L=\ln(1/a).
~~~

Thus $R\ge0$ by cutting a length-$`2n`$ word into halves. For $a$ sufficiently small, $R$ is bounded below by a positive constant as recalled below. Define

~~~math
       W=\ln(2S/R),\qquad
       \rho=\frac R S\left(1+\ln(1+W)+\frac{W}{L}\right).
~~~

For a positive integer $t$ and an integer representative $z$ of $x$, write $S_t$ for the log number of classes of width-$`n`$ binary polynomials modulo $(p,X-z)^t$. In particular $S_1=S$. All upper bounds apply also to the first $t$ Hasse coefficients modulo $p$ and to ordinary scalar sums at any lift of $x$ modulo $p^t$.

**Theorem.** At every such prime and multiplier with $a$ sufficiently small,

~~~math
                \boxed{ S_t\le t S(1+C t\rho)\qquad(t\ge1). }          \tag{1}
~~~

The constant is absolute. If $R/S\to0$, this gives the leading upper bound $(1+o(1))tS$ throughout $t\rho\to0$. In particular the conclusion applies at every fixed depth, with no requirement on the size of $\ln n$ relative to the deficit. Neither a minimization over multipliers nor an order condition is needed.

There is also a single monic integral polynomial $Q$ with $Q(x)=0\bmod p$, $|Q(0)|=1$, degree $D$ and log Mahler measure $H$ such that

~~~math
 \boxed{\displaystyle
     D\ll R/L,\qquad |S-nH|+E_Q(n)\ll \rho S,\qquad
     E_Q(v)-E_Q(n)\ll R\ln(v/n)\quad(v\ge n).}                         \tag{2}
~~~

Here $E_Q(j)=\ln T_Q(j)-jH$, with $T_Q(j)$ the volume of the first $j$ coefficient shifts of $Q$. The log measure in (2) includes every factor. For example if $\mathrm{ord}_p(x)\ge n$, $R/S\to0$ and $a\le(2-\delta)H_n$ for a fixed $\delta>0$, then $Q$ has only one nontorsion irreducible factor $P$ counted with multiplicity. Here $H_n$ is the minimum positive log measure of an algebraic unit of degree at most $n$. The [cyclotomic removal estimate (1)](removing-all-cyclotomic-factors-from-a-small-shift-volume.md#the-polynomial-comparison) then gives $E_P(n)\ll\rho S$. We justify the marking of $P$ below.

## Smoothing by adding copies of the ordinary support

Let $\Lambda_j$ be the integer lattice of relations at $x$ in width $j$. Use the minimum

~~~math
       B(j)=\min_{M\subseteq\Lambda_j}
         \big(\ln\det M+(j-\mathrm{rank}\,M)u\big),
                 \qquad u=\ln\sqrt2 ,
~~~

where $\det$ denotes covolume and $\det 0=1$. Put $B=B(n)$. We prove

~~~math
               B\le S+O\big(R(1+\ln(1+W))\big).                       \tag{3}
~~~

Set $U=U_n(x)$ and let $bU$ denote sums of $b$ members with repetitions. The [binary alphabet inequality (6)](what-nearly-maximal-binary-growth-at-a-stride-forces-at-the-original-multiplier.md#small-sums-of-copies-of-the-whole-support) with stride two gives

~~~math
                    \ln|bU|\le S+10\lceil\log_2(b+1)\rceil R.           \tag{4}
~~~

For $s\ge3$ let $g_s$ be the integer probability proportional to $\exp(-j^2/(2s^2))$, and $`\Theta_A(s)=\sum_{v\in A}\exp(-\|v\|^2/(2s^2))`$. Take $b=\lceil2s^2\rceil$. The collision probability for the sum of $b$ independent fair binary words is at least $1/|bU|$. The [Fourier comparison (5)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#choosing-a-sublattice-of-the-kernel) gives

~~~math
            |bU|^{-1}\le g_s^{\otimes n}(\Lambda_n).
~~~

Indeed each factor $\cos^{2b}(\pi y)$ of the collision integral is at most $\widehat g_s(y)$.

We spell out the error in the lattice estimate since it is useful that it costs $B$ times an exponential, even when $B/n$ is very small. Write $M$ for a greatest-rank minimizer at $n$, $k$ for its codimension and $\Gamma$ for the projection of $\Lambda_n$ off its span. With $\tau=\sqrt2$, both $\Gamma/\tau$ and $`\tau M^*`$ are weakly stable, meaning that every sublattice has covolume at least one. This follows by testing a lifted sublattice and the kernel of a quotient, respectively.

The [relative Gaussian bound (4)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) applied to the dual, spanned over the reals by the projections of coordinate vectors, gives for $v=1/(2\pi s)$

~~~math
       \ln\Theta_{M^*}(v)\le(n-k)\ln\Theta_{\mathbb Z}(v)
                                      +C e^{-c s^2}\ln\det M .
~~~

In that proof the stability parameter is fixed at $1/\tau$. Both error terms, the weakly stable block bound and the logarithmic derivative on the single-vector blocks, are $O(e^{-c/v^2})$ directly from the displayed estimates there. By the same [projection bound (6)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#choosing-a-sublattice-of-the-kernel) at variable width,

~~~math
      \Theta_\Gamma(s)\le (\sqrt{2\pi}s/\tau)^k\exp(Ck e^{-c s^2}).
~~~

Indeed split into successive minimum-slope blocks of slopes at least $\tau$, bound each normalized unimodular block at width $s/\tau$, and apply Poisson summation and the weakly stable estimate on its dual at width $\tau/(2\pi s)$. Gaussian sums on translates are largest at zero. Summing first along $M$ and applying Poisson summation gives

~~~math
 \begin{aligned}
   g_s^{\otimes n}(\Lambda_n)
    &\le\frac{\Theta_\Gamma(s)}{(\sqrt{2\pi}s)^k \det M}
                   \frac{\Theta_{M^*}(v)}{\Theta_{\mathbb Z}(v)^n}
    \\ &\le \exp\big(-B+C B e^{-c s^2}\big).
 \end{aligned}
~~~

Now $B\le48 S$ by [binary comparison (1)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md). Taking $s^2=C_0(1+W)$ with a sufficiently large absolute $C_0$ makes $B e^{-c s^2}\ll R$. Use (4) to obtain (3).

## Using two widths

The [prefix bound (6a)](what-nearly-maximal-binary-growth-at-a-stride-forces-at-the-original-multiplier.md#a-bound-down-to-stride-two) gives

~~~math
                  \ln|U_j(x)|\le aj+5R\qquad(1\le j\le n).
~~~

Only splitting words, sumset inequalities and the invertibility of $x$ enter its proof. Thus $5R\ge\ln2-a$. Put $m=\min(\lceil R/a\rceil,\lfloor n/32\rfloor)$. Since $R\le2S$, we have $m\asymp R/a$ and $B(j)\ll R$ through width $m$ by binary comparison.

At each width take a greatest-rank minimizer. Use the [two padding inclusions and consecutive-width argument](sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#before-saturation-in-the-prime-field). Until width $2n$ the costs are at most $2B$ by monotonicity and subadditivity, so they are below $\ln p$ for small $a$. Each minimizer is saturated in the ambient integer lattice since its index in its saturation divides $p$ by primitivity inside the kernel and is less than $p$ by the covolume bound. The codimensions are positive and nonincreasing once the minimizer is nonzero, since the two paddings together increase rank by at least one.

On $[\lceil m/2\rceil,m]$ each codimension is $O(R)=o(m)$ as $a\to0$. At some pair of consecutive widths with equal codimension $d$ the earlier minimizer consists of all fitting shifts of one primitive integral polynomial $F$ and their integer combinations. Write $j$ for this earlier width and $l=j-d$. Then

~~~math
          \ln T_F(l)\ll R,\qquad d\ll R/L,\qquad l\ge4d.
~~~

Indeed $F$ has degree $d$ and nonzero constant. The [disjoint block bound (6)](exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#a-bound-for-the-slope-at-the-original-width) gives $\ln T_F(l)\ge(d/2)\ln\lfloor j/d\rfloor$. Since $j/d\gg1/a$ this proves the sharper degree estimate. Jensen gives $\ln M(F)\ll a$, so we may choose $F$ monic with unit constant.

At width $n$ the codimension $k$ is at most $d$. There is a pair of equal consecutive codimensions in $[n,n+k]$ since codimension cannot reach zero. Let $w$ be its earlier width and $Q$ the corresponding primitive polynomial, of degree $D\le k$. Then $Q(x)=0\bmod p$. Moreover $Q\mid F$, since the minimizer at $w$ contains the padded earlier minimizer and hence $F$. Choose $Q$ monic. It has unit constant. When the order of $x$ is at least $n$, every factor of $Q$ vanishing at $x$ modulo $p$ is nontorsion. Indeed a marked root of unity would have order at least $n$. All rows of the minimizer at $w$ vanish at it, so the log number of binary values there in width $n$ would be at most $2B(w)\ll na$ by binary comparison. This contradicts the [high-order prefix estimate](../../research/lehmer-mahler-measure/near-full-binary-entropy-for-prefixes-of-high-order-roots-of-unity.md) on a sufficiently small fixed fraction of the sites.

The [Gram increment estimate (2)](the-gram-increments-of-every-factor-from-one-short-block.md) for the factor $Q$ of $F$ gives

~~~math
          E_Q(v)-E_Q(u')\ll R\ln(v/u')\qquad(v\ge u'\ge4l).             \tag{5}
~~~

We used $E_F(l)\le\ln T_F(l)$ and $d\ll R$. In particular $w-D\ge n/2\ge4l$. By padding from width $n$ at cost at most $ku$ and using (3),

~~~math
        (w-D)H+E_Q(w-D)=B(w)-Du\le S+O(\rho S).
~~~

Thus $H\ll a$ since $\rho=O(1)$. Write $V=S-nH$. As $|w-D-n|\le k$, (5) and monotonicity yield

~~~math
                   0\le E_Q(2n-D)\le V+O(\rho S).                     \tag{6}
~~~

The square count tests the other direction. At width $2n$ all fitting shifts of $Q$ are modular relations. The [projected cube bound (5)](the-size-of-the-binary-support-and-derivatives-at-proportional-widths.md#an-asymptotic-for-log-support) gives

~~~math
 \begin{aligned}
    2S-R&\le\ln|U_{2n}(x)|
         \\ &\le(2n-D)H+E_Q(2n-D)+D\ln2+\tfrac12\ln\binom{2n}D
         \\ &\le 2nH+V+O(\rho S).
 \end{aligned}
~~~

Indeed $D\ln(2\mathrm e n/D)\ll(R/L)\ln(Cn L/R)\ll R(1+W/L)$ by monotonicity and $n/R=e^{L+W}/2$. It follows that $V\ll\rho S$. The opposite bound follows from (6), proving (2).

## Higher derivatives

If $tD\ge n/2$, then $t\rho S\gg n$ by (2), so (1) follows from $S_t\le n\ln2$. Otherwise $Q^t$ is in the joint kernel and all $n-tD$ fitting shifts give relations. The [power comparison at proportional widths (5)](a-common-algebraic-lift-for-two-slow-power-readings-at-one-prime.md#raising-a-polynomial-and-changing-the-width) gives

~~~math
                 E_{Q^t}(n-tD)\le E_{Q^t}(tn)
                             \le t^2\big(E_Q(n)+D/2\big).
~~~

For the last step take the full width of $tn$ shifts in the cited inequality and subtract the identical log measure term $nt^2H$ on both sides. Applying the projected cube bound again gives

~~~math
 \begin{aligned}
       S_t &\le ntH+O(t^2\rho S)+tD\ln2+\tfrac12\ln\binom n{tD}
           \\ &\le tS+O(t^2\rho S),
 \end{aligned}
~~~

since $tD\ln(\mathrm e n/(tD))\le tD\ln(\mathrm e n/D)\ll t\rho S$. This proves (1).

In the [lower estimate (14) at the original multiplier](derivative-growth-from-the-first-reading-at-the-original-multiplier.md#the-leading-constant-across-a-long-interval-of-depths) the earlier count at depth one is precisely $S$. Thus if $t\ge\ln n$, $ta\to0$ and $t\rho\to0$, both the joint and Hasse log counts are $(1+o(1))tS$ at this same multiplier. For uniform positive ordinary growth it remains necessary to exclude arbitrarily slow rates. A small relative square deficit is compatible with the estimates above.

## An application to selected ordinary counts

Here is a setting where the two estimates match even for depths well below $\ln n$. Assume uniform ordinary exponential growth fails. Use the [finite selection by two ordinary counts](one-possible-intermediate-loss-under-repeated-squaring.md#why-the-finite-minimization-works), retaining $\lceil 2^{n/2}\rceil$ distinct primes as in the larger selection there. Work on its retained blocks $2^k\le n<2^{k+1}$. For every selected pair,

~~~math
     a\sim H_n,\qquad \frac R S\ll \frac{(\ln k)^4}k+e^{-c/a},
     \qquad
     \rho\ll \frac{(\ln k)^5}k+e^{-c'/a}.
~~~

Indeed the square is before the possible change in degree, so use the estimate following (7) there at $j=1$. For the last inequality bound $\rho$ by $C(R/S)(1+\ln(2S/R))$ and distinguish which of the two terms dominates.

For all but a vanishing fraction of the retained primes, simultaneously along every choice of positive depths satisfying

~~~math
             ta\longrightarrow0,\qquad t(\ln k)^5/k\longrightarrow0 ,
~~~

both the joint and Hasse log counts are $(1+o(1))tS$. The upper bound follows from (1) at every retained prime. The [Hasse lower bound (1)](a-sharp-linear-lower-bound-for-binary-hasse-readings.md) is $(1-o(1))ntH_n$ outside at most $\exp(O(n/\ln n))$ primes, fewer than a vanishing fraction of the selection. The selection itself uses no derivative readings.

## A sharper bound for the marked irreducible factor

Suppose $\mathrm{ord}_p(x)\ge n$, $a\to0$, $R/S\to0$ and $a\le(2-\delta)H_n$ with fixed $0<\delta<1$. Write $P$ for the unique nontorsion factor from (2), $d_P=\deg P$. Then

~~~math
 \boxed{\displaystyle E_P(n)\ll_\delta R(1+W/L),\qquad
                d_P\ll_\delta R a^{1/3}/L .}                           \tag{7}
~~~

In the first inequality the term $\ln(1+W)$ from smoothing is absent. The argument uses a short prefix before comparing widths.

Write $f(j)=\ln|U_j(x)|$, $f(0)=0$. Cutting the word at $x^2$ after $j$ sites and padding the remaining sites with zeros gives, for $1\le j\le n$,

~~~math
    \ln|U_j(x^2)|\ge 2S-R-f(2n-2j)\ge 2aj-6R.
~~~

Indeed the prefix upper bound $f(i)\le ai+5R$ holds even for $n<i\le2n$, by cutting at $n$. In particular the square deficit of every prefix is at most $16R$. Use (3) at widths

~~~math
                m'\le j\le 2m',\qquad m'=\lceil C_\delta R/a\rceil,
~~~

which lie below $n$ eventually. The smoothing argument only used the word width and the additive inequality, which holds for every width by the same residue-class proof. Directly, (4) at width $j$ uses the decomposition into even and odd sites. The log sizes of their two supports sum to at least $\ln|U_j(x^2)|$ by cutting that word into the two lengths. The proof of (4) then applies unchanged. Take a fixed Gaussian width $s$ large enough in terms of $\delta$ that $(1-Ce^{-cs^2})^{-1}\le1+\delta/16$. This gives

~~~math
       B(j)\le (1+\delta/16) f(j)+O_\delta(R)
                               \le (1+\delta/4)aj
~~~

by choosing $C_\delta$ sufficiently large. Here $f(j)/j$ is small by its prefix upper bound.

At two consecutive equal codimensions in this interval use the polynomial $F'$ of the earlier width $j$ as before. Its degree $d'$ is $O_\delta(R)$ and $l'=j-d'\asymp_\delta R/a$. Write $H'=\ln M(F')$. Since $B(j)<ju$, Jensen gives $H'<u$ and hence

~~~math
                 jH'\le B(j)\le(1+\delta/4)aj<2jH_n .
~~~

The polynomial $F'$ has unit extreme coefficients and $Q\mid F'$ by padding to $w$. It therefore consists of $P$ and cyclotomic factors. Applying [cyclotomic removal (1)](removing-all-cyclotomic-factors-from-a-small-shift-volume.md#the-polynomial-comparison) at $l'\ge d'$ gives $E_P(l')\ll_\delta R$. By the [comparison of widths (8)](a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error),

~~~math
           E_P(n)\ll\frac{\ln(n/d_P)}{\ln(l'/d_P)}
                                     (E_P(l')+d_P)
                          \ll_\delta R(1+W/L).
~~~

Indeed $\ln(l'/d_P)\ge L-O_\delta(1)$ and $\ln(n/l')\le W+O(1)$.

Finally $H=\ln M(P)\sim a$ by (2) and $d_P\le D\ll R/L$. Thus $j_0=\lfloor d_P/a\rfloor$ is below $l'$ and is in the [intermediate range for the determinant excess](the-abel-sum-of-spacings-at-dyadic-ranks.md#what-a-small-log-measure-forces). More explicitly $j_0/d_P$ tends to infinity and is $o(H^{-4/3}\ln(1/H))$. The lower bound at the upper end of that range and the cited width comparison give

~~~math
        R\gg_\delta E_P(l')\ge E_P(j_0)
                    \gg d_P H^{-1/3}\ln(j_0/d_P)\gg d_P a^{-1/3}L .
~~~

This proves the second estimate in (7).
