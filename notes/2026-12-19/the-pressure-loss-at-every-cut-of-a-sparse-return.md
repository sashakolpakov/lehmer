# The pressure loss at every cut of a sparse return

How much more likely is a signed return if two consecutive pieces can cancel each other? At small activity, the log of this factor is exponentially small in the inverse cube of the activity, up to a finite-measure error, **on the scale of the two-block loss** $Q$. A direct use of the [sparse pressure estimate](a-weighted-projection-and-the-inverse-cube-in-the-sparse-pressure.md#the-uniform-bound) gives the same kind of decay on the much larger scale $nH$.

The proof also gives a necessary condition on the dependence between consecutive digits in long returns. It applies all the way to differences of two fair binary words.

## The finite test

Under failure of uniform growth take the [selected near-minima](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion). Use the original prime $p$ of bit length $n=2^j$, the multiplier $y$ and the ordinary binary subset sums $B_w$ at width $w$. Write

~~~math
 S=\ln |B_n|,\qquad \rho=S/n,\qquad Q=2S-\ln |B_{2n}|,\qquad
 T=\ln(1/\rho),\qquad \Delta=Q\rho^{1/15}.
~~~

We have $\rho\to0$ and $Q\ll S/j$. For a finite set of positions $I$, put

~~~math
 Z_I(z)=\sum_{\substack{a\in\{0,\pm1\}^I
                         \\ \sum_{i\in I}a_i y^i=0}}z^{|\mathop{\mathrm{supp}}a|},
                  \qquad Z_w=Z_{[0,w)}.
~~~

Take $1\le u,v\le n$, $0\le g\le 2n$ and $I=[0,u)\cup[u+g,u+g+v)$. Define

~~~math
         J_{u,v,g}(z)=\ln\frac{Z_I(z)}{Z_u(z)Z_v(z)}.
~~~

In particular $\exp(-J_{u,v,g})$ is the probability that **both pieces return separately**, conditional on their combined return, for independent digits with probabilities proportional to $1,z,z$ at $0,1,-1$. The case $z=1/2$ uses exactly the differences of two independent fair bits at each position.

**Theorem 1.** There is an absolute $c>0$ such that, uniformly in both lengths and the gap,

~~~math
 \boxed{\displaystyle
    0\le J_{u,v,g}(\lambda\rho/2)
       \ll Q\left(e^{-c/\lambda^3}+\rho T\lambda^2\right)
                      \qquad (0<\lambda\le1).}                         \tag{1}
~~~

In particular there is no remainder independent of $\lambda$. With the same digits at every cut and $g=0$, this bounds the negative log of the conditional chance of splitting even a return of length $2n$ into two returns of length $n$. For $\lambda$ a sufficiently small constant times $T^{-1/3}$ the bound is $O(Q\rho T^{1/3})$. This is a log probability estimate and need not give probability close to one.

## A bound by the dependence in a short block

Use the lifting unit $\beta$, of degree $d$ and log Mahler measure $H$, and write $X=S-nH$. The [scale estimates (5)](a-single-alphabet-for-every-disjoint-placement-up-to-the-field-size.md#bounds-for-a-word-before-reduction) give

~~~math
 H\sim\rho,\qquad X=Q+O(Q/T),\qquad d\ll Q\rho^{1/3}/T,\qquad
                  d\ln n=o(n).                                      \tag{2}
~~~

For the proof take all words on powers of $\beta$ in $O=\mathbb Z[\beta]$. This preserves the stated finite tests. In fact for a nonzero sum in $O$ at width at most $4n$ with signed digits, its log absolute norm is at most $4nH+d\ln(4n)<\ln p$. Vanishing in the field would force divisibility by $p$. The reverse implication uses reduction. Limits in the width below are always taken at the fixed unit before varying the near-minimum.

Let $0<z\le1/2$, $q=2z/(1+2z)$, and denote by $\pi$ the law with probabilities $1-q,q/2,q/2$ at $0,1,-1$. Write

~~~math
 \begin{gathered}
 A_w=w\ln(1+2z)-\ln Z_w(z),\qquad
 a=\lim_{w\to\infty} A_w/w,\qquad
 \Pi=\ln(1+2z)-a,\qquad D_w=A_w-wa .
 \end{gathered}
~~~

Thus $e^{-A_w}$ is the return probability for the product law $\pi^w$. The limit exists and $D_w\ge0$ by concatenating returns. All parameters here depend on $z$.

Condition a word of length $m$ on a return. Take the law as seen from a uniformly selected site and pass to any stationary subsequential limit $\nu$ on two-sided sequences as $m\to\infty$. For example, extend the word by zero outside its positions. Compactness gives a subsequence with convergence on every fixed window, and shifting the site by one costs at most $2/m$ in total variation. Use $\nu_l$ for the marginal on $l$ consecutive positions and $\mathsf H$ for Shannon entropy in nats.

**Theorem 2.** Fix a sufficiently large absolute $C$. For any $L\ge0$ put

~~~math
       b=\left\lceil\frac{X+C\Delta+dL}{H}\right\rceil,\qquad
       \delta=d e^{-L}.
~~~

Uniformly for $1\le w\le n$ and for every such limit,

~~~math
 \boxed{\begin{aligned}
    0\le D_w
      &\le ba-D_{\rm KL}(\nu_b\Vert\pi^b)+O(\delta)
      \\ &\le b\big(a-D_{\rm KL}(\mathop{\mathrm{Bern}}(\mu)
                        \Vert\mathop{\mathrm{Bern}}(q))\big)+O(\delta),
 \end{aligned}}                                                       \tag{3}
~~~

where $`\mu=\nu\{a_0\ne0\}`$. The following bounds apply to the two-piece tests at every activity in this range,

~~~math
       J_{u,v,g}\le D_u+D_v+g\Pi,\qquad
       J_{u,v,g}\ll\delta\quad(g\ge b).                              \tag{4}
~~~

Taking $L=\Delta/d$ gives $b\sim Q/\rho$ and an error exponentially small in $\Delta/d$ relative to $Q$. We also obtain a dependence test entirely in the original prime. Put $m=\lfloor n/(4\rho)\rfloor$. Draw signed digits $X_0,\ldots,X_{m-1}$ with law $\pi^m$ conditioned on their return at $y$ in the prime field. Write $\mathsf I$ for mutual information in nats. Then

~~~math
 \boxed{\displaystyle
 \frac1m\sum_{i=0}^{m-1}
  \mathsf I(X_{[0,i)}\,;\, X_{[i,\min(i+b,m))})
      \ge \frac12 J_{n,n,0}(z)-O(Q\rho).}                             \tag{5}
~~~

In particular if $J_{n,n,0}(z)\ge\eta Q$ for a fixed $\eta>0$, any sequential description with the past and future conditionally independent given a state at each cut needs at least $\exp((\eta/2-o(1))Q)$ states at some cut. This follows by bounding the mutual information there by the entropy of the state. It applies even if the transition rules depend on the position. One can replace $b$ in (5) by $\lceil 2Q/\rho\rceil$ by monotonicity of mutual information, so the test requires no lifting parameters.

## Separated blocks

The common counting input is as follows. Use $k$ words of the same width $w\le n$, at starts separated by at least $w+b$. For angles on the character torus of $O$, let $y_i$ denote the angle in radians at $\beta^i$. Write

~~~math
       F_I(t)=\int \exp\left(t\sum_{i\in I}\cos y_i\right),
          \qquad F_w(t)=F_{[0,w)}(t)
~~~

with Haar probability. If $U$ is the union of the $k$ intervals, then for $0\le t\le1$,

~~~math
  0\le\ln Z_U(z)-k\ln Z_w(z)\ll k\delta,\qquad
  0\le\ln F_U(t)-k\ln F_w(t)\ll k\delta .                             \tag{6}
~~~

This also holds with the two appropriate individual logs for two unequal intervals as in (4) with $g\ge b$. We give details since the Fourier series for $F$ has unbounded digits.

Set $s=\max(w,d)$ and give $O$ the [Lewis metrics](lifting-masks-at-the-actual-log-support.md#a-metric-for-the-entire-word) $M,N$ at widths $s,s+d$. Thus $`\|\beta^i x\|_N\le\|x\|_M`$ for $0\le i<d$ and

~~~math
 \left\|\sum_{i\lt w} c_i\beta^i\right\|_M^2
     \le\sum_{i\lt w}\omega_i c_i^2,\qquad
       \sum_{i\lt s}\omega_i=d,\qquad
            -\ln\det_N O\le wH+X+O(\Delta).                           \tag{7}
~~~

For the last estimate the negative log covolume is at most the log cube volume $V(s+d)$ as in [the width-$`n`$ calculation (6)](a-single-alphabet-for-every-disjoint-placement-up-to-the-field-size.md#bounds-for-a-word-before-reduction). For $d\le l\le n+d$ the [projection bound (23)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width) and complementary minors give

~~~math
        V(l)=(l-d)H+E(l-d)+U_l+O(\Delta).
~~~

Here $E(r)$ is the log volume of $r$ coefficient shifts of the minimal polynomial less $rH$, and $U_l$ sums $\tfrac12\ln^+(\min(l,1/|\ln|\zeta||)/d)$ over conjugates $\zeta$ with $1/0=\infty$. Both terms are nondecreasing. The projection error is $O(d(1+H+\ln(1+E(n)/d)))=O(\Delta)$ by (2) and $E(n)\ll Q$ from the same scale estimates. At $l=n+d$ the [ordinary volume comparison (4)](each-additional-derivative-costs-more-than-the-previous-one.md#an-error-smaller-than-one-second-difference) gives $V(n+d)\le S+d\ln2+O(\Delta)$ by adding $d$ bits. Subtract the nondecreasing terms and use $s-w\le d$ to get (7).

For starts $t_i$ let $\Gamma\subset O^k$ be the lattice of tuples $x$ with $\sum_i\beta^{t_i}x_i=0$. Choosing $C$ large in $b$ makes every start gap times $H$ at least $-\ln\det_N O+dL$. The [Gaussian estimate following (11)](an-exterior-power-bound-at-independent-cuts-of-a-subset-sum.md#a-bound-for-the-largest-fiber) at scale $e^{L/2}$ in the sum metric gives

~~~math
     \ln\sum_{x\in\Gamma}
         \exp\left(-\frac{\|x\|_M^2}{2e^L}\right)
                              \ll kd e^{-L}.                          \tag{8}
~~~

For two unequal intervals pad the shorter words outward by zeros to width $n$, so the start gap becomes $n+g$. Use the metrics for $w=n$. A common translation of all exponents does not change a native return.

For $Z$ the site factor in Haar integration is $1+2z\cos y_i$, nonnegative for the stated $z$. Both kinds of site factors are nonnegative with nonnegative Fourier coefficients. Their integral selects the weighted returns. Under these weights conditioned on a total return in $U$, let $Y\in\Gamma$ be the tuple of the individual block values before shifting. Every Fourier coefficient of a block is bounded by its constant term, by taking absolute values in the integral. Consequently the probability of any one tuple is at most the product of the individual partitions divided by the joint partition. The log ratios in (6) are nonnegative by choosing all individual returns, and are bounded above by $\mathsf H(Y)$.

We have $`\mathbb E\|Y\|_M^2\le 2kd`$. For $Z$ this follows immediately from (7). For $F$, expand each site into two exponential series with weights $(t/2)^{r+s}/(r!s!)$ and digit $r-s$. Given the total return, the first two factorial moments of $r+s$ at any site are at most $t$ and $t^2$. Indeed remove one or two ordered signed occurrences in the series. After fixing their signs, the remaining coefficient is a Fourier coefficient of the full integrand bounded by its constant term. Sum over signs. Hence the digit second moment is at most $t+t^2\le2$, as claimed. Comparison with the normalized Gaussian in (8) bounds the entropy by its log normalizer plus $`\mathbb E\|Y\|_M^2/(2e^L)`$. This proves (6) and the second bound of (4). For the first bound of (4), adding all missing sites only increases the signed series, and $\ln Z_{u+g+v}\le(u+g+v)\Pi$.

## The information in the omitted positions

Let $R_m$ be the conditional law of a return on $m$ sites. For any partition of the sites into $U$ and $G$, the relative entropy chain rule gives

~~~math
 \begin{aligned}
 A_m &=D_{\rm KL}(R_m\Vert\pi^m)
     \\ &\ge D_{\rm KL}((R_m)_G\Vert\pi^G)
                   +|U|\ln(1+2z)-\ln Z_U(z).
 \end{aligned}                                                       \tag{9}
~~~

Given the digits on $G$, the sum on $U$ is prescribed. Its probability under $\pi^U$ is at most the probability of zero by nonnegativity of the Fourier integrand. This proves the conditional lower bound.

Tile the integer line periodically by $w$ retained sites and $b$ omitted sites. Use all $w+b$ translations in turn. In $[0,m)$ take $U$ to consist of the full retained blocks. For each translation the number of retained blocks is $m/(w+b)+O(1)$. By (6) the last two terms of (9) are at least this number times $A_w-O(\delta)$. The relative entropy on $G$ dominates the sum of relative entropies on its full omitted blocks, by subadditivity of entropy. On averaging translations each possible length-$`b`$ window occurs once in that sum before division by $w+b$. By convexity its average relative entropy is at least that of the average window law. Divide (9) by $m$, take the defining subsequence for $\nu$, and multiply by $w+b$ to obtain

~~~math
       (w+b)a\ge A_w-O(\delta)+D_{\rm KL}(\nu_b\Vert\pi^b).
~~~

Projection to the separate occupation bits and subadditivity give the last inequality in (3).

## A finite bound on mutual information

For $m\ge w$ use the same tiling but keep **also the truncated blocks** at the two ends. Bound the interaction of all retained intervals by (6). Indeed each truncated interval is padded back to its original length by zeros in the counting argument, which keeps the start gaps and the bound on the squared norm. Thus if a translation has $r$ retained intervals, $k$ of them full, its contribution $|U|\ln(1+2z)-\ln Z_U$ to (9) is at least

~~~math
                        |U|a+k D_w-O(r\delta).
~~~

Here a truncated interval of length $l$ contributes at least $la$. Now sum over the $w+b$ translations. Each site is retained $w$ times, the total of $k$ is $m-w+1$, and the total of $r$ is $m+w-1$.

Under $R_m$ let $e_i$ be the expected relative entropy of the conditional law at position $i$ given all preceding digits, relative to $\pi$. Then $\sum_i e_i=A_m$. For any omitted interval $J=[i,l)$, including truncations,

~~~math
 D_{\rm KL}((R_m)_J\Vert\pi^J)
    =\sum_{j\in J} e_j-\mathsf I(X_{[0,i)}\,;\,X_J)
~~~

by the chain rule. In summing over the translated tilings each site occurs $b$ times in omitted intervals. Partial intervals cut off on the left start at zero and have zero mutual information with the empty past. Every interval starting at a site $i$ in the word and ending at $\min(i+b,m)$ occurs once from a start inside the word. Thus (9) and subadditivity of entropy give the finite inequality

~~~math
 \sum_{i=0}^{m-1}\mathsf I(X_{[0,i)}\,;\,X_{[i,\min(i+b,m))})
      \ge (m-w+1)D_w-wD_m-O((m+w)\delta).                            \tag{10}
~~~

Take $w=n$ and $m=\lfloor n/(4\rho)\rfloor$. The norm test still applies to $R_m$ because $mH+d\ln m\le n/4+o(n)<\ln p$. We claim $D_m\ll Q$ uniformly in $z$. First $a\le H$. Choose a Bernoulli bias $r$ satisfying $2r(1-r)=q$. The return probability at length $l$ is the collision probability of the sum of these bits, hence at least the reciprocal of its support size. At fixed $\beta$ this support has log size at most $lH+O_\beta(\ln(l+1))$. Indeed in each embedding at $\zeta$ its radius is at most $l\max(1,|\zeta|^l)$. Count the lattice of the order in this box by adding a fixed fundamental cell, counting each complex pair in two real dimensions. This proves the claim about $a$ on taking the limit.

At width $m$ one may repeat the first inequality of (3) involving relative entropy with a gap $b'=\lceil C'Q/H\rceil$, for a sufficiently large absolute $C'$, and with $L=\Delta/d$. In fact the Lewis covolume bound needed in (7) is now $mH+O(Q)$. The [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives $E(m)\ll Q$ from $E(n)\ll Q$, since $\ln(m/n)\ll T\ll\ln(n/d)$. Also $U_{m+d}-U_n\ll d(1+T)$. These bounds give $V(m+d)\le mH+O(Q)$ by the same projection estimate. Consequently $D_m\le b'a+O(\delta)\ll Q$, as claimed. Now (10) proves (5) since $D_n\ge J_{n,n,0}/2$, $n/m\ll\rho$ and $\delta=o(Q\rho)$.

## The sparse scale

We first record a convenient consequence of (3). For every $0<\epsilon\le1$,

~~~math
       D_w\le b\left(\ln(1+2\epsilon z)-\Pi
                                 +\mu\ln(1/\epsilon)\right)+O(\delta).
                                                                         \tag{11}
~~~

Indeed in the Bernoulli relative entropy in (3) compare with the new parameter $2\epsilon z/(1+2\epsilon z)$. Dropping the nonnegative divergence relative to this new parameter gives (11).

The conditional expected number of occupied sites at length $m$ is the derivative of $\ln Z_m$ in $\ln z$. Its quotient by $m$ tends to $\mu$ on the selected subsequence. Convexity in $\ln z$ and comparison at $2z$ give

~~~math
              0\le\Pi(z)\le\Pi(2z),\qquad \mu\ln2\le\Pi(2z).
~~~

At $z=\lambda\rho/2$ the [inverse cube estimate (1)](a-weighted-projection-and-the-inverse-cube-in-the-sparse-pressure.md#the-uniform-bound) gives, with an absolute $c_0>0$,

~~~math
               \Pi(2z)\ll H\left(e^{-c_0/\lambda^3}
                                             +H\lambda^3\right).
~~~

Here $H\sim\rho$, so this applies directly for small $\lambda$, and at larger $\lambda$ use $\Pi(2z)\le\ln(1+4z)$.

Put $L=\Delta/d+3\ln(1/\lambda)$ and take

~~~math
          \ln(1/\epsilon)=\min\{c_0/\lambda^3,\ln(1/(H\lambda^2))\}.
~~~

In (11) the term $\ln(1+2\epsilon z)$ is at most $O(H(e^{-c_0/\lambda^3}+H\lambda^3))$. In the occupancy term use the first bound on the logarithm for the exponential summand and the second for the other summand. This gives

~~~math
     D_w\ll bH\left(e^{-c_1/\lambda^3}
                     +H\lambda^3(T+\ln(1/\lambda))\right)+\delta
~~~

with $0<c_1<c_0$. Here $bH\ll Q(1+\ln(1/\lambda))$ and $\delta\ll Q\rho\lambda^3$. Absorb logarithms by decreasing the exponential constant and using $\lambda(1+\ln(1/\lambda))^2\ll1$. This proves the bound in (1) for each $D_w$. In (4) the additional term at $g<b$ is bounded by $b\Pi(2z)$ and satisfies the same estimate. This proves Theorem 1.

## The exponential pressure

There is a corresponding estimate with no Bernoulli entropy term for the exponential integral itself. On the native torus put $\mathcal P(t)=\lim_{l\to\infty}l^{-1}\ln F_l(t)$. For $0\le t\le1$ and $1\le w\le n$ we have

~~~math
 \boxed{\displaystyle
      0\le w\mathcal P(t)-\ln F_w(t)
       \le b\big(t\mathcal P'_+(t)-\mathcal P(t)\big)+O(\delta).}       \tag{12}
~~~

Indeed start with $k$ retained blocks separated by $b$ missing sites. Fill the gaps by increasing their couplings from zero to $t$. Each derivative in a single coupling is at most $`\mathcal P'_+(t)`$ by monotonicity in the other couplings and the [regular-character bound (2)](all-orders-decay-of-the-sparse-return-pressure.md#controlling-every-regular-character). Thus

~~~math
       \ln F_{kw+(k-1)b}(t)
            \le k\ln F_w(t)+O(k\delta)+(k-1)bt\mathcal P'_+(t)
~~~

by (6). Divide by $k$ and take the limit. The lower bound follows by concatenation.

One can remove the leading single-site term and obtain for $t=\lambda H$, $0<\lambda\le1$,

~~~math
     \boxed{\displaystyle w\mathcal P(t)-\ln F_w(t)
                   \ll Q\left(e^{-c/\lambda^3}+H\lambda^{9/4}\right).} \tag{13}
~~~

Here are details to account for very small $\lambda$. Let $`m(t)=\mathcal P'_+(t)`$. The [inverse cube estimate (1)](a-weighted-projection-and-the-inverse-cube-in-the-sparse-pressure.md#the-uniform-bound) gives $m(t)\le\mathcal P(2t)/t\ll e^{-c/\lambda^3}+t$ after decreasing $c$. It suffices to work at sufficiently small $\lambda$ since $m(t)\le1$ handles the rest.

When one site is inserted by raising its coupling $s$ from zero to $t$, its mean $A(s)$ of the cosine satisfies

~~~math
           \tfrac12-m(t)^2\le A'(s)\le\tfrac12+\tfrac12m(t).
~~~

Indeed $A'$ is the variance, the mean of the cosine of twice the angle lies in $[0,m(t)]$, and $0\le A(s)\le m(t)$. The doubled label is regular in the order. For insertion at the **left boundary** the [bound after (7)](a-weighted-projection-and-the-inverse-cube-in-the-sparse-pressure.md#the-pressure-and-the-possible-obstruction) gives $A(0)\ll\lambda m(t)$ uniformly in the number of sites to the right. Thus integration and the Taylor bound for the one-site integral give

~~~math
 \frac{t^2}4-O(t^4)\le \mathcal P(t)
        \le \frac{t^2}4+O\left(H e^{-c/\lambda^3}+t^2\lambda\right).
~~~

For the lower bound use concatenation and $\ln\int e^{t\cos y_0}=t^2/4+O(t^4)$. Taking the forward secant to $(1+\sqrt\lambda)t$ in the last display yields

~~~math
             m(t)\le t/2+O(t\sqrt\lambda+e^{-c'/\lambda^3}).
~~~

Now fill the gaps in (12) one site at a time. Since $A(t)\le m(t)$, integrating the **lower** bound on $A'$ backwards from $t$ shows that each insertion costs at most

~~~math
       t m(t)-t^2/4+t^2 m(t)^2/2 .
~~~

Consequently we can replace the expression in parentheses in (12) by $O(H e^{-c''/\lambda^3}+t^2\sqrt\lambda)$. Use $L=\Delta/d+3\ln(1/\lambda)$ as in (11), absorbing the extra logarithm with $\lambda^{1/4}(1+\ln(1/\lambda))\ll1$. This proves (13).

These bounds limit the gain from cancellation across a cut at low activity. They do not establish a fixed interval of zero limiting pressure or uniform exponential growth.
