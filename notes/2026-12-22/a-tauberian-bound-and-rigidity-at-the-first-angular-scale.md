# A Tauberian bound and rigidity at the first angular scale

## The lower bound

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit. Write $d=\deg P$ and let $H=\ln M(P)$ tend to zero along any sequence. Count conjugates with multiplicity and put

~~~math
 \begin{aligned}
 Z&=(9/(4H))^{1/3},\qquad L=\ln Z,\qquad
 s_j=\sum_{P(\alpha)=0}
       \left(\frac{\alpha}{\max(1,|\alpha|)^2}\right)^j,
 \\ E(N)&=\frac1d\sum_{1\le j\le N}\frac{|s_j|^2}{j},
 \qquad F(r)=\frac1d\sum_{j\ge1}\frac{|s_j|^2}{j}r^j.
 \end{aligned}
~~~

Take $\gamma=4^{-1/3}$. More generally, if $\limsup \ln d/(ZL)\le B$ for some finite $B\ge1$, we can use $\gamma=\max(4^{-1/3},1/\sqrt B)$. In particular **take $\gamma=1$** in the limiting case $H(\ln d/\ln\ln d)^3\to9/4$. Set $K=\lfloor d/(\gamma Z)\rfloor$. The [degree bound](the-next-term-in-the-prime-cycle-growth-bound.md#the-bound-at-every-prime) gives $K\to\infty$.

For every fixed $u>0$ and $t>1$,

~~~math
 \boxed{\displaystyle
  \liminf\frac{F(e^{-u/K})}{\gamma Z}
                       \ge -\ln(1-e^{-u}),\qquad
  \liminf\frac{E(tK)}{\gamma Z}\ge 2(1-1/t).}                         \tag{1}
~~~

In particular the Abel lower bound at $u=\ln2$ is $\ln2$ in these units. The estimates apply without assumptions on the degree, number of real roots or torsion quotients. The second estimate makes the constant in the [short cutoff](../2026-12-18/two-angular-cutoffs-for-the-correlations-between-distinct-powers.md#the-bound-below-the-degree) explicit. The first gives the full comparison function at that scale.

**Rigidity.** Suppose the first quotient in (1) converges to the lower bound at even one $u>0$. The same conclusion below holds if instead $E(K)=o(Z)$. Then for every continuous compactly supported function $\psi$ on $[0,\infty)$,

~~~math
 \boxed{\displaystyle
   \sum_{j\ge1}\frac{|s_j|^2}{d^2}\psi(j/K)
                    \longrightarrow\sum_{m\ge1}\psi(m).}            \tag{2}
~~~

In either case equality holds in the Abel limit for every $u>0$, and for each positive noninteger $t$,

~~~math
       \frac{E(tK)}{\gamma Z}\longrightarrow
                        \sum_{1\le m\lt t}\frac1m.                       \tag{3}
~~~

Thus a small initial sum forces all the limiting squared trace mass onto the positive integers after rescaling. A single multiple may receive contributions from many traces. For the unconditional choice of $\gamma$, [the actual conjugates](#clusters-of-the-actual-conjugates) must form groups of about $d/K$ roots in arcs of length $O(1/(dZ^{3-\epsilon}))$ for any fixed small $\epsilon>0$.

## Arithmetic input at two widths

Write $R=dZ^3L^2$, $\sigma=E(d)/(ZL)$ and $\tau=E(R)/(ZL)$. We use the following implication along sequences with $\tau$ bounded,

~~~math
            \sigma^2 \tau\ge1-o(1),\qquad
            \sigma^2 \frac{\ln d}{ZL}\ge1-o(1).                      \tag{4}
~~~

The second assertion here is read as a lower bound, including when $\ln d/(ZL)$ is unbounded. We give the constants in the argument because the length $R$ determines the factor four in (1).

First remove any pure substitution $P(X)=Q(X^a)$ of maximal exponent. The new polynomial is again monic irreducible with unit constant coefficient. It has the same $H$, and $`E_P(N)=E_Q(N/a)`$ since only multiples of $a$ contribute. Thus $\sigma,\tau$ are unchanged and $\ln\deg Q\le\ln d$. Work with the reduced polynomial and call its degree $d$ until the end of this section.

Use the vectors from the [two-cutoff proof (2)–(7)](../2026-12-18/two-angular-cutoffs-for-the-correlations-between-distinct-powers.md#the-forced-correlations), with short width $d$ and long width $T=\lceil dZ\rceil$. To recall the estimates, the vector of a polynomial at width $T$ has entries $`s_j(P)\sqrt{w_j(T)/(dj)}`$, where $`w_j(T)`$ are the nonnegative minorant weights at the link. The central vector $z$ replaces $`\sqrt{w_j(T)}`$ by $`w_j(d)/\sqrt{w_j(T)}`$ for $`j<d`$ and uses zero elsewhere. For an odd prime $q$ use the vector $`u_q`$ there, including the degree-drop correction in (7) of that proof. This gives for different primes $p,q$

~~~math
 \begin{aligned}
   \|z\|^2&\le E(d),&
   \langle z,u_q\rangle &\le (q+1)H+\ln2-\ln q,
   \\ \langle u_p,u_q\rangle &\le(p+q)H+d(\ln2)/T,&
   \|u_q\|^2 &\le A(qT)+2qH+d(\ln2)/T ,
 \end{aligned}
~~~

where $`A(N)=d^{-1}\sum_{j<N}w_j(N)|s_j|^2/j\le E(N)`$. The longer width pays for the pairings between primes. The pairing with $z$ uses exactly the short width.

Take the odd primes up to $Y=cZ^2 L$ for fixed $c>0$ and $`b_q=(1-q/Y)/Z`$. Then $qT\le R$ eventually and the [diagonal estimate (3)](../2026-12-18/two-angular-cutoffs-for-the-correlations-between-distinct-powers.md#the-quadratic-form-at-one-cutoff) also gives $A(qT)\le\ln d+O(L)$. By the prime number theorem and partial summation,

~~~math
 \sum b_q\sim c Z/4,\quad
 \sum q b_q\sim c^2 Z^3 L/12,\quad
 \sum b_q^2\sim c/6,\quad
 \sum b_q\ln q\sim c Z L/2 .
~~~

Put $b=\min(\tau,\ln d/(ZL))$. Since $H=9/(4 Z^3)$, for $`v=\sum b_q u_q`$ we get

~~~math
    \frac{-\langle z,v\rangle}{ZL}\ge c/2-o(1),\qquad
    \frac{\|v\|^2}{ZL}\le cb/6+3c^3/32+o(1).
~~~

The cubic term comes from $`2H(\sum b_q)(\sum q b_q)`$. The long-width error contributes $O(Z)=o(ZL)$ before normalization. Pass to a subsequence on which $\sigma,b$ converge. Cauchy–Schwarz yields for their limits

~~~math
             \sigma\ge \frac{c}{2b/3+3c^2/8}\qquad(c>0).
~~~

Boundedness excludes $b=0$ by taking $c$ small. Choosing $c=4\sqrt b/3$ gives $\sigma\ge1/\sqrt b$. This proves (4), also after the original degree is restored.

## Recovering local mass from a long sum

Return to the original $d$. Put $`a_j=|s_{|j|}|^2/d^2`$ for nonzero integers $j$ and $`a_0=1`$. These are the Fourier coefficients of a probability measure $\rho$ on the circle of length one. Indeed average the Poisson probabilities at the folded roots, taking point masses at boundary roots, and convolve the resulting probability with its reflection. Define

~~~math
             V(M)=\sum_{j\in\mathbb Z}(1-|j|/M)_+ a_j
                    \qquad(M>0).
~~~

For integer $M$ this is the integral against $\rho$ of the Fejér kernel

~~~math
             J_M(x)=\frac{\sin^2(\pi Mx)}{M\sin^2(\pi x)} .
~~~

The inequality $`|\sin(ry)|\le r|\sin y|`$ gives $V(rM)\le rV(M)$ for integral $r\ge1$. By monotonicity, $V(y)\le(y/M+1)V(M)$ for $y\ge M$. Two consequences, the first for integer $M$ and $N\ge M$, are

~~~math
 \begin{aligned}
 E(N)&\le E(M)+\frac dM V(M)(\ln(N/M)+O(1)),
 \\ V(M)&\le1+\frac{M}{2d}E(M).
 \end{aligned} \tag{5}
~~~

For the first, integrate $(V(y)-1)/y^2$ from $M$ to $N$. A coefficient $`a_j`$ with $`M<j\le N`$ contributes $`a_j(1/j-2/N+j/N^2)`$. The missing part of its weight is at most $2/N$, and $`\sum_{1\le j\le N}a_j\le V(2N)`$. For the second, use $2x(1-x)\le1/2$ on $[0,1]$.

Suppose for now that $E(K)=O(Z)$. Then $V(K)=O(1)$ and $`E(tK)=O_t(Z)`$ for every fixed $t>0$. In particular $\tau$ is bounded by (5). For $M=\lfloor tK\rfloor$ the first bound in (5) gives

~~~math
      \sigma\le \frac{\gamma}{t}V(M)+o(1),\qquad
      \tau\le \frac{4\gamma}{t}V(M)+o(1).
~~~

Here $`\ln(d/M)=L+O_t(1)`$ and $\ln(R/M)=4L+o(L)$. By (4) and the choice of $\gamma$,

~~~math
                 \liminf V(\lfloor tK\rfloor)\ge t
                                       \qquad (t>0).                 \tag{6}
~~~

Indeed the first inequality of (4) gives $4^{-1/3}t/\gamma$, and the second gives $t/(\gamma\sqrt B)$ when applicable. Combining (6) and (5) proves the sharp-cutoff assertion of (1). It suffices there to consider subsequences on which $E(tK)/Z$ is bounded, which supply the hypothesis $E(K)=O(Z)$.

For $t\ge2$ the sharp-cutoff lower bound in (1) improves to $1+\ln(t/2)$. Indeed for $`0<x\le t`$,

~~~math
       \frac1x\ge 2\int_0^{t/2}\frac{(y-x)_+}{y^3}\,dy
                                    +\frac{4(t-x)}{t^2}.
~~~

There is equality for $x\le t/2$. Beyond that point this is the tangent line inequality. Sum at $x=j/K$ with weights $`a_j`$. Since $`\sum_{j\ge1}(y-j/K)_+a_j=y(V(yK)-1)/2`$, (6) and Fatou's lemma give the lower limit of $K E(tK)/d$ at least

~~~math
          \int_1^{t/2}\frac{y-1}{y^2}\,dy+2(1-1/t)
                                  =1+\ln(t/2).
~~~

For the Abel assertion we need the following concentration estimate at zero, where $`\|x\|`$ denotes distance to the nearest integer. For every fixed $\epsilon>0$,

~~~math
       \liminf K\,\rho\{\|x\|\le\epsilon/K\}\ge1
                        \qquad\text{if }E(K)=O(Z).                  \tag{7}
~~~

Every arc of length $1/K$ has mass $O(1/K)$, because the integral of any translate of $`J_K`$ is at most $V(K)$ by $`a_j\ge0`$, and $`J_K\gg K`$ for $`\|x\|\le1/(2K)`$. For a fixed positive integer $r$, the integral of $`J_{rK}/r`$ is at least $1-o(1)$ by (6). The kernel divided by $r$ is at most $K$ everywhere and at most $`1/(4r^2K\|x\|^2)`$ off zero. On $`\|x\|>\epsilon/K`$, summing over arcs of length $1/K$ therefore costs $`O_\epsilon(1/r^2)`$. Let $r\to\infty$ after the lower limit to get (7).

## A positive polynomial below the Poisson kernel

Fix $v>0$, put $r=e^{-v/K}$ and use

~~~math
    P_r(x)=\sum_{j\in\mathbb Z}r^{|j|}e^{2\pi i jx},
    \qquad C=\frac1K\sum_{|j|\lt K}(1-|j|/K)r^{-j}\ge1 .
~~~

The comparison polynomial is

~~~math
                 G(x)=P_r(x)\left(1-\frac{J_K(x)}{KC}\right).
~~~

Its Fourier coefficients are nonnegative and vanish for $`|j|\ge K`$. In fact for $j\ge0$ the coefficient subtracted from $r^j$ is

~~~math
             \frac1{KC}\sum_{|l|\lt K}(1-|l|/K)r^{|j-l|}
                 \le\frac1{KC}\sum_{|l|\lt K}(1-|l|/K)r^{j-l}=r^j
~~~

with equality when $j\ge K$. The other coefficients follow by symmetry. Also $`0\le G\le P_r`$ pointwise. On the grid $h/K$ the two functions agree except at zero, so averaging gives the exact identity

~~~math
       \widehat G(0)+\frac{P_r(0)}{KC}
                   =\frac1K\sum_{h=0}^{K-1}P_r(h/K)
                   =1+\frac2{e^v-1}.                                \tag{8}
~~~

Integrating $G$ against $\rho$ gives at least $\widehat G(0)$. On $`\|x\|\le\epsilon/K`$, both $`J_K(x)/K`$ and $`P_r(x)/P_r(0)`$ are at least $`1-O_v(\epsilon^2)`$ for small fixed $\epsilon$. For the latter use the denominator $(1-r)^2+4r\sin^2(\pi x)$. Thus (7) applied to $`P_r-G`$ gives its integral at least $`P_r(0)/(KC)-o(1)`$, letting $\epsilon$ decrease to zero and using $`P_r(0)/K=O_v(1)`$. Equation (8) yields

~~~math
     \liminf B_K(v)\ge\frac1{e^v-1},\qquad
            B_K(v)=\sum_{j\ge1} a_j e^{-vj/K}
                           \qquad\text{if } E(K)=O(Z).              \tag{9}
~~~

When $E(K)=o(Z)$ there is equality in this limit. Indeed $`\sum_{j<K}a_j=o(1)`$, so the nonconstant terms in the integral of $G$ contribute $o(1)$. The integral of $`P_r-G`$ is at most $`P_r(0)V(K)/(KC)`$ with $V(K)=1+o(1)$.

Finally,

~~~math
       \frac Kd F(e^{-u/K})=\int_u^\infty B_K(v)\,dv .               \tag{10}
~~~

On any subsequence where this integral is bounded we have $E(K)=O(Z)$ because $E(K)\le e^u F(e^{-u/K})$. Fatou's lemma in (9) now proves the Abel assertion of (1).

## Equality at one parameter

Use the measures $`\eta_K=\sum_{j\ge1}a_j\delta_{j/K}`$ on $[0,\infty)$. Under $E(K)=O(Z)$, (5) and the bound on $V(rK)$ give

~~~math
       \eta_K([0,b])\le V(2bK)\ll 1+b,\qquad
       \int_{(0,1]}x^{-1}\,d\eta_K(x)=K E(K)/d=O(1).
~~~

Thus along any subsequence we may pass to a further one with convergence on compactly supported continuous tests. Write $\eta$ for a limit. The linear bound controls all exponential tails, so $`B_K(v)`$ converges to the continuous Laplace transform of $\eta$ for every $v>0$. This transform is at least $1/(e^v-1)$ by (9). If equality holds in the limit of (10) at one $u$, Fatou's lemma and continuity give equality of the transforms on $v>u$. If $E(K)=o(Z)$, (9) already gives equality everywhere.

The limit must therefore be $`\sum_{m\ge1}\delta_m`$. Indeed, multiply both candidate measures by $`e^{-v_0 x}`$ for any sufficiently large fixed $`v_0`$ and push them to $[0,1]$ by $x\mapsto e^{-x}$. All their nonnegative integer moments agree, so polynomial approximation gives equality. The limit is unique, proving (2).

To recover (3) we need to exclude weight escaping to zero after division by $x$. In the case $E(K)=o(Z)$ this follows from the second integral above. In the other case the integrals of $e^{-ux}/x$ converge to the full integral of the limiting measure by hypothesis. For each fixed $`0<b<1`$ the parts over $[b,\infty)$ already converge to that same integral, by the linear bound and (2). Thus $`\int_{(0,b)}x^{-1}\,d\eta_K(x)\to0`$. This proves (3) and also convergence in (10) at every positive parameter.

## Clusters of the actual conjugates

Under either rigidity hypothesis the following holds. Set $\nu=4$ for the unconditional choice $\gamma=4^{-1/3}$ and $\nu=1$ for the larger choices of $\gamma$. Fix any $`0<\epsilon<\nu`$ and put

~~~math
                      w=\frac{1}{K Z^{\nu-\epsilon}} .
~~~

Partition the circle into $K$ equal arcs with a suitable common shift. In all but $o(K)$ of the arcs, there is a subarc of length at most $4w$ containing $(1+o(1))d/K$ arguments of actual conjugates, measured in turns. The error can be chosen uniformly over the retained arcs. In particular, for the unconditional choice of $\gamma$ these groups have about $4^{-1/3}Z$ roots each in arcs of length $O(1/(dZ^{3-\epsilon}))$.

First (2) gives $V(K)\to1$, and we have $E(K)=O(Z)$ in both cases. Thus (5) gives $\sigma\le\gamma+o(1)$ and $\tau\le4\gamma+o(1)$. By (4), $\sigma\to\gamma$ in all cases and $\tau\to4\gamma$ if $\nu=4$. Set $N=R$ for $\nu=4$ and $N=d$ for $\nu=1$. Then

~~~math
         E(N)\sim \nu\gamma ZL,\qquad \ln(N/K)\sim\nu L.
~~~

Take $r=\lfloor Z^{\nu-\epsilon/2}\rfloor$ and $M=rK$. Apply (5) from $K$ to $M$, then from $M$ to $N$. It gives

~~~math
     \nu-o(1)\le (\nu-\epsilon/2)V(K)
                          +(\epsilon/2)V(M)/r+o(1).
~~~

Since $V(M)\le r V(K)$, we get $V(M)/r\to1$. This implies

~~~math
                        K\rho\{\|x\|\le w\}\to1 .
~~~

Indeed the integral of $`J_M/r`$ tends to one. On $`w<\|x\|\le1/K`$ the kernel divided by $r$ is $O(K/(Mw)^2)$, on a set of mass $O(1/K)$, and $Mw\to\infty$. Farther away the cost is $O(1/r^2)$ as in (7). On the inner arc the integrand is at most $K$. The reverse bound follows by integrating $`J_K`$, which is uniformly $(1+o(1))K$ there.

Write $\mu$ for the folded probability used to define $\rho$, and $`I_i`$ for the arcs in a uniformly shifted partition. Set $`m_i=K\mu(I_i)`$. The expected mean square of these masses tends to one. In fact by Parseval on the moving interval it equals

~~~math
     \mathbb E\frac1K\sum_i m_i^2
        =1+2\int_0^\infty
          \left(\frac{\sin\pi x}{\pi x}\right)^2 d\eta_K(x)
        \longrightarrow1
~~~

by (2) and the linear mass bound, which makes the tail beyond $A$ cost $O(1/A)$. Thus the mean squared deviation from one tends to zero in expectation. Moreover the expected value of

~~~math
          K\sum_i\int_{I_i}\int_{I_i}
              1_{\{\|x-y\|\le w\}}\,d\mu(x)\,d\mu(y)
~~~

is at least $`(1-Kw)K\rho\{\|x\|\le w\}\to1`$ since a pair at that distance is separated by a random boundary with probability at most $Kw$. Subtracting from the expected mean square shows that the complementary same-arc pair count tends to zero in this normalization.

We can choose a shift for which both nonnegative errors just estimated tend to zero, and also the $\mu$-mass within $w$ of the boundaries tends to zero, since its expectation is $2Kw=o(1)$. Consequently on all but $o(K)$ arcs the mass is $(1+o(1))/K$ and all but $o(1)$ of the conditional pair probability has distance at most $w$. Averaging over the first point shows that one interval of radius $w$ captures all but $o(1/K)$ of the mass in each such arc.

Finally couple $\mu$ to the actual uniform list of arguments by choosing the conjugate first, then drawing its Poisson displacement. At a conjugate of absolute log radius $b$ the probability of displacement larger than $w$ is $O(b/w)$ by integrating the Poisson kernel, including zero displacement when $b=0$. The mean exceptional probability is therefore

~~~math
                O(H/(dw))=O(Z^{\nu-4-\epsilon})=o(1).
~~~

Outside this event and the boundary strips the two points are in the same arc. Thus the total variation between their distributions on the partition tends to zero, and enlarging the chosen intervals to radius $2w$ and intersecting with their arcs gives the asserted counts. At each use of a vanishing mean error one can discard the indices with error above the square root of that mean.

## Clustering well above the equality value

For this section use the unconditional $\gamma=4^{-1/3}$ and $K=\lfloor d/(\gamma Z)\rfloor$. The clustering implication also has a version with a fixed margin. Suppose

~~~math
 \limsup\frac Kd F(2^{-1/K})<
     \frac{-\ln(1-2^{-\gamma})}{\gamma}=1.64932\ldots .                \tag{11}
~~~

For example an upper bound of $3/2$ suffices, while (1) only requires $\ln2$. Then for some constants $\delta,c>0$, at least $cd$ conjugates each have at least $cZ$ **other** conjugates within angular distance $1/(dZ^\delta)$, measured in turns. The constants can be chosen in terms of the margin in (11). This assertion concerns the actual arguments before Poisson smoothing.

### Why two widths have to differ

Under (11) we have $E(K)=O(Z)$, so both $\sigma$ and $\tau$ are bounded. We claim $`\limsup\sigma<1`$. Otherwise take a subsequence with $\liminf\sigma\ge1$. Put $K'=\lfloor d/Z\rfloor$. For $M=\lfloor tK'\rfloor$ with fixed $t>0$, (5) gives

~~~math
             1-o(1)\le\sigma\le V(M)/t+o(1).
~~~

Thus (6) holds with $K'$ in place of $K$, and so do (7)–(10) and the Abel lower bound with this new scale. Since $K'/K\to\gamma$, applying it at fixed $u>\gamma\ln2$ and then decreasing $u$ to $\gamma\ln2$ contradicts (11) by monotonicity of $F$.

By (4) this forces $\liminf(\tau-\sigma)>0$. Choose small fixed $`0<\delta<1`$ and $M=\lfloor K Z^{1+2\delta}\rfloor$. Applying (5) first from $d$ to $M$ and then from $M$ to $R$ gives

~~~math
       \tau-\sigma\le
          (2\delta+o(1))\frac{V(d)}{Z}
           +(3-2\delta+o(1))\frac{d V(M)}{M Z}.
~~~

Here $V(d)=O(Z)$ follows by comparison with $V(K)$. Taking $\delta$ small enough proves $\liminf K V(M)/M>0$. Set $w=1/(3dZ^\delta)$. Then $Mw\to\infty$ and $Kw\to0$. The same kernel estimates as in the proof for clusters above give

~~~math
                  \liminf K\rho\{\|x\|\le w\}>0 .                   \tag{12}
~~~

### Small exceptional sets cannot supply the pairs

For any positive submeasure $\lambda\le\mu$ write $`V_\lambda(y)`$ for the triangular sum with $`a_j`$ replaced by $`|\widehat\lambda(j)|^2`$, including $j=0$. We claim

~~~math
       \lambda(\mathbb R/\mathbb Z)=o(1)
                   \quad\Longrightarrow\quad V_\lambda(K)=o(1).      \tag{13}
~~~

For an integer $h\le K$, nonnegativity of the Fejér kernel gives

~~~math
     V(h)\ge V_\lambda(h)+(1-\lambda(\mathbb R/\mathbb Z))^2,
     \qquad V_\lambda(K)\le\lceil K/h\rceil V_\lambda(h).
~~~

Indeed expand the integral over the two parts $\lambda,\mu-\lambda$, and apply the integer multiple estimate to $\lambda$. If $`V_\lambda(K)\ge b>0`$ on a subsequence, then for every $`0<t<1`$ use $h=\lfloor tK\rfloor$ and monotonicity to get $\liminf(V(tK)-1)\ge bt/2$. But

~~~math
        \int_0^1\frac{V(tK)-1}{t^2}\,dt
                        \le K E(K)/d=O(1)
~~~

by integrating each triangular weight. Fatou's lemma gives a contradiction, proving (13). As $`J_K\gg K`$ for $`\|x\|\le w`$, Cauchy–Schwarz on the Fourier coefficients now gives

~~~math
     K\iint_{\|x-y\|\le w}d\lambda(x)d\mu(y)
               \ll\sqrt{V_\lambda(K)V(K)}=o(1).                     \tag{14}
~~~

Use the coupling with the original conjugates. The part of $\mu$ from displacements larger than $w$ has mass $O(H/(dw))=o(1)$. Discard pairs involving this part by (14). For every remaining pair counted in (12), the underlying arguments are within $3w$ of one another.

Fix $b>0$ below half the lower limit in (12). If the proportion of conjugates with at least $bd/K$ arguments within $3w$, including their own, tended to zero on a subsequence, their contribution as first point could also be discarded by (14). Each remaining first point has second-point probability at most $b/K$, contradicting (12). Thus the proportion is bounded below. Since $d/K\sim\gamma Z\to\infty$ we may exclude the conjugate itself and reduce the constant. The argument is uniform at any fixed positive margin in (11), as otherwise a sequence with the same margin would violate the conclusion for every fixed pair of smaller constants.

## What would suffice

For any fixed integer $K$, the equally weighted probability on the $`K`$th roots of unity has $`a_j=1_{K\mid j}`$. Its rescaled measure is exactly the one on the right in (2), and it gives equality in (9) and (10) with $K/d$ normalization. This explains the comparison function. The example supplies no nontorsion irreducible polynomial approaching equality.

For a positive gap it would suffice to prove, at all sufficiently small strict degree records, for $K=\lfloor 4^{1/3}d/Z\rfloor$ and some fixed $\epsilon>0$,

~~~math
                 \frac Kd F(2^{-1/K})\le\ln2-\epsilon .              \tag{15}
~~~

Indeed arbitrarily small positive log measures would give a sequence of such records by finiteness in each bounded degree. Alternatively one could use $\ln2+o(1)$ in (15) together with a violation of (2) or (3) on a subsequence. The proof here gives the opposite, necessary inequality in (1). It establishes neither of these sufficient conditions. The [version with a fixed margin](#clustering-well-above-the-equality-value) allows an upper bound of $3/2$ instead if one can also exclude its positive proportion of tight groups.
