# Exponentially long translations with large coefficients for a Salem lift

The cost of a finite graph carrying a Salem unit of log measure $H$ is at least $H-e^{-c/H}$. When the upper error is also exponentially small, the stationary law has an explicit translation profile for integral Laurent polynomials of **both length and height exponential in $1/H$**. The two real evaluations can be small because of cancellation among arbitrarily many large terms within these bounds.

The graph in the prime cycle below uses a longer return length and a new choice of prime of the same bit length as the [earlier translation theorem](long-translations-for-one-expanding-real-root.md). We first work on the order, with no restriction on the degree or size of the graph.

## The translation theorem on the order

Take a unit $\beta=e^H>1$ with reciprocal conjugate $\gamma=e^{-H}$ and all remaining conjugates of modulus one. Let $O=\mathbb Z[\beta]$, and denote evaluation at $\beta,\gamma$ by subscripts $+,-$. On a nonempty finite strongly connected set $E\subset O$ keep the edges

~~~math
           x\longmapsto\beta x+a,\qquad
           p_{-1}=p_1=1/4,\quad p_0=1/2
~~~

that stay in $E$, with the indicated weights. Suppose the Perron root $e^{-h}$ is positive. Write $\pi$ for the stationary Perron law, extended by zero, and

~~~math
             C(b)=\sum_{x\in O}\sqrt{\pi(x)\pi(x+b)} .
~~~

**Theorem.** For an absolute $c>0$ and all sufficiently small $H$,

~~~math
                         h\ge H-e^{-c/H}.                              \tag{1}
~~~

Suppose $H\to0$ and $h\le H+e^{-1/H}$. Uniformly for integral Laurent polynomials $P=\sum_{i=-L}^L b_i X^i$ with $`L,\max_i|b_i|\le e^{c/H}`$,

~~~math
 \boxed{\displaystyle
    C(P(\beta))=\exp\left(-\tfrac H2
                 \big(P(\beta)^2+P(\gamma)^2\big)\right)+o(1).}         \tag{2}
~~~

With $`J(x)=\sqrt H\,(x_+,-\gamma x_-)`$, suppose $b=P(\beta)$ and $`\|J(b)\|=O(1)`$. For $x$ sampled from $\pi$, we have $x+b\in E$ with probability tending to one and

~~~math
      \ln\frac{\pi(x+b)}{\pi(x)}
         =-2\big(\|J(x+b)\|^2-\|J(x)\|^2\big)+o_{\Pr}(1).            \tag{3}
~~~

The same conclusions hold with $e^{-1/H}$ replaced by $e^{-A/H}$ for any fixed $A>0$, allowing $c$ to depend on $A$.

The cost bound (1) alone already follows for arbitrary nontorsion units from the [native atom estimate (7)](../2026-12-18/what-survives-independent-hints-about-every-binary-position.md#the-algebraic-estimate-with-a-prescribed-lower-measure) at full retention. Indeed each entry of the graph matrix raised to the power $m$ is bounded by the peak of one binary reading by conditioning on the second reading. Take $m$-th roots of the maximum row sum and let $m$ tend to infinity on the fixed graph. We need the transition approximation in the proof below for the much longer range in (2).

## Two scalar transition tests

Use a positive right Perron vector $v$ on $E$, extended by zero. The forward transition probabilities are

~~~math
        q_a(x)=e^h p_a v(\beta x+a)/v(x).
~~~

Multiplying $v$ by the left Perron vector pointwise and normalizing gives $\pi$. At $y=\beta x+a$ the reverse transition with label $a$ goes to $\gamma(y-a)$ and has probability $q^-_a(y)$ given by

~~~math
                     \pi(x)q_a(x)=\pi(y)q^-_a(y).                     \tag{4}
~~~

In either orientation, writing $q$ for its label vector, $\mathbb E_\pi D(q\Vert p)=h$ by telescoping the log Perron vector, using the left vector in reverse. The active coordinate $z$ in the two orientations is respectively the first and second entry of $J$. In either case it evolves by

~~~math
          z\longmapsto T_a z=\beta z+\sqrt H\,a,\qquad
             Kf(z)=\sum_a p_a f(T_a z).
~~~

Telescoping along a bounded future gives $`|z|\le\sqrt H/(\beta-1)\le1/\sqrt H`$. Also $\mathbb E_\pi z^2=O(1)$ under the upper cost hypothesis. Indeed $u=q_1-q_{-1}$ satisfies $\mathbb E u^2\le 2h$ by the total variation bound from relative entropy. Stationarity gives

~~~math
       (\beta^2-1)\mathbb E z^2
               \le 2\beta\sqrt H\,\|z\|_2\|u\|_2 .
~~~

For every positive function $g$ define $\bar q_a(z)=p_a g(T_a z)/Kg(z)$. A second telescoping gives

~~~math
        \mathbb E_\pi D(q\Vert\bar q)
                  =h+\mathbb E_\pi\ln\frac{Kg(z)}{g(z)}.             \tag{5}
~~~

## A density with exponentially small absolute error

Let $\xi_i$ have the independent common law $p$, let $G$ be an independent standard normal, and put

~~~math
        t_i=\sqrt H\,\gamma^{i+1},\qquad
        Y=\sum_{i\ge0}t_i\xi_i,\qquad
        Y_s=Y+sG,\qquad s=e^{-\alpha/H}.
~~~

For the density $g_s$ of $Y_s$ we have $Kg_s=\gamma g_{\gamma s}$ by the distributional identity $`Y\overset{d}{=}\gamma(Y'-\sqrt H\,\xi_0)`$ with $Y'$ an independent copy. For some absolute $\alpha,c_0,\eta>0$ and constants $`C,c_*>0`$,

~~~math
 \begin{aligned}
      \|Kg_s-\gamma g_s\|_\infty&\le e^{-c_0/H},&
      g_s(z)&=\sqrt{2/\pi}\,e^{-2z^2}+o(1)\quad\text{uniformly},
      \\ g_s(z)&\le C e^{-c_*z^2} && (|z|\le 1/\sqrt H),
      \\ g_s(z)&\ge C^{-1} e^{-Cz^2} && (|z|\le\eta/\sqrt H).
 \end{aligned}                                                       \tag{6}
~~~

To prove these bounds, tilt $Y_s$ by $e^{rY_s}$ with $`|r|\le 1/\sqrt H`$. Tilted digits stay independent with each probability bounded below since $`|rt_i|\le1`$. The Gaussian is shifted with unchanged variance. For any tilted digit the characteristic function at $u$ has modulus at most $e^{-c_1 u^2}$ for $`|u|\le1`$, by retaining the terms of difference one in the squared modulus. Thus for $`|t|\le1/t_0`$ the product over the digits is bounded by $e^{-c_2t^2}$ since $\sum_i t_i^2\asymp1$. At larger frequencies start at the first $i$ with $`|t t_i|\le1`$. Then $`|t t_i|>\gamma`$ and $t^2\sum_{k\ge i}t_k^2\gg1/H$, so the product is bounded by $e^{-c_3/H}$. With the Gaussian factor, the integral on this tail is $O(s^{-1}e^{-c_3/H})$, also with $\gamma s$ in place of $s$. Fix $0<\alpha\lt c_3/2$. On the lower frequencies the two untilted Gaussian factors differ by $O(s^2t^2)$. Fourier inversion proves the first estimate of (6).

Write $\Lambda(r)=\ln\mathbb E e^{rY_s}$. The tilted variance $v_r=\Lambda''(r)$ is bounded above and below by positive constants uniformly in the stated range. On each fixed bounded frequency interval the centered tilted characteristic function is

~~~math
                 \exp(-v_r t^2/2+O_t(\sqrt H)),
~~~

by Taylor expansion and $\sum_i t_i^3=O(\sqrt H)$. The integral estimates therefore give uniform convergence of the centered tilted density to the Gaussian density of matching variance, with error tending to zero uniformly in $r$. At zero tilt the variance tends to $1/4$. The tilted density is bounded above everywhere and bounded below at its mean. Undo the tilt with $r=\epsilon z$ for a sufficiently small constant $\epsilon>0$ to get the upper bound in (6), using $\Lambda(r)\ll r^2$. For the lower bound solve $\Lambda'(r)=z$ with $`|r|\ll |z|`$, possible for small $\eta$ by the variance bound and $\Lambda'(0)=0$. This proves (6).

## Controlling the boundary of the graph

For small fixed positive $\theta,\delta$ with $\delta+\theta\lt c_0/2$ use

~~~math
       L(z)=e^{-\theta z^2},\qquad
       g(z)=g_s(z)+e^{-\delta/H}L(z),\qquad
       w(z)=e^{-\delta/H}L(z)/g(z).
~~~

The added term satisfies

~~~math
    \frac{KL(z)}{L(z)}
       \le e^{-\theta(\beta^2-1)z^2}\cosh^2(\theta\beta\sqrt H z)
       \le e^{-\theta H z^2}
~~~

by $\cosh u\le e^{u^2/2}$ and small $\theta,H$. For $`K_\theta\le |z|\le1/\sqrt H`$ with $K_\theta$ sufficiently large this is at most $\gamma(1-c_\theta H z^2)$. On the complementary compact interval $g_s$ is bounded below. On the entire range $g\ge e^{-(\delta+\theta)/H}$. Hence by (6), for some $b>0$,

~~~math
      \ln\frac{Kg(z)}{g(z)}
           \le -H+O(e^{-b/H})
              -c_\theta H z^2 w(z){\bf1}_{|z|\ge K_\theta}.          \tag{7}
~~~

Equations (5) and (7) give (1). Under the upper cost hypothesis they also show that the mean divergence and the expected last loss in (7) are exponentially small in $1/H$.

For every sufficiently small fixed $\tau>0$ there is $b_\tau>0$ such that

~~~math
             \pi\{\max(|x_+|,|x_-|)>\tau/H\}\le e^{-b_\tau/H}.        \tag{8}
~~~

Indeed, use (7) in both orientations, choosing $`\delta+\theta\lt c_*\tau^2/8`$ so that $w\ge1/2$ when $`|z|\ge\tau/(2\sqrt H)`$, by (6). On this range the loss is bounded below by a positive constant depending on $\tau$.

Now fix $\delta,\theta$ independently of $\tau$. By (5)–(7), the total variation inequality and Markov's inequality, for some $a_0>0$ both transition vectors differ from their respective $\bar q$ by at most $e^{-a_0/H}$ entrywise outside a set $B\subset E$ with $\pi(B)\le e^{-a_0/H}$. Write

~~~math
   \Phi(x)=\ln g_s(\sqrt H\,x_+)+\ln g_s(-\gamma\sqrt H\,x_-).
~~~

There are fixed constants $\nu>0,C_1>0$ for which the following hold for any sufficiently small fixed $t>0$ and all sufficiently small $H$ depending on $t$. Call a point central when $`\max(|x_+|,|x_-|)\le t/H`$, and good when it is central and belongs to $E\setminus B$. At every central point $`|\Phi(x)|\le C_1t^2/H`$. At a good point, all three moves in each orientation stay in $E$, each with probability at least $e^{-C_1t^2/H}$, and

~~~math
    \ln q_a(x)
       =\ln p_a+H+\ln g_s(T_a z)-\ln g_s(z)+O(e^{-\nu/H}).             \tag{9}
~~~

Here $q$ again denotes the vector for the chosen orientation. Indeed both arguments of $g_s$ lie within $2t/\sqrt H$. Its lower bound in (6) absorbs the additive errors $O(e^{-c_0/H}+e^{-\delta/H}+e^{-a_0/H})$ when $t$ is small, also after taking logs. By (4) and (9), on each edge between good points in either direction,

~~~math
        \ln\frac{\pi(y)}{\pi(x)}
                  =\Phi(y)-\Phi(x)+O(e^{-\nu/H}).                    \tag{10}
~~~

Fix $t$ so small that $100 C_1 t^2<\min(a_0,\nu)$.

## Following a random path with a prescribed displacement

In forward and reverse time take respectively

~~~math
            (\lambda,\chi)=(\beta,1),\quad (\gamma,\beta).
~~~

The following assertion holds with absolute $b_1,b_2>0$. Suppose $m\le e^{b_1/H}$ and

~~~math
             z_0=0,\qquad z_{i+1}=\lambda z_i+\chi d_i,
      \qquad d_i\in\mathbb Z,\quad
      |d_i|, |(z_i)_+|, |(z_i)_-|\le 100,
~~~

including the two evaluation bounds at the endpoint. Outside a set of starting points $x$ of $\pi$-mass at most $e^{-b_2/H}$, $x+z_m\in E$ and

~~~math
      \left|\ln\frac{\pi(x+z_m)}{\pi(x)}
              -\Phi(x+z_m)+\Phi(x)\right|\le e^{-b_2/H}.             \tag{11}
~~~

Sample a stationary path $X_0,\ldots,X_m$ in the chosen orientation. Follow it with a second path starting at $X_0$. At step $i$ from $X_i+z_i$ use the same label as the sampled path. In either orientation this gives $X_{i+1}+\lambda z_i$. Then translate by $\chi d_i$ using a bounded number of forward and reverse moves. Translation by $\pm1$ is a reverse zero followed by the corresponding forward label. Translation by $\beta d_i$ is a reverse zero, translation by $d_i$, then a forward zero.

For the moment define every proposed point in the whole order. Each is a fixed affine permutation of its baseline $X_i$ or $X_{i+1}$, as multiplication by a unit is bijective. Use $X_{i+1}$ as baseline from the instant the common random move is completed. With probability at least $1-O((m+1)(e^{-b_{t/10}/H}+e^{-a_0/H}))$ all baselines are outside $B$ and satisfy both evaluation bounds with $t/10$ in place of $t$, by (8). All proposed points are then central because their displacements and the number of moves for each inserted translation are bounded, with multipliers tending to one at both evaluations.

Put $D=C_1t^2/H$. For a proposed point $Y=F(X_i)$ with baseline $X_i$, the probability of

~~~math
                  Y\in B,\qquad \pi(Y)\ge e^{-10D}\pi(X_i)
~~~

is at most $e^{10D}\pi(B)$ by injectivity of $F$. Exclude all these events. There are $O(m+1)$ of them. Choose $b_1$ sufficiently small compared to $b_{t/10},a_0,\nu$ so that the total exceptional probability is exponentially small.

Inductively, as long as the proposed walk has remained good, (10) telescopes on both walks. At each comparison with its current baseline the log mass ratio equals the potential difference up to $O((m+1)e^{-\nu/H})=o(1)$ since the two walks start together. Thus the ratio is at least $e^{-3D}$. The next move exists, and the proposed point reached has mass at least $e^{-D}$ times the preceding mass by (4) and (9). If the baseline changes, its own mass increases by at most a factor $e^{3D}$ by (10). Hence the new ratio is at least $e^{-7D}$, so the new point avoids $B$ and is good. This proves the induction. At time $m$ the baseline has law $\pi$ and the displacement is the deterministic $z_m$. Reducing $b_2$ if needed proves (11).

## Splitting a polynomial into bounded walks

We now prove (3) for displacements of the form $\chi F(\lambda)$ with $F$ an ordinary integer polynomial having at most $e^{u/H}$ coefficient positions and height at most $e^{u/H}$. Choose $u>0$ such that $4u<\min(b_1,b_2)$. Suppose $`\|J(\chi F(\lambda))\|\le R`$ for fixed $R$. Read the coefficients $d_i$ in descending order using

~~~math
                 r_0=0,\qquad r_{i+1}=\lambda r_i+d_i,
                     \qquad r_m=F(\lambda).
~~~

At the embedding where $\lambda$ contracts, sum the geometric series from the start. At the other, work backwards from the endpoint. This gives

~~~math
                 \max_i\max(|r_{i,+}|,|r_{i,-}|)
                            \ll_R e^{u/H}/H.                         \tag{12}
~~~

Let $N=\lceil e^{2u/H}\rceil$. For every $0\le k\le N$ construct another integral word with prefixes $r_{k,i}$ approximating $(k/N)r_i$. Start at zero. At each step choose the integer digit nearest to $(k/N)d_i-\beta e_i$, where $e_i$ is the current signed error $r_{k,i}-(k/N)r_i$ evaluated at the expanding place of $\lambda$. Thus $`|e_i|\le1/2`$. For the error $f_i$ at the contracting place,

~~~math
               f_{i+1}-e_{i+1}
                   =\gamma(f_i-e_i)+(\gamma-\beta)e_i.
~~~

Hence $`|f_i|\le 1/2+(\beta-\gamma)/(2(1-\gamma))\le3`$ for small $H$. Each chosen digit differs from $(k/N)d_i$ by at most two. At $k=0,N$ these constructions are exact.

For consecutive $k-1,k$, the difference word therefore has digits bounded by five. Its prefixes multiplied by $\chi$ have both evaluations bounded by $100$ by (12). Thus (11) applies to each difference of consecutive displacements $b_k=\chi r_{k,m}$. The cumulative displacements satisfy $`\|J(b_k)\|\le R+1`$, since their two evaluations differ by bounded amounts from those of $(k/N)b_N$.

Restrict $x$ to $`\|J(x)\|\le R'`$ with $R'$ fixed. By (6) all $\Phi(x+b_k)$ are bounded in terms of $R,R'$. While the comparisons (11) have succeeded, telescoping gives

~~~math
       \ln\frac{\pi(x+b_k)}{\pi(x)}
          =\Phi(x+b_k)-\Phi(x)+O(Ne^{-b_2/H}).
~~~

The ratio is bounded below by a fixed positive constant depending on $R,R'$. By injectivity of each translation, the probability of a first failure is at most $O_{R,R'}(Ne^{-b_2/H})$, summing the exceptional masses in (11) at the translated points. The total error tends to zero. Now use (6) on compact sets and tightness from the second moments, letting $R'$ grow. This proves (3) for the stated ordinary words.

For a Laurent polynomial write $P(X)=F(X)+G(X^{-1})$ with $F,G$ ordinary and choose $c$ in the theorem sufficiently small compared with $u$. When $`\|J(P(\beta))\|\le R`$, all four evaluations of $F,G$ at $\beta,\gamma$ are $O_R(e^{c/H}/H)$, first at $\gamma$ by the geometric series and then at $\beta$ by subtraction. Choose $U(X)=s_0+s_1 X$ with integral coefficients to approximate $F$ to within two at both places, solving the real linear system and rounding. Its coefficients are $O_R(e^{c/H}/H^2)$. Split

~~~math
       P(\beta)=(F-U)(\beta)
                   +\beta\big(\gamma G(\gamma)+s_0\gamma+s_1\big).
~~~

Each summand has bounded scaled displacement and satisfies the ordinary bounds just proved in the corresponding orientation. Compose the two estimates on a compact set as above, using the lower bound on the first ratio to control the second exceptional set. This gives (3).

## Identifying the profile

Along any subsequence where $J(x)$ converges in distribution to $X$, fix $v\in\mathbb R^2$. We may take displacements $b=s_0+s_1\beta$ with $J(b)\to v$ by solving and rounding as above, now with coefficients $O_v(H^{-3/2})$. Put $R_b(x)=\pi(x+b)/\pi(x)$ on $E$. Equation (3) gives convergence in law of $R_b$ to $`\exp(-4v\cdot X-2\|v\|^2)`$. Also $\mathbb E R_b=\Pr_\pi(x-b\in E)\to1$ by (3) with $-b$. Since

~~~math
        \mathbb E[R_b{\bf1}_{R_b>K}]\le\Pr_\pi(R_{-b}<1/K),
~~~

the positive limiting law of the reverse ratio gives uniform integrability along the subsequence. Hence $`\mathbb E\exp(-4v\cdot X)=\exp(2\|v\|^2)`$ for all $v$, so $X$ is normal with covariance $I_2/4$ and mean zero. Tightness shows this convergence along the full sequence.

For any allowed $b$ with $J(b)\to v$, the same limit law for $R_b$ and uniform integrability of $\sqrt{R_b}$ now give $`C(b)\to\exp(-\|v\|^2/2)`$. If $`\|J(b)\|\to\infty`$, tightness and Cauchy–Schwarz on a fixed ball and its complement give $C(b)\to0$. Since $\gamma\to1$, the two alternatives prove (2) uniformly by subsequences.

## A necessary size of the graph

Under the upper cost hypothesis every such graph on the order must satisfy, for $d=\deg\beta$ and a possibly smaller absolute $c'>0$,

~~~math
        \ln |E|\ge \frac{c'}{H}\min\{d,e^{c'/H}\}.
~~~

Indeed choose $B=\lfloor e^{c/H}\rfloor$ and $k=\min(d,B)$. Ordinary polynomials of width $k$ with coefficients in $[0,B]$ give $(B+1)^k$ distinct elements by linear independence. The two real evaluations lie in intervals of lengths at most $B e^{kH}/H$ and $2B/H$. Divide into unit boxes and take differences from one element in a most populated box. This gives at least

~~~math
              \gg (B+1)^k B^{-2} H^2 e^{-kH}
~~~

distinct displacements with both real evaluations bounded by one. Each has overlap $1-o(1)$ uniformly by (2), and

~~~math
                 \sum_{b\in O} C(b)
                    =\left(\sum_{x\in E}\sqrt{\pi(x)}\right)^2
                    \le |E| .
~~~

Taking logs proves the claim since $k\to\infty$. Indeed bounded degree and bounded conjugates allow only finitely many monic integral minimal polynomials. The same size bound holds after the faithful reduction below.

## A finite graph at the same bit length

Suppose uniform exponential growth fails. Work on any [selected sequence](a-single-alphabet-for-every-disjoint-placement-up-to-the-field-size.md#bounds-for-a-word-before-reduction) with a Salem lift as above, of degree $d$, at bit length $n=2^j$. Write $S$ for log binary support at width $n$, $Q$ for twice $S$ minus log binary support at width $2n$, and $T=\ln(1/H)$. In particular

~~~math
     H\sim S/n\to0,\quad H\gg(\ln j/j)^3,\quad
     Q\ll nH/j,\quad d\ll QH^{1/3}/T,\quad d\ln n=o(n).
~~~

There exists an $n$-bit prime admitting reduction $\beta\mapsto y$ of order at least $n$ and an induced strongly connected graph containing zero in this cycle with

~~~math
            \ln |E|\ll Q/(HT)=o(n/j),\qquad h\le H+e^{-1/H}.         \tag{13}
~~~

For its stationary law on the field, (2) holds with $P(y)$ in place of $P(\beta)$ **on the left**, simultaneously in the sense of a uniform error for all the polynomials of that theorem satisfying at least one of

~~~math
       \max(|P(\beta)|,|P(\gamma)|)\le e^{1/H},
           \qquad LH\le n(\ln 2)/4.                                  \tag{14}
~~~

In particular the first condition retains every polynomial of the theorem with bounded scaled displacement. For all polynomials of the theorem without (14), the right side of (2) still gives a lower bound up to $o(1)$.

### Enlarging the return length before reduction

Set $M=\lceil n e^{2/H}\rceil$. Form $D_M$ on the order from all signed words $x$ of width $M$ for which $\beta^M x$ is also a signed word of that width. Take the component of zero as in the [return graph calculation](the-perron-root-on-the-states-of-returning-words.md#the-size-and-the-lifting-of-the-graph). We justify the new error term in that calculation.

Let $E_P(k)$ be the log covolume of $k$ coefficient shifts of the minimal polynomial minus $kH$, and $V(m)$ the log volume of the cube image modulo that polynomial in the power basis. We have $E_P(n)\ll Q$ by the selection. Also $V(n)\le nH+O(Q)$ by the [ordinary volume comparison (4)](each-additional-derivative-costs-more-than-the-previous-one.md#an-error-smaller-than-one-second-difference) and $S-nH=O(Q)$. By the [projection lower bound (23)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width), the $d-2$ unit circle roots contribute at least $(d-2)\ln(n/d)/2-O(d)$ to the log projection volume. Since $E_P(n-d)\ge0$, this gives $d\ln(n/d)\ll Q$ for large $d$.

For $M\le m\le M+d$ use the [angular comparison (2)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#the-finite-test) with both shorter parameters equal to $n$. As $\ln(n/d)\gg T$,

~~~math
             E_P(m-d)\ll Q\frac{\ln(m/d)}{\ln(n/d)}
                                \ll Q/(HT).
~~~

The log projection volume is at most $\tfrac12\ln\binom md\le (d/2)\ln(em/d)$ by Cauchy–Schwarz on the maximal minors of a matrix with orthonormal rows. This costs $O(Q+d/H)=O(Q/(HT))$. Adding the shift volume gives $V(m)\le mH+O(Q/(HT))$.

Adding unit cells to the binary support costs at most $d\ln2$ above $V(M)$ since the first $d$ columns form the identity. Thus the [return probability bound (2)](the-perron-root-on-the-states-of-returning-words.md#a-finite-comparison-at-every-prime) on the order gives $h\le H+O(Q/(MHT))\le H+e^{-1/H}$. As in the same graph calculation, use the [two metrics](lifting-masks-at-the-actual-log-support.md#a-metric-for-the-entire-word) at $M,M+d$ and the [independent cuts estimate (9)](an-exterior-power-bound-at-independent-cuts-of-a-subset-sum.md#a-bound-for-the-largest-fiber) for the two signed letters $x,\beta^M x$. Their relation charges $MH$ once against a negative log covolume at most $V(M+d)$. This gives $`\ln|D_M|\ll Q/(HT)`$, proving (13) before reduction.

### Preserving the graph and the translations

By the [prime count](using-the-digits-themselves-as-bases-at-the-field-size.md#one-prime-for-all-the-sums) there are at least $\exp(n\ln2-o(n))$ admitting primes. To keep the graph induced, discard primes dividing the norm of any nonzero vertex difference or any nonzero $x'-\beta x-a$ with $x,x'\in E$ and a digit $a$. For the translations also discard those dividing nonzero norms of $x'-x-P(\beta)$ under (14).

To count these tests, the unit circle conjugates of $P(\beta)$ are bounded by $(2L+1)e^{c/H}\le e^{1/H}$ after reducing $c$ if needed. At both real conjugates the bound is $\exp(1/H+n(\ln2)/4)$ by (14) and the coefficient bound. Partition the real embedding coordinates and real and imaginary parts at one place of each complex pair into intervals of length $1/3$. Each box contains at most one distinct algebraic integer, since the absolute norm of a nonzero difference is at least one. The log number of possible values is therefore at most

~~~math
                  n(\ln2)/2+O(d/H)=n(\ln2)/2+o(n).
~~~

The vertex pairs cost another $o(n)$. Every nonzero norm tested has logarithm $O(MH+d\ln(M+2)+n+d/H)=e^{o(n)}$ by the signed representations and $1/H\le j^{O(1)}$. Each excludes at most $e^{o(n)}$ primes. Thus a proportion tending to one of the admitting primes still qualify. The order is at least $n$ by the norm test on $\beta^i-1$ for $1\le i\lt n$.

Reduction at any remaining prime preserves the graph, the law, and every pair contributing to (2) under (14) in both directions. Without (14), every native pair still contributes. This proves the finite assertion. The result allows the prime to change and assumes one expanding real conjugate. It leaves open whether all the prescribed overlaps can occur in such small sets.
