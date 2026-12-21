# Many summands and homoclinic characters

## The limit as the number of summands grows

Let $\theta$ be a nontorsion algebraic unit with $0<H=\ln M(\theta)<\ln2$. At an $n$-bit prime $p$ choose any reduction $x$ of $\theta$. Fix $0<s<\beta_0<1$ and write

~~~math
 A=\left\{u\bmod p:sn\le
       \left|\sum_{i=0}^{n-1}\exp(2\pi\mathrm i u x^i/p)\right|
                                   \le\beta_0 n\right\}.
~~~

For $m\ge3$ let $N_m(A)$ count ordered zero-sum $m$-tuples in $A$. Use natural logarithms. Write

~~~math
 I(s)=\lim_{p\to\infty}\frac1n\ln\frac{p}{|A|},\qquad
 J_m(s)=\lim_{p\to\infty}\frac1n\ln\frac{|A|^{m-1}}{N_m(A)} .
~~~

Both limits are at the fixed unit through its reducing primes. We can also use the real part instead of the modulus, or omit the upper cutoff.

Suppose first that $\theta$ has no conjugate on the unit circle. For explicit constants $B,\kappa>0$ given below,

~~~math
 \boxed{\displaystyle
      I(s)-\ln(1+B e^{-\kappa m})\le J_m(s)\le I(s)
                            \qquad(m\ge3).}                           \tag{1}
~~~

Thus the cost increases to the full band exponent along the even orders. The difference $I(s)-J_m(s)$ also has a positive exponential lower bound, given in (9) below. In particular $J_m(s)\ge I(s)/2$ for

~~~math
                 m\ge \kappa^{-1}\ln(2B/I(s)).
~~~

There is no restriction on how quickly even $m=m(p)$ grows with the prime. If $m(p)\to\infty$ at this fixed unit, the finite normalized log ratio converges to $I(s)$.

At small $H$ the rate $I(s)$ is asymptotic to $sH$. The required number of summands depends on the unit. We also give an independent upper bound uniform in $m$, valid with or without conjugates on the circle. It shows how long the saving can remain sublinear in $H$.

## The Fourier moment for the cost

Let $O=\mathbb Z[\theta]$ and let $X$ be the torus of characters of its additive group, written multiplicatively. Use Haar probability. Set

~~~math
 V_N(\chi)=\sum_{i=0}^{N-1}\Re\chi(\theta^i),\qquad
 P(t)=\lim_N\frac1N\ln\int_X e^{t V_N(\chi)}\,d\chi .
~~~

For the joint moment take $\chi_1,\ldots,\chi_{m-1}$ independent Haar and $\chi_m=(\chi_1\cdots\chi_{m-1})^{-1}$. Write

~~~math
 Q_m(t)=\lim_N\frac1N\ln
                \mathbb E\exp\left(t\sum_{i=1}^m V_N(\chi_i)\right).
~~~

By the [scalar and simultaneous band argument](the-exact-energy-exponent-of-a-fixed-band-from-two-pressures.md#from-a-scalar-tail-to-all-four-readings),

~~~math
 \begin{aligned}
      I(s)&=\sup_{t\ge0}\{st-P(t)\},
      \\ (m-1)I(s)+J_m(s)&=\sup_{t\ge0}\{mst-Q_m(t)\}.
 \end{aligned} \tag{2}
~~~

For clarity, the argument there for four coordinates works unchanged at each fixed $m$. The free torus has $m-1$ factors. The law of its independent characters with the last character determined as above is invariant under every permutation and simultaneous inversion. The joining construction applied to the mean of the $m$ real parts gives a convex continuous tail cost, with upper bound $(m-1)H$ by small boxes. To attain all the band constraints, repeat a cell of near-optimal readings on independent segments using each permutation and both simultaneous signs equally often. Each coordinate then has the same real average strictly inside the band, with the small margin sent to zero after the segment lengths increase. Phase removal gives the reverse bound. The [grid coupling](the-exact-energy-exponent-of-a-fixed-band-from-two-pressures.md#uniform-coupling-to-the-prime-grid) rounds the free coordinates separately with phase error $O_{\theta,m}(1/n)$ at fixed $m$. The simultaneous probability on that grid is $p^{1-m}N_m(A)$. This proves existence and (2).

Choose any supporting slope $t$ of $I$ at $s$. Thus $t>0$ and $I(s)=st-P(t)$ by the scalar duality. The upper bound $I(1)\le H$ for the left limit gives $t\le H/(1-s)$. Moreover $t\sim H$ for fixed $s$ as $H\to0$, by comparing with the endpoints and using $I(s)\sim sH$. Normalize the exponential on $X$ to a probability density $f_N=e^{tV_N}/\int e^{tV_N}$, and put

~~~math
                 b_v=\int_X f_N(\chi)\chi(v)\,d\chi
                           \quad(v\in O).
~~~

The coefficients are real, even, nonnegative and absolutely summable by the exponential series. They satisfy $b_0=1$ and $b_v\le1$. For any fixed parameter, the joint integral divided by the $`m`$th power of the scalar integral equals $\sum_v b_v^m$ by orthogonality. It is at least one, so $Q_m\ge mP$ at every parameter, giving $J_m(s)\le I(s)$. Testing (2) at our chosen $t$ gives

~~~math
             I(s)-J_m(s)\le
                     \lim_N\frac1N\ln\sum_{v\in O} b_v^m .           \tag{3}
~~~

The limit on the right exists since both pressures exist.

## Constants from a homoclinic character

Choose a nontrivial character $\psi\in X$ with $z_j=\psi(\theta^j)\to1$ as $j\to\pm\infty$. Such characters exist for a hyperbolic unit, and the convergence is exponential at each fixed unit. Indeed take the Laurent expansion of the reciprocal of the minimal polynomial $F$ on an annulus about the unit circle, in the convention $\sum_j c_j T^{-j}$. The identity $F(T)\sum_j c_j T^{-j}=1$ makes $\theta^j\mapsto e^{2\pi\mathrm i c_j}$ well defined. If all $c_j$ were integers the expansion would be a Laurent polynomial, which is impossible. See the [bilateral recurrence proof](../2026-12-20/a-shannon-entropy-bound-for-bilateral-characters.md#the-bilateral-recurrence).

Here are explicit choices. Take $`F_*`$ to be any nonzero integer polynomial vanishing at $\theta$, for instance $F$. Write $`\|F_*\|_1`$ for the sum of absolute coefficients. Choose any $`t_*\ge t`$, for example $H/(1-s)$, and put

~~~math
 \begin{aligned}
       \delta&=(4\|F_*\|_1)^{-1},\qquad B=\lceil1/\delta\rceil,
       \\ Z&=\sum_{j\in\mathbb Z}|1-z_j|,\qquad
       E_\psi=\sum_{j\in\mathbb Z}(1-\Re z_j),
       \\ T&=\lceil 2+t_*Z\rceil,\qquad
       \lambda=\delta^2\exp(-1-t_*E_\psi).
 \end{aligned}
~~~

Choose any integer $R\ge0$ for which

~~~math
         Z_R=\sum_{|j|>R}|1-z_j|,\quad
          2T Z_R\le1,\qquad 32t_* T Z_R\le\lambda,\qquad
          \kappa=\frac{\lambda}{2(2R+1)}.                            \tag{4}
~~~

For $H\le 1/4$ one can ensure $B\ll d\ln(2d)$, where $d$ is the degree of the unit. Indeed the binary readings at length $l$ have at most $(5l)^d e^{lH}$ values. In each embedding they have modulus at most $l\max(1,|\sigma\theta|^l)$, and different readings are separated by at least one in some embedding by the integer norm. Partition each real coordinate into intervals of length $1/2$ and use both coordinates of each complex embedding. Taking $l=\lceil 100d\ln(2d)\rceil$ makes this count smaller than $2^l$. Subtract two equal readings to get $`F_*`$ with $`\|F_*\|_1\le l`$.

We will bound $b_v$ using the positions $j$ at which $\psi(v\theta^j)$ has distance at least $\delta$ turns from one. Call these positions marked for $v$. For each $v$ their number $h(v)$ is finite by the two tails and the representation of $v$ by powers of $\theta$.

## Independent random translations

We claim

~~~math
                         b_v\le e^{-\kappa h(v)}.                     \tag{5}
~~~

Select a residue class modulo $2R+1$ containing at least $h(v)/(2R+1)$ marked positions and let $S$ be the marked positions in this class. For $j\in S$ use the translating character $\psi_j(w)=\psi(w\theta^j)$. Choose independent integers $\sigma_j\in[-T,T]$ with probabilities proportional to $e^{-\sigma_j^2}$. Under the translation $\chi\mapsto\chi\prod_{j\in S}\psi_j^{\sigma_j}$ the factor $\chi(v)$ acquires a multiplier $\prod_j \gamma_j^{\sigma_j}$, with $\gamma_j=\psi_j(v)$.

Fix $\chi$. First keep in the exponent $tV_N$ only local translations, using $\sigma_j$ at site $i$ if $|i+j|\le R$ and no translation there if no such $j$ exists. At most one is used per site. Weighting the independent integers by this local exponential and renormalizing leaves them independent. Their individual laws have weights

~~~math
 \pi_j(l)\ \propto
   \ \exp\left(-l^2+t\sum_{\substack{0\le i\lt N\\|i+j|\le R}}
                                  \Re(\chi(\theta^i)z_{i+j}^l)\right).
~~~

At every interior $l$ the second difference of $\ln\pi_j(l)$ is at least $-2(1+tE_\psi)$, because the second difference of $z^l$ is $-2(1-\Re z)z^l$ on the circle. Thus one of the two neighbors has mass at least $e^{-1-tE_\psi}\pi_j(l)$. At either endpoint the inward neighbor has larger mass, because the gain $2T-1$ in the log prior exceeds the largest possible loss $tZ$ in the remaining exponent.

Summing the smaller mass on each adjacent pair gives at least $e^{-1-tE_\psi}/2$, since each pair can be selected by at most two positions. Choose the better of the two parities of pairs so the pairs are disjoint and the sum is at least $e^{-1-tE_\psi}/4$. Within each such pair, the two equal portions of mass lose a factor $1-|\cos(\pi u)|$ in the modulus of their sum, where $u$ is the centered turn of $\gamma_j$. Since $2(1-|\cos(\pi u)|)\ge4\delta^2$, the triangle inequality gives

~~~math
           \left|\mathbb E_{\pi_j}\gamma_j^{\sigma_j}\right|
                     \le1-\lambda\le e^{-\lambda}=:\rho .             \tag{6}
~~~

### Restoring the other translations

Write $D$ for the full translated exponent minus the local exponent. For a function of the integers $\sigma_j$ use the norm

~~~math
     \|G\|_*=\inf_{G=\sum_{A\subseteq S}G_A(\sigma_A)}
                             \sum_A 2^{|A|}\|G_A\|_\infty.
~~~

It dominates the supremum norm and is submultiplicative by taking products of the decompositions. Under the local product law $\pi$, (6) and $\rho\ge1/2$ give

~~~math
        \left|\mathbb E_\pi G\prod_j\gamma_j^{\sigma_j}\right|
                        \le\rho^{|S|}\|G\|_* ,
~~~

by integrating outside each $A$ first.

At site $i$ the local phase has norm at most two. Each omitted factor $z_{i+j}^{\sigma_j}$ differs from one by a function of norm at most $2T|1-z_{i+j}|$. Write $L_i=\sum_{j\in S,\ |i+j|>R}|1-z_{i+j}|$. The product of the omitted factors minus one has norm at most $e^{2T L_i}-1\le4T L_i$ by expansion and (4). Taking real parts cannot increase the norm. Summing over sites gives

~~~math
           \|D\|_*\le 8tT\sum_i L_i\le 8tT Z_R |S|.
~~~

Take $G=e^D$ and use $`\|e^D\|_*\le e^{\|D\|_*}`$ and $`\mathbb E_\pi e^D\ge e^{-\|D\|_*}`$. The ratio of the modulus of the translated numerator averaged over the integers to the averaged positive denominator at this fixed $\chi$ is at most

~~~math
                    \rho^{|S|} e^{2\|D\|_*}
                              \le e^{-\lambda |S|/2}.
~~~

Integration over $\chi$ preserves this bound on the ratio by the triangle inequality, and Haar invariance restores the original numerator and denominator. This proves (5).

## Counting marked positions

The normalized Fourier coefficients also satisfy $b_v=p_v/p_0$. Here $p_v$ is the probability that the signed sum equals $v$ when each of the first $N$ powers receives an independent Poisson number of jumps of mean $t$, with independent fair signs. This follows by expanding the exponentials, using symmetry. The empty word gives $p_0\ge e^{-Nt}$. Take $C=e^2(1+t)$. Outside the readings admitting a digit representation of total absolute coefficient at most $CN$, the sum of $b_v^m$ is at most

~~~math
       e^{Nt}\Pr\{\mathrm{Poisson}(Nt)>CN\}\le e^{-N}
~~~

by exponential Markov at parameter one and $b_v\le1$.

For the remaining readings use the [separation by a character on one window](../2026-12-20/a-shannon-entropy-bound-for-bilateral-characters.md#separating-all-readings-on-one-window). Write $z_j=e^{2\pi\mathrm i a_j}$ in centered turns and choose $K_N=O_{\theta,\psi,t}(\ln(2N))$ such that $2CN\sup_{|j|>K_N}|a_j|<\delta$. On

~~~math
                 -N+1-K_N\le j\le K_N
~~~

encode an unmarked position by a single symbol. At each marked position record which of $B$ equal half-open arcs contains $\psi(v\theta^j)$.

This encoding is injective. For two readings with the same code let $w$ be their difference. The centered turns of $\psi(w\theta^j)$ have magnitude at most $2\delta$ everywhere, by the code inside the window and the coefficient bound outside it. They tend to zero at both ends. Applying the recurrence with coefficients of $`F_*`$ gives integers of magnitude at most $`2\delta\|F_*\|_1<1`$. Thus the sequence satisfies the real recurrence exactly and is zero by the two tails. Indeed its Laurent series converges in an annulus about the circle by exponential decay, and its product with $`F_*`$ is identically zero. A nonzero $w$ generates a finite-index ideal $wO$. A character trivial on that ideal has finite image, so its two tails force it to be trivial on consecutive powers forming an integral basis. This contradicts the choice of $\psi$.

Consequently (5) gives

~~~math
       \sum_{v\in O} b_v^m
           \le e^{-N}+(1+B e^{-\kappa m})^{N+2K_N}.
~~~

Now (3) proves (1). For the assertion on varying even orders, at every prime

~~~math
   \frac{N_m(A)}{|A|^{m-1}}
     =\frac{|A|}{p}\sum_{v\bmod p}
       \left|\frac1{|A|}\sum_{u\in A} e^{2\pi\mathrm i vu/p}\right|^m
                       \quad(m\ {\rm even})
~~~

by symmetry of $A$. This is nonincreasing and at least $|A|/p$. Sandwich the normalized log inverse between the one at any fixed smaller even order and the finite band cost. Pass to the prime limit and then let the smaller order increase.

## An independent restriction on the required number

Here allow neutral conjugates as well. Put $B_0(z)=\ln I_0^{\rm Bes}(z)$, where $I_0^{\rm Bes}$ is the average of $e^{z\cos u}$ over a circle. Let $\tau$ solve $\tau-B_0(\tau)=H$ and put

~~~math
                  E_s=s\tau-B_0(\tau)-I(s).
~~~

At each fixed $s$ and sufficiently small $H$ one has $E_s\ge0$ and $E_s=o(H)$ by the [scalar comparison at fixed thresholds](one-disjoint-coefficient-at-the-bessel-transition.md#other-fixed-thresholds). Uniformly for all integers $m\ge3$,

~~~math
 \boxed{\displaystyle
        J_m(s)\le(m-1)E_s+
            (1-s)\left(\frac{m-1}{4m}H^2+O(H^3)\right).}            \tag{7}
~~~

Indeed the constant Fourier terms and the small boxes for the $m-1$ free characters give

~~~math
             Q_m(t)\ge\max\{mB_0(t),mt-(m-1)H\}.
~~~

Let $z(h)$ solve $z-B_0(z)=h$ near zero. For $r=1-1/m$, the upper bound on the supremum in (2) from these two branches is attained at $t=z(rH)$, since $B_0'(z(rH))<s$ uniformly for small $H$. Thus

~~~math
       J_m(s)\le(m-1)E_s+
            (1-s)\big((m-1)B_0(\tau)-m B_0(z(rH))\big).
~~~

Write $D(h)=B_0(z(h))/h=h/4+O(h^2)$, analytic at zero using the removable value. The difference in parentheses is $(m-1)H(D(H)-D(rH))$. Since $D'(h)=1/4+O(h)$, the remainder in (7) is independent of $m$.

In particular if $m E_s=o(H)$ then the saving is still $o(H)$. For Salem units the [scalar estimate at the transition](../2026-12-20/the-quadratic-shift-of-the-pressure-transition-at-a-real-conjugate.md#the-estimates) gives $E_s=O_{s,\epsilon}(H^{3-\epsilon})$ for every fixed $0<\epsilon<1/4$. Thus even $m=o(H^{-2+\epsilon})$ leaves a sublinear saving on such a sequence.

For hyperbolic units combining (1) and (7) at $m=\max(4,\lceil\kappa^{-1}\ln(2B/I(s))\rceil)$ gives

~~~math
                 E_s\gg_s \frac{\kappa H}{\ln(2B/H)}                 \tag{8}
~~~

for sufficiently small $H$, using $I(s)\sim sH$. This is a necessary restriction on every admissible homoclinic character. The constants in $\kappa$ can deteriorate with the unit, so this does not yield a uniform linear lower bound for $E_s$.

## A lower bound on the residual cost

For all units in the statement, including ones with neutral conjugates, let $a>0$ be the log modulus of an expanding conjugate, take an integer $l$ with $e^{al}>3$, and put

~~~math
     t_0=I(s)/(2s),\qquad r_0=B_0'(t_0)>0.
~~~

Then for every $m\ge3$,

~~~math
 \boxed{\displaystyle
      I(s)-J_m(s)\ge
        \min\left\{\tfrac12 m I(s),\ \frac1l\ln(1+2r_0^m)\right\}.}    \tag{9}
~~~

For sufficiently small $H$ the factor $1/l$ may be replaced by $H/(2\ln5)$ independently of the expanding conjugates.

Indeed, at a parameter $u\ge t_0$ use the coefficients $b_v$ above with tilt $u$. By [nonnegative cosine correlations](../2026-12-18/a-contour-shift-and-a-zero-interval-for-the-sparse-pressure.md#monotonicity-of-the-local-expectations),

~~~math
      b_{\theta^i}\ge B_0'(u)\ge r_0,\qquad
      b_{v+w}+b_{v-w}\ge 2b_v b_w .
~~~

For the first inequality remove every site except $i$ from the tilt. This only decreases the mean cosine, and the remaining angle is uniform before tilting.

Choose a set $D_N$ of sites with all signed sums on digits $0,\pm1$ distinct. Multiples of $l$ work, since a difference has coefficients at most two in magnitude and the highest nonzero power at the chosen conjugate dominates the rest. For any subset $S\subseteq D_N$, the average of $b_v$ over its independent sign choices is at least $r_0^{|S|}$ by iterating the second inequality. Jensen and distinctness give

~~~math
                      \sum_v b_v^m\ge (1+2r_0^m)^{|D_N|}.
~~~

Thus $Q_m(u)\ge mP(u)+l^{-1}\ln(1+2r_0^m)$. At parameters $0\le u<t_0$ use $msu-Q_m(u)\le mI(s)/2$. Taking the supremum in (2) proves (9).

For the improvement use the [distinct digit sums estimate (1)](distinct-sums-after-deletions-up-to-the-logarithm-of-the-difference-alphabet.md#a-bound-at-every-prime) with alphabet $0,1,2$, which becomes the signed alphabet by translation. It gives $\liminf_N |D_N|/N\ge H/(2\ln5)$ for maximum such sets at every sufficiently small $H$. Otherwise choose a sequence of units with $H\to0$ violating this and lengths with $NH\to\infty$ still violating it, in contradiction to the cited estimate with $\sigma=H$.

Combining (1) and (9) shows that at each fixed hyperbolic unit the difference from the limiting cost is exponentially small in the number of summands, with upper and lower exponential bounds whose constants may differ.

## Why the restriction to hyperbolic units matters

With a conjugate on the unit circle there is no nontrivial character tending to one at both ends. Indeed applying the recurrence to its centered turns gives a finitely supported integer sequence. On both tails the turns decay exponentially by the ordinary linear recurrence, since the neutral components must vanish there. Their Laurent series therefore converges in an annulus about the circle. Multiplying by $F$ gives an integral Laurent polynomial vanishing at the neutral conjugate. Irreducibility and monicity make it divisible by $F$ over the integral Laurent polynomials. Thus the centered turns are integers, hence zero. This prevents using the separating character in (5) for a Salem unit. The independent upper bound (7) remains valid there.
