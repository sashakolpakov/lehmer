# Two limiting profiles for the forced first power

Replace one random power in a sum by the fixed power $1$. We compute the total variation distance between the two laws when a positive real conjugate accounts for almost all the contraction, or when the fourth moment of the contracting projection is small. In each case a single real observation recovers the limiting distance of the full experiment. The proof compares the relative entropy of that observation with the entropy gain of the first digit.

## The finite count and the limits

Let $\beta$ run through nontorsion algebraic units of degree $d$. Write $S$ for the set of conjugates strictly inside the unit disk and $H$ for the log Mahler measure. The unit norm gives $H=\sum_{z\in S}-\ln|z|$. Use widths $n$ with

~~~math
                 H\to0,\qquad nH\to\infty,\qquad
                                d\ln(6n)=o(nH).
~~~

At an odd $n$-bit prime $p$ let $x$ be any root of the minimal polynomial modulo $p$. Its order is at least $n$ eventually, as verified below. As in the [endpoint test](one-forced-endpoint-and-the-entropy-of-all-the-powers.md#a-test-using-only-the-original-list), count the ordered lists of $k$ exponents from $[0,n)$ whose powers of $x$ sum to $v$ modulo $p$. Write $C_k(v)$ for these counts, allowing repetitions and counting the empty list at zero. Put

~~~math
   E_k=\frac1{2n^k}\sum_{v\bmod p}|C_k(v)-n C_{k-1}(v-1)|,\qquad
   R=\min\big(\{n\}\cup\{1\le k\le n:E_k\le1/2\}\big).
~~~

For probability laws $P,Q$ write $`\|P-Q\|_{\rm TV}=\sup_A|P(A)-Q(A)|`$. The law of a sum of $k$ independent uniform powers has distance $E_k$ from the law with one slot forced to be $1$.

For the second limit let $\Pi$ be the real orthogonal projection in $\ell^2(\mathbb N_0)$ onto the span of the real and imaginary parts of the sequences $(z^j)_{j\ge0}$ for $z\in S$. Put $b=\Pi e_0$, $a_0=1-e^{-2H}$, and $v_j=b_j/a_0$. This is the [projection used for the fourth moment](../2026-12-19/a-grid-piece-from-a-large-fourth-moment.md#statement).

**Theorem.** For every $k/(nH)\to t$ with $0<t<\infty$ we have $E_k\to\delta(t)$ under either of the following hypotheses.

**Positive real contraction.** Suppose $S$ contains a positive real $z=e^{-h}$ with $h/H\to1$. Let $\mathcal P_t$ be a Poisson process of intensity $t$ on $(0,\infty)$, and put $D_t=\sum_{u\in\mathcal P_t}e^{-u}$. Then

~~~math
        \boxed{\displaystyle
               \delta(t)=
                  \|\mathcal L(D_t+1)-\mathcal L(D_t)\|_{\rm TV}.}      \tag{1}
~~~

This case includes any sequence of Salem numbers with $H\to0$.

**Small fourth moment.** Suppose $H\sum_{j\ge1}v_j^4\to0$. With $\Phi$ the standard normal distribution function,

~~~math
        \boxed{\displaystyle
                    \delta(t)=2\Phi(1/\sqrt{2t})-1.}                    \tag{2}
~~~

Each profile is continuous and strictly decreasing from one to zero. In particular

~~~math
                R/(nH)\to t_*,\qquad \delta(t_*)=1/2 .
~~~

In (1) we have $`t_*>1`$. In (2) we have $`t_*=1/(2(\Phi^{-1}(3/4))^2)`$. The conclusions are conditional on the indicated sequences of units. They do not establish the existence of units of arbitrarily small positive log measure.

## Information at the first position

We first work over $\mathbb Z[\beta]$ and keep a separate integer coordinate for the number of summands. Write $g_j=(\beta^j,1)$ and take independent $N_j$ of Poisson law with mean $a=tH$, with $t>0$ fixed. Denote by $P_n$ the law of $\sum_{j=1}^{n-1}N_jg_j$, by $Q_n$ its translate by $g_0$, and by $M_n$ the law of the sum including $N_0g_0$. We will use

~~~math
       \|M_n-P_n\|_{\rm TV}\le 1-e^{-a},\qquad
                  D(Q_n\Vert M_n)\le 1/t+o(1),                       \tag{3}
~~~

where $D$ denotes relative entropy in nats. The first inequality follows by using the same counts.

For the second inequality write $F_m$ for the entropy of $\sum_{j=0}^{m-1}N_j g_j$ at this same $a$. The increment $F_m-F_{m-1}$ is the information about $N_0$ in the sum. In fact conditioning on $N_0$ leaves the law of the shorter sum with its first coordinate multiplied by $\beta$, up to a translation. The information decreases weakly with $m$ by independent addition. Hence $F_n-F_{n-1}\le F_n/n$.

To bound $F_n$, condition on the total count $l$. At an embedding taking $\beta$ to $w$ the reading has modulus at most $l\max(1,|w|)^n$. Cover each real interval and one complex disk per nonreal conjugate pair by boxes of diameter less than one. Taking boxes of side $1/2$ uses at most $(8(1+l))^d e^{nH}$ products of boxes. Two distinct readings in the same product would have a nonzero integral norm of their difference of magnitude less than one. By Jensen and the geometric maximum entropy bound for a nonnegative integer with mean $na$,

~~~math
       F_n\le nH+d\ln(8(1+na))+1+\ln(1+na)=nH+o(nH).
~~~

Mutual information is the average of the relative entropies of the conditional output laws against the output law. Keeping the term $N_0=1$ gives

~~~math
          ae^{-a}D(Q_n\Vert M_n)\le F_n-F_{n-1}\le H+o(H),
~~~

as required.

## Recovering total variation from a real observation

Suppose a real statistic of the output, possibly depending on $n$, has absolutely continuous limiting laws $Q$ under $Q_n$ and $P$ under $M_n$, in the sense of weak convergence. In the applications $P$ has a positive density on all of $\mathbb R$ or on $(0,\infty)$, and in the latter case both laws are supported on $[0,\infty)$. We claim that

~~~math
     D(Q\Vert P)=1/t
     \quad\Longrightarrow\quad
        \|Q_n-M_n\|_{\rm TV}\longrightarrow \|Q-P\|_{\rm TV}.          \tag{4}
~~~

For a finite interval partition of the real line into cells of positive $P$ mass, also use the induced partition on outputs. Add a superscript $`*`$ for partition laws. By the chain rule for relative entropy and Pinsker's inequality on the conditional laws,

~~~math
 \begin{aligned}
       0&\le\|Q_n-M_n\|_{\rm TV}-\|Q_n^*-M_n^*\|_{\rm TV}

        \\ &\le\sqrt{\tfrac12
           \left(D(Q_n\Vert M_n)-D(Q_n^*\Vert M_n^*)\right)} .
 \end{aligned}
~~~

Indeed first change the conditional laws keeping the cell masses of $Q_n$, then change the cell masses. The first cost is bounded by the average of the conditional distances with weights $`Q_n^*`$, to which Cauchy–Schwarz applies.

The two partition laws converge cell by cell and their relative entropy tends to $`D(Q^*\Vert P^*)`$. Take nested finite interval partitions generating the Borel sets on the support of $P$ up to null sets, using positive cut points in the half-line case. Their relative entropies tend to $D(Q\Vert P)$ and their distances to $`\|Q-P\|_{\rm TV}`$. Indeed the conditional expectations of $dQ/dP$ on these partitions converge almost surely and in $L^1(P)$ to that density. Apply Jensen and Fatou to $u\ln u$, which is bounded below, for the entropy assertion. Taking first the width limit in the bounds above using (3), then refining the partition, proves (4).

## A positive real contraction

Use the embedding taking $\beta$ to $e^{-h}$ on the first coordinate. Under $P_n$ the statistic is $\sum_{j=1}^{n-1}N_j e^{-hj}$. For $s\ge0$ the log Laplace transform has the limit

~~~math
       tH\sum_{j=1}^{n-1}(\exp(-s e^{-hj})-1)
            \longrightarrow t\int_0^\infty(\exp(-s e^{-u})-1)\,du .
~~~

This is the log Laplace transform of $D_t$. The convergence follows by Riemann sums since $h/H\to1$, $nh\to\infty$ and the integrand is bounded in absolute value by $s e^{-u}$. The Poisson integral formula on the right follows first for simple functions from independence on disjoint intervals, then by approximation. In particular $D_t$ is finite almost surely, has mean $t$, and has finite exponential moments at all positive arguments by the same formula. The limiting observations under $M_n,Q_n$ are therefore $D_t,D_t+1$ by (3) and translation.

We give details of the entropy identity for this limiting pair. The first arrival separates the sum as

~~~math
                 D_t\ \stackrel{\rm law}=
                  \ U(1+D_t'),\qquad \Pr(U\le v)=v^t
                           \quad (0\le v\le1),
~~~

where $D_t'$ has the law of $D_t$ and is independent of $U$. This follows from the exponential waiting time and the independent process after the first arrival. The law has unbounded support by the number of arrivals in $(0,1)$. Conditioning on $D_t'$ gives a density $f$ positive for every $x>0$, extended by zero to negative arguments. For $x>0$,

~~~math
          f(x)=t x^{t-1}\int_{(x-1)_+}^\infty
                                     (1+y)^{-t} f(y)\,dy .
~~~

Thus $f$ is locally absolutely continuous on $(0,\infty)$ and equals a positive constant times $x^{t-1}$ on $(0,1)$. Differentiating almost everywhere gives

~~~math
          (xf(x))'=t(f(x)-f(x-1)),\qquad
                   xf(x)=t\int_{x-1}^x f(y)\,dy.                     \tag{5}
~~~

The second equality follows by integration from zero. At infinity it gives exponential decay of $xf(x)$ by the exponential moment bound. In particular $\int f|\ln f|$ is finite and $xf(x)\ln f(x)$ tends to zero at both ends. Integrate by parts first on compact intervals in $(0,\infty)$ to obtain

~~~math
 \begin{aligned}
  t\int_0^\infty(f(x)-f(x-1))\ln f(x)\,dx
      &=\int_0^\infty (xf(x))'\ln f(x)\,dx
      \\ &=-\int_0^\infty x f'(x)\,dx=1.
 \end{aligned}
~~~

The last integral converges by (5) and integrability of $f$. These identities also give finiteness of the cross integral with $f(x-1)$, since $\ln f$ is negative eventually and there is no contribution from that term near zero. Translating the first entropy term now gives

~~~math
       D(\mathcal L(D_t+1)\Vert\mathcal L(D_t))=1/t .
~~~

This proves (4) for the first observation.

## The contracting projection

We record the projection identities to specify the normalization. For the Blaschke product $B$ with zeros $S$ and $B(0)=e^{-H}$,

~~~math
   \sum_{j\ge0} b_j Z^j=1-e^{-H}B(Z),\qquad
   b_0=\sum_{j\ge0} b_j^2=a_0,\qquad
   \sum_{j\ge1}j b_j^2=e^{-2H}|S|\le d.                            \tag{6}
~~~

Indeed, identifying square summable complex sequences with Taylor coefficients in the Hardy space, the orthogonal complement of the complexified span is the space of functions vanishing on $S$, since $S$ is closed under conjugation. This space is $BH^2$. Division by $B$ after removing the zeros preserves membership since $1/|B|$ is bounded on circles sufficiently close to the unit circle. The projection of the constant one onto $BH^2$ is $e^{-H}B$, by the orthonormal basis $Z^jB$. This gives the first formula and the second follows by orthogonal projection. For the third integrate $\overline{B(Z)} Z B'(Z)$ over the unit circle with Haar probability. Its value is the winding number $|S|$ by $|B|=1$ on the circle and the argument principle. Termwise integration gives the sum of squared Taylor coefficients weighted by their indices, as $B$ is analytic on a neighborhood of the closed disk.

Since $v=b/a_0$ lies in the real span of the mode sequences, a real linear combination of the real and imaginary parts of the embeddings gives an additive functional on $\mathbb Z[\beta]$ taking $\beta^j$ to $v_j$ for every $j$. Apply this functional to the first coordinate and subtract the deterministic center $a\sum_{j=1}^{n-1}v_j$. Under $P_n$ the statistic is

~~~math
                 \sum_{j=1}^{n-1}v_j(N_j-a).
~~~

By (6),

~~~math
   a\sum_{j\ge1}v_j^2=a(1/a_0-1)\to t/2,\qquad
   a\sum_{j\ge n}v_j^2\le\frac{ad}{na_0^2}=o(1).
~~~

Under the fourth moment hypothesis $a\sum_{j\ge1}|v_j|^3=o(1)$ by Cauchy–Schwarz. At each fixed real $s$ the log characteristic function therefore satisfies

~~~math
       a\sum_{j=1}^{n-1}(\exp(\mathrm i s v_j)-1-\mathrm i s v_j)
                      \longrightarrow -t s^2/4
~~~

by the cubic remainder bound. The law converges to the centered normal of variance $t/2$. Since $v_0=1$, the limiting observations under $M_n,Q_n$ are this normal and its translate by one. The relative entropy of the latter against the former is $1/t$ by direct integration, so (4) applies. Their densities cross at $1/2$, yielding (2).

## Continuity and the half-distance

For the Gaussian formula the claims follow directly. For (1), independent superposition gives $D_{t+s}$ the law of $D_t+D_s'$ for $s>0$ and independent summands. Convolution strictly decreases the distance here. Indeed both the positive and negative parts of the nonzero difference between the translated and untranslated laws at $t$ have positive mass in some bounded interval. After convolution with the strictly positive density of $D_s'$ on $(0,\infty)$ they overlap on a half-line, giving strict cancellation.

The densities vary continuously in $L^1$ at every $t_0>0$. Split off a fixed independent summand of intensity $t_0/2$ for $t$ near $t_0$. Couple the remaining sums at $t$ and $t_0$ by nesting their Poisson processes, so their expected absolute difference is $|t-t_0|$. Translation continuity in $L^1$ of the fixed density and boundedness of its translation distances by two prove the assertion. As $t$ decreases to zero the distance tends to one by testing $[0,1)$ and using $\mathbb E D_t=t$. As $t$ increases to infinity the entropy identity and Pinsker give convergence to zero.

For $t\le1$, (5) gives $xf'(x)=(t-1)f(x)-t f(x-1)\le0$ almost everywhere. Thus $\delta(t)=\Pr(D_t<1)$. At $t=1$ the first arrival formula gives $\Pr(D_1<1)=\mathbb E(1+D_1)^{-1}>1/2$ by strict Jensen, proving the claimed strict inequality for $`t_*`$.

## Returning to a fixed length and a prime

Let $E_l^\beta$ be the same forced-position distance at length $l$ computed in $\mathbb Z[\beta]$. Write $\mu_l$ for the unforced law and $p_l$ for the Poisson probabilities of mean $na$. At integer count $l$, $M_n$ has slice $p_l\mu_l$ and its translate by $g_0$ has slice $p_{l-1}\tau_1\mu_{l-1}$ for $l\ge1$, with zero translated mass at count zero. Here $\tau_1$ translates by one. Changing the first weight to $p_{l-1}$ with $p_{-1}=0$ costs at most

~~~math
      \tfrac12\sum_{l\ge0}|p_l-p_{l-1}|
          =\max_l p_l=O((na)^{-1/2})
~~~

by unimodality and Stirling. The translated law differs from $Q_n$ by at most $1-e^{-a}$ in total variation. It follows from (3)–(4) in either regime that

~~~math
           \mathbb E E^\beta_{1+\mathrm{Pois}(tnH)}
                                      \longrightarrow\delta(t).
~~~

The distances $E^\beta_l$ decrease weakly by convolution. For $k/(nH)\to t$ use Poisson means $(t-\varepsilon)nH$ and $(t+\varepsilon)nH$ for any fixed $0<\varepsilon<t$. The corresponding random lengths lie respectively below and above $k$ with probability tending to one. Thus the lower and upper limits of $E^\beta_k$ lie between $\delta(t+\varepsilon)$ and $\delta(t-\varepsilon)$. Continuity proves the fixed-length limit.

Finally the reduction $\mathbb Z[\beta]\to\mathbb F_p$ is injective on the union of all readings of lengths at most $n$. Indeed any nonzero difference there has absolute norm at most

~~~math
                       (2n)^d e^{nH}=\exp(o(n))\lt p
~~~

eventually, by bounding its at most $2n$ signed terms at each embedding. Reduction to zero would force $p$ to divide that integral norm. In particular the first $n$ powers remain distinct since $\beta$ is nontorsion. For $k/(nH)\to t$ we have $k\le n$ eventually. All forced and unforced readings then lie in this same set, so $E_k=E^\beta_k$ exactly. This order of the argument avoids any reduction of unbounded Poisson counts. Testing fixed parameters on either side of $`t_*`$ and using monotonicity gives the limit for $R$.
