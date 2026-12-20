# A common space of dimension below the log count for tight masks

Suppose uniform growth fails and take the [selected inputs](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion). Write $x$ for the multiplier in the prime field of order $P$, $n$ for the bit length, $M$ for the log number of ordinary sums on $[0,n)$, and $h=M/n$. The [lifting bounds](a-single-alphabet-for-every-disjoint-placement-up-to-the-field-size.md#bounds-for-a-word-before-reduction) give a unit $\beta$ reducing to $x$, of degree $d$ and log measure $H$ with $H\sim h\to0$, $d\ln n=o(M)$. All signed returns lift since the log absolute norm of a nonzero reading is at most $nH+d\ln n=o(\ln P)$.

For $A\subseteq[0,n)$ and a uniform field frequency $\xi$ write

~~~math
  y_i=2\pi\xi x^i/P,\quad c_i=\cos y_i,\qquad
  W_A(t)=-\ln\mathbb E_\xi\exp\left(-t\sum_{i\in A}(1-c_i)\right).
~~~

The [critical bound on every mask](counting-and-covering-masks-with-small-subset-sums.md#equality-in-the-original-prime-under-failure-of-uniform-growth) gives $W_A(H)\ge H|A|-o(M)$ uniformly, since changing the parameter from $h$ to $H$ costs $o(M)$. Call a family of sets tight if for some fixed $\delta>0$ every member satisfies

~~~math
               W_A((1+\delta)H)\le H|A|+o(M)                          \tag{1}
~~~

with uniform error.

**Theorem.** For every tight family there is a common real space of dimension $o(M)$ spanned by discrete Fourier modes on $\mathbb Z/n\mathbb Z$ (taking real and imaginary parts), such that each indicator is within squared Euclidean distance $o(n)$ of the space. Consequently the family can be covered by $\exp(o(M))$ Hamming balls of radius $o(n)$.

There is also a shift estimate. Let $\Pi$ project in real $\ell^2(\mathbb N_0)$ onto the span of the real and imaginary parts of the sequences $`(z^k)_{k\ge0}`$ for the contracting conjugates $z$ of $\beta$. Put $`b_k=(\Pi e_0)_k`$. Uniformly in the family,

~~~math
 \boxed{\displaystyle
        \sum_{k\ge0}b_k^2\,|A\mathbin{\triangle}(A+k)|=o(M).}           \tag{2}
~~~

The shifts in (2) are ordinary integer shifts. In particular

~~~math
    \sup_{j\ge1}\ |b_j|^2 |A\mathbin{\triangle}(A+j)|=o(nH^2).           \tag{3}
~~~

For example, with a single real contracting conjugate this implies $|A\mathbin{\triangle}(A+j)|=o(n)$ uniformly through $j\le C/H$ for any fixed $C$. The general result does not assume that any particular coefficient is large.

## A prediction from the previous digits of a return

Use the [Blaschke projection identity](../2026-12-18/the-full-sparse-pressure-from-a-fourth-moment-of-the-contracting-modes.md#a-uniform-fourth-moment-for-weighted-projections). For the finite Blaschke product $B$ with zeros the contracting conjugates, normalized by $B(0)=e^{-H}$,

~~~math
  b(z)=\sum_{k\ge0} b_k z^k=1-e^{-H}B(z),\qquad
  a=b_0=\sum_{k\ge0}b_k^2=1-e^{-2H},\qquad
  |b_k|\le a .
~~~

For the last estimate, the projection space is invariant under the contractive left shift, and evaluation at zero there has norm $\sqrt a$. The triangular matrix $L$ on the sites of $A$ with entries $L_{ij}=b_{j-i}$ for $j\ge i$, zero otherwise, has operator norm at most two by Parseval and $|b(z)|\le2$ on the circle.

Fix a large constant $K$ and put $p=KH$. Since $W_A$ is increasing and concave, (1) and the lower bound at $H$ give $W_A(p)=H|A|+o_K(M)$ for every fixed $K>1+\delta$. At each site of $A$ independently take $X_i$ equal to zero with probability $1-p$ and each sign with probability $p/2$. Condition on the event $E$ that the reading vanishes. Its log cost is

~~~math
    D=-\ln\Pr(E)=-\ln\mathbb E_\xi\prod_{i\in A} F_i
             = H|A|+o_K(M),\qquad F_i=1-p(1-c_i).                    \tag{4}
~~~

Indeed the product and exponential weights differ by a factor $\exp(O(np^2))$. Let $\mu$ be the frequency distribution with density proportional to that product. By comparison of its entropy relative to uniform with the tilt at $H$,

~~~math
       D\ge W_A(H)+(p-H)\sum_{i\in A}\mathbb E_\mu(1-c_i),
       \qquad
       \sum_{i\in A}\mathbb E_\mu(1-c_i)=o_K(n).                      \tag{5}
~~~

Here the entropy identity uses $-\ln F_i\ge p(1-c_i)$.

Under $E$ the score

~~~math
                     T_i=p^{-1}\sum_{j\in A,\ j\ge i} b_{j-i}X_j
~~~

is determined by the digits before $i$. Indeed after lifting, at each contracting conjugate $z$ the sum $\sum_{j\ge i}X_j z^{j-i}$ is known from the preceding digits. The vector of coefficients $b$ is in the span defining $\Pi$. Applying the relative entropy chain rule to the conditioned law and testing the one-site law against its exponential tilt with parameter $T_i$ gives

~~~math
     D\ge\sum_{i\in A}\mathbb E\left[X_iT_i-p(\cosh T_i-1)\mid E\right].
                                                                         \tag{6}
~~~

We used $\ln(1+p(\cosh t-1))\le p(\cosh t-1)$.

## The gain for a missing site

The [conditional covariance identity](the-projection-bound-for-conditional-intersections.md#a-finite-identity-for-the-covariance) gives, with $r_i=(1-c_i)/F_i$ and $u_i=\sin(y_i)/F_i$,

~~~math
 p^{-1}\mathbb E[XX^{\mathsf T}\mid E]
    =\mathrm{diag}_i\,\mathbb E_\mu[1-(1-3p)r_i-p(1-2p)r_i^2]
                              -p\mathbb E_\mu uu^{\mathsf T}.
~~~

This follows by inserting one factor $\mathrm i p\sin y_i$ for $X_i$ or $p c_i$ for its square in Fourier inversion. Since $F_i\ge1/2$ eventually, (5) bounds the sum of the diagonal errors and the mean of $`\|u\|^2`$ by $o_K(n)$. Taking the trace against $L$, whose diagonal is $a$ and whose norm is at most two, yields

~~~math
                 \sum_i\mathbb E[X_iT_i\mid E]
                         =a|A|+o_K(M).                               \tag{7}
~~~

For the second term of (6), the [conditional exponential moment bound](the-projection-bound-for-conditional-intersections.md#a-lattice-of-approximate-constraints) gives, for any real vector $v$,

~~~math
 \mathbb E[e^{v\cdot X}\mid E]\le
               \prod_{j\in A}\left(1+\frac p{1-p}(\cosh v_j-1)\right).
~~~

Indeed $|1-p+p\cos(y-\mathrm i v)|\le1-p+p\cos y+p(\cosh v-1)$ for $p\le1/2$ by squaring. Expand the resulting product in the added constants. Omitting a site raises the return probability by at most a factor $1/(1-p)$, by forcing that digit to be zero.

Use either sign of row $i$ of $L/p$ as $v$. Its entries have modulus at most $a/p\le2/K$. Write $s_i=\sum_{j\in A,\ j\ge i}b_{j-i}^2\le a$. The log moment is at most $(1+O(p+K^{-2}))s_i/(2p)=O(1/K)$, so

~~~math
          p\mathbb E[\cosh T_i-1\mid E]
                \le \left(\tfrac12+O(p+1/K)\right)s_i
~~~

with absolute implied constants. Combining this with (4), (6), (7) and $a=2H+O(H^2)$ gives

~~~math
       \sum_{i\in A}\sum_{k\ge0:\ i+k\notin A}b_k^2
                 = a|A|-\sum_i s_i \le O(M/K)+o_K(M).
~~~

Send $K$ to infinity after the input limit. The inner missing-site counts, summed over $i$ at each $k$, equal $|A\mathbin{\triangle}(A+k)|/2$. This proves (2).

## Individual shifts

On the circle $|b|^2=2\Re b-a$, so $\sum_{k\ge0}b_{k+j}b_k=b_j$ for $j\ge1$. Let $f$ be the zero-extended indicator of $A$ on $\mathbb Z$ and $T$ the shift. By the triangle inequality and Cauchy–Schwarz,

~~~math
 \begin{aligned}
  |b_j|\|T^jf-f\|_2
   &\le\sum_{k\ge0}|b_{k+j}b_k|
                   \big(\|T^{k+j}f-f\|_2+\|T^kf-f\|_2\big)
   \\ &\le 2\sqrt a\left(\sum_{k\ge0}b_k^2\|T^kf-f\|_2^2\right)^{1/2}.
 \end{aligned}
~~~

This proves (3). With just one real contracting conjugate $z$ the projection gives $b_j=az^j$ with $|z|=e^{-H}$, proving the stated range.

## Counting the Fourier modes

Let $\nu(k)=b_k^2/a$ for $k\ge0$. This probability law has maximum atom at most $a$ and

~~~math
            \sum_k k\nu(k)=\frac{e^{-2H}\deg B}{a}
                        \le\frac{d}{a}=o(n).
~~~

Indeed the sum of $k$ times the squared Taylor coefficient of $B$ is its winding number, by integrating $\overline B(z)zB'(z)$ over the unit circle with probability measure. Condition $\nu$ on a segment $[0,L]$ of length $o(n)$ containing $1-o(1)$ of its mass by Markov's inequality, and call the resulting law $\nu_0$. Its maximum atom is at most $2a$ eventually. Passing to the cycle $\mathbb Z/n\mathbb Z$ only decreases each shift discrepancy, since every intersection in the integer interval is retained. Thus (2) implies

~~~math
    \sum_k\nu_0(k)\|T^k f-f\|_2^2=o(n)
~~~

on the cycle. With $\widehat\nu_0(r)=\sum_k\nu_0(k)e^{2\pi i kr/n}$, Parseval puts all but $o(n)$ of the squared norm of each indicator in the same modes

~~~math
            \mathcal S=\{r:\Re\widehat\nu_0(r)\ge1-\eta_n\}
~~~

for a sufficiently slowly decreasing $\eta_n\to0$.

We show $|\mathcal S|=o(nH)$. For each fixed positive integer $l$, the convolution of $l$ copies of $\nu_0$ has no wrap around for large $n$ and

~~~math
                 \|\nu_0^{*l}\|_\infty\ll H/\sqrt l                  \tag{8}
~~~

with absolute constant. Here are details on the integer line. Put $m=\lfloor1/(2a)\rfloor$, so every atom is at most $1/m$. Any finite probability vector with this cap is a mixture of uniform laws on $m$-element subsets. Indeed two entries strictly inside the allowed interval can be perturbed oppositely, so every vertex of the capped simplex has all entries at endpoints. It suffices to take $l$ possibly different such uniform laws. Order each set increasingly. All tuples giving a prescribed sum form an antichain in the coordinate order on $`\{0,\ldots,m-1\}^l`$.

Its size is bounded by the central rank size. To see this, partition the grid into saturated chains with endpoint ranks summing to $l(m-1)$. In dimension one take the whole chain. Multiplying a chain by a new coordinate gives a rectangle. Peel off the bottom row and then the right column above it as one chain, repeating on the remaining rectangle. Each peel keeps the same sum of endpoint ranks. The construction follows by induction, and each chain passes through the lower central rank.

Divided by $m^l$ the central rank size is at most

~~~math
       \int_{-1/2}^{1/2}
               \left|\frac{\sin(\pi m t)}{m\sin(\pi t)}\right|^l dt
                 \ll\frac1{m\sqrt l}\qquad(l\ge2).
~~~

For $|t|\le1/m$ the modulus is at most $\exp(-c m^2 t^2)$ for large $m$. Indeed one minus its square is $\mathbb E[1-\cos(2\pi t(X-Y))]$ for independent uniform indices, and $m/4\le|X-Y|\le m/2$ has probability bounded below. Outside use $(2m|t|)^{-1}$. This proves (8), with $l=1$ immediate.

Parseval now gives

~~~math
      |\mathcal S|(1-\eta_n)^{2l}
       \le\sum_{r\bmod n}|\widehat\nu_0(r)|^{2l}
       =n\|\nu_0^{*l}\|_2^2\ll nH/\sqrt l .
~~~

Send $l\to\infty$ after the input limit. The modes form a conjugation-invariant set, giving the claimed real dimension. Within the space the ball of radius $\sqrt n$ has a net of mesh $\epsilon\sqrt n$ and size at most $(1+2/\epsilon)^{|\mathcal S|}$ by packing disjoint balls. Choose $\epsilon\to0$ slowly enough to keep this size $\exp(o(M))$. Thresholding the net points at $1/2$ gives the Hamming cover since each erroneous bit costs at least $1/4$ of squared distance.

## The active sets under collision weights

In the [growing-order experiment](individual-coefficients-and-ratios-at-growing-collision-orders.md#all-orders-proportional-to-the-size-divided-by-m) let $k/M\to\infty$, $k/n\to\theta\in[0,1)$ and $rM/k\to t>0$. Draw a $k$-subset $J$ with probability proportional to $C(J)^r$, where $C$ is the fair binary collision probability. Let $v$ be the limiting value of $-\ln C(J)/M$ in that experiment. Define

~~~math
       A=J\cup\{i\notin J:C(J\cup\{i\})/C(J)\ge3/4\}.
~~~

Then with probability tending to one $|A|=vn+o(n)$ and $A$ belongs to a tight family, so all conclusions above apply even when $\theta=0$.

Indeed take $\mu_J$ with density proportional to $\prod_{i\in J}(1+c_i)/2$ and put $m_i=\mathbb E_{\mu_J}c_i$. The [insertion result and its proof](individual-coefficients-and-ratios-at-growing-collision-orders.md#how-much-one-more-bit-costs) give the size assertion, $\sum_{i\in A}(1-m_i)=o(n)$ and $-\ln C(J)=vM+o(M)$ in probability. For the used sites one can also use $\sum_{i\in J}(1-m_i)/2\le-\ln C(J)$ directly from the entropy identity. The relative entropy of $\mu_J$ against uniform is at most $-\ln C(J)$. Thus for any fixed $\delta>0$ comparison with the tilt on $A$ gives

~~~math
 W_A((1+\delta)H)\le -\ln C(J)+(1+\delta)H\sum_{i\in A}(1-m_i)
                          \le H|A|+o(M)
~~~

in probability. A deterministic error tolerance tending to zero sufficiently slowly gives the family in (1).

The theorem restricts the possible shapes of the active regions. It leaves open whether these regions can occur for arbitrarily small log measure.

## The active sets at every fixed real order above one

We can also prove tightness for a mask of size comparable to $M$. Here the entropy of the tilted frequency alone gives too large an upper bound. We use the entropy of the **ordered list of sites** to recover the missing term.

Use the [fixed-order experiment](higher-collision-moments-on-one-random-mask.md#real-moments-and-a-local-consequence). The bias of the binary digits is a fixed $\tau\in(0,1)$. Put $q=2\tau(1-\tau)$, $a_0=1-q$, fix a real $r>1$, and write

~~~math
       A_0=a_0^r,\qquad D_0=1-A_0,\quad
       u=\min(1,\max(0,\lambda/r-A_0/D_0)),\qquad
       L=A_0+D_0u,\quad y=u/L .
~~~

Take $k/M\to\lambda>0$ and weight the uniform $k$-subset $J$ by $C(J)^r$, using the collision probability at this bias. Define $m_i(J)$ by weighting the frequency with $\prod_{j\in J}(a_0+q c_j)$ and averaging $c_i$, and put $`A(J)=\{i:m_i(J)\ge1/2\}`$. Adding or deleting the used sites from this definition changes $o(n)$ entries.

**Claim.** With probability tending to one $|A(J)|=un+o(n)$ and $A(J)$ belongs to a tight family. In fact there is a deterministic $\ell=o(k)$ such that observing just the first $\ell$ sites in a random ordering of $J$ predicts $A(J)$ to within $o(n)$ errors in probability.

By [polarization and the moment formula (1)–(2)](higher-collision-moments-on-one-random-mask.md#real-moments-and-a-local-consequence) the size assertion holds, with $m_i(J)$ concentrating at zero and one. The endpoints $u=0,1$ follow immediately by comparison with the empty or full interval. Indeed changing $o(n)$ sites costs $o(M)$ at fixed multiples of $H$, and the full interval has cost at most $M$ by comparison with the fair collision probability for small parameter. Assume $0<u<1$. Then

~~~math
  L=\lambda D_0/r,\qquad
  -M^{-1}\ln C(J)\ \longrightarrow\ s=u+\lambda(1-y)\ln(1/a_0)
~~~

in probability and mean, since $C(J)\ge a_0^k$.

### Predicting the active region from a short prefix

Order the sites uniformly as $I_1,\ldots,I_k$. Write $\mathbb P$ for this tilted law and $U$ for independent uniform sampling with replacement. Their relative entropy satisfies

~~~math
 \frac1k D(\mathbb P\Vert U)
      \longrightarrow \kappa
       =\frac{ru-\lambda\ln L-rs}{\lambda}
       =-\ln L+(1-y)\ln A_0 .                                       \tag{9}
~~~

Indeed the cost of requiring distinct sites is $O(k^2/n)=o(k)$ and the rest follows from the log normalizer and the mean above.

Given all sites except $I_j$, with remaining set $J'$, the conditional probabilities of $I_j$ are proportional on the unused sites to

~~~math
                (a_0+q m_i(J'))^r.
~~~

The marginal law of $J'$ has bounded density relative to the tilted law at size $k-1$, since the mean insertion weight is between $A_0$ and one. Thus polarization applies there too. Also $|A(J')\mathbin{\triangle} A(J)|=o(n)$ in probability. Indeed if $m_i(J')$ approaches one then restoring a factor of size at most one and mean at least $a_0$ increases $1-m_i$ by a factor at most $1/a_0$. All but $o(n)$ sites of $A(J')$ are therefore retained, and both sets have size $un+o(n)$.

Consequently the full conditional probability vector is within $o(1)$ in expected $\ell^1$ distance of the vector having entries $1/(nL)$ on $A(J)$ and $A_0/(nL)$ elsewhere. Its mean relative entropy to uniform tends to $\kappa$, by boundedness of the densities relative to uniform and continuity of $x\ln x$ at zero. The limiting mass in the first region is $y$.

The difference between this mean conditional relative entropy and that given just the preceding $j-1$ sites is the mean relative entropy of the full conditional vector to the prefix conditional vector, by the chain rule. These nonnegative differences sum to $o(k)$ by (9). Hence for some deterministic $\ell=o(k)$ the difference at $j=\ell+1$ tends to zero. For example, average over a first fraction of the sites tending sufficiently slowly to zero. Pinsker's inequality shows that

~~~math
                 p_i=\mathbb P(I_{\ell+1}=i\mid I_1,\ldots,I_\ell)
~~~

is also within $o(1)$ of the displayed two-level vector in expected $\ell^1$ distance. Take $`B=\{i:np_i>(1+A_0)/(2L)\}`$. This proves the prediction assertion, and $|B|/n\to u$, $\sum_{i\in B}p_i\to y$ in probability and mean. By conditional exchangeability the expected number of subsequent sites in $B$ is $\lambda y M+o(M)$.

### Paying for the remaining sites

Given the prefix, form a reference law $Q_B$ on ordered lists. Give each index independent Poisson multiplicity of mean $h g_i$ and order all occurrences uniformly, with

~~~math
     g_i=
       \begin{cases}
          s_1=r/D_0 & i\in B,
          \\ s_0=r a_0^{r-1}/D_0 & i\notin B .
       \end{cases}
~~~

Let $N=k-\ell$ and $\mathbb P_{\rm tail}$ denote the conditional law of the remaining list. Its mean relative entropy to the independent uniform law of length $N$ is at most $k\kappa+o(k)$ by (9). The probability under $Q_B$ of an ordered list $(j_1,\ldots,j_N)$ is $e^{-h\sum g_i} h^N\prod g_{j_l}/N!$. Therefore Stirling's formula and the two mean counts give

~~~math
 \begin{aligned}
 \frac1M\mathbb E D(\mathbb P_{\rm tail}\Vert Q_B)
     &\le \lambda\kappa+us_1+(1-u)s_0-\lambda+\lambda\ln\lambda
          -\lambda y\ln s_1-\lambda(1-y)\ln s_0+o(1)
     \\ &= \lambda(1-y)(1/a_0-1+\ln a_0)+o(1).
 \end{aligned}                                                       \tag{10}
~~~

Indeed $s_1=\lambda/L$, $s_0=s_1 A_0/a_0$.

Take the collision probability $C_{\rm tail}$ of the list, using independent bits at each occurrence. Its expectation under $Q_B$ is

~~~math
             \exp(-W_{\rm mix})=
     \mathbb E_\xi\exp\left(-h\sum_i q g_i(1-c_i)\right)
~~~

by the Poisson generating function. Comparing the reference law tilted by $C_{\rm tail}$ to $\mathbb P_{\rm tail}$ and using $C_{\rm tail}\ge C(J)$ on the actual lists yields

~~~math
 \begin{aligned}
   \mathbb E W_{\rm mix}
    &\le \mathbb E D(\mathbb P_{\rm tail}\Vert Q_B)
                                   +\mathbb E[-\ln C_{\rm tail}]
    \\ &\le M\big(u+\lambda(1-y)(1/a_0-1)\big)+o(M)
       =M\big(u+(1-u)t_0\big)+o(M),
 \end{aligned}                                                       \tag{11}
~~~

where $t_0=q s_0$ and $t_1=q s_1$. Strict convexity of $z^r$ gives $t_0<1<t_1$ by comparing its derivatives at $a_0,1$ with its secant slope. By concavity of the negative log integral in the vector of couplings,

~~~math
      W_{\rm mix}\ge t_0 W_{[0,n)}(h)
               +(1-t_0) W_B\left(\frac{t_1-t_0}{1-t_0}h\right).
~~~

Since the first cost is at least $M-o(M)$, (11) gives an upper bound $uM+o(M)$ in mean for the second cost. Its deterministic lower bound is $h|B|-o(M)$ and $\mathbb E|B|=un+o(n)$. Markov's inequality on the gap after adding the uniform error proves tightness in probability for $B$, and then for $A(J)$ by the prediction assertion and $h\sim H$. This proves the claim.

Thus even at fixed real order above one, the active regions admit a common cover of size $\exp(o(M))$ at $o(n)$ Hamming error. Such an error can still exceed the whole size of a mask on the scale $k\asymp M$. The cover alone does not determine the uniform-mask collision rate at that scale.

### A fixed family detecting the atypical masks

For $0<u<1$, there exists a deterministic family $\mathcal U$ of $\exp(o(M))$ sets of sizes $un+o(n)$, with the following properties. Under the tilted law there is a choice $V\in\mathcal U$ based just on the short prefix, satisfying in probability

~~~math
     |A(J)\mathbin{\triangle}V|=o(n),\qquad
                         |J\cap V|/k\longrightarrow y .              \tag{12}
~~~

The second conclusion is significant because $k=o(n)$ and $y>u$. Under the uniform $k$-subset law, for every fixed $u<z<y$,

~~~math
 \begin{aligned}
 -\frac1k\ln\Pr\{\max_{V\in\mathcal U}|J\cap V|\ge zk\}
    &\longrightarrow z\ln(z/u)+(1-z)\ln((1-z)/(1-u)).
 \end{aligned}                                                       \tag{13}
~~~

As $z\uparrow y$ this gives exactly the cost $\kappa$ in (9).

Indeed cover the high-probability tight family of predicted sets $B$ by the Hamming balls above, retaining one representative of the family in each occupied ball. Use these representatives for $\mathcal U$ and let $V$ be a nearest one to $B$. The first assertion of (12) follows by the triangle inequality. On positions in $V$ put weight one and elsewhere $A_0$, and normalize to a probability vector $\pi_V$. We claim

~~~math
             \mathbb E D(\mathbb P_{\rm tail}\Vert\pi_V^{\otimes N})
                                      =o(M).
~~~

In fact under the conditional reference law with $V$ fixed by the prefix, the log density of a tail relative to the independent uniform law is

~~~math
    (N-\#\text{ tail entries in }V)\ln A_0
                  -N\ln(A_0+D_0|V|/n).
~~~

Its expectation under the actual law is $k\kappa+o(k)$. To see this, the conditional probability of the next entry falling in $V$ tends to $y$ in mean since $\sum_{i\in B}p_i\to y$ and $\max_i p_i\le1/(A_0(n-k))$ by averaging the full conditional probabilities. Use conditional exchangeability again. Subtract this expected log density from the mean relative entropy to independent uniform sampling, bounded by $k\kappa+o(k)$ as above. This proves the claim.

Under the reference law the count in $V$ is binomial of parameter $y+o(1)$ uniformly. Each fixed deviation of its frequency from $y$ has probability at most $e^{-c k}$ for some $c>0$. Applying the relative entropy bound to the event and its complement shows that the actual probability is $o(1)$. Since $\ell=o(k)$ this proves (12). Finally under the uniform law the hypergeometric probabilities for each set agree with the corresponding binomial ones up to factors $\exp(O(k^2/n))=\exp(o(k))$ by the falling factorial formula. Stirling's formula and a union bound over the family give (13), with any one representative giving the matching lower probability.
