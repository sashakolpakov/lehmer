# Avoiding half-turns in a short hyperbolic character

## The product and its consequences

Let $\theta$ be a nontorsion algebraic unit with no conjugate on the unit circle. Write $P$ for its minimal polynomial, $d$ for its degree and $H=\ln M(P)$ for its log Mahler measure. Assume

~~~math
   0\lt H\le (\ln2)/68,\qquad
   m=\left\lceil\frac{200d}{H}\ln\frac{2d}{H}\right\rceil .
~~~

An additive character $\psi$ of $O=\mathbb Z[\theta]$ gives an orbit $\psi(\theta^i)=\exp(2\pi\mathrm i v_i)$ for $i\in\mathbb Z$, since $\theta$ is a unit. Write $`\|x\|`$ for distance to the nearest integer and $\delta(x)$ for distance to $\frac12+\mathbb Z$.

**Theorem.** There is such a character and an interval $I$ of $5m$ consecutive integers containing zero with

~~~math
 \boxed{\begin{aligned}
       \|v_0\|&\ge 1/16,\qquad \inf_{i\in\mathbb Z}\delta(v_i)\ge m^{-2},
       \\ \sum_{i\in\mathbb Z}-\ln\cos^2(\pi v_i)&\le101m,\qquad
       \sum_{i\notin I}-\ln\cos^2(\pi v_i)\le1 .
 \end{aligned}}                                                       \tag{1}
~~~

In particular the orbit tends to one at both ends and its full squared cosine product is at least $e^{-101m}$. The [earlier Laurent construction](../2026-12-12/how-the-deficit-in-ordinary-collision-growth-forces-bulk-fourier-energy.md#strict-deficit-at-a-fixed-unit-with-no-neutral-conjugate) gives positivity at a fixed hyperbolic unit. Here we control the logarithm of the product by smoothing a character from the [lattice of two tails](../2026-12-20/a-width-independent-drop-from-a-hyperbolic-character-orbit.md#a-lattice-of-two-tails) with an integer linear combination of its translates. The [degree estimate (2)](a-radial-saving-in-the-powered-discriminant-bound.md#a-radial-saving-in-the-powered-discriminant-bound) gives $1/H\ll\ln^3(2d)$, so $m\ll d\ln(2d)/H$.

For a word of length $N$ with independent fair bits let

~~~math
      Y_N=\sum_{i=0}^{N-1}B_i\theta^i,\qquad
      a_{N,i}=\mathbb E\big[\mathbb E(2B_i-1\mid Y_N)^2\big],\qquad
      h=\lim_{N\to\infty}\frac{\mathsf H(Y_N)}N .
~~~

The entropy rate exists by subadditivity. We prove the uniform bounds

~~~math
 \boxed{\displaystyle
      a_{N,i}\ge e^{-102m}\quad(0\le i\lt N),\qquad H-h\ge e^{-102m}.}   \tag{2}
~~~

The first estimate uses the same character at every site, translated to that site. For the second, we add independent copies of just one bit in each interval of $5m$ sites. In the [recursive observations](what-repeated-noisy-observations-can-recover-from-a-slow-word.md#one-word-and-the-auxiliary-observations), the direct copies alone suffice to recover a fixed fraction of the information about $Y_N$ by depth $\exp(O(d\ln(2d)/H))$ at every length. The degree dependence and the exclusion of neutral conjugates remain limitations.

## Starting with two small tails

We give the lattice argument with the parameters needed here. The polynomial $P$ is reciprocal by the [small-measure reciprocal criterion](../2026-12-19/asymmetric-widths-for-a-signed-ratio.md#the-entire-original-prime-width). To see this directly, write $P^\ast$ for its reversal. After normalizing the constant coefficient to one, $P/P^\ast$ is the ratio of two finite Blaschke products with constant coefficients $e^{-H}$. Indeed its interior zeros are the contracting roots of $P$ and its interior poles are the reciprocals of the expanding roots, before cancellation. Pair each zero or pole with its reflection in the circle, using the unit norm and real coefficients. Both products have squared boundary norm one. If the ratio is nonconstant, the first nonconstant Taylor coefficient has absolute value at least one by integrality. At that index the difference of the two Blaschke coefficients has modulus at least $e^{-H}$, contradicting the Parseval bound $2\sqrt{1-e^{-2H}}\lt e^{-H}$.

Let $U,V$ be the roots of $P$ outside and inside the circle, respectively. They have size $d/2$ and inversion exchanges them. Put $A=\prod_{z\in U,w\in V}|z-w|$. The Vandermonde determinants on the whole root set and the two parts satisfy $|\Delta|=A|\Delta_U\Delta_V|$. Since $|\Delta|^2$ is a positive integer, Hadamard's inequality gives

~~~math
    A^{-1}\le |\Delta_U\Delta_V|
        \le (d/2)^{d/2} e^{(d/2-1)H},\qquad A^{-4/d}\le d^2.
~~~

For $\beta$ in the trace dual $`\{\beta\in\mathbb Q(\theta):\mathop{\mathrm{Tr}}(\beta O)\subseteq\mathbb Z\}`$ write $\beta_z$ for the embedding taking $\theta$ to $z$, applied to $\beta$. Use the real square-summable list

~~~math
       \left(\sum_{z\in U}\beta_z z^i\right)_{i<-m}
             \ \oplus
       \ \left(\sum_{w\in V}\beta_w w^i\right)_{i\ge0}.
~~~

Its lattice has rank $d$ and covolume $e^{-mH}A^{-2}$ in its span, as in [the two-tail determinant (3)](../2026-12-20/a-width-independent-drop-from-a-hyperbolic-character-orbit.md#a-lattice-of-two-tails). Indeed the embedding matrix of the basis dual to $1,\theta,\ldots,\theta^{d-1}$ has absolute determinant $1/|\Delta|$ by the trace pairing. At $m=0$ the column Gram matrices of the two lists of powers have entries $(z\overline{z'}-1)^{-1}$ and $(1-w\overline{w'})^{-1}$. The Cauchy determinant formula gives their determinants as

~~~math
      \frac{|\Delta_U|^2}{e^{dH/2}A},\qquad
      \frac{|\Delta_V|^2}{e^{-dH/2}A}.
~~~

The denominators follow by factoring out the second variable and using inversion. Shortening the first tail by $m$ multiplies its column volume by $e^{-mH}$. The square root of the product of the determinants times the embedding determinant gives the asserted covolume. The Hermitian calculation computes real volume on the trace-dual basis since the resulting lists are real.

Minkowski's theorem on a cube in orthonormal coordinates gives a nonzero $\beta$ whose list has squared norm at most

~~~math
                 dA^{-4/d}e^{-2mH/d}\le m^{-100}.
~~~

In fact $R=2d/H>300$, $m=\lceil100R\ln R\rceil\le R^3$ and the left side is at most $d^3 R^{-400}$. For $a\in O$, with embeddings $a_z$, define

~~~math
       \chi(a)=\exp\left(2\pi\mathrm i\sum_{z\in U}\beta_z a_z\right).
~~~

The sum is real by complex conjugation. Let $u_i\in[-1/2,1/2)$ be the centered turns of $\chi(\theta^i)$. The trace of $\beta\theta^i$ is an integer, so on the right tail we may use the negative of the second list before centering. It follows that

~~~math
         \left(\sum_{i\notin[-m,0)}u_i^2\right)^{1/2}\le m^{-50}.    \tag{3}
~~~

This orbit is nonzero. Otherwise the uncentered negative tail would be integral and eventually zero, forcing all $\beta_z$ for $z\in U$ to vanish by Vandermonde independence.

## Finding a coefficient at an intermediate scale

Use $L=\lceil16d\ln(2d)\rceil\le m$. There is a nonzero polynomial $F$ of degree below $L$ with coefficients in $`\{-1,0,1\}`$ vanishing at $\theta$. Indeed the [embedding count](an-exact-abel-extremum-and-its-sharp-cutoff-for-paired-prime-strides.md#a-simultaneous-lift-at-every-prime) bounds the log number of readings at length $L$ by $LH+d\ln(5L)\lt L\ln2$, since $\ln(5L)\le8\ln(2d)$. Subtract two words with the same reading and remove initial zero coefficients. Thus the constant and leading coefficients of $F$ have modulus one.

For the forward shift $S$ the sequence $F(S)u$ is integral by the character relation. It cannot vanish identically, since $u\ne0$ is square-summable and the Fourier multiplier of $F(S)$ is nonzero almost everywhere. Consequently $|u_{i_0}|\ge1/L$ for some $i_0\in[-m,0)$, using (3).

Put $J=4m$ and $\tau=m^{-3}$. For each $i$ consider the coefficients $u_{i-s}$ for $0\le s\lt J$. We claim that

~~~math
  \max_{0\le s\lt J}|u_{i-s}|\ge\tau
      \quad\Longrightarrow\quad
          \tau/L\le |u_{i-s}|<\tau\quad\text{for some }0\le s\lt J.       \tag{4}
~~~

At least one end of this interval of $J$ indices contains $L$ consecutive sites outside $[-m,0)$, since that central interval has length $m$. Start at such an end and scan to the first coefficient of modulus at least $\tau$. Apply the recurrence on that site and the preceding $\deg F$ sites in the scan. We can scan either way because both end coefficients of $F$ are units. The new centered value is congruent modulo one to a signed sum of earlier values. Its modulus is at most the sum of their moduli, proving (4).

## Integer smoothing and the singularity at a half-turn

Let $G_0,\ldots,G_{J-1}$ be independent centered real Gaussians of standard deviation $m^6$. Round them to nearest integers $w_s$ and form the real sums

~~~math
          V_i=\sum_{s=0}^{J-1}w_s u_{i-s}.
~~~

Their phases are the orbit of the character $a\mapsto\prod_s\chi(\theta^{-s}a)^{w_s}$. The integer rounding is important for this assertion.

For $0<\eta\le1/8$ we claim

~~~math
               \Pr(\delta(V_i)\le\eta)\le6(\eta+2m^{-2}).            \tag{5}
~~~

We use two elementary density bounds for a centered Gaussian of standard deviation $\sigma>0$ reduced modulo one. Write $\varphi_\sigma$ for its real density. At any point in $[1/4,3/4]$ the wrapped density is at most

~~~math
       2\sum_{h\ge0}\varphi_\sigma(h+1/4)
                 \le 2\varphi_\sigma(1/4)+1
                 \le \frac8{\sqrt{2\pi\mathrm e}}+1<3.
~~~

For $\sigma\ge1$ the same argument starting at zero bounds the density on the whole circle by $2\varphi_\sigma(0)+1<2$.

If every coefficient in the window has modulus below $\tau$, then $V_i$ differs from the centered Gaussian $\sum_s G_s u_{i-s}$ by at most $J\tau/2=2m^{-2}$. The first density bound proves (5), and the zero-variance case is immediate. Otherwise choose the coefficient in (4) and condition on all other weights. Before rounding this single Gaussian its contribution has standard deviation at least $m^6\tau/L\ge1$. Rounding moves the sum by at most $\tau/2$, so the probability of landing within $\eta$ of **any** prescribed turn is at most $4(\eta+\tau/2)$. This proves (5) in the second case. It also gives

~~~math
                       \Pr(\|V_{i_0}\|\le1/16)<1/3,                  \tag{6}
~~~

because that window contains $u_{i_0}$ itself.

Write $I_0=[-m,J)\cap\mathbb Z$ and truncate the loss at $4\ln m$,

~~~math
                Z_i=\min\{-\ln\cos^2(\pi V_i),\,4\ln m\}.
~~~

The inequality $|\cos(\pi x)|=\sin(\pi\delta(x))\ge2\delta(x)$ shows that for $t\ge2\ln4$, the event $Z_i>t$ implies $\delta(V_i)\lt e^{-t/2}/2\le1/8$. Integrating (5) gives

~~~math
           \mathbb E Z_i\le2\ln4+6e^{-\ln4}
                               +48m^{-2}\ln m<5 .
~~~

There is a simultaneous choice of the weights with all four properties

~~~math
  \sum_{i\in I_0}Z_i\le100m,\qquad
  \min_{i\in I_0}\delta(V_i)>m^{-2},\qquad
  \|V_{i_0}\|>1/16,\qquad
  \max_s|w_s|\le2m^7 .
~~~

The four failure probabilities are at most $1/4$, $90/m$, $1/3$ and $4/m$, respectively, by Markov's inequality, (5), (6), and Chebyshev's inequality for the $G_s$. Their sum is below one. For this choice the truncation is inactive on $I_0$. Outside $I_0$ all the shifted indices are in the tails of (3). Hence

~~~math
        \left(\sum_{i\notin I_0} V_i^2\right)^{1/2}
                         \le \sum_s |w_s|m^{-50}\le8m^{-42}.
~~~

There $|V_i|<1/4$ and $-\ln\cos^2(\pi V_i)\le2\pi^2 V_i^2$, so the total remaining loss is at most one. Translate to $v_i=V_{i+i_0}$ and $I=I_0-i_0$ by precomposing the character with multiplication by $\theta^{i_0}$. This proves (1).

## One bit at any position and a Shannon entropy deficit

For $0\le i\lt N$ use $\psi_i(a)=\psi(\theta^{-i}a)$. Independence gives

~~~math
 \begin{aligned}
  a_{N,i}
    &\ge\left|\mathbb E\left[(2B_i-1)\psi_i(Y_N)\right]\right|^2
    \\ &=\sin^2(\pi v_0)\prod_{\substack{0\le j\lt N\\j\ne i}}
                            \cos^2(\pi v_{j-i})
      \ge e^{-101m}/64 .
 \end{aligned}                                                       \tag{7}
~~~

The first inequality is conditional expectation followed by Cauchy–Schwarz. The last uses $`\sin(\pi\|v_0\|)\ge2\|v_0\|`$ and (1).

To get the second bound of (2), let $S$ be the multiples of $5m$ in $[0,N)$ and add fresh independent fair bits $D_i$ on those sites. Put $Z=Y_N+\sum_{i\in S}D_i\theta^i$. The analogue of (7) for an extra bit gives

~~~math
   \mathbb E\big[\mathbb E(2D_i-1\mid Z)^2\big]
       \ge\sin^2(\pi v_0)\prod_{0\le j\lt N}\cos^2(\pi v_{j-i})
                     \prod_{j\in S\setminus\{i\}}\cos^2(\pi v_{j-i})
       \ge e^{-101m-1}/64 .
~~~

Indeed the first product is bounded below by the full product in (1), and all indices in the second are outside $I$ by spacing. For a fair bit the mutual information is at least half the expected squared posterior sign mean. Indeed its integrand at posterior sign mean $x$ is $((1+x)\ln(1+x)+(1-x)\ln(1-x))/2$, with value and derivative zero at zero and second derivative $1/(1-x^2)\ge1$. Since the extra bits are independent, conditional subadditivity gives

~~~math
 \mathsf H(Z)-\mathsf H(Y_N)
   =\mathsf I\big(Z;(D_i)_{i\in S}\big)
   \ge\sum_{i\in S}\mathsf I(Z;D_i)
   \ge |S|e^{-101m-1}/128 .
~~~

On the other hand $\mathsf H(Z)\le NH+d\ln(10N)$ by packing in the embeddings with digits at most two. Indeed each coordinate at a conjugate $z$ has modulus at most $2N\max(1,|z|^N)$ and distinct values must differ by at least one in some embedding, by the integral norm. Covering real and imaginary coordinates by intervals of length $1/2$ gives the bound. Divide by $N$ and pass to the limit. This gives $H-h\ge e^{-101m-1}/(640m)\ge e^{-102m}$, proving (2). The [pressure bound for bilateral characters](../2026-12-20/a-shannon-entropy-bound-for-bilateral-characters.md#the-small-positive-pressure-and-the-fair-bit) also gives a deficit from the full product as $H\to0$.

## Reconstruction on the prime cycle

Suppose $y$ is a reduction of $\theta$ in $\mathbb F_p$ preserving the labeled partition of length $N$ binary words. A sufficient condition is $d\ln N+NH<\ln p$, since this bounds the log absolute norm of any nonzero signed difference, and one vanishing modulo $p$ would have norm divisible by $p$. The posterior means in (7) then transfer exactly. In particular this covers the hyperbolic lifts at full length in the [central binomial equality case](what-repeated-noisy-observations-can-recover-from-a-slow-word.md#at-equality-in-the-central-binomial-bound).

Use the observations $W_r$ of that note. For each bit they include $r$ independent fresh sums conditional on the shared bit. For one fresh sum let $P_0,P_1$ be its conditional laws and $M$ its posterior sign mean. Its affinity satisfies

~~~math
      \sum_z\sqrt{P_0(z)P_1(z)}
              =\mathbb E\sqrt{1-M^2}\le1-a_{N,i}/2 .
~~~

Affinities multiply for independent copies. The binary entropy of a sign of mean $x$ is at most $(\ln2)\sqrt{1-x^2}$. Indeed for $0\lt x<1$ the derivative of the difference between this bound and the entropy has the sign of $s/\sinh s-\ln2$ with $s=\mathop{\mathrm{arctanh}}x$. The sign changes once from positive to negative and the difference vanishes at both endpoints. By symmetry the bound holds on $[-1,1]$. Applying it to the posterior and summing over sites gives

~~~math
           \mathsf H(Y_N\mid W_r)
              \le N\ln2\,\exp\left(-r e^{-102m}/2\right).            \tag{8}
~~~

Here $Y_N$ can be read either at $\theta$ or at $y$. The [Gaussian lower estimate (12)](what-repeated-noisy-observations-can-recover-from-a-slow-word.md#entropy-after-independently-revealing-bits) gives $\mathsf H(Y_N)\ge NH/2$. For any $0<\epsilon<1$, a depth

~~~math
                 r\ge 2 e^{102m}\ln\frac{2\ln2}{\epsilon H}
~~~

therefore suffices to leave at most a fraction $\epsilon$ of the entropy unknown. This is independent of the word length. It does not match the [exponential delay (11)](what-repeated-noisy-observations-can-recover-from-a-slow-word.md#an-exponential-delay-for-the-recursive-observations) uniformly in the degree. With a neutral conjugate the two-tail construction fails, and the [bilateral recurrence argument](../2026-12-20/a-shannon-entropy-bound-for-bilateral-characters.md#the-bilateral-recurrence) rules out a nontrivial character with the finite loss in (1).
