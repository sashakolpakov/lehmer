# Thinning the binary word measures its linear rank

Take the first $n$ powers $`v_i=x^i`$ of a multiplier of order at least $n$ in a prime field of bit length at least $n$. Start with $i=0$. Write $s$ for the natural log of the number of binary subset sums divided by $n$ and $T=\ln(1/s)$. For $0\le q\le1$ retain each site independently with probability $q$. Given the retained set $U$, let $`\mu_U`$ be the law of the sum of a uniform subset of $U$. Write

~~~math
     F(q)=\mathbb E_U\mathsf H(\mu_U),\qquad
     C(q)=-\ln\mathbb E_U\sum_y\mu_U(y)^2.
~~~

The mask is known in $F$ and the averaging precedes the logarithm in $C$. Both quantities can be read from the partition of the full binary cube, by setting omitted bits to zero.

Let $\Pi$ be orthogonal projection onto the orthogonal complement of the span over $\mathbb R$ of all differences of words in the same class. Put $`r=\mathop{\mathrm{tr}}\Pi`$. Thus $r$ is the number of independent real linear combinations of the bits determined exactly by the sum.

## A rank estimate from two entropies

Let $`h_n`$ be the least positive log measure of an algebraic unit of degree at most $n$. Suppose $`s\le(1+\eta)h_n`$ for a sufficiently small absolute $\eta>0$, with $s$ sufficiently small. There exists a nontorsion algebraic unit of degree $d$ reducing to $x$, of log measure $`h_n\le H\le s`$, with native log count per site $s'=s+O(e^{-cT/s})$. Set

~~~math
                  W=(s'-H+s^4)s^{1/3}/T .
~~~

One may instead start with **any** nontorsion unit with exactly the given binary partition. In this case take $s'=s$ and no reduction map is needed. For the chosen unit let $V$ have the first $n$ powers as columns in the power basis and $`D_n=\tfrac12\ln\det(VV^{\mathsf T})`$. Then $d\ll nW$ and uniformly for $s^{9/10}\le q\le1$,

~~~math
   \boxed{\begin{aligned}
       C(q)&=D_n+\tfrac d2\ln q+O(nW),
       \\ F(q)&=D_n+\tfrac d2\ln q+O(nW).
   \end{aligned}}                                                     \tag{1}
~~~

If the partitions agree then

~~~math
       \boxed{\displaystyle
       0\le r-d\ll nW/T,\qquad
       \frac4T\big(F(1)-F(\sqrt s)\big)=r+O(nW/T).}                 \tag{2}
~~~

The second estimate also holds for $C$. In particular the extra rank allowed by the binary alphabet costs a further factor $1/T$ compared with the bound on the entire rank. Below we also estimate the individual bit predictions including both endpoints.

## Recovering the full width

Use the [weighted lift (1)](../2026-12-19/lifting-every-mask-through-the-full-width-by-weighted-recurrence-projections.md#statement) with parameter $\lceil(\ln2)/s\rceil-1$. At every mask each prime fiber splits into at most $\exp(O(n e^{-cT/s}))$ native fibers. The loss in Shannon entropy is bounded by the logarithm of this number. The loss in negative log collision probability, even after averaging collisions, satisfies the same bound by Cauchy–Schwarz within each fiber. This is $o(nW)$. When the partitions agree we work directly at the given unit.

Let $P$ be its minimal polynomial. The [native estimates (6)](a-larger-range-for-the-box-of-middle-powers.md#fitting-this-width-inside-a-word-of-small-excess) imply

~~~math
  h_n\le H\le s',\qquad E_P(n)\ll X_0,\qquad
       d\ll X_0 s^{1/3}/T,\qquad X_0=n(s'-H).
~~~

For the lift we also have $H\le s$ since its polynomial divides the initial gcd of log measure at most $s$ by [the initial estimates (2)](../2026-12-19/lifting-every-mask-through-the-full-width-by-weighted-recurrence-projections.md#the-available-determinant-at-the-full-length). Here $`E_P(w)`$ is the log covolume of the first $w$ fitting shifts of $P$ minus $wH$. Write $`P(Z)=P_0(Z^a)`$ with $a$ maximal, $`d_0=d/a`$ and $m=\lfloor n/a\rfloor$. The $a$ residue classes give a direct sum of power bases for $`P_0`$ of lengths $m$ or $m+1$. The log determinants add by the orthogonal block structure after permuting the basis. The entropies and negative log averaged collisions also add since the masks in different classes are independent.

We detail why the [variable mask estimate (5)](prescribed-deletions-and-uniform-patterns-near-the-minimum.md#a-bit-tested-at-a-small-sampling-probability) gives the **coefficient** of $\ln q$ at the specified width. Use its constants and take

~~~math
       X=C_0'(X_0+ns^4)/a,\quad B=X/d_0,\quad
       u=2A_0 X/m,\qquad K=\ln(1/u),\qquad N_0=\lceil A_0 X/u\rceil .
~~~

Here $`C_0'`$ is a sufficiently large absolute constant. We have $m\to\infty$, $`0<u\le H`$ on choosing $\eta$ small, $K\le5\ln(1/H)$, $B\gg s^{-1/3}T$, and $`E_{P_0}(\lfloor X/u\rfloor)\le E_P(n)/a\le2X`$. The degree cutoff in [the terminal hypotheses (3)](a-larger-range-for-the-box-of-middle-powers.md#paying-for-a-random-mask-at-the-terminal-width) is at most $n$, so its measure minimum is at least $`h_n\ge u/2`$. These are the same hypotheses used for the variable mask estimate, with $`N_0=\lceil m/2\rceil`$ here.

At the second of the [two minimizations](the-binary-support-at-the-width-of-the-determinant-excess.md#two-minimizations-with-different-thresholds), the codimensions throughout $`[N_0,2N_0]`$ are nonincreasing integers at most the initial degree $\deg Q\ll X/K=o(m)$. Among the last $\deg Q+1$ consecutive pairs ending at or before $m$ one pair has equal codimensions. Use the lower member $N$ of such a pair. Thus

~~~math
                     0\le m-N\le \deg Q+1\ll X/K.
~~~

No other step of the proof prescribes the position of this equal pair in $`[N_0,2N_0]`$.

Write $`D_R(l)`$ for the half log Gram determinant of the $l$ power columns in the quotient by a monic polynomial $R$ with unit constant term. By complementary minors this is the log covolume of its fitting multiples. At $N$ the terminal polynomial is $`R=P_0 A`$, with $A$ cyclotomic or one. Putting $`D_*=X s^{1/3}/T`$, the proof of the variable mask estimate gives

~~~math
 D_R(N)\ge D_{P_0}(N)-O(D_*),\qquad
 (\deg A) K+\ln|\{\text{binary remainders modulo }A\}|\ll D_* ,
~~~

where the remainders use width $N$. We have $`d_0\ll D_*`$. To retain the logarithmic term, stop before bounding the Gaussian volume in that proof. Its estimate for the collision averaged over masks of density $q/2$ is

~~~math
 \exp\left(-D_R(N)+O(Nu^2)\right)
              (\pi/q)^{(d_0+\deg A)/2}.
~~~

This is an upper bound, by the normalized integral at exponent $q$, since the weights are at least one. The same upper bound holds at density $q$ by adding independent bits. Passing to $`P_0`$ costs at most the number of remainders modulo $A$ by coprimality and Cauchy–Schwarz. Since $`Nu^2\ll Xu\ll D_*`$ and $\ln(1/q)\ll K$, the negative log averaged collision at $`P_0`$ is at least

~~~math
                      D_{P_0}(N)+\tfrac{d_0}2\ln q-O(D_*).
~~~

Increasing to $l=m$ or $m+1$ does not decrease this lower bound. By concavity in the number of shifts, for widths from $N$ to $m+1$ the determinant increments are $O(H+X/m)=O(s)$, using $`E_{P_0}(m+1-d_0)\ll X`$. Thus $`D_{P_0}(l)-D_{P_0}(N)\ll s X/K\ll D_*`$. Summing over the classes proves the lower bound on $C(q)$ in (1). Jensen and entropy versus collision give $C(q)\le F(q)$.

## The upper bound by adding noise in one basis

At the unit, put $`U_0=(VV^{\mathsf T})^{-1/2}V`$. Each column has squared length $O(s)$. Indeed the squared length is the variance of the best linear prediction of the corresponding sign from the projected signs. It is at most twice the information about that sign in the sum by binary divergence. The [longer endpoint interval argument (4)](deletions-and-disjoint-windows.md#information-from-one-color) at retention one bounds the information by $2s'$ and works at a unit by the same rescaling. This argument also bounds $`\rho_i=\Pi_{ii}\le4s`$ at the prime, since the projection of the signs by $\Pi$ is a function of the sum.

Condition on a mask and map the native sum by $(VV^{\mathsf T})^{-1/2}$. Add independent noise uniform in the parallelepiped of the **first $d$ columns** of $`U_0`$. Since the corresponding columns of $V$ are an integral basis, the translates at distinct sums are disjoint up to null sets. Thus the differential entropy equals the conditional discrete entropy minus $`D_n`$. The noise covariance has trace $O(ds)$. Averaging the conditional covariance of the masked sums gives $`q I_d/4`$ since $`U_0 U_0^{\mathsf T}=I_d`$. Gaussian maximal entropy, the arithmetic-geometric mean inequality on the eigenvalues and Jensen give

~~~math
     F(q)\le D_n+\tfrac d2\ln\big(2\pi\mathrm e(q/4+O(s))\big)
          = D_n+\tfrac d2\ln q+O(d)
~~~

at the unit. This finishes (1).

## Averaged linearity of the bit predictions

Suppose the two partitions agree. For each $i$ keep that bit, mask the other sites with probability $q$, and let $`m_i`$ be the posterior mean of the fair sign $`X_i`$ given the mask and the sum. Write $`I_i(q)`$ for the mutual information of that sign with these observations. In terms of independent Bernoulli mask variables $`B_l`$ for $l\ne i$, set

~~~math
       Z_i=\rho_i X_i+\sum_{l\ne i}\Pi_{il} B_l X_l,\qquad
       L_i=\frac{Z_i}{q+(1-q)\rho_i}.
~~~

The linear statistics are observed because setting omitted bits to zero in a binary word permits recovery of its projection, and the centering of every live sign is known. By independence and $\Pi^2=\Pi$,

~~~math
   \mathbb E X_i Z_i=\rho_i,\qquad
   \mathbb E Z_i^2=\rho_i(q+(1-q)\rho_i),\qquad
   \mathbb E m_i^2=\frac{\rho_i}{q+(1-q)\rho_i}
                               +\mathbb E(m_i-L_i)^2.
~~~

By taking the derivative in each inclusion probability, $`F'(q)=\sum_i I_i(q)`$. Binary divergence gives $`2I_i(q)\ge\mathbb E(m_i^2+m_i^4/6)`$. Hence

~~~math
       2 F'(q)\ge
       \frac r{q+4s}
           +\sum_i\mathbb E\big((m_i-L_i)^2+m_i^4/6\big).
~~~

Integrate from $`q_0=s^{9/10}`$ to one. By (1), $`2(F(1)-F(q_0))=d\ln(1/q_0)+O(nW)`$. Since $r\ge d$ by equality of partitions, subtraction gives

~~~math
 \boxed{\displaystyle
   (r-d)\ln\frac{1+4s}{q_0+4s}+
     \int_{q_0}^1\sum_i\mathbb E\big((m_i-L_i)^2+m_i^4/6\big)\,dq
       \ll nW .}                                                      \tag{3}
~~~

Indeed the difference of the two logarithms multiplied by $d$ is $`O(ds/q_0)\ll nW`$. This proves (2) and bounds the total nonlinear error, including at the two ends. The [comparison at two densities](comparing-one-bit-predictions-at-two-densities.md#recovering-the-derivative-and-the-rank-at-every-high-density) gives pointwise bounds and sharpens (4) below. At full density we also have

~~~math
                d\le r\le\sum_i \mathbb E m_i(1)^2\ll nW.            \tag{4}
~~~

Here $`m_i(1)`$ denotes the prediction at retention one. Each $`I_i(q)`$ is nonincreasing by adding independent summands, so the upper bound follows from $2 F'(1)\le4(F(1)-F(1/2))$ and (1).

## A test on the original minimizing pairs

At $n=2^j$ take $`s=s_j`$ to be the minimum over $n$-bit primes and multipliers of order at least $n$. Put $`T_j=\ln(1/s_j)`$, $`K_j=T_j s_j^{-5/6}`$. Under failure of uniform exponential growth, **off a set of indices of density zero**, the following tends to zero uniformly over all minimizing pairs:

~~~math
 \boxed{\displaystyle
   \frac{K_j^2}{n}
   \max_{s_j^{9/10}\le q\le1}
      \frac{\left|2(F(1)-F(q))-r\ln(1/q)\right|}{T_j}
                   \longrightarrow0 .}                              \tag{5}
~~~

The same statement holds with $C$ in place of $F$. On this same set of indices the left side of (3), multiplied by $`K_j^2/(nT_j)`$, tends to zero, and $`(K_j^2/n)(r-d)\to0`$.

In fact let $`\sigma_j`$ be the minimum rate over nontorsion units. At the [regular indices in the dyadic sum](a-larger-range-for-the-box-of-middle-powers.md#summing-at-the-original-minima) we have $`s_j=\sigma_j`$ and can take the unit with the identical partition. Its excess per site is $`O(\sigma_j-\sigma_{j+1})`$. Thus the expressions in question are bounded by a constant times

~~~math
          \frac{K_j^2 W}{T_j}
                 \ll s_j^{-4/3}(\sigma_j-\sigma_{j+1})+o(1)
                 \ll \sigma_{j+1}^{-1/3}-\sigma_j^{-1/3}+o(1).
~~~

The sum of the nonnegative differences through $J$ is $O(J/\ln J)$ by the [degree lower bound](the-second-term-in-the-fourth-root-bound.md#the-degree-and-discriminant). Discarding terms above the square root of their mean on each dyadic block of indices gives the assertion. In particular a fixed discrepancy in (5) on a set of positive upper density suffices for uniform exponential growth, **even at the full scale $`K_j`$**. Such a discrepancy has not been established.
