# A uniform power saving for sparse signed returns

Let $p>2^{n-1}$ be an odd prime and let $x$ have order at least $n$ in the multiplicative group modulo $p$. Put $`a_j=x^j`$ for $`0\le j<n`$. Let $d$ be the largest number of positions on which all binary subset sums are distinct and put $\delta=d/n$. For a set of positions $J$ write

~~~math
 Z_J(z)=\sum_{v\in\{0,\pm1\}^J:\ \sum v_j a_j=0}
                              z^{|\mathop{\mathrm{supp}}v|},
                  \qquad Z_n=Z_{[0,n)} .
~~~

**Theorem.** With $\eta=1/128$, uniformly for $`0<\lambda\le1`$,

~~~math
        \boxed{\displaystyle
          \ln Z_n(\lambda\delta/2)\ll d\lambda^{2+\eta}.}             \tag{1}
~~~

Here we assume $`a_i\ne\pm a_j`$ for distinct positions. This is automatic for sufficiently small $\delta$. Indeed the log binary count per site is at most $\delta\ln(\mathrm e/\delta)$ by the [binary Sauer bound](the-rank-from-the-roots-of-the-signable-set-polynomial.md#counting-each-support-once). The [common lift on all masks](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#statement) then excludes opposite pairs by comparing three binary readings at such a pair with four at the nontorsion unit. The proof of this application only uses the lower bound on $p$.

In particular the ratio to $d\lambda^2$ tends uniformly to zero at small activity. This removes the length restriction in [the finite pressure bound (8)](a-finite-pressure-bound-at-every-stride-and-every-long-prefix.md#the-bound-at-the-original-length). The estimate still uses $d$ and leaves a uniform positive lower bound for $d/n$ open.

We prove (1) for sufficiently small $\lambda$, since $`\ln Z_n(\lambda\delta/2)\le\lambda d`$. We may assume $n$ sufficiently large and $\lambda\ge n^{-4}$. Indeed the absence of signed returns of weight one or two gives $`\ln Z_n(\lambda\delta/2)\ll (\lambda d)^3`$ for $\lambda d\le1$, sufficient in the remaining cases.

## Random masks and a uniform bound on all character means

Put

~~~math
      u=\lambda^{1/8},\qquad h=u^{1/8},\qquad
                   r=2\lambda\delta/u .
~~~

For a mask $J$ let $`Q_J(c)`$ be the mean of $`\cos\theta_c`$ under the density proportional to

~~~math
          \exp\left(2u\sum_{j\in J}\cos\theta_{a_j}\right),
              \qquad \theta_c=2\pi bc/p
~~~

relative to uniform $b$ modulo $p$. We allow repetitions of sites. These means are nonnegative by Fourier expansion and increase weakly upon adding any cosine with nonnegative coupling. The [two-copy argument](../2026-12-19/all-orders-decay-of-the-sparse-return-pressure.md#controlling-every-regular-character) applies since doubling is invertible. Adding one site changes any mean by at most $2u$ by the covariance bound. We use independent masks, each site present with the same probability $s$, writing $`\mathbb E_s`$ for expectation in this law.

We first show that for $c\ne0$,

~~~math
                         \mathbb E_s Q_J(c)\ll\lambda                  \tag{2}
~~~

uniformly for $s\le 100r$, also for the multiset sum of two such independent masks. All fixed multiples of $r$ used below are less than one for small $\lambda$.

Indeed dominate the multiplicities by independent Poisson counts of mean $400r$ per position. Tilt their law by the normalizing integral of the density defining $Q$. This integral is increasing by Fourier positivity. The mean of $Q$ can only increase by positive association of independent variables. Averaging the unnormalized density now gives, up to constants, a cosine exponential with nonnegative couplings at $`k a_j`$, $k\ge1$. Their sum per site is $O(ru)$ by expanding
$400r(\exp(2u\cos\theta)-1)$ in Fourier series. Discard the constant harmonics including $p\mid k$.

For each $`0\le l<n`$, translate the mask by $l$ and the target to $c x^l$. The preceding estimate is unchanged by permuting frequencies. Extend the averaged couplings to every position in $[0,2n)$ by monotonicity, using a common exponent $V$. Thus $`n\mathbb E_s Q_J(c)`$ is at most the mean of $`U=\sum_{l<n}\cos\theta_{c x^l}`$ in density proportional to $e^V$. Convexity bounds this by

~~~math
 (ru)^{-1}\ln\mathbb E_b\exp(V+ru U)\ll n ru/\delta .
~~~

Here $`\mathbb E_b`$ denotes uniform averaging and $`\ln\mathbb E_b e^V\ge0`$. For the last estimate each length-$`n`$ harmonic sum $U'$ with a nonzero multiplier satisfies $`\ln\mathbb E_b e^{vU'}\ll nv^2/\delta`$ by the [translated dissociated set estimate](the-rank-from-the-roots-of-the-signable-set-polynomial.md#two-estimates-on-the-positive-ray). Split the double interval in half and use Hölder with reciprocal exponents proportional to the couplings, whose sum is $O(ru)$. This proves (2).

## A maximum over random tests

Fix $c\ne0$. For each $j$ let $`L_j(J)`$ be the maximum of $`Q_J(c+a_j)`$ and $`Q_J(c-a_j)`$, omitting zero arguments. For an independent test mask $B$ of density $r$ put

~~~math
                      R(J,B)=\max_{j\in B}L_j(J)
~~~

with empty maximum zero. We prove

~~~math
    \mathbb E_{r,B} R^8\ll u^3\lambda,
          \qquad \Pr_r\left(\max_{j\in J}L_j(J)>h\right)
                                      \ll u^2\lambda .                 \tag{3}
~~~

For $s\le100r$, $`\mathbb E_{s,B} R\ll\lambda/u`$. Indeed adding a copy of the maximizing site to $J$ gives a mean at $c$ at least $u e^{-2u} R$ by the first Fourier coefficient of $\exp(2u\cos\theta)$ and positivity. Adding the other sites of $B$ and using (2) proves the assertion.

For an increasing real function $F$ of a mask write $`\Delta_j F`$ for the difference with site $j$ present and absent. The independent-coordinate variance inequality gives

~~~math
 \mathop{\mathrm{Var}}_s F\le s(1-s)\sum_j\mathbb E_s(\Delta_j F)^2,
       \qquad \partial_s\mathbb E_s F=\sum_j\mathbb E_s\Delta_j F .
~~~

The first follows by successive conditioning, the second by differentiation. Fix $B$ and apply this to $F=R^k$, $1\le k\le4$. Since $`\Delta_j R\le2u`$, Cauchy–Schwarz on the interval between the two values gives
$`(\Delta_j R^k)^2\ll u\Delta_j(R^{2k-1})`$. Also put $`G(B)=\mathbb E_s R^k`$. Adding test $j$ raises $G$ by at most $`\mathbb E_s L_j\ll\lambda`$ by (2). For a given $B$, the sum of the drops on deleting single tests is at most $G(B)$, since for each $J$ only a unique maximizer can contribute. Thus $`\mathop{\mathrm{Var}}_B G\ll\lambda\mathbb E_B G`$ by the same variance inequality in its deletion form.

Writing $`m_i(s)=\mathbb E_{s,B} R^i`$ gives

~~~math
       m_{2k}(s)\ll us\,\partial_s m_{2k-1}(s)+(\lambda/u)^2 .
~~~

Integrate with $ds/s$ from $s$ to $2s$ and use monotonicity. First $`m_2(s)\ll\lambda`$ for $s\le 50r$. Each subsequent step uses $`m_{2k-1}\le m_{2k-2}`$ and halves the range of $s$. Since $\lambda=u^8$, this gives the first estimate in (3).

For the second, let $N(J)$ count all sites $j$ with $`L_j(J)>h/2`$. Testing independently gives

~~~math
     \mathbb E_r\min(1,rN(J))\ll\Pr_{r,B}(R>h/2)
                                   \ll u^3\lambda/h^8=u^2\lambda .
~~~

Discard masks with $N(J)\ge1/r$. If an active $j$ has $`L_j(J)>h`$, it still has $`L_j(J\setminus\{j\})>h/2`$ since $`2u<h/2`$. The smaller mask still has $`N<1/r`$. Summing over deletions, the probability of such a witness is at most
$`\frac r{1-r}\mathbb E_r[N(J)\mathbf1_{N(J)<1/r}]`$. This proves (3).

## A smaller second moment at a single target

Let $`Q^*_J(c)`$ omit the site $j$ with $`c=\pm a_j`$, if present. There is at most one such site. Uniformly for $c\ne0$ we obtain

~~~math
                \boxed{\displaystyle
                          \mathbb E_r (Q^*_J(c))^2\ll uh\lambda .}        \tag{4}
~~~

Indeed along inclusion of site $j$, differentiation in its coupling gives covariance with $`\cos\theta_{a_j}`$. The cosine product identity bounds this covariance from above by $`L_j(J)`$ if $`c\ne\pm a_j`$, with $J$ taken after insertion. On masks outside the second event of (3), every insertion along a path of subsets of $J$ changes $`Q^*`$ by at most $2uh$.

Set

~~~math
              F(J)=\min_{K\subseteq J}
                         \left(Q^*_K(c)+2uh|J\setminus K|\right).
~~~

This function is increasing, has increments at most $2uh$, and agrees with $`Q^*_J(c)`$ outside the event in (3). The variance inequality gives
$`\mathbb E_s F^2\le (\mathbb E_s F)^2+2uhs\partial_s\mathbb E_s F`$.
Integrating as before and using (2) gives $`\mathbb E_r F^2\ll\lambda^2+uh\lambda`$. Restoring the event costs $O(u^2\lambda)$. This proves (4).

## Few exceptional coordinates in a sampled mask

Let $`\Lambda_J\subseteq\mathbb Z^J`$ be the lattice of modular relations. Choose a greatest-rank minimizer $`M\subseteq\Lambda_J`$ of

~~~math
                     \ln\det M+9(|J|-\mathop{\mathrm{rank}}M)
~~~

using Euclidean covolume. Put $`l=\mathop{\mathrm{rank}}M`$. We have

~~~math
                          \mathbb E_r l\ll nr^2/\delta .              \tag{5}
~~~

Indeed $\ln\det M\le9l$ by the zero trial. At a fixed $\sigma=e^{10}$, Poisson summation on $M$ gives

~~~math
 e^l\le \sum_{v\in M}e^{-\|v\|^2/(2\sigma^2)}
       \le \mathbb E_b\prod_{j\in J}K(\theta_{a_j}),\qquad
 K(y)=\sum_{k\in\mathbb Z}e^{-k^2/(2\sigma^2)} e^{\mathrm i k y}.
~~~

The last expression counts all modular relations with these weights. Average over $J$, bounding the product of $1+r(K-1)$ by the exponential of $`r\sum_j(K-1)`$. The same Hölder estimate as in (2) bounds the log integral by $O(nr^2/\delta)$, since the nonconstant Fourier coefficients are absolutely summable. The terms with $k\ne0$ divisible by $p$ cost $O(nr e^{-c p^2})$, absorbed since $\lambda\ge n^{-4}$. Jensen proves (5).

Write $\Pi$ for projection off the span of $M$, $`b_i=\Pi_{ii}`$. Call a site $i\in J$ exceptional if $`b_i<1/2`$. If $M$ is not saturated in $\mathbb Z^J$, call every site of $J$ exceptional. There are $O(l)$ exceptional sites. Indeed $`\sum_{i\in J}(1-b_i)=l`$, and in the nonsaturated case $\det M\ge p$ since $M$ is saturated in $`\Lambda_J`$ by minimality and the latter has index $p$. Then $9l\ge\ln p\gg n$.

Let $D(J)$ denote the set of exceptional sites. By (4), (5), independence of site $i$ from $`J\setminus\{i\}`$ and Cauchy–Schwarz,

~~~math
 \mathbb E_r\sum_{i\in D(J)}Q_{J\setminus\{i\}}(a_i)
       \ll \left((nr^2/\delta)\,nr uh\lambda\right)^{1/2}
       \ll nr\lambda\sqrt h .                                       \tag{6}
~~~

## The regular coordinates and the pressure

Set $z=u/2$. We claim

~~~math
                    \mathbb E_r\ln Z_J(z)\ll nr u\lambda\sqrt h .     \tag{7}
~~~

First assume $M$ is saturated in $\mathbb Z^J$. On the character torus of $\mathbb Z^J/M$, use the coordinate labels $`e_i`$. By the [projection comparison (5)](a-finite-pressure-bound-at-every-stride-and-every-long-prefix.md#a-derivative-estimate-for-one-finite-word), replacing the modular signed count by the sum over $M$ costs $`O(|J|u^{20})`$ in the logarithm. In fact the comparison there uses only saturation and weak stability of $`e^{-9}\Pi\Lambda_J`$ by the minimization, and its exponent $e^{18}/(32\pi\mathrm e)$ exceeds twenty. If $M$ is nonsaturated, work directly on the modular group, so every site is exceptional and the comparison costs zero.

Write $`I_k`$ for the $`k`$th Fourier coefficient of $e^{2u\cos\theta}$. The normalized series divided by $`I_0`$ dominates $1+u\cos\theta$ coefficientwise for small $u$. Expand the product of normalized series by inserting the sites in any order. Write $`q_i(v)`$ for the mean of the cosine at label $v$ before insertion of $i$ in the density proportional to the preceding exponentials. Then

~~~math
    \ln Z_J(z)\le O(|J|u^{20})+
              \sum_{i\in J}\sum_{k\ge1}\frac{2I_k}{I_0}q_i(k e_i).
~~~

This follows by bounding each log increment by the increment of the ratio above one. All these means are nonnegative and
$`q_i(v)\le Q_{J\setminus\{i\}}(\sum_j v_j a_j)`$ by adding the missing couplings and restricting to the modular characters. For the restriction add arbitrarily large positive cosine couplings on generators of $`\Lambda_J/M`$ and use [monotonicity and concentration on the subgroup](a-finite-pressure-bound-at-every-stride-and-every-long-prefix.md#a-derivative-estimate-for-one-finite-word).

For $`2\le k<20`$ the expected contribution is $O(nr u^2\lambda)$ by (2), independence and $p>20$. All higher $k$ cost $O(nr u^{20})$. The exceptional terms with $k=1$ satisfy (7) by (6).

For each remaining $i$, let $`v_{ij}=\Pi_{ij}/b_i`$. The direction with these entries kills $M$ and has entry one at $i$. Integrating twice by parts in this direction as in [the finite derivative estimate](a-finite-pressure-bound-at-every-stride-and-every-long-prefix.md#a-derivative-estimate-for-one-finite-word) gives

~~~math
 q_i(e_i)\le 2u\sum_{j\in J\setminus\{i\}}v_{ij}^2
       \left(Q_J(a_j)+\tfrac12 Q_{J\setminus\{i\}}(a_i+a_j)
                        +\tfrac12 Q_{J\setminus\{i\}}(a_i-a_j)\right).
~~~

Indeed the second derivative of the density divided by itself is a square minus the weighted sum of cosines. The mean of the square equals the mean of the subtracted term. In the integral against minus the cosine at $i$, bound the square term by that mean and expand the cosine products.

The off-diagonal row sums of $`v_{ij}^2`$ are $`(1-b_i)/b_i\le2(1-b_i)`$. Each column sum over these rows is at most four by the projection identity. The total off-diagonal sum is therefore at most $2l$. In the first term use $`Q_J(a_j)\le2u+Q_{J\setminus\{j\}}(a_j)`$ and (2). In the neighbor terms the maximum over $j$ is at most $h$ except with probability $O(u^2\lambda)$ conditionally on $i\in J$, by (3) at $`c=a_i`$ on the mask with $i$ removed. Deletion only decreases the maximum. All the neighbor arguments are nonzero by hypothesis. Hence

~~~math
 \mathbb E_r\sum_{i\in J\setminus D(J)}q_i(e_i)
   \ll u\big((u+h)\mathbb E_r l+nr\lambda+nr u^2\lambda\big)
   \ll nr\lambda h .
~~~

Multiplying by $O(u)$ proves (7), since $u^{20}\ll u\lambda\sqrt h$.

Finally $`Z_n(\lambda\delta/2)=\mathbb E_{r/2}Z_J(z)`$ by expansion. Tilting this mask law by $`Z_J(z)`$ increases the conditional odds of including a site by a factor at most $1+u$, by Fourier inversion with nonnegative factors $1+u\cos\theta$. Thus the tilted law is dominated by the independent mask of density $r$, by sampling one coordinate at a time. The logarithm of the untilted expectation is at most the tilted expectation of the logarithm by nonnegativity of relative entropy. Since $`Z_J`$ increases under inclusion, (7) proves (1) using $\sqrt h=\lambda^{1/128}$.

## The second moment and its tail

For the [polynomials of balanced signable sets](the-rank-from-the-roots-of-the-signable-set-polynomial.md#including-the-number-of-splittings) write $`F_b(v)=\prod_{i=1}^n(1-v\xi_{b,i})`$. Its coefficient at a set of sites is the fraction of balanced zero signings raised to the power $b\ge0$, taking $0^0=0$. Uniformly in $b$,

~~~math
      \boxed{\displaystyle
       \frac1n\sum_{|\xi_{b,i}|\ge R}|\xi_{b,i}|^2
         \ll \frac1\delta\min(1,(\delta R)^{-\eta}) \quad(R>0).}      \tag{8}
~~~

In particular the full second moment per root is $O(1/\delta)$, matching the [annular lower bound (2)](the-rank-from-the-roots-of-the-signable-set-polynomial.md#counting-each-support-once) for fixed $b$ as $\delta\to0$.

Indeed $`F_b(v)\le Z_n(v)`$ for positive $v$. For $R\ge4/\delta$ apply Jensen's circle formula at $v=2/R$ and (1) to bound the count above $R$ by $O(d(\delta R)^{-2-\eta})$. Summing on doubling annuli gives (8) there. Below $4/\delta$ the count is $O(n/R)$ by the same formula and $`\ln Z_n(v)\le2nv`$. Summing the remaining annuli downwards proves (8).
