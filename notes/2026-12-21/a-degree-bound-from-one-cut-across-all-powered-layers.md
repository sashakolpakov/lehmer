# A degree bound from one cut across all powered layers

## A condition on the individual lift

For a nontorsion algebraic unit $\alpha$ of degree $d$ put

~~~math
   H(\alpha)=\ln M(\alpha),\qquad
   H^\circ(\alpha)=\min_{\zeta\ \mathrm{a\ root\ of\ unity}} H(\zeta\alpha).
~~~

The minimum exists. All the candidates have the same positive absolute logarithmic height, so we are minimizing the degree of a twist. In particular $`H^\circ(\alpha)\ge h_d`$, the least positive log measure among units through degree $d$. If every power of $\alpha$ has degree $d$, then $H^\circ(\alpha)=H(\alpha)$ by raising each twist to the order of the root of unity.

Use the first $n$ powers, starting at one, of a nontorsion unit or of a residue of order at least $n$ modulo an $n$-bit prime. Put $S$ equal to the log number of distinct ordinary binary sums and

~~~math
           s=S/n,\quad L=\ln(1/s),\quad u=\ln\sqrt2,\quad v=u+L/2 .
~~~

Let $\Lambda$ be the integer coefficient relations at the given reading. In the native case take $\alpha$ equal to the given unit. In the prime case use the [exact lift (2)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md) to a nontorsion unit $\alpha$. For $a\ge0$ put

~~~math
          C_a(n)=\min_{M\subseteq\Lambda}
             \big\{\ln\det M+a(n-\mathrm{rank}\,M)\big\},
~~~

with Euclidean covolume in the span and $\det 0=1$. Write $`k_a(n)`$ for the codimension of the greatest-rank minimizer. Let $F$ be the primitive gcd with positive leading coefficient of the minimizing rows at $u$ and put $X=S-n\ln M(F)$.

**Theorem.** For sufficiently small $s$ there is an absolute $\kappa>0$ such that, with $\tau=\min(1,s^2/H^\circ(\alpha))$, uniformly for $10^4s\le a\le v$,

~~~math
 \boxed{\begin{aligned}
    k_a(n)&\ll \tau^\kappa X/L ,

    \\ S-C_a(n)&\le C\tau^\kappa X
                          \left(1+\frac{\ln(S/X)}{L}\right).
 \end{aligned}}                                                       \tag{1}
~~~

In particular the degree of the gcd at $u$ or $v$ satisfies the first bound. If $H^\circ(\alpha)/s^2\to\infty$, the two costs, log support and all the Rényi entropies of the ordinary fair binary sum from Shannon entropy to negative log peak agree to first order. In this case, for each fixed $C'>0$, the log support with digits from zero to $b$ is $(1+o(1))S$ uniformly for integers $1\le b\le s^{-C'}$.

For example a lift whose powers all preserve degree and whose log measure is at least $s^{2-\epsilon}$, for fixed $`0<\epsilon\le1`$, gives a power saving $s^{\kappa\epsilon}$ in the codimension. Conversely if $`k_a(n)L\gg X`$ as $s\to0$, some twist of the actual lift must have log measure $O(s^2)$. The restriction therefore concerns the given root and its twists. The [previous comparison (1)](the-lattice-cost-of-ordinary-sums-below-the-square-root-of-the-degree-bound.md) uses $`h_n`$ and gives a more explicit exponent in its range.

The argument sorts **all** the powered layers at all the primes together. Each surviving preimage then counts toward the same rank cutoff. A weighted sum of the estimates for these nested cuts gives a power saving. The proof applies separately to each multiplier, at every eligible prime.

## A determinant estimate

For a monic integer polynomial $A$ with unit constant coefficient write $`d_A=\deg A`$, $`H_A=\ln M(A)`$ and $`E_A(k)`$ for log volume of its first $k$ shifts in coefficient norm minus $`kH_A`$. Write

~~~math
                E_A=E_A(N),\qquad V_N(A)=(N-d_A)H_A+E_A(N-d_A)
~~~

at the width $N$ used in this section. Use zeros for the constant polynomial one. The excesses are nonnegative, nondecreasing and concave by Jensen and orthogonalizing successive shifts.

Let $G$ have degree $D\lt N$, with a nontorsion root $\beta$ whose minimal polynomial has exponent gcd one. The exponent gcd is the gcd of the positive exponents with nonzero coefficients. Suppose that

~~~math
       h=H_G\le b,\qquad D+E_G\le Y\le Nb,\qquad \ell=\ln(1/b)
~~~

where $b$ is sufficiently small. Here $b$ is a rate parameter. Suppose also that for some $a\ge0$

~~~math
         V_N(G)+aD\le V_N(B)+a d_B
               \qquad(B\mid G,\ B(\beta)=0).                          \tag{2}
~~~

All divisors in this argument are monic. Then we claim

~~~math
        \boxed{\displaystyle D\ell\ll Y\,\theta^\kappa,\qquad
          \theta=\min\left(1,\max\left\{b^{1/3},
                           \frac{bh}{H^\circ(\beta)}\right\}\right).}   \tag{3}
~~~

Here and below all implied constants are absolute.

For every $A\mid G$ we use

~~~math
    d_A\ell\ll E_A,\qquad
    E_A(k)\asymp E_A\quad
           (\lfloor N\sqrt b\rfloor\le k\le N/b^2).                   \tag{4}
~~~

Indeed $D\le Nb$. Take $\lfloor b^{-1/4}\rfloor$ disjoint blocks of $`d_A`$ consecutive powers modulo $A$. They fit even at the lower endpoint. The [block determinant bound (6)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#a-bound-for-the-slope-at-the-original-width) gives at least $`(d_A/2)\ln\lfloor b^{-1/4}\rfloor`$ for the log covolume at their total width, since each block is a unimodular basis. Subtracting the linear term costs at most $`d_A b^{3/4}`$. Now apply the [comparison of widths (7)–(8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) since the log ratio of the smallest width to the degree is at least $\ell/2-O(1)$. In particular $D\ell\ll Y$. By (2), for every divisor retaining the root,

~~~math
                 E_B\ge E_G-O(Db).                                    \tag{5}
~~~

Indeed $`E_G(N-D)\ge(1-D/N)E_G`$ and $`(N-D)h-(N-d_B)H_B\ge-Dh`$.

It suffices to treat $\theta$ sufficiently small, since otherwise (4) proves (3). Set

~~~math
        Q=\ell b^{-2/3}\theta^{1/3},\qquad
        m=|\mathcal Q|\asymp Q/\ell\asymp b^{-2/3}\theta^{1/3},
                  \qquad \Gamma=mY .
~~~

Take $\mathcal Q$ to be all primes in a dyadic half of $[Q,4Q)$ having the larger count, using the [elementary prime bounds](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides). Thus $\ln Q\asymp\ell$ and no prime in the list divides another minus one. We will use

~~~math
      \sqrt m\, Qb/\ell\ll\theta^{1/2},\qquad
      mQD/N\ll\sqrt m\,\theta^{1/2},\qquad
      32Qm\lt b^{-2} .                                                \tag{6}
~~~

## Counting the appearances of the marked powers

At each $q\in\mathcal Q$ use the $q$ powered layers $`G_{q,i}`$ of $G$. At a point $y$ the multiplicity in layer $i$ is the $`i`$th largest of the multiplicities of the $q$ preimages of $y$ in $G$, including zeros. These polynomials are integral by Galois invariance.

For each $q$ let $`c_q`$ count the pairs $(r,i)$ with $r\in\mathcal Q$ such that $\beta^q$ occurs in $`G_{r,i}`$. Equivalently each distinct root $z$ of $G$ with $z^r=\beta^q$ contributes once at that $r$, regardless of multiplicity. We have

~~~math
                           \sum_q c_q\le m+5h/H^\circ(\beta).          \tag{7}
~~~

Put $`R=\prod_{q\in\mathcal Q}q`$ and $K=\mathbb Q(\beta^R)$. By the [cyclotomic degree divisibility (4)](../2026-12-18/a-divisor-list-for-all-powers-of-small-log-measure.md#exact-factorization-of-a-stride), $e=[\mathbb Q(\beta):K]$ divides $2\varphi(R)$ since the exponent gcd is one. Thus $\gcd(e,R)=1$. Choosing integers $u',v'$ with $u'e+v'R=1$ gives

~~~math
               \gamma=N_{\mathbb Q(\beta)/K}(\beta)^{u'}
                                   (\beta^R)^{v'}\in K,\qquad
               \gamma^R=\beta^R .
~~~

In particular $\gamma$ generates $K$ and is a twist of $\beta$. Write $\mathfrak h$ for absolute logarithmic height. Then $[K:\mathbb Q]\mathfrak h(\beta)=H(\gamma)\ge H^\circ(\beta)$.

For $r=q$, apart from $\beta$ itself, every contributing $z$ occurs at most once across the primes and satisfies $z^R=\beta^R$. In any irreducible factor with such a root there are exactly $[\mathbb Q(z):K]$ roots with this $`R`$th power, by counting embeddings over $K$. Each of these costs $H(\gamma)$ out of that factor's log measure. For $r\ne q$, the ratio $\mathfrak h(z)/\mathfrak h(\beta)=q/r$ determines the ordered pair, so different pairs use disjoint irreducible factors. Each contributing factor has $[\mathbb Q(z):\mathbb Q(\beta^q)]$ roots with the required $`r`$th power. Each costs at least $H(\gamma)/4$ in log measure since $\mathbb Q(\beta^q)$ contains $K$. Summing proves (7).

Keep a subset $\mathcal P\subseteq\mathcal Q$ of at least half the primes with $`c_q\le 2+10h/(mH^\circ(\beta))`$. Write $`M=|\mathcal P|`$. By (6) and the choice of $\theta$,

~~~math
      c_q/\sqrt m\ll m^{-1/2}+\frac h{m^{3/2}H^\circ(\beta)}
                   \ll\theta^{1/2}\qquad(q\in\mathcal P).
~~~

Define integers

~~~math
               j_0=\lceil \sqrt m\,\theta^{1/4}\rceil,\qquad
               J=\lfloor \sqrt m\,\theta^{1/8}\rfloor .
~~~

For small enough $\theta$ we have $`c_q\lt j_0`$ on $\mathcal P$, $`j_0\to\infty`$ and $`j_0/J\ll\theta^{1/8}`$.

## Sorting once for every cutoff

Sort the combined list of **every** $`G_{q,i}`$ with $q\in\mathcal P$ in decreasing order of multiplicity separately at each root. Write $`J_i`$ for the resulting polynomials and fill with ones after the list ends. Thus $`J_1`$ is the lcm of the first layers. Put

~~~math
          W_i=E_{J_i}(2mN)+d_{J_i},\qquad
                             A(j)=\sum_{i\ge j}W_i .
~~~

We first prove

~~~math
             d_{J_1}\ll\sqrt m\,Y/\ell,\qquad
                            \sum_i W_i\ll\Gamma .                      \tag{8}
~~~

Take $N'=\lceil Y/b\rceil\le N$. The log volume of the first $N'$ shifts of $G$ is at most $`N'h+E_G\ll Y`$. The [successive resultant bound (2)](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#the-degree-of-the-union-of-the-powered-roots) gives

~~~math
              \min\{N'/Q,d_{J_1}\}\ll\sqrt m\,(D+Y/\ell).
~~~

By (4) and (6) the first entry exceeds the right side for sufficiently small $\theta$. This proves the first part of (8).

For clarity, the same sorting estimate applies to any list of divisors $`P_q\mid G`$ in place of $G$. If $`U_i`$ are the sorted powered layers for that list, then

~~~math
 \sum_i\big(E_{U_i}(2mN)+d_{U_i}\big)
       \ll \sum_{q\in\mathcal P} E_{P_q}+mD+\theta^{1/2}\Gamma.         \tag{9}
~~~

Indeed the [interleaving estimate (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) gives

~~~math
        \sum_i E_{(P_q)_{q,i}}(4mN)
              \le E_{P_q}(8qmN)+qD h\ll E_{P_q}+qD h
~~~

by (4), using $8qm\le32Qm\lt b^{-2}$ for small $b$. Sorting at total width $4mN$ by monic lcm and gcd preserves products and does not increase the sum of fitting log volumes, by the [shift index inequality (3)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations). Each intermediate polynomial divides $`J_1`$. Hence all degrees fit and each final polynomial has at least $2mN$ fitting shifts. On subtracting the linear terms the extra cost is at most

~~~math
            d_{J_1}\sum_{q\in\mathcal P} qH_{P_q}
                         \ll \sqrt m\,(Y/\ell)mQb
                         \ll\theta^{1/2}\Gamma .
~~~

The other interleaving error is $O(mDQb)=O(mD)$, and the degrees sum to at most $mD$. This proves (9), and hence (8). Using the first part of (8) in the sorting error is important at this prime range.

## A weighted estimate of the interaction

For any $`j_0\le j\le J`$ and every $q\in\mathcal P$ put

~~~math
       R_q=\gcd(G,J_j(T^q)),\qquad B_q=G/R_q,\qquad
             Z=\sum_q E_{B_q},\qquad U=\sum_{i\le j}\sqrt{W_i}
                                           +j\sqrt{W_j}.
~~~

In this section $T$ is the polynomial variable and all sums over primes use $\mathcal P$. By (7) and the selection, $\beta^q$ does not occur in $`J_j`$. Thus $\beta$ survives in every $`B_q`$ and $`Z\ge M E_G-O(mDb)`$ by (5). At each output, taking the minimum of each preimage multiplicity with the common cutoff commutes with sorting. So the sorted powered layers of the $`R_q`$ are $`J_{\max(i,j)}`$. By (9),

~~~math
             A(j)\ll\sum_q E_{R_q}+mD+\theta^{1/2}\Gamma .            \tag{10}
~~~

Raising the roots of all $`B_q`$ to their respective powers $q$ and **adding** multiplicities gives the polynomial

~~~math
             \prod_{i\lt j}J_i\,/\,J_j^{\,j-1}.                         \tag{11}
~~~

This follows at each output by summing positive parts above the cutoff. The individual polynomials in (11) will allow us to keep $U$ in place of a bound using only the number of layers.

Use the kernel $`V(x)=-\ln|1-e^{2\pi i x}|`$ on the circle in turns, its pairing $`\mathcal B(f,g)=\int(V*f)g`$ and norm $`\|f\|_V^2=\mathcal B(f,f)`$ modulo constants. Write $`\mu_P`$ for the sum of Poisson probabilities at the folded roots of $P$, using boundary point masses and reflecting outside roots in the unit circle. We recall the [variational and resultant estimates](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials). At a shift count $w$ large relative to $`d_P`$, optimize over densities $`0\le\nu\le w+d_P`$ of mass $`d_P`$. Then

~~~math
   E_P(w)\le \max_\nu\big(\mathcal B(\nu,\mu_P)
                             -\tfrac12\|\nu\|_V^2\big)
                       \le E_P(w)+d_P/2 .
~~~

The optimizer $`\nu_P`$ has $`V*(\mu_P-\nu_P)=h_P'-\delta_P`$ with $`h_P'\ge0`$ of mean $`\delta_P`$ and

~~~math
            w\delta_P+\tfrac12\|\nu_P\|_V^2\le E_P(w)+d_P/2 .
~~~

In particular for any bounded nonnegative density $\rho$ and $`W=E_P(w)+d_P`$,

~~~math
   -\sqrt{2W}\|\rho\|_V-\|\rho\|_1 W/w
       \le \mathcal B(\rho,\mu_P)
       \le\sqrt{2W}\|\rho\|_V+\|\rho\|_\infty W/w.                    \tag{12}
~~~

The potential upper bound $`V*\nu_P\le V*\mu_P+\delta_P`$ holds pointwise. For coprime integral $P,A$, one has $`\mathcal B(\mu_P,\mu_A)\le d_P H_A+d_A H_P`$. Use zero densities at constant polynomials.

Give $`R_q`$ the shift count $w'=\lfloor N\sqrt b\rfloor$ and $`B_q`$ the count $w=N-w'$. Write $`\nu_q,\delta_q`$ for the optimizer and error for $`B_q`$ there. By (4), $`\delta_q\ll E_{B_q}/N`$. Push each $`\nu_q`$ forward by multiplication by $q$ on the circle and sum the results to form $\rho$. Its mass is at most $mD$ and its density is at most $2mN$ since pushforward averages over the preimages. The potential inequality pushes forward with error $`q\delta_q`$, by the identity $`\sum_{l=0}^{q-1}V((x+l)/q)=V(x)`$. The Poisson probabilities push to the powered roots. Thus (11) gives

~~~math
     V*\rho\le\sum_{i\lt j}V*\mu_{J_i}-(j-1)V*\mu_{J_j}
                                          +\sum_q q\delta_q .
~~~

Use the inequality almost everywhere, interpreting the difference as the potential of (11). Integrate against $\rho$. Apply the upper bound of (12) to the positive terms and the lower bound to the subtracted term at $2mN$. With $`P_0=\|\rho\|_V`$ this gives

~~~math
  P_0^2\ll P_0 U+\Gamma+j(D/N)W_j+(mDQ/N)Z
      \ll P_0 U+\Gamma+j\theta^{1/4} Z .
~~~

Indeed $`jD/N\le\sqrt m\, b\ll1`$ and $`mDQ/N\ll\sqrt m\,\theta^{1/2}\le j\theta^{1/4}`$ by (6). Hence

~~~math
          P_0\ll U+\sqrt\Gamma+\sqrt{j\theta^{1/4} Z}.                \tag{13}
~~~

The substitution identity $`\mathcal B(\nu_q,\mu_{J_j(T^q)})=\mathcal B(\pi_q\nu_q,\mu_{J_j})`$, with $`\pi_q`$ denoting the pushforward, follows by factoring $T^q-z$ or by Fourier series. By (12)–(13),

~~~math
 -\sum_q\mathcal B(\nu_q,\mu_{J_j(T^q)})
  \le C\big(\sqrt{W_j}(U+\sqrt\Gamma)+\theta^{1/4}Z+(D/N)W_j\big) .
~~~

Here $`\sqrt{j\theta^{1/4} Z W_j}\le jW_j+\theta^{1/4}Z`$ and $`jW_j`$ is already included in $`\sqrt{W_j}U`$.

The quotient $`J_j(T^q)/R_q`$ is coprime to $`B_q`$, by the minimum defining $`R_q`$. The potential and resultant bounds give

~~~math
 \sum_q\mathcal B(\nu_q,\mu_{J_j(T^q)/R_q})
       \le C\big(mD H_{J_j} + mQd_{J_j}h+ Qd_{J_j} Z/N\big)
       \ll \theta^{1/4}(\Gamma+Z).
~~~

Indeed $`jH_{J_j}\le4mQh`$ and $`jd_{J_j}\le mD`$ by sorting. Use $mQ b/(j\ell)\ll\theta^{1/4}$, from (6) and $`j\ge j_0`$, and $D\ell\ll Y\le Nb$. Combining the last two displays yields

~~~math
      -\sum_q\mathcal B(\nu_q,\mu_{R_q})
           \le C\big(\sqrt{W_j}(U+\sqrt\Gamma)+\theta^{1/4}(\Gamma+Z)\big).       \tag{14}
~~~

Test the variational problem for $G$ at shift count $N$ by adding $`\nu_q`$ and the optimizer for $`R_q`$ at $w'$. The masses and caps add correctly. The cross term other than $`\mathcal B(\nu_q,\mu_{R_q})`$ is bounded below by $`-d_{R_q}\delta_q`$ since $`V*(\mu_{B_q}-\nu_q)\ge-\delta_q`$. By concavity $`E_{B_q}(w)\ge(1-\sqrt b)E_{B_q}`$ and by (4) $`E_{R_q}(w')\gg E_{R_q}`$. Summing and using (14) gives an absolute $c>0$ with

~~~math
    (1-O(\theta^{1/4})) Z+c\sum_q E_{R_q}
       \le M E_G+O\big(mD+\theta^{1/4}\Gamma
                                +\sqrt{W_j}(U+\sqrt\Gamma)\big).
~~~

Use (5) to replace $Z$ on the left by its lower bound, with positive coefficient. Now (10) gives the estimate needed for every rank in the range,

~~~math
   A(j)\ll
       mD+\theta^{1/4}\Gamma
       +\sqrt{\Gamma W_j}+jW_j
       +\sqrt{W_j}\sum_{i\le j}\sqrt{W_i}.                            \tag{15}
~~~

## Summing the nested estimates

Let $`0<\eta\le1/4`$. For any integer $`K\in[j_0,J]`$,

~~~math
 \begin{aligned}
  \sum_{j\le K} j^{\eta-2}\left(\sum_{i\le j}\sqrt{W_i}\right)^2
     &\ll\sum_{j\le K} j^{\eta-3/2}\sum_{i\le j} i^{1/2}W_i
       \ll \sum_{i\le K} i^\eta W_i .
 \end{aligned}
~~~

This is Cauchy–Schwarz with $`\sum_{i\le j}i^{-1/2}\ll\sqrt j`$, followed by summation in the other order. The constants are uniform in $\eta$. Multiply (15) by $j^{\eta-1}$ and sum up to $K$ starting at $`j_0`$. The last term costs $`O(\sum_{i\le K}i^\eta W_i)`$ by another Cauchy–Schwarz. Use $`\sqrt{\Gamma W_j}\le jW_j+\Gamma/j`$. On the left, each $`W_i`$ receives weight at least $`(\min(i,K)^\eta-j_0^\eta)/\eta`$ by integral comparison. Using (8) gives

~~~math
     \sum_i\min(i,K)^\eta W_i
          \ll j_0^\eta\Gamma + K^\eta(mD+\theta^{1/4}\Gamma)
                          +\eta\sum_{i\le K}i^\eta W_i .
~~~

Fix an absolute $\eta>0$ small enough to absorb the last term. Taking $K=\lfloor J/2\rfloor$ gives

~~~math
           A(K)\ll mD+\theta^{\eta/8}\Gamma .
~~~

Choose $K\le j\le J$ with $`jW_j\ll A(K)`$ by averaging. From (8) we have $U\ll\sqrt{j\Gamma}$ at this index. To keep the $mD$ term linear, use the weighted estimate just proved also at $K=J$. It gives

~~~math
      \left(\sum_{i\le j}\sqrt{W_i}\right)^2
            \le\left(\sum_{i\le j}i^{-\eta}\right)
                               \left(\sum_{i\le J}i^\eta W_i\right)
              \ll j\big(mD+\theta^{\eta/8}\Gamma\big).
~~~

Consequently $`\sqrt{W_j}U\ll mD+\theta^{\eta/8}\Gamma`$, and $`\sqrt{\Gamma W_j}\le jW_j+\Gamma/j`$ has the same bound since $j\gg\theta^{1/8}\sqrt m\gg\theta^{-1/2}$. Applying the estimate preceding (15) once more,

~~~math
       \sum_q d_{R_q}\ell\ll\sum_q E_{R_q}
                    \ll mD+\theta^{\eta/8}\Gamma .
~~~

At every output fewer than $j$ preimages across the primes have positive multiplicity in the $`B_q`$, because their original multiplicities had to exceed the $`j`$th largest. Each surviving multiplicity is at most the corresponding multiplicity of $`J_1`$. Thus $`\sum_q d_{B_q}\le j d_{J_1}\ll m\theta^{1/8}Y/\ell`$ by (8). Adding the two degree bounds and using $M\ge m/2$ gives $D\ell\ll D+\theta^{\eta/8}Y$. Absorb the first term to prove (3) with $\kappa=\eta/8$.

## Passing to the original binary count

We give the details for (1), including the reduction of substitutions. The [full gcd comparison](../2026-12-19/the-peak-pays-for-the-entire-excess-of-a-single-binary-reading.md) gives $F$ monic with unit constant term, $`H_F\le s`$, $`0<X\le S`$ and $`C_u(n)-nH_F\asymp X`$. Also $`C_u(n)\le48S`$ by [binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md). Thus in the prime case the exact lift applies for all widths through $n$ and thresholds through $u$. It identifies the actual minimizing lattices there. In particular the original rows vanish at $\alpha$, so $`H^\circ(\alpha)\le H(\alpha)\le H_F\le s`$.

Write the minimal polynomial of $\alpha$ as $P(T^r)$ for maximal $r$, and put $\beta=\alpha^r$. Then $P$ is irreducible with exponent gcd one. Moreover

~~~math
                  H^\circ(\beta)\ge H^\circ(\alpha).
~~~

Indeed each twist of $\beta$ has an $`r`$th root which is a twist of $\alpha$, with absolute logarithmic height divided by $r$ and degree at most $r$ times that of the given twist.

At $\alpha$ the integer relations split into an orthogonal direct sum at $\beta$ on the $r$ residue classes of exponents modulo $r$, of lengths $`n_i`$ equal to $\lfloor n/r\rfloor$ or $\lceil n/r\rceil$. This is independence of the first $r$ powers over $\mathbb Q(\beta)$. As in the [substitution argument](the-lattice-cost-of-ordinary-sums-below-the-square-root-of-the-degree-bound.md#when-the-marked-polynomial-is-a-substitution), costs and codimensions at thresholds up to $u$ add over these classes. Indeed every greatest-rank minimizer contains the direct sum of the separate minimizers by nesting, and projection to any summand sends a minimizing lattice into that summand's greatest-rank minimizer by contraction of orthogonal quotients.

Here $`r\le\deg F\le C_u(n)/u\ll S`$, so every $`n_i\gg1/s`$. Write $`C_{a,i}`$ for the cost of the $`i`$th class. At threshold $u$, monotonicity and subadditivity in the width give

~~~math
          C_{u,i}\le 2C_u(n)/r\le200s n_i .
~~~

All rows in its minimizing lattice are divisible by the gcd $`F_i`$ for that class and $`F\mid F_i(T^r)`$, since substitution with the corresponding starting power gives rows of the full minimizer and $F(0)\ne0$. Thus every such row has log measure at least $`H_F`$. In echelon order the successive orthogonal residuals are still multiples of $`F_i`$ over the reals with nonzero integer leading coefficient, giving the same lower bound for their log norms by Jensen. Equivalently use divisibility by $F$ after the isometric substitution. Hence

~~~math
             X_i=C_{u,i}-n_i H_F\ge0,\qquad \sum_i X_i\asymp X .
~~~

Fix $10^4s\le a\le u$. In each class choose the last consecutive equal codimensions at $N,N+1$ with $`n_i/2\le N\lt n_i`$, writing $D$ for this common value. In detail the greatest-rank minimizers on the interval are nonzero and have codimension at most $`200s n_i/a\le n_i/50`$. Their codimensions are nonincreasing by padding and shifting, so the pair exists and $`n_i-N\le D+1`$. By the [consecutive width argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans), the minimizer at $N$ consists of all fitting integral multiples of one primitive polynomial $G$ of degree $D$ with nonzero constant term and positive leading coefficient. Its log measure is at most $`200s n_i/(N-D)\le500s`$ by Jensen on the orthogonalized shifts, so it is monic with unit constant term. It vanishes at $\beta$, and (2) holds by using the fitting multiples of each allowed divisor as a trial.

The width increments from $N$ to $`n_i`$ are at least $`H_F`$. Indeed intersect the minimizer at each next width with the old coordinate space. A rank loss costs an orthogonal quotient with nonzero integral last entry and log length at least $`H_F`$ by divisibility after substitution into the full minimizer. If there is no rank loss the new threshold term is $`a\ge H_F`$. This also shows $`H_G\ge H_F`$ directly by substitution at width $N$. We obtain

~~~math
    (a-H_F)D+(N-D)(H_G-H_F)+E_G(N-D)
         \le C_{a,i}-n_i H_F\le X_i .
~~~

The block proof of (4) gives $`DL\ll X_i`$ in two steps. First two disjoint blocks at width $2D$ give $`D\ll E_G(N-D)\le X_i`$, since $`H_G\le500s`$. Now $`D\ll s n_i`$ and the $\lfloor s^{-1/4}\rfloor$ blocks fit. By concavity $`E_G(N)\ll X_i`$. Thus (3) applies with $`Y=C_1 X_i`$ and $`b=C_2 s`$ for sufficiently large absolute constants in that order. Since $s\le\tau\le1$ and $H^\circ(\beta)\ge H^\circ(\alpha)$, its parameter satisfies $\theta\ll\tau^{1/3}$. Decreasing the exponent in (1) to one third of that in (3), we get

~~~math
                            D\ll \tau^\kappa X_i/L .                   \tag{16}
~~~

Write $`D_i`$ for these degrees. Their sum bounds the original codimension by monotonicity within each class. For the support, project the binary cube at width $N$ off the fitting lattice of $G$. One projection determines the reading at $\beta$ by saturation. The [projected cube bound](the-lattice-cost-of-ordinary-sums-below-the-square-root-of-the-degree-bound.md#a-short-extension-from-consecutive-equal-codimensions) bounds the log count by $`V_N(G)+O(D_i\ln(en_i/D_i))`$. The remaining at most $`D_i+1`$ bits cost $`O(D_i)`$. The list of native readings determines the original sum even in the prime case by reduction. Hence, with $`D_*=\sum_i D_i`$,

~~~math
         S\le C_a(n)+O\left(D_*\ln(en/D_*)\right)
~~~

by concavity. Insert (16) using monotonicity of $x\ln(en/x)$ and $\ln(1/\tau)\le L$. This gives (1) through $u$. Increasing the threshold only lowers the codimension and raises the cost, proving (1) up to $v$ as stated.

Finally $`C_{\sqrt s}(n)`$ bounds the negative log peak from below up to a factor $1-o(1)$ by the [arbitrary-list estimate (3)](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#a-scalar-estimate-on-arbitrary-subsets), using auxiliary integer $\lfloor1/s\rfloor$ and the fair bit Fourier bound. Thus (1) and $X\ln(S/X)\le S/e$ give the entropy conclusion. The same cube projection with digits bounded by $b$ costs at most an additional $`O((1+\ln b)D_*)`$, by scaling its enclosing ball and counting Voronoi cells as in the [ordinary support comparison](ordinary-sumset-growth-and-a-strict-saving-for-two-rows.md#the-upper-bound). Equivalently in the prime case use (1) of that comparison directly with $`C_{v+\ln b}(n)-C_v(n)\le k_v(n)\ln b`$. This proves the repeated-sum assertion.

The estimate still allows the obstructing twist to have log measure comparable to or smaller than $s^2$. It supplies no uniform positive lower bound for $s$.
