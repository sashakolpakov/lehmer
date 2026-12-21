# Periodic colors at the nine-fourths threshold

Use the [two adjacent blocks and common signed values](a-fixed-number-of-colors-on-two-adjacent-binary-blocks.md#a-finite-group-inequality-with-no-minimizing-input). Now give position $i$ the color $i\bmod q$, with the same origin for both blocks. Write $I_q$ for the number of values with a separate signed representation in each color of each block, and $Y$ for the number of ordinary binary sums over the two blocks together.

**Theorem.** If the lower coefficient $9/4$ for log Mahler measure in terms of degree is attained asymptotically, there are primes $p$, multipliers $x$ of order at least the bit length $n$ and lengths $r\to\infty$ with $2r\le n$ such that for every fixed integer $q\ge1$,

~~~math
                         I_q=Y^{1/3+o(1)}.                            \tag{1}
~~~

The same inputs and lengths work for all fixed periods. In particular a bound $I_q^4\le Y$ for **one fixed periodic coloring** at all sufficiently large eligible inputs would imply

~~~math
             \liminf_{d\to\infty}
                  h_d(\ln d/\ln\ln d)^3>9/4,
~~~

where $h_d$ is the least positive log Mahler measure through degree $d$ among algebraic units. It would give the same strict improvement for the normalized negative log peak per site at every eligible prime, by [the lift under (13)](the-first-binary-prefix-at-three-halves-of-the-final-rate.md#the-correction-in-the-original-count-at-the-degree-bound). This result concerns the extremal coefficient. It does not settle uniform exponential growth.

## A unit and its powers

Take a sequence of units $\alpha$ of degree $d\to\infty$ with minimal polynomial $P$, log measure $H$ and

~~~math
             H(\ln d/\ln\ln d)^3\to9/4 .
~~~

For now assume no quotient of distinct conjugates is a root of unity. We may always choose such a sequence under the hypothesis of the theorem. Indeed minimize through each degree cutoff with ties broken by least degree. The [degree bound (2)](a-radial-saving-in-the-powered-discriminant-bound.md#choosing-the-weights) still gives the same limit at the resulting degrees. If some power lost degree, multiply the conjugates in each fiber over that power. The resulting Galois invariant list has fewer entries and total positive log modulus $H$, since each fiber has constant modulus. Each product is nontorsion since a power of it is a power of a nontorsion conjugate. This contradicts the choice of degree.

Put $Z=d\ln d$, $L=\ln(1/H)$, and use $S_m(\beta)$ for ordinary binary sums at $\beta$ in characteristic zero. We prove, for each fixed $q\ge1$ and $m\asymp Z/H$,

~~~math
       \boxed{\displaystyle
            \ln|S_m(\alpha^q)|=qmH+\tfrac12 Z+o(Z).}                 \tag{2}
~~~

The assertion is uniform on fixed compact ranges of $mH/Z$ in $(0,\infty)$. The upper bound holds also for any fixed digit range $0,\ldots,b$. Indeed the minimal polynomial $P_q$ of $\alpha^q$ has degree $d$ and log measure $qH$. Use the [projected cube bound](the-first-binary-prefix-at-three-halves-of-the-final-rate.md#recovering-the-excess-up-to-twice-the-final-rate) and [Hadamard on the embedding rows (5)](linear-binary-averages-at-a-degree-record.md#determinants-and-reductions-at-this-width). The errors $O_b(d\ln(2m/d))$ are $o(Z)$ and $\ln m\sim\ln d$.

## Equality in the weighted prime inequality

For a monic unit polynomial $A$ use $E_A(s)$ for the log volume of its first $s$ coefficient shifts minus $sH_A$, where $H_A=\ln M(A)$. We use the notation $\mu_A,\mathcal B,\mathcal E,\mathcal L_A(s),\nu_A,\delta_A$ and the estimates of [the circle formula (3), the width bounds and (4)](ordinary-binary-sums-at-the-scalar-maximum-without-a-next-degree-hypothesis.md#a-volume-estimate-with-all-the-extra-factors-present). In particular $\nu_A$ at width $s$ has mass $\deg A$, cap $s+\deg A$ and potential at most that of $\mu_A$ plus $\delta_A$. The form $\mathcal B$ is the real inner product on nonconstant Fourier coefficients with weights $1/k$ at positive indices. Write $`\|v\|^2=\mathcal E(v)`$.

Take an integer $N\asymp Z/H$. A key consequence of equality at $9/4$ is

~~~math
 \begin{aligned}
       E_P(N)&=(1/2+o(1))Z,
       \\ \mathcal B(\nu_P,\mu_A)&\ge-o(Z)
 \end{aligned}                                                       \tag{3}
~~~

for any monic unit polynomial $A$ with $\deg A=o(Z/L)$, $H_A=O(H)$ and $E_A(N)=O(Z)$. This allows repeated factors and does not require coprimality to $P$.

Here are details. Put $Y_0=H^{-2/3}L$. Use $P_j$ for $j=1$ and the primes through $K Y_0$ for a sufficiently large fixed $K$. Omit any fixed initial segment of primes, including all those with $jH\le H_A$. Let $v_j$ be the optimizer at $\lfloor N/j\rfloor-d$ shifts, except that $v_1=\nu_P$ uses $N$ shifts. As in [the finite prime comparison (9)](linear-binary-averages-at-a-degree-record.md#a-lower-bound-for-the-finite-excess), interleaving gives $E_{P_j}(\lfloor N/j\rfloor-d)\le E_P(N)+djH$ at the primes. The width over degree has log $\gg L$ throughout, so the potential errors are $O(Zj/(NL))=o(jH)$. Hadamard gives $2E_P(N)\le (1+o(1))Z$. Thus

~~~math
 \begin{aligned}
        \|v_j\|^2&\le 2E_P(N)+O(d),
        \\ \mathcal B(v_i,v_j)&\le (1+o(1))d(i+j)H
                    -\ln|\mathop{\mathrm{Res}}(P_i,P_j)|\quad (i\ne j).
 \end{aligned}
~~~

Use the [weights at radial parameter zero](a-radial-saving-in-the-powered-discriminant-bound.md#choosing-the-weights), with $C=12^{-1/3}H^{-1/3}L\sim\ln d$, $R=\ln Y_0$, $l=R/C$ and $b_j=(R/Y_0)f(j/Y_0)$ at the retained primes. Write $W=l+\sum b_j$, $U=l+\sum j b_j$, $S=l^2+\sum b_j^2$. Their computation gives $W=O(1)$, $U=O(Y_0)$, $S\asymp l^2\asymp H^{2/3}$ and

~~~math
                 2l\sum b_j\ln j-2HWU=CS+o(CS).
~~~

Indeed this is equality for the optimizing tail in (4) there, with $HY_0\asymp CS$. Omitting boundedly many primes leaves the asymptotics unchanged. By Frobenius the resultants with $P$ have absolute value at least $j^d$. Hence

~~~math
  0\le\left\|l v_1+\sum b_j v_j\right\|^2
           \le (2E_P(N)-dC)S+o(ZS)=o(ZS)
~~~

where the upper bound on $E_P(N)$ and nonnegativity give both the first assertion in (3) and the vanishing relative squared norm.

Pair this sum with $\nu_A$ at $N$. Its pairing has size $o(lZ)$ by Cauchy–Schwarz since $`\|\nu_A\|^2=O(Z)`$. Each retained $P_j$ is coprime to $A$ by measure, so the potential comparisons and the folded resultant estimate give

~~~math
     \mathcal B(v_j,\nu_A)\ll dH+(\deg A)jH
             \qquad\text{as an upper bound}.
~~~

In fact $\delta_A=O(Z/N)=O(H)$. The weighted total upper bound is $O(dH+(\deg A)Y_0H)=o(lZ)$ by the strict degree saving. Thus $\mathcal B(v_1,\nu_A)\ge-o(Z)$. Replacing $\nu_A$ by $\mu_A$ costs at most $d\delta_A=o(Z)$ in this lower bound. This proves (3).

## Pulling back the fitted multiple

For the word at $\beta=\alpha^q$ use the native lattice cost $C_\lambda(i)$ at threshold $\lambda=\sqrt H$ on its initial $i$ positions, as in [the binary peak argument](ordinary-binary-sums-at-the-scalar-maximum-without-a-next-degree-hypothesis.md#the-binary-peak). Write $s_i=\ln|S_i(\beta)|/i$. For $m/2\le i\le m$ we have $s_i\asymp_q H$. The upper bound follows from the projection estimate above and the lower from [the ordinary atom bound (4)](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#ordinary-powers-and-their-largest-fiber) since $H_\beta=qH$. Also $h_i\gg H$ by the degree bound since $\ln i\sim\ln d$.

Apply [the codimension saving (1)](the-lattice-cost-of-ordinary-sums-below-the-square-root-of-the-degree-bound.md#a-comparison-at-the-original-width) to these native lists with auxiliary parameter $\lfloor H^{-1/6}\rfloor$. It lies below the allowed constant times $\min(s_i^{-1/5},h_i/s_i^2)$, and $\lambda\ge 10^4 s_i$ eventually. The greatest-rank minimizing codimensions are therefore $o(Z/L)$ since the excess there is at most $i s_i=O(Z)$. The lattices are nonzero and the codimensions are nonincreasing, so some $i=(1-o(1))m$ with $i<m$ has equal codimensions at $i,i+1$. By the [consecutive-width argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) and saturation, the minimizer at $i$ consists of all fitting multiples of a primitive $G$ divisible by $P_q$, of degree $D=o(Z/L)$. We have

~~~math
    \ln |S_m(\beta)|\ge (1-o(1))C_\lambda(m)
      \ge (1-o(1))\big((i-D)H_G+E_G(i-D)\big)
~~~

by [the low threshold bound (4)](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#a-low-threshold-for-arbitrary-lists) and monotonicity. Consequently $qH\le H_G=O(H)$, forcing $G$ to be monic up to sign with unit constant term. Also $E_G(i-D)=O(Z)$.

Put $N=i-D$, $B(T)=G(T^q)$ and $A=B/P$. Then $E_B(qN)=q E_G(N)$ exactly by splitting shifts by residue class. We have $H_A=O(H)$, $\deg A=o(Z/L)$ and $E_A(N)=O(Z)$. For the last assertion use $E_B(N)\le E_B(qN)$ and the [signed sum estimate after (4)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials) on the difference of the centered log moduli of $B$ and $P$.

Test $\mathcal L_B(qN)$ with the sum of the $q$ rotations of $\nu_P$ by multiples of $1/q$ in turns, adding the constant $\deg B-qd$ to bring the mass to $\deg B$. This is admissible since the cap is $qN+\deg B$. Each rotated density has the same pairing with $\mu_B$, by invariance. By (3) this pairing is at least $\mathcal B(\nu_P,\mu_P)-o(Z)$.

The sum of the pairings of distinct rotated densities is at most $o(Z)$. Indeed the potential comparisons replace each by its rotated root measure for an upper bound at cost $O_q(d\delta_P)=o(Z)$. The rotated root sets of $P$ are disjoint by preservation of degree at $q$. Folding each pair bounds their total pairing above by $O_q(dH)$ minus the log absolute product of the ordered cross resultants. This is the same pairwise modulus inequality as in [the folded bound (8)](linear-binary-averages-at-a-degree-record.md#a-lower-bound-for-the-finite-excess). Although individual rotations use coefficients in the cyclotomic field, that product is a nonzero rational algebraic integer by Galois invariance. Constants have zero pairing. The test thus gives

~~~math
        q E_G(N)+qD/2\ge\mathcal L_B(qN)
                    \ge q\mathcal L_P(N)-o(Z)
                    \ge (q/2-o(1))Z .
~~~

Thus $E_G(N)\ge (1/2-o(1))Z$, which proves (2) since $(i-D)H_G\ge qmH-o(Z)$.

## The same periodic coloring at one prime

Take $r=\lfloor Z/(2H)\rfloor$ and bit length $n=\lceil 8 Z/H\rceil$. The [reduction argument at degree records](linear-binary-averages-at-a-degree-record.md#determinants-and-reductions-at-this-width) supplies a prime $p$ of this bit length and a reduction $x$ of $\alpha$ of order at least $n$. All binary partitions through $n$ lift since $d\ln n+nH<\ln p$. In particular every progression in our two blocks has the same binary count in characteristic zero and at $x$.

In either block every residue class modulo $q$ has $\lfloor r/q\rfloor$ or $\lceil r/q\rceil$ positions, with step $q$. By (2) its binary log count is $(1+o(1))Z$, as is the log count of the full block. The full two-block log count is $(3/2+o(1))Z$. With $B$ now denoting the first block's binary sums, the upper bounds for digits through three give $\ln |B-B|,\ln |B+B-B|\le(1+o(1))Z$ since these sets are translates of the corresponding enlarged digit sets. The [finite signed intersection bounds (2)](a-fixed-number-of-colors-on-two-adjacent-binary-blocks.md#the-easy-direction-and-a-finite-estimate) give

~~~math
      (2q-3/2-(2q-2)-o(1)) Z\le\ln I_q
                                  \le (2-3/2+o(1)) Z.
~~~

This proves (1). Changing the color origin in either block only permutes its labels. No uniformity in growing $q$ is asserted.
