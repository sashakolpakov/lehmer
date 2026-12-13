# What the central swap spectrum measures at every prime

Let $n=\lfloor\log_2 p\rfloor$. Write $Y$ for the number of distinct binary sums of $1,x,\ldots,x^{n-1}$ in $\mathbb F_p$, where $x$ has multiplicative order at least $2n$. Sample a difference of two binary words and fix its unordered digits in each adjacent pair, along with any unpaired last digit. Write $h$ for the indicator of a return on this orbit of orientations. Assume the orbit admits at least one return. For an unequal digit pair, its orientation is a fair bit. The spectral law gives each set $S$ of unequal pairs probability $|\widehat h(S)|^2/\mathbb E h$. [Adjacent-swap operator and its orbit decomposition](how-many-ordinary-collisions-can-survive-local-shuffles-of-the-powers.md)

Choose any mask $A$ of $J\ge1$ unequal pairs. The same formula governs dense and sparse masks. Write $U_A=J-2|S\cap A|$. In a uniform returning orientation $d$, let $m_A(d)$ count the unordered pairs of sites in $A$ whose two individual swaps have opposite changes in the word sum. Set $V_A(d)=J+2m_A(d)$. The opposite pairs are disjoint, so $J\le V_A(d)\le2J$. At every such prime,
```math
 \mathbb E U_A=0,\qquad \mathbb E U_A^2=\mathbb E_d V_A(d).
```
For each fixed even $r\ge4$ and each fixed odd $s\ge3$, uniformly in the prime, mask and returning orbit,
```math
 \mathbb E (U_A/\sqrt J)^r
   =(r-1)!!\,\mathbb E_d (V_A(d)/J)^{r/2}+O_r(J^{-1}),\qquad
 |\mathbb E (U_A/\sqrt J)^s|=O_s(J^{-1/2}).
```
Consequently whenever the measured variance $V_A(d)/J$ converges in distribution to $V$ along growing masks, the centered swap degree $U_A/\sqrt J$ converges in distribution to $`\sqrt V\,G`$, with $G$ an independent standard normal. Bounded Gaussian variances ensure that the limiting moments determine the law.

**A test using just two swaps.** If $\mathbb E U_A^2>J$ on one orbit, then $Y\ge\exp(cn)$ for an absolute $c>0$ at every sufficiently large prime. On a density-one set of primes, the same finite test gives $Y\ge p/(\log_2 p)^3$, simultaneously for every eligible mark. In particular at these primes every mark below this support threshold has standard Gaussian central moments on every growing mask. This controls the central scale. The exponentially small mass required at $S=\varnothing$ does not follow from these fixed moments.

## Counting the simultaneous switches

Write $b_j(d)$ for the effect of swapping unequal pair $j$, divided by the common nonzero factor $1-x$. These residues have the form $\pm a_j x^{2j}$, with $`a_j\in\{1,2\}`$. The order assumption makes the $x^{2j}$ distinct up to sign. Thus a site has at most one opposite partner. The Walsh autocorrelation identity, obtained by expanding $h$ in the orthonormal characters of the orientation cube, gives for each $T\subseteq A$
```math
 \mathbb E_S (-1)^{|T\cap S|}
     =\frac{\mathbb E_d^{\rm all} h(d)h(d\oplus T)}{\mathbb E_d^{\rm all}h(d)}
     =\Pr_{d\mid h}\left(\sum_{j\in T}b_j(d)=0\right).
```
Fix a returning $d$. Compare this last indicator with the even-multiplicity rule obtained by giving opposite partners a shared fair sign and every unpaired coordinate its own independent fair sign. The two quantities coincide whenever all sites of $T$ can be paired into opposites, or the modular sum is nonzero. The model sum of signs has variance $V_A(d)$.

For fixed $t$, the number of labeled minimal vanishing sums on $t$ distinct sites in $A$, with coefficients from $`\{\pm1,\pm2\}`$, is $O_t(J)$. To see this, translate the smallest index to zero. The small-cell proof for powers of $x^2$ bounds the number of possible offset lists by a constant at logarithmic width. In that proof fix the coefficient list, replace the row one-norm bound $t$ by $2t$, choose $K=t!(2t)^t$, and choose the cell width $\lfloor c_t\log p\rfloor$ with $2tc_t\log K<1$. The minors and the lift then have the same properties. The fixed nonzero coefficients multiply the coefficients in the nondegenerate unit equation. The order of $x^2$ exceeds the largest offset, so distinct offsets give distinct powers in the lift. The translated anchor has at most $J$ choices. The finitely many coefficient lists cost a constant depending only on $t$. [Small-cell lifting proof](../../solved-conjectures/research/lehmer-mahler-measure/gaussian-spectral-moments-of-short-geometric-progressions-in-every-prime-field.md#lifting-short-cells-with-arbitrary-relative-phases) · [Evertse, Schlickewei and Schmidt, Theorem 1.1](https://annals.math.princeton.edu/2002/155-3/p04)

Expand $U_A^r$ and let $T$ be the $t$ indices of odd multiplicity in a monomial. If the modular rule differs from the shared-sign model, partition $T$ into minimal vanishing subsums. Each block has at least two positions, and some block has at least three. There are at most $\lfloor(t-1)/2\rfloor$ blocks and $O_r(J)$ choices per block. The remaining $r-t$ occurrences can be added in pairs with at most $O_r(J^{(r-t)/2})$ choices. Thus exceptional terms contribute $O_r(J^{\lfloor(r-1)/2\rfloor})$. All comparisons are uniform in $d$. For the independent weighted signs of the model, whose weights are one or two, the odd moments vanish. In an even moment all pairings give $(r-1)!!V_A(d)^{r/2}$ with overcount $O_r(J^{r/2-1})$ from indices used at least four times. For $r=2$ both moment calculations agree exactly. Averaging over $d$ gives the formulas above.

## How an excess variance bounds the original support

An opposite pair has distinct magnitudes, so $x^{2s}$ is one of $\pm2,\pm1/2$ for some $1\le s<n/2$. The all-prime bound for a rational power hit applies with height three and exponent below $n$, giving $\log Y\ge cn$. [Rational-return estimate, equation (2)](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md)

For the density-one estimate fix a dyadic interval $X=2^n\le p<2X$. Let $B$ run through the $O(n)$ binomials $T^{2s}\pm2$ and $2T^{2s}\pm1$ in this range. For any two independent fair $n$-bit words form their difference polynomial $D$. If $D\ne0$, remove any power of $T$ and adjust its sign. The result is monic with constant term $\pm1$, including the possible constant $1$. All of its roots are algebraic units. No root of $B$ is an algebraic unit, since a positive power equals $\pm2$ or its reciprocal. Thus $`\mathop{\mathrm{Res}}(D,B)`$ is a nonzero integer for every $B$. The untrimmed polynomial also has nonzero resultant since $B(0)\ne0$. Hadamard's inequality on the Sylvester matrix gives
```math
 |\mathop{\mathrm{Res}}(D,B)|\le (\sqrt n)^{\deg B}(\sqrt5)^{\deg D}.
```
For fixed $D\ne0$ and $B$ only $O(\log(n+1))$ primes in the interval divide this integer. Any simultaneous modular root requires such a divisor. For each prime maximize the nontrivial collision probability over all roots of all indicated binomials, taking zero if there are none. Bounding the maximum by the probability of the union over the admissible marks and summing first over primes, then averaging over $D$, gives
```math
 \sum_{X\le p<2X}\max_{x:\exists B,\ B(x)=0}
        \Pr(D\ne0,\ D(x)=0)\ll n\log(n+1).
```
The diagonal event has probability $2^{-n}$. The total collision probability $\rho_x$ satisfies $Y\ge1/\rho_x$. The number of primes in the interval where $\rho_x>n^3/p$ for some eligible mark is $O(X\log(n+1)/n^2)$ by the last sum. This is a vanishing fraction of the primes in every dyadic interval, yielding the asserted density-one bound.

At $p=131$, the mark $x=103$ has order $130$ and $Y=107$ at width seven. The orbit containing $(-1,1,-1,0,0,1,-1)$ admits simultaneous switches of its first two pairs. The exact computation below compares Walsh autocorrelations with return counts over every mask on this orbit. [Exact finite check](verify_central_swap_fluctuations.py)
