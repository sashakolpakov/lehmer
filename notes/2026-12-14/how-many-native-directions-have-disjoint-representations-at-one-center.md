# How many native directions have disjoint representations at one center?

Let $F(x)=\sum_{i=0}^{n-1}x_i\alpha^i$ for binary words $x$, where $\alpha$ is an algebraic unit of degree $d$ and $R=\mathbb Z[\alpha]$. Put $Y=|\mathop{\mathrm{im}}F|$ and $\rho=\ln(Y)/n$. Fix $s\ge2$, $K=2^s-1$, and $\eta=2/(K+1)$. Write $L=\lfloor n/d\rfloor$ and suppose $L\ge1$. For any nonempty exact fiber $A$ of $F$, put $r=\ln(2^n/|A|)$ and write $a$ for its native endpoint.

There is one reference word $x\in A$ giving at least
```math
       \frac18\left(\frac{\eta^2 Ld}
                   {\pi e\,[Kr+\ln(2Y)]}\right)^{d/2}              \tag{1}
```
distinct targets $c\in R$, with zero allowed in the count. Each nonzero target has $K$ pairwise disjoint signed representations on the original positions. With the signs $(-1)^{x_i}$ fixed at every position, exactly specified blocks give $(K+1)/2$ representations of $c$ and $(K-1)/2$ representations of $-c$. By switching whole blocks in $x$, one reaches every endpoint
```math
              a+jc,\qquad -(K-1)/2\le j\le(K+1)/2.                  \tag{2}
```
For every one of these endpoints $b$, the original exact fiber satisfies
```math
             |F^{-1}(b)|\ge
                 \frac{2^n e^{-(K+1)r}}{8(K+1)Y}.                    \tag{3}
```
The count concerns distinct native values $c$. Several may generate the same rational line. At an original eligible prime input the same distinctness and the fiber sizes in (2) hold after transfer. Indeed every $a+c$ is an actual binary endpoint, and all equalities between binary endpoints are preserved. [Short-power-list transfer](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

For a largest fiber $r\le\ln Y$. If $n\ge2d$, (1) is at least
```math
             \frac18\left(
                 \frac{2}{\pi e(K+1)^2(K+2)\rho}
                         \right)^{d/2}.                              \tag{4}
```
In particular the logarithm of the number of targets, divided by $d$, diverges whenever $K^3\rho\to0$. This improves the parity count at a common center by measuring the actual targets on the full dual torus. Conversely, an upper bound of $C^d$, $C\ge1$, on the number of targets allowed by (2), (3) and the disjoint representations at each reference in even one largest fiber implies
```math
                   \rho\ge
             \frac{1}{32\pi e (K+1)^2(K+2)C^2}.
```
This last rate holds also for $n<2d$, when a set of $\min(n,d)$ independent powers already gives $\rho>(\ln2)/2$. The positive bound applies even when the allowed number of common targets grows exponentially in the degree.

## Choosing a reference with large destination fibers

Consider independent uniform binary words $x,u_1,\ldots,u_s$. The event $E$ requires that $x\oplus\bigoplus_{j\in S}u_j\in A$ for every proper subset $S$ of $[s]$. Its probability is at least $e^{-(K+1)r}$ by successive Cauchy–Schwarz, counting the full cube. Group the sites by their row $(u_{1,i},\ldots,u_{s,i})$. On $E$, the sums of $(-1)^{x_i}\alpha^i$ on nonzero rows are $c$ on odd rows and $-c$ on even rows, for a common $c$. This follows by Walsh inversion from the equal sums at the proper vertices. In particular
```math
        c=(-1)^{s-1}\sum_i(-1)^{x_i}\alpha^i\prod_{j=1}^s u_{j,i}.
```
[Exact cube identity and disjoint representations](how-many-higher-binary-digits-occur-in-a-single-signed-return.md#disjoint-representations-of-one-nonzero-value)

For each integer $j$ in (2) prescribe in advance a list of $j$ odd rows if $j\ge0$, or $-j$ even nonzero rows otherwise. The corresponding switch $y_j$ flips the sites in these rows. With $x,u_1,\ldots,u_s$ independent, each $y_j$ is uniform over all binary words, since the positions to flip are independent of $x$. For a uniform word the probability of lying in a fiber of size less than $2^ne^{-T}$ is at most $Y e^{-T}$. Choose $T=(K+1)r+\ln(8(K+1)Y)$. The unconditional probability that some switch violates (3) is at most $e^{-(K+1)r}/8$.

Given $x\in A$, write $p_x$ for the conditional probability of $E$ with that word fixed, and $b_x$ for the probability of $E$ and at least one bad switch. Averaging on $A$ gives $\mathbb E p_x\ge e^{-Kr}$ and $\mathbb E b_x\le e^{-Kr}/8$. References with $p_x<e^{-Kr}/2$ contribute at most half the former lower bound. Those with $b_x>p_x/2$ contribute at most $2\mathbb E b_x$. Choose one of the remaining references. Then $p_x\ge e^{-Kr}/2$ and at least half the allowed cubes have all switches passing (3).

## Fourier concentration of the exact common target

Let $\mu$ be the conditional distribution of $c$ on $E$ with this $x$. Integrate its characters over the dual torus of $R$, with probability Haar measure. For a character indexed by $\theta$ put $t_i=\langle\theta,\alpha^i\rangle\in\mathbb R/\mathbb Z$, with $`\|t_i\|`$ the distance to an integer. Then
```math
       |\widehat\mu(\theta)|
        \le 2 e^{Kr}\prod_i
             \left(1-\eta(1-|\cos(\pi t_i)|)\right)^\eta
        \le 2\exp\!\left(Kr-2\eta^2\sum_i\|t_i\|^2\right).          \tag{5}
```
Before dividing by $p_x$, the integrand is the product of the phase of the displayed formula for $c$ and the proper-vertex constraints. Assign each constraint to one absent direction. Apply Cauchy–Schwarz $s-1$ times, dropping the bounded factors that omit the current direction and introducing two independent copies of it. In the final direction the phase at each site has multiplier equal, up to sign, to the product of the previous $s-1$ bit differences. The remaining constraint factors are independent of the last direction. When the product is nonzero, averaging the last fair bit gives a factor of modulus $|\cos(\pi t_i)|$. The nonzero events are independent across sites, each of probability $2^{1-s}=\eta$. Take the $2^{s-1}$-st root and use $p_x\ge e^{-Kr}/2$. The second bound uses $`1-|\cos(\pi t)|\ge2\|t\|^2`$.

For $u>0$, Haar measure satisfies
```math
  \Pr_\theta\left(\sum_i\|t_i\|^2\le uLd\right)
                               \le(2\pi e u)^{d/2}.                  \tag{6}
```
On each of $L$ disjoint consecutive power bases the $d$ torus coordinates are independent uniform. For $v>0$, apply Hölder across these bases to $`\exp(-v\sum_i\|t_i\|^2/L)`$. Its integral is at most $`(\int_{-1/2}^{1/2}e^{-v z^2}\,dz)^d\le(\pi/v)^{d/2}`$. Markov's inequality with $v=1/(2u)$ proves (6).

Take $u=[Kr+\ln(2Y)]/(2\eta^2 Ld)$. Parseval using the trivial bound one on the region (6) and (5) outside it gives
```math
         \sum_c\mu(c)^2\le(2\pi e u)^{d/2}+Y^{-2}.
```
Here $Y\ge(1+L)^d$ by counting independently indexed sublists of the $L$ bases with the deletion and contraction bound. Also $Y\ge2^d$ gives $2\pi e u\ge1/L$, so $Y^{-2}\le(2\pi e u)^{d/2}$. As the good switches have conditional probability at least one half, Cauchy–Schwarz bounds their number of distinct common targets below by $1/(4\sum_c\mu(c)^2)$. This gives (1). For (4) use $Ld\ge n/2$ and $Kr+\ln(2Y)\le(K+2)\ln Y$. [Independent-sublists lower bound for power bases](../2026-12-13/the-first-extra-binary-equality-modulo-an-integer.md#bounds-at-every-modulus)

## A single target at several gcd tests

The same reference works after reducing its good targets modulo any positive integer $q\ge2$. Put $u=[Kr+\ln(2Y)]/(2\eta^2 Ld)$ as above and $b=q\sqrt{u}$. The number $N_q$ of distinct reduced targets satisfies
```math
        N_q\ge
         \frac{q^d}{4\left[e^{bd}(1+\sqrt{\pi b})^d+q^d/Y^2\right]}.
                                                                    \tag{7}
```
Indeed (5) remains valid on the finite character group of $R/qR$. In (6) the one-dimensional Gaussian integral is replaced by an equally spaced mean. Splitting the decreasing Gaussian profile on either side of zero bounds this mean by $1/q+\sqrt{\pi/v}$. Markov's bound for the low-energy region is now $[e^{v u}(1/q+\sqrt{\pi/v})]^d$. Set $v=q/\sqrt u$ and use finite Parseval, keeping the same $Y^{-2}$ bound on the complementary region. At least half the conditional mass still comes from cubes passing (3), which proves (7).

In a largest fiber take $d\to\infty$ and $K^3\rho\to0$. For any fixed finite list of primes take $q$ to be their product. Then $b\to0$ and $Y\ge(1+L)^d$ with $L\to\infty$. Thus at least $q^d\exp(-o(d))$ residue classes are represented by good targets at the same reference. This means that the loss in logged cardinality is $o(d)$.

Let $f$ be the minimal polynomial of $\alpha$. **One actual common target $c$** can be chosen with
```math
        \max_{\ell\mid q}\deg\gcd(\bar f,\bar c)=o(d),
                                                                    \tag{8}
```
where $c$ is written in the integral power basis and $\bar c$ is its representative of degree less than $d$ in $\mathbb F_\ell[T]$. To see this, the number of monic divisors of a degree-$`d`$ polynomial over each fixed $\mathbb F_\ell$ is $\exp(o(d))$ uniformly in the polynomial. Separate irreducible factors of degree at most $h=\lfloor(\log_\ell d)/2\rfloor$ from the rest. There are at most $2\sqrt d$ possible low-degree factors, each with at most $d+1$ multiplicity choices. The total multiplicity of the higher-degree factors is at most $d/(h+1)$, giving at most $2^{d/(h+1)}$ choices. For any monic divisor of degree $g$, the proportion of degree-below-$`d`$ residues that it divides is exactly $\ell^{-g}$. For each fixed $\epsilon>0$, the Chinese remainder theorem and a union bound therefore make the proportion with gcd degree at least $\epsilon d$ at any listed prime at most $\sum_{\ell\mid q}\ell^{-\epsilon d}\exp(o(d))$. This is smaller than the proportion in (7) for all large $d$. Minimizing the maximum gcd degree over the good targets proves (8).

For $g=\deg\gcd(\bar f,\bar c)$, the first $d-g$ shifts $\bar c,T\bar c,\ldots,T^{d-g-1}\bar c$ are independent modulo $\bar f$ because the annihilating polynomial of $\bar c$ is $\bar f/\gcd(\bar f,\bar c)$. Thus a single target with disjoint representations supplies $d-o(d)$ independent shifts at each of the chosen primes. The assertion concerns the algebraic residue ring; shifting its representation by $a$ positions increases its width by $a$.

The factor $K^3$ in the rate test comes from $K$ proper-vertex conditions and the $\eta^2$ Fourier exponent in (5). Neither the disjointness nor the lower bound on all destination fibers currently yields a degree-uniform $C^d$ upper bound on the hard family.
