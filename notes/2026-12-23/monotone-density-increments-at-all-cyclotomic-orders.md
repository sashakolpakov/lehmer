# Monotone density increments at all cyclotomic orders

## The degree of a minimizing multiple

Let $s\to0$, $L=\ln(1/s)$, $X\to\infty$ and $g\asymp X/s$ an integer. Take a monic integral polynomial $G=FC$ with unit constant term, where $C$ is its full cyclotomic part, with repetitions. Write $D=f+a$ for the degrees of $G,F,C$ respectively, and assume $f>0$. For a monic polynomial $U$ write $`d_U=\deg U`$, $`H_U=\ln M(U)`$ and

~~~math
  t_W(U)=(W-d_U)H_U+E_U(W-d_U)
~~~

for the log volume of its first $`W-d_U`$ coefficient shifts in the Hermitian metric. Thus $`E_U`$ is the shift excess. Write $r$ for the number of distinct positive absolute logarithmic heights of the roots of $F$, and put $J=1+(\ln r)/L$. Assume

~~~math
   D\ll X/L,\qquad H_G\ll s,\qquad E_G(g)\ll X.
                                                                         \tag{1}
~~~

**Theorem.** If

~~~math
                 E_G(g)\le E_F(g+a)+O(Xs^{1/3}),
                                                                         \tag{2}
~~~

then

~~~math
       \boxed{\displaystyle D\ll\frac XL\min(1,J^2s^{1/3}).}          \tag{3}
~~~

In particular $D\ll Xs^{1/3}/L$ for $\ln r=O(L)$. The constants in (3) may depend on those in (1), (2) and the comparison of $g$ with $X/s$. Condition (2) holds for the [minimizing multiple](a-logarithmic-factor-between-power-loss-and-doubling.md#a-recurrence-at-a-fraction-of-the-available-length) in width $g+D$ at price $`\lambda\ge H_G`$. Indeed the fitting shifts of $F$ retain the required nontorsion factor and give $`E_G(g)+(\lambda-H_G)a\le E_F(g+a)`$.

There is no restriction on the number or size of the prime valuations of the cyclotomic orders. Distinct primes can send some of the heights to the same value. We use a matching to choose the factors to compare at each prime, then estimate their outputs inside one least common multiple.

The [total nontorsion degree estimate (1)](the-total-nontorsion-degree-from-expansion-on-prime-exponents.md#the-bound-for-any-collection-of-heights) gives

~~~math
                            f\ll XJs^{1/3}/L .                         \tag{4}
~~~

Indeed at width $g+D$ its log volume is $O(X)$ and its rate is $O(s)$, so its log reciprocal rate is at least $L-O(1)$. Put $N=\lceil s^{-1/3}\rceil$. We prove $`E_C(g)\ll XJ^2/N`$ for $J\le c\sqrt N$ with $c>0$ sufficiently small. For larger $J$ the degree bound (3) follows from (1).

## Monotonicity at a fixed cap

Use the [circle formulas (3)–(4)](sorting-the-powered-layers-through-all-cyclotomic-orders.md#a-mixed-estimate-with-a-bound-on-the-number-of-levels). Write $`V(x)=-\ln|2\sin\pi x|`$ on the unit circle, $`\mathcal B(\mu,z)=\int (V*\mu)z`$ and $`\|z\|^2=\mathcal B(z,z)`$. The root measure $`\mu_U`$ sums the Poisson probabilities of the roots folded into the closed disk, with point masses on the boundary. For integral width $w$ sufficiently large compared with $`d_U`$, write

~~~math
 \begin{aligned}
  \mathcal L_U(w)&=\max_{0\le z\le w+d_U,\ \int z=d_U}
             \left(\mathcal B(\mu_U,z)-\tfrac12\|z\|^2\right)
            \in [E_U(w), E_U(w)+d_U/2],
  \\ \mathcal L_U(w)&=w\delta+\tfrac12\|\eta\|^2,\qquad
          V*(\mu_U-\eta)=h-\delta,\qquad h\ge0,\qquad \int h=\delta .
 \end{aligned}                                                         \tag{5}
~~~

Here $\eta$ is the unique maximizing density, by strict concavity at fixed mass using Fourier coefficients. Write $`B=w+d_U`$ for the cap. Then $(B-\eta)h=0$ almost everywhere, since (5) gives $\int h\eta=B\delta$. The empty product has zero data.

**Lemma.** At a common integral cap $B$, increasing the root measure from $`\mu_1`$ to $`\mu_2\ge\mu_1`$ increases both $h$ and $\eta$ almost everywhere, assuming both widths satisfy (5).

For the proof put $`u=h_2-h_1`$ and use the Poisson semigroup $`P_t`$ with multipliers $`e^{-t|k|}`$. Since $`\widehat V(k)=1/(2|k|)`$ for $k\ne0$ and the measures on the right have total mass zero,

~~~math
       \frac2t(u-P_tu)
         =\frac1t\int_0^t P_v(\mu_2-\mu_1+\eta_1-\eta_2)\,dv .
                                                                         \tag{6}
~~~

The negative part $`u_-`$ is continuous and bounded. Convolutions of $V$ with bounded densities are continuous, and any remaining singularities of $u$ are positive logarithmic poles. Integrate (6) against $`u_-`$ and let $t\downarrow0$. The right side tends to a nonnegative value, since $`u<0`$ forces $`h_1>0`$ and $`\eta_1=B`$ almost everywhere there. By positivity of $`P_t`$ the left side is at most

~~~math
           -\frac2t\sum_k(1-e^{-t|k|})|\widehat{u_-}(k)|^2 .
~~~

Thus $`u_-`$ is constant. A positive constant would force $`\eta_1=B`$ almost everywhere despite its smaller mass. Hence $u\ge0$. On $u>0$ we have $`\eta_2=B`$ almost everywhere. On $u=0$ the left side of (6) is nonpositive. The right side tends almost everywhere to the density of $`\mu_2-\mu_1`$ plus $`\eta_1-\eta_2`$ by Poisson convergence at Lebesgue points, with the finitely many atoms omitted. This proves the lemma.

For an ordered factorization of a polynomial, take successive partial products at the same cap, starting with one. Differences of the data in (5) give to each factor $U$ a density $z$ and a number $e$ with

~~~math
     z\ge0,\qquad \int z=d_U,\qquad V*(\mu_U-z)=h'-e,
            \qquad h'\ge0,\qquad\int h'=e .
                                                                         \tag{7}
~~~

The densities sum to the final optimizer, and the errors $e$ sum to its $\delta$. We call these differences increments. They need no separate optimality. For a nonnegative density $y$,

~~~math
  -e\int y\le \mathcal B(\mu_U-z,y)\le e\|y\|_\infty .
                                                                         \tag{8}
~~~

The lower bound holds against any positive measure by continuity off the positive poles. In particular for a coprime monic polynomial $P$ the [folded resultant estimate](sorting-the-powered-layers-through-all-cyclotomic-orders.md#a-mixed-estimate-with-a-bound-on-the-number-of-levels) gives

~~~math
    \mathcal B(z,\mu_P)
       \le d_P(H_U+e)+d_U H_P-\ln|\mathop{\mathrm{Res}}(U,P)|.
                                                                         \tag{9}
~~~

For algebraic integer coefficients the last term is nonpositive after averaging over embeddings. Sums of any subset of increments satisfy (7) for the corresponding product.

## Matching the input heights

Take $N$ distinct primes in $[Q,2Q]$, $Q=N^2$, possible by the prime number theorem. Let $\mathcal H$ be the height set of $F$. For every nonempty $A\subseteq\mathcal H$, the [expansion estimate (1)](expansion-of-height-sets-by-distinct-primes.md#expansion-of-height-sets-by-distinct-primes) applied to its indicator gives

~~~math
              |\{qh:h\in A,\ q\text{ selected}\}|\gg N|A|/J .
~~~

Indeed $\ln r\ll\sqrt N\ln N$, so $`\ln(2+N/\ln(2|A|))\gg\ln N\asymp L`$. By Hall's theorem applied to $K$ copies of each height, with $K\asymp N/J$ a sufficiently small fixed multiple rounded down, we can assign $K$ distinct primes to each height with all assigned products $qh$ distinct. Let $`F_q`$ consist of the factors of $F$ at heights assigned to $q$, keeping all multiplicities. These are integral since height is constant on conjugacy classes. Thus

~~~math
                          \prod_q F_q=F^K .
~~~

Put $v=g-\lfloor gs^{1/3}\rfloor$, $`Z=\mathcal L_F(v)`$, $`Y=E_C(g)`$. We may assume $a>0$, and $Y\gg aL$ by disjoint unimodular power bases, since $g/a\gg L/s$. Let $\nu$ optimize $F$ at $v$. At cap $K(v+f)$ the optimizer for $F^K$ is $K\nu$ by scaling (5), and its error is $`K\delta_F\le KZ/v`$. Split this optimizer into increments $`\nu_q,e_q`$ for $`F_q`$. In particular

~~~math
              \sum_q\nu_q=K\nu,\qquad \sum_q e_q\le KZ/v .
                                                                         \tag{10}
~~~

## One output for all assigned factors

For every selected prime apply the [sorted construction (1)](sorting-the-powered-layers-through-all-cyclotomic-orders.md#one-polynomial-for-a-prime) to $F$ and $`F_q`$, with the same rotations through the largest $q$-adic valuation occurring among the orders of $C$. Denote the two outputs by $`R_q`$ and $`U_q`$. Each comparison preserves divisibility, so $`U_q\mid R_q`$. Every transformed root has height $q$ times its original height. Thus the $`U_q`$ are pairwise coprime, and

~~~math
             \prod_q U_q\mid R=\mathop{\mathrm{lcm}}_q R_q,
        \qquad d_R\le Nf\ll JX/L,\qquad H_R\le 2NQ H_F .
~~~

We work simultaneously at each embedding of one cyclotomic field containing all coefficients. Angular brackets denote their uniform average. All displayed degree, height and divisibility bounds hold at each embedding.

Take $w=\lfloor JX\rfloor$. By (4), $`w\gg Ld_R`$ and $2qw\le v$ eventually since $J/N=o(1)$. The [gcd and lcm comparison (3)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations) at width $2w$ has nonnegative averaged resultant cost at every step. Consequently

~~~math
  \langle\mathcal L_R(w)\rangle
   \le \langle t_{2w}(R)\rangle+d_R/2
   \le \sum_q t_{2qw}(F)+d_R/2\ll N(X+Z).
                                                                         \tag{11}
~~~

Here we used the sorted volume bound on each $`R_q`$, monotonicity of $`E_F`$ and $`qwH_F\ll X`$. In particular the optimizer $\tau$ of $R$ has $`\langle\|\tau\|^2\rangle\ll N(X+Z)`$ and $`\langle\delta_R\rangle\ll (N/J)(1+Z/X)`$. Split it at cap $`w+d_R`$ into increments $`\tau_q,e'_q`$ for the $`U_q`$, followed by the remaining quotient. This gives $`\sum_q e'_q\le\delta_R`$ pointwise in the embedding. We only use the norm bound in (11) for the whole output.

## One cap for all the cyclotomic orders

Fix a selected prime $q$. Write $`C=\prod_l\Phi_l^{c_l}`$ and put

~~~math
    k_j=q^j,\quad D_j=\prod_{q\nmid l}\Phi_l^{c_{k_j l}},\quad
    B_j(T)=D_j(T^{k_j}),\quad a_j=d_{B_j},\qquad
    C_q^+=\prod_{j\ge0}B_j=C C_q^- .
~~~

By the [completion estimate (6)](sorting-the-powered-layers-through-all-cyclotomic-orders.md#completing-the-cyclotomic-factors),

~~~math
       d_{C_q^-}\ll a/q,\qquad \mathcal L_{C_q^-}(g)\ll Y/q,
                 \qquad \mathcal L_{C_q^+}(g)\ll Y .                 \tag{12}
~~~

This part uses no bound on the number of levels. Indeed the products $`\prod_l\Phi_l^{c_{q^i l}}`$ for $i\ge1$ multiply to $`C_q^-`$. Their successive costs at $g$ decrease by a factor $O(1/q)$ by the powered layers and width comparison since $\ln(g/a)\gg L$ and $\ln q\asymp L$. The sum of the square roots of these costs is $O(\sqrt{Y/q})$.

Choose $`b=\lfloor C_1 J^2 X N^2\rfloor`$ with large fixed $`C_1`$. Take $c$ in $J\le c\sqrt N$ small enough afterwards that $b\le g$. Since $b\gg XN^2$, the cap $`b+d_{C_q^+}`$ is admissible for the partial products. Add the nonconstant $`B_j`$ in **decreasing** order of $j$. Write $`\psi_j,\epsilon_j`$ for their increments. Every partial product through $`B_j`$ is a polynomial in $`T^{k_j}`$, as is the product just before adding it. By uniqueness in (5) both optimizers are invariant under rotation by $`1/k_j`$. Thus

~~~math
       \psi_j(x)=k_j\gamma_j(k_j x),\qquad
       \sum_j \psi_j\le b+d_{C_q^+},\qquad
       \sum_j\epsilon_j\ll Y/b .                                     \tag{13}
~~~

For the last bound use (5), (12) and $`E_{C_q^+}(b)\le E_{C_q^+}(g)`$. The nonnegative density $`\gamma_j`$ has mass $`d_{D_j}`$ and satisfies (7) for $`D_j`$ with error $`\epsilon_j`$. Indeed $`V*\mu_{B_j}(x)=(V*\mu_{D_j})(k_j x)`$ and $`V*\psi_j(x)=(V*\gamma_j)(k_j x)`$ by the sine product or Fourier expansion. This step keeps the **sum** of the potential errors bounded independently of the number of nonempty orders.

## Transfer through the assigned outputs

Write $M^{[k]}$ for the polynomial with all roots of $M$ raised to the $k$-th power, retaining multiplicities, and $`T_q`$ for pushforward by multiplication by $q$ on the circle. For the current $j$ put $`k=k_j`$. The [sorted divisibility (1)](sorting-the-powered-layers-through-all-cyclotomic-orders.md#one-polynomial-for-a-prime) on the **selected** source gives an algebraic integer polynomial

~~~math
       P_j(T)=\frac{U_q^{[k]}(T^q)}{F_q^{[k]}(T)},\qquad
       d_{P_j}\le qf,\qquad H_{P_j}\le kqH_F .
~~~

All its roots are nontorsion. Applying (9) to $`\gamma_j`$ and averaging over embeddings gives

~~~math
        \langle\mathcal B(\mu_{P_j},\gamma_j)\rangle
                                  \le a_j qH_F+qf\epsilon_j .
~~~

By the [transfer identity](sorting-the-powered-layers-through-all-cyclotomic-orders.md#transferring-a-level-through-the-sorted-output),

~~~math
 \mathcal B(\mu_{F_q},\psi_j)
     =\mathcal B(\mu_{U_q},k(T_q\gamma_j)(k\,\cdot))
                                   -\mathcal B(\mu_{P_j},\gamma_j).
~~~

Since $`T_q\mu_{D_j}=\mu_{D_j}`$, the density $`k(T_q\gamma_j)(k\,\cdot)`$ satisfies (7) for $`B_j`$ with error $`q\epsilon_j`$. Indeed pushforward multiplies the potential by $q$ after pushing forward the original potential, and the pullback with factor $k$ changes only its argument. Apply (8) first to $`\tau_q`$ and then to this density. The first term on the right is at least

~~~math
      \mathcal B(\tau_q,\mu_{B_j})-a_j e'_q-(w+d_R)q\epsilon_j .
~~~

On the left, sum first over $j$ and use (8) with $`\nu_q`$ against the **sum** in (13), then with the $`\psi_j`$ against $`\nu_q`$. This gives the upper bound

~~~math
     \mathcal B(\nu_q,\mu_{C_q^+})+(b+d_{C_q^+})e_q
                                          +f\sum_j\epsilon_j .
~~~

Combining, since $`d_R+f\ll w`$, gives

~~~math
  \mathcal B(\nu_q,\mu_{C_q^+})\ge
       \langle\mathcal B(\tau_q,\mu_{C_q^+})\rangle
       -O\left(b e_q+a\langle e'_q\rangle
                        +a Qs+QwY/b\right).                          \tag{14}
~~~

## Paying for the different completions

The correction $`C_q^-`$ depends on $q$. On the input side (9) bounds its pairing above by $`O((a/Q)(H_{F_q}+e_q))`$. On the output side the required direction is a lower bound. We use the entire optimizer $\tau$, whose norm we control, and subtract its complementary increments by (9). Specifically,

~~~math
 \begin{aligned}
    \langle\mathcal B(\tau_q,\mu_{C_q^-})\rangle
       &\ge \langle\mathcal B(\tau,\mu_{C_q^-})\rangle
                -O\left(\frac aQ\langle H_R+\delta_R\rangle\right),
    \\ \sum_q\langle\mathcal B(\tau_q,\mu_C)\rangle
       &\ge\langle\mathcal B(\tau,\mu_C)\rangle
                -a\langle H_R+\delta_R\rangle .
 \end{aligned}                                                        \tag{15}
~~~

In the first line the complement represents $`R/U_q`$ and in the second it represents $`R/\prod_q U_q`$. Both have only nontorsion roots. By (8) at the cyclotomic optimizers of width $g$, Cauchy–Schwarz, (11) and (12),

~~~math
 \begin{aligned}
  \langle\mathcal B(\tau,\mu_{C_q^-})\rangle
       &\ge -O\left(\sqrt{N(X+Z)Y/Q}+d_RY/(gQ)\right),
  \\ \langle\mathcal B(\tau,\mu_C)\rangle
       &\ge -O\left(\sqrt{N(X+Z)Y}+d_RY/g\right).
 \end{aligned}
~~~

Sum (14) over all $N$ primes and divide by $K$. By (10) the input pairing with $C$ becomes $`\mathcal B(\nu,\mu_C)`$. The two square roots just displayed give a total at most $O(\sqrt{(J^2/N)(X+Z)Y})$ since $N/K^2\asymp J^2/N$ and $N^3/(QK^2)\asymp J^2/N$. Also

~~~math
   \frac{\langle H_R+\delta_R\rangle}{K}\ll 1+Z/X,\qquad
   \frac{N Qw}{K b}\ll 1/C_1,\qquad
   \frac{d_R}{Kg}\ll \frac{J^2}{N^4L}.
~~~

Here $`H_R\ll NQs=O(1)`$ and $N/Q\le1$. The total input error from $`e_q`$ is $O(bZ/v)$, and $aNQs/K\ll a$. Thus with $\rho=J^2/N$ we obtain

~~~math
 \mathcal B(\nu,\mu_C)\ge
  -O\left(\sqrt{\rho(X+Z)Y}+C_1\rho Z+
       a(1+Z/X)+(C_1^{-1}+o(1))Y\right).                            \tag{16}
~~~

The implied constant is independent of $`C_1`$ for $b\le g$.

## Comparing the two energies

Use $\nu$ plus the optimizer for $C$ at width $g-v$ in (5) for $G$ at $g$. The masses and caps add. The [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) and the disjoint bases bound give $`E_C(g-v)\gg Y`$ since $\ln((g-v)/a)\gg\ln(g/a)$. The remaining mixed term is bounded below by $-aZ/v$ by (8). Consequently for a fixed $`c_2>0`$,

~~~math
       Z+c_2Y\le E_G(g)+D/2-\mathcal B(\nu,\mu_C)+aZ/v .              \tag{17}
~~~

Choose $`C_1`$ large so the term in $`Y/C_1`$ in (16) costs at most $`c_2Y/8`$. Then choose $c$ small so $\rho\le c^2$ makes the terms in $Z$ from (16) absorbable after the square inequality. Since $a\ll X/L$ and $Y\gg aL$, (17) first gives $Z+Y\ll X$.

Now by (2) and concavity,

~~~math
      E_G(g)\le E_F(v)+O\left(X\frac{g-v+a}{v}+Xs^{1/3}\right)
               \le Z+O(X/N).
~~~

Substitute in (17) to cancel $Z$. The square root in (16) now costs at most $`c_2Y/4+O(\rho X)`$, and $D=f+a\ll XJ/(NL)+a$. Absorbing the terms proportional to $a$ by $Y\gg aL$ yields $Y\ll\rho X$. Hence $a\ll XJ^2/(NL)$, which together with (4) proves (3).

## Distinct components of the height graph

In (3) we may replace $r$ by the largest component size of the following finite graph. Take the positive heights in $F$ as vertices. Join distinct $h,h'$ if $qh=q'h'$ for two primes in the list used for (4), or for two primes in the list used in the Hall argument. Fix these lists before defining the graph. Their choices in both proofs are independent of the number of heights.

Indeed for either list, the sets of products of primes and heights from distinct components are disjoint. In the proof of (4) apply the expansion inequality within each component, using the largest size in the denominator. The left sides sum to the same quantity bounded by [the single volume estimate (2)](the-total-nontorsion-degree-from-expansion-on-prime-exponents.md#the-bound-for-any-collection-of-heights). In the Hall step do the same with each subset intersected with each component. This gives both inputs with the smaller logarithmic loss, and all subsequent arguments use only those inputs and the resulting value of $J$.
