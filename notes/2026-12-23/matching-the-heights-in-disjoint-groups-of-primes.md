# Matching the heights in disjoint groups of primes

## The total degree

Let $s\to0$, $L=\ln(1/s)$, $X\to\infty$ and $g\asymp X/s$ an integer. Take a monic integral polynomial $G=FC$ with constant term $\pm1$, with $C$ its full cyclotomic part including repetitions. Write $D=f+a$ for the degrees of $G,F,C$ respectively, and assume $f>0$. For a monic polynomial $U$ let $`d_U`$ be its degree, $`H_U=\ln M(U)`$ and
$`t_W(U)=(W-d_U)H_U+E_U(W-d_U)`$
the log volume of its first $`W-d_U`$ coefficient shifts in the Hermitian metric. Let $r$ count the distinct absolute logarithmic Weil heights of the roots of $F$. Suppose

~~~math
   D\ll X/L,\qquad H_G\ll s,\qquad E_G(g)\ll X,
   \qquad E_G(g)\le E_F(g+a)+O(Xs^{1/3}).                             \tag{1}
~~~

The last comparison holds for a [minimizing multiple](monotone-density-increments-at-all-cyclotomic-orders.md#the-degree-of-a-minimizing-multiple) at price at least $`H_G`$.

**Theorem.** For integers $`m\ge m_0`$ with $`m_0`$ sufficiently large and a sufficiently small fixed $c>0$,

~~~math
     \boxed{\displaystyle
          m^3s\left(1+\frac{\ln r}{\ln m}\right)\le c
             \quad\Longrightarrow\quad
            E_C(g)\ll X/m,\qquad D\ll X/(m L).}                       \tag{2}
~~~

The constants may depend on those in (1) and in $g\asymp X/s$. In the estimate for $`E_C(g)`$ we take $m$ larger than a fixed constant. For bounded $m$ the degree estimate already follows from (1).

For example, put $J=1+(\ln r)/L$. If $J\le s^{-\theta}$ for fixed $0\le\theta\lt1$, choose $m$ a sufficiently small constant times $(sJ)^{-1/3}$ rounded down. Then $`\ln m\gg_\theta L`$, and

~~~math
                     D\ll_\theta X(sJ)^{1/3}/L .
~~~

The [nontorsion degree estimate](a-single-resultant-at-many-primes-and-the-entropy-of-the-heights.md#the-degree-estimate) gives $f\ll X/(mL)$ under (2). Indeed at $W=g+D$ we have $Ws\asymp X$ and $`t_W(G)=gH_G+E_G(g)\ll Ws`$. We take this as input below. What remains is to control the interaction with $C$ at the same scale. We can suppose $a>0$ and $m$ sufficiently large. In particular $`Y=E_C(g)\gg aL`$ by the [disjoint consecutive power bases](the-total-nontorsion-degree-from-expansion-on-prime-exponents.md#the-bound-for-any-collection-of-heights), since $g/a\gg L/s$.

## A matching with separate outputs in each group

Put

~~~math
       M=\left\lceil1+\frac{\ln r}{\ln m}\right\rceil,
       \qquad N=m M,\qquad Q=\frac{L}{sm}.
~~~

Take $N$ distinct primes in $[Q,2Q]$ and partition them arbitrarily into $M$ groups of $m$ primes. Indeed $\ln Q\asymp L$ by (2), and the prime number theorem gives $\gg 1/(sm)\gg m^2 M$ primes. Also $Q\ge m^2$.

For every height $h$ in $F$ we can assign $K\asymp N$ distinct primes to $h$ so that **within a group** all assigned products $qh$ are distinct. The same product may appear in several groups.

To prove this, let $A$ be any nonempty subset of the heights and choose $h$ uniformly from $A$. As in the [height expansion proof](expansion-of-height-sets-by-distinct-primes.md#passing-to-heights-and-multiplicities), record the coset $O$ under multiplication by integer powers of the selected primes, then the unique exponent vector relative to a fixed representative of that coset. Write $`V_i`$ for the block of exponents belonging to group $i$. For $h\in A$ let $`A_i(h)`$ be its fiber with $O$ and all blocks other than $i$ fixed. Conditional on these data, $h$ is uniform on the fiber. Hence by the chain rule and conditioning,

~~~math
  \frac{1}{|A|}\sum_{h\in A}\sum_{i=1}^M\ln |A_i(h)|
      =\sum_i\mathcal H(V_i\mid O,(V_j)_{j\ne i})
      \le \mathcal H(V_1,\ldots,V_M\mid O)
      \le \ln |A|\le M\ln m .                                      \tag{3}
~~~

At least half the pairs $(i,h)$ therefore belong to fibers of size at most $m^2$. In each such fiber $B$ the products by primes in group $i$ have cardinality $`\gg m|B|`$ by [expansion (2)](expansion-of-height-sets-by-distinct-primes.md#expansion-of-height-sets-by-distinct-primes), since $`\ln |B|\le 2\ln m\le\sqrt m`$ for large $m$. Products from different fibers of this group stay separate. Thus the neighbors $(i,qh)$ of $A$ number $`\gg N|A|`$ when $q$ belongs to group $i$. Applying Hall's theorem to $K$ copies of each height proves the assignment. For fixed $h$ each neighbor determines its prime.

Write $`F_q`$ for the product of the factors at heights assigned to $q$, with all their multiplicities. These are integral since conjugates have equal height. We have

~~~math
                              \prod_q F_q=F^K .                       \tag{4}
~~~

## The optimizers for the separate groups

We use the [capped energies and monotone increments (5)–(9)](monotone-density-increments-at-all-cyclotomic-orders.md#monotonicity-at-a-fixed-cap). In that notation $`\mu_U`$ is the sum of the folded Poisson measures, $\mathcal B$ the circle pairing with kernel $`-\ln|2\sin\pi x|`$, and $`\|z\|^2=\mathcal B(z,z)`$. At width $t$ the optimizer $\eta$ for $U$ has cap $`t+d_U`$, mass $`d_U`$ and

~~~math
    E_U(t)\le\mathcal L_U(t)=t\delta_U+\tfrac12\|\eta\|^2
                       \le E_U(t)+d_U/2 .
~~~

For any ordered factorization, the increments at fixed cap split $\eta$ into nonnegative densities and $`\delta_U`$ into nonnegative errors. An increment $z$ with error $e$ for factor $A$ satisfies

~~~math
 \begin{aligned}
       -e\int y&\le \mathcal B(\mu_A-z,y)\le e\|y\|_\infty
                                  &&(y\ge0),
      \\ \mathcal B(z,\mu_P)&\le d_P(H_A+e)+d_AH_P
                                  &&((A,P)=1).
 \end{aligned}                                                       \tag{5}
~~~

The second bound uses monic integer polynomials, or the average over embeddings for algebraic integer coefficients.

Set $v=g-\lfloor g s^{1/3}\rfloor$, $`Z=\mathcal L_F(v)`$, and let $\nu$ optimize $F$ at width $v$. Scaling both the measure and cap by $K$ gives the optimizer $K\nu$ for (4). Take increments $`\nu_q,e_q`$ in that factorization. Thus

~~~math
                 \sum_q\nu_q=K\nu,\qquad \sum_q e_q\le K Z/v.       \tag{6}
~~~

Use the [sorted outputs (1)](sorting-the-powered-layers-through-all-cyclotomic-orders.md#one-polynomial-for-a-prime) $`R_q,U_q`$ of $`F,F_q`$ respectively, with the same rotations through the largest $q$-adic valuation among the orders in $C$. Monotonicity gives $`U_q\mid R_q`$. The heights of the output roots are the input heights multiplied by $q$. For a group $i$, write $q\in i$ for membership, and put $`R_i^*=\mathop{\mathrm{lcm}}_{q\in i} R_q`$. The assignment gives

~~~math
        \prod_{q\in i} U_q\mid R_i^*,\qquad
        d_{R_i^*}\le m f\ll X/L,\qquad H_{R_i^*}\le 2mQ H_F\ll L.     \tag{7}
~~~

These bounds hold at every embedding of the common cyclotomic field. Write $\langle\cdot\rangle$ for the uniform average over these embeddings.

Take large fixed constants $`C_0,C_1`$ and put

~~~math
              w=\lfloor C_0 X/L\rfloor,\qquad b=\lfloor C_1 Qw\rfloor .
~~~

Here $`C_0`$ is large enough for $w$ to exceed the degrees in (7) by a sufficiently large factor. Then $b\le g$ and $2qw\le v$ for large enough $m$, since $`Qw/g\ll C_0/m`$. Also $`qwH_F\ll C_0 X/m\ll X`$. At width $2w$ the [gcd and lcm comparison (3)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations) and the sorted volume bound give

~~~math
  \langle\mathcal L_{R_i^*}(w)\rangle
       \le \langle t_{2w}(R_i^*)\rangle + d_{R_i^*}/2
       \le \sum_{q\in i} t_{2qw}(F)+d_{R_i^*}/2
       \ll m(X+Z).
~~~

The first inequality uses monotonicity of the excess. In the second, all extra resultant costs have nonnegative average. For the optimizer $`\tau_i`$ of $`R_i^*`$ let $`\delta_i`$ be its error and take increments $`\tau_q,e'_q`$ for the factors $`U_q`$ followed by the remaining quotient. We obtain

~~~math
     \langle\|\tau_i\|^2\rangle\ll m(X+Z),\qquad
     \sum_{q\in i}\langle e'_q\rangle\le\langle\delta_i\rangle
                    \ll \frac{mL}{C_0}(1+Z/X).                      \tag{8}
~~~

The constants here are independent of $`C_0,C_1`$ once $m$ is sufficiently large in terms of both.

## Transferring all cyclotomic orders

At each prime use the [completion (12) and transfer (14)](monotone-density-increments-at-all-cyclotomic-orders.md#one-cap-for-all-the-cyclotomic-orders). Explicitly, for $`C=\prod_l\Phi_l^{c_l}`$ put $`C_q^-=\prod_{j\ge1,l\ge1}\Phi_l^{c_{q^j l}}`$ and $`C_q^+=C C_q^-`$. We have

~~~math
 \begin{aligned}
   d_{C_q^-}&\ll a/Q,\qquad
   \mathcal L_{C_q^-}(g)\ll Y/Q,\qquad \mathcal L_{C_q^+}(g)\ll Y,
   \\ \mathcal B(\nu_q,\mu_{C_q^+})
     &\ge \langle\mathcal B(\tau_q,\mu_{C_q^+})\rangle
       -O\left(b e_q+a\langle e'_q\rangle+a Qs+QwY/b\right).
 \end{aligned}                                                       \tag{9}
~~~

For clarity, the completion costs only use $\ln q=O(L)$, $q\to\infty$ and $\ln(g/a)\gg L$. For the transfer, the completed levels at cap $`b+d_{C_q^+}`$ give increments whose densities sum to at most that cap and whose errors sum to $O(Y/b)$. The input term in the comparison therefore costs $`O(b e_q+fY/b)`$. On the output side the cap is $`w+d_{R_i^*}\ll w`$, the level errors after pushing forward are multiplied by $q$, and the resultant terms cost $`O(a q H_F+qfY/b)`$. These yield (9) since $f\ll w$ and $a\ll b$. Each use involves only the group containing $q$.

The terms with $`C_q^-`$ require a lower bound on the output side. Use (5) to subtract the complementary increments in $`R_i^*`$, then the optimizer at width $g$ for $`C_q^-`$ with (5), Cauchy–Schwarz and (8). This gives

~~~math
 \begin{aligned}
  \langle\mathcal B(\tau_q,\mu_{C_q^-})\rangle
    &\ge -O\left(
          \sqrt{m(X+Z)Y/Q}+\frac{mfY}{gQ}
                 +\frac aQ (L+\langle\delta_i\rangle)\right),
    \\ \sum_{q\in i}\langle\mathcal B(\tau_q,\mu_C)\rangle
    &\ge -O\left(
          \sqrt{m(X+Z)Y}+\frac{mfY}{g}
                 +a(L+\langle\delta_i\rangle)\right).
 \end{aligned} \tag{10}
~~~

In the second line the complementary factor is $`R_i^*/\prod_{q\in i}U_q`$ and the optimizer is for $C$. All complementary factors are nontorsion. On the input side (5) gives $`\mathcal B(\nu_q,\mu_{C_q^-})\ll (a/Q)(H_F+e_q)`$.

Sum (9) over all primes and divide by $K\asymp m M$. Apply (6), (8) and (10). The first square root of (10) occurs $m$ times per group and the second just once. Since $Q\ge m^2$ both together contribute $O(\sqrt{(X+Z)Y/m})$ after division. We have $`b/v\ll C_0 C_1/m`$, $`Qw/b\ll 1/C_1`$ and $Qs=L/m$. Consequently

~~~math
  \mathcal B(\nu,\mu_C)\ge -O\left(
       \sqrt{\frac{(X+Z)Y}{m}}+\frac{C_0 C_1 Z}{m}
       +a L\left(\frac1m+\frac{1+Z/X}{C_0}\right)
       +\left(\frac1{C_1}+\frac f g\right)Y\right).                  \tag{11}
~~~

## Finishing the estimate

The [energy comparison (17)](monotone-density-increments-at-all-cyclotomic-orders.md#comparing-the-two-energies) gives, with fixed $`c_2>0`$,

~~~math
           Z+c_2Y\le E_G(g)+D/2-\mathcal B(\nu,\mu_C)+aZ/v .          \tag{12}
~~~

Indeed $g-v\asymp gs^{1/3}$ still gives $\ln((g-v)/a)\gg\ln(g/a)$. Thus the cyclotomic optimizer at $g-v$ retains a fixed fraction of $Y$ and fits together with $\nu$.

First use $aL\ll X$ and $aL\ll Y$. Choose $`C_0,C_1`$ large and then take $m$ sufficiently large. The terms in (11) proportional to $Z$ or $Y$ can be absorbed in (12), using the square inequality for the square root. This yields $Z+Y\ll X$ by (1), with a constant independent of $`C_0,C_1`$. By (1), concavity and $m^3s\ll1$,

~~~math
      E_G(g)\le E_F(v)+O\left(X\frac{g-v+a}{v}+Xs^{1/3}\right)
               \le Z+O(X/m).
~~~

Substitute in (12), cancel $Z$ and use $f\ll X/(mL)$. With $Z\ll X$ the square root now costs at most $`c_2Y/4+O(X/m)`$. The terms proportional to $a$ and $Y$ are absorbed using $aL\ll Y$, taking the fixed constants sufficiently large and then $m$ sufficiently large. Thus $Y\ll X/m$ and $a\ll X/(mL)$ as claimed.

## A version with two entropies

An optional refinement weights the heights by the contribution that must be estimated. At width $v=g-\lfloor g s^{1/3}\rfloor$ factor $F$ in any order into the polynomials $`A_h`$ at its distinct heights. Split the optimizer $\nu$ into corresponding increments $`z_h,e_h`$ as in (5). Put

~~~math
    p_h=d_{A_h}/f,\qquad
    u_h=a(H_{A_h}+e_h)-\mathcal B(z_h,\mu_C),\qquad U=\sum_h u_h .
~~~

These weights are nonnegative by (5). In (2) we may replace $\ln r$ by
$`H_* = \max\{\mathcal H(p),\mathcal H(u/U)\}`$,
omitting the second entry for $U=0$. The first entropy suffices for the cited nontorsion estimate. If $U=0$, then $`\mathcal B(\nu,\mu_C)\ge0`$ and (12) suffices. Otherwise use $`M=\lceil 1+H_*/\ln m\rceil`$.

In each group and for each possible output $y$, assign only a prime $q$ maximizing $`u_{y/q}`$, with zero weights at missing heights and no assignment if the maximum is zero. Then

~~~math
            \sum_i\sum_y\max_{q\in i}u_{y/q}\gg N U .                \tag{13}
~~~

To see this put $`A(t)=\{h:u_h>t\}`$ for $t\ge0$. The distribution $u/U$ is a mixture of uniform distributions on the nonempty $A(t)$ with weights $`|A(t)|\,dt/U`$. Entropy concavity gives
$`\int |A(t)|\ln |A(t)|\,dt\le U\mathcal H(u/U)`$
with $0\ln0=0$. Thus after integrating (3) on these sets, the total weight of pairs in fibers of size greater than $m^2$ is at most $MU/2$. The small fibers give (13) by the same expansion and integration.

For each $q$ take $`F_q`$ to be the product at the assigned heights, and $`\nu_q,e_q`$ the sums of their increments. Equation (4) is no longer needed. Each height is used at most $N$ times and each such sum satisfies (5). Hence $`\sum_q e_q\le NZ/v`$. Equations (7)–(10) still hold. Sum as before, now dividing by $N$. The left side after removing the completions is

~~~math
    \frac1N\sum_q\mathcal B(\nu_q,\mu_C)
       \le a(H_F+\delta_F)-\frac1N\sum_i\sum_y\max_{q\in i} u_{y/q}
       \le a(H_F+\delta_F)-c_3 U
~~~

for an absolute $`c_3>0`$. Since $`\mathcal B(\nu,\mu_C)=a(H_F+\delta_F)-U`$, this yields (11) with a changed constant and an extra error $O(a(s+Z/v))$. This error is absorbed in (12) as before. The reduction to the entropy of $p$ alone would need further information about the distribution of the second set of weights.
