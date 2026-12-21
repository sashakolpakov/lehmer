# Keeping a single root through many prime strides

## A determinant comparison

For a monic integer polynomial $A$ with unit constant coefficient, write $d_A=\deg A$, $H_A=\ln M(A)$, and let $E_A(v)$ be the logarithm of the Euclidean volume of the first $v$ coefficient shifts minus $vH_A$. Use zeros for $A=1$. For $n>d_A$ put

~~~math
                 D_n(A)=(n-d_A)H_A+E_A(n-d_A).
~~~

Write $h_n$ for the smallest positive log measure of an algebraic unit of degree at most $n$. All implied constants are absolute.

Suppose $F$ is such a polynomial of degree $D$, with a marked nontorsion root $\alpha$ whose minimal polynomial has exponent gcd one. Let $0<S\le ns$, $L=\ln(1/s)$, with $s>0$ sufficiently small. Assume

~~~math
            D+E_F(n)\le S,\qquad H_F\le 2s .
~~~

There are absolute constants $c>0$ and $t_0$ such that for any integer

~~~math
              t_0\le t\le c\min\{s^{-1/5},h_n/s^2\}                 \tag{1}
~~~

there is a monic divisor $B$ of $F$ with $B(\alpha)=0$ and no roots of unity. For $R=F/B$ we have

~~~math
 \boxed{\begin{aligned}
          d_B&\ll S/(L\sqrt t),
          \\ D_n(B)+c_1 E_R(n)+ nH_R
                    &\le D_n(F)+O(S/\sqrt t)
 \end{aligned}}                                                       \tag{2}
~~~

for an absolute $c_1>0$. In particular the discarded part pays a positive multiple of $d_R L$. The same result holds if the hypothesis on the exponent gcd is replaced by the availability of the primes below.

The issue in (2) is the leading coefficient one. Keeping a polynomial of small degree with log volume $O(S)$ would allow a fixed loss every time the calculation is repeated. We use the [interior layer construction](../2026-12-19/removing-cyclotomic-factors-by-iterating-the-cheapest-interior-layer.md#one-step-with-a-marked-root) at many primes and a [common test density](../2026-12-19/the-cyclotomic-excess-at-a-slow-binary-minimum.md#a-density-shared-by-all-the-prime-strides). The factors removed can be different at every prime.

## Finding the primes

Excesses are nonnegative, nondecreasing and subadditive by Jensen on successive monic orthogonal residuals and projection. The [disjoint block estimate (6)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#a-bound-for-the-slope-at-the-original-width) applied at width $\lfloor D/\sqrt{s}\rfloor$ gives $D\ll S/L$. For later use,

~~~math
   E_F(n)\ll S,\qquad
   E_A(n)\gg d_A L\quad\text{for every nonconstant divisor }A\mid F. \tag{3}
~~~

For the latter inequality apply the disjoint block estimate to $A$ at width $\lfloor d_A/\sqrt{s}\rfloor$. This width fits for small $s$, and its linear term is $O(d_A\sqrt{s})$.

Put $Q=L/(st)$. Use all the primes in one of $[Q,2Q)$ and $[2Q,4Q)$ with the larger count. There are $\gg Q/\ln Q\gg 1/(st)$ such primes by the [elementary estimates](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides). No one of them divides another minus one. We claim we can keep $t$ of them such that at each retained prime $q$ the following hold.

1. No nontorsion root $z$ of $F$ is a $q$-th power in its own field.
2. For every nontorsion root $z$ whose minimal polynomial has exponent gcd prime to $q$, its fiber among distinct roots of $F$ under $z\mapsto z^q$ consists only of $z$.
3. The marked root is of the second type.

The exponent gcd is the gcd of the positive exponents with nonzero coefficient. When it is divisible by $q$, all $q$ preimages lie in the same irreducible factor and have equal multiplicity.

List the distinct nontorsion irreducible factors as $P_i$ with a chosen root $z_i$, measure logarithm $H_i$ and exponent gcd $m_i$. The first condition costs at most $\sum_i\ln(H_i/h_n)/\ln Q$ primes by the [power product bound (3)](../2026-12-19/counting-all-the-degrees-in-a-common-binary-relation.md#an-estimate-before-taking-determinants). Coprime powers in the field combine into a power of the product by Bézout.

For the second condition process all the primes in an arbitrary order. Write $a$ for the product processed so far, initially one. Track the irreducible classes of the $z_i^a$, identifying classes which agree. For each $i$ we have

~~~math
           e_i(a)=\frac{[\mathbb Q(z_i):\mathbb Q(z_i^a)]}
                              {\gcd(a,m_i)}\le H_i/h_n .              \tag{4}
~~~

This is the [degree comparison (4)](../2026-12-19/counting-all-the-degrees-in-a-common-binary-relation.md#losses-within-a-stride) for this sublist. The number $e_i$ stays the same at a step $q\mid m_i$, because rotating $z_i$ by all $q$-th roots of unity still gives $q$ distinct conjugates after the previous power $a$. At every other step it is multiplied by the relative degree of $z_i^a$ over $z_i^{aq}$.

If the second condition fails at $q$, take two distinct witnesses with the same $q$-th power. Neither is from a full substitution since one full orbit would exhaust the fiber. Their $a$-th powers are still distinct. Thus either two tracked classes merge, or a tracked class loses degree by a factor at least two at a step with $q\nmid m_i$. Mergers are permanent. By (4) the number of primes lost is at most the number of classes initially plus $\sum_i\log_2(H_i/h_n)$. Together the first two conditions cost $O(\sum_i H_i/h_n)=O(s/h_n)$ primes. The third is automatic for our marked root. This leaves at least $t$ primes by (1), with $c$ sufficiently small.

## Divisors selected at individual primes

For each retained prime let $B_q$ be the product, with original multiplicities, of the nontorsion factors of $F$ with exponent gcd prime to $q$. Factor

~~~math
              F=B_q C_q(T^q) A
~~~

where $A$ is the entire cyclotomic part. Use $T$ for the variable. Write $U^{[q]}$ for the monic polynomial obtained by raising the roots of $U$ to the $q$-th power with summed multiplicities. The polynomial $B_q^{[q]}$ is coprime to $F$. Indeed each $z$ of $B_q$ generates the same field as $z^q$ by condition 2. Thus $z^q$ could not itself be a root of $F$ by condition 1. Also $B_q^{[q]}$ and $B_r^{[r]}$ are coprime for distinct retained primes. Otherwise $z^q=w^r$ lies in a field generated by either $z$ or $w$, making $z$ an $r$-th power there by Bézout.

We use the [comparison of widths (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) repeatedly. For any polynomial here of degree $d\le D$, increasing the shift count from $n$ to $2qn$ increases its excess to at most a constant times the initial excess plus degree. The same holds from $\lfloor n/(2t)\rfloor$ to $n$, since the ratios of the logarithms of width over degree stay bounded.

Let $G_i$ put at any nonzero point the $i$-th largest multiplicity among its $q$ preimages in $F$, including zeros. Let $A_{q,0}$ have multiplicity at $\Phi_l$ equal to that of $\Phi_{ql}$ in $A$. All the interior layers $G_i$, $2\le i\le q-1$, equal $J_q=C_q A_{q,0}$. By [interleaving (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) at width $2n$,

~~~math
       \sum_i E_{G_i}(n)\le E_F(2qn)+D q H_F\ll S,\qquad
       E_{J_q}(n)+d_{J_q}\ll S/q .                                  \tag{5}
~~~

The second bound uses $\sum d_{G_i}=D$. The cancellation identity is

~~~math
     \frac{F(T)J_q(T)^2}{G_1(T)G_q(T)J_q(T^q)}
                             =\frac{B_q(T)}{B_q^{[q]}(T)} .          \tag{6}
~~~

Indeed for order $l$ prime to $q$ the preimage orders are one $l$ and $q-1$ copies of $ql$, and otherwise all are $ql$. This cancels the cyclotomic multiplicities. Full substitutions cancel separately. By orthogonality of the $q$ residue classes $E_{J_q(T^q)}(n)\le qE_{J_q}(n)$. Every degree on the left is $O(D)$ and the log measures are $O(qs)$. The right side is in lowest terms, so the [signed quotient estimate (4)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials) gives

~~~math
                            E_{B_q}(n)\ll S.                          \tag{7}
~~~

Here all degree times log measure errors are $O(DQs)=O(S/t)$. These estimates allow $qH_F$ to exceed one.

## Intersecting all the divisors

Take $B=\gcd_q B_q$. Each of its roots has a singleton fiber at every retained prime. The least common multiple of the first layers $G_1$ therefore contains the product of all $B^{[q]}$, of degree $td_B$. Put $N=\lceil S/s\rceil\le n$. The log volume of the first $N$ shifts of $F$ is at most $NH_F+E_F(n)\ll S$. By the [successive resultant inequality (2)](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#the-degree-of-the-union-of-the-powered-roots),

~~~math
          \min\{N/Q,td_B\}\ll \sqrt t\,(D+S/\ln Q)
                                      \ll \sqrt t\,S/L .
~~~

Since $N/Q\ge tS/L$, the first alternative is impossible for $t_0$ large enough. This proves the degree estimate in (2).

For each $q$ put $W_q=B_q/B$. It has a factorization into at most $t-1$ polynomials $U(T^r)$, for retained primes $r\ne q$, such that

~~~math
                         E_U(n)+d_U\ll tS/r .                         \tag{8}
~~~

To see this, start with $B_q$ and intersect successively by gcd with all the other $B_r$. Every intermediate polynomial has excess at $n$ at most $O(tS)$, by (7) and the [gcd and lcm inequality (3)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations) at the same width $2n$. Indeed compare a current divisor $V$ and a new $B_r$ at common width $2n$. For $J=\gcd(V,B_r)$ and $`U_*=\mathrm{lcm}(V,B_r)`$ the resultant of the coprime quotients has modulus at least one. Subtract the linear terms using $`H_J+H_{U_*}=H_V+H_{B_r}`$, with total degree correction $O(Ds)$, and discard the nonnegative excess of $`U_*`$. This gives $E_J(2n-d_J)\le E_V(2n-d_V)+E_{B_r}(2n-d_{B_r})+O(Ds)$. Iterating at this same width and using (7) proves the claim, also at $2n$ by subadditivity. Each discarded quotient is a product of entire factors in $T^r$, since the factors of $B_r$ have full original multiplicity. Its excess at $2n$ is $O(tS)$ by the [signed sum estimate (3)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials) applied to the difference of the centered log moduli. To pass from $U(T^r)$ to $U$, splitting the first $r\lfloor n/r\rfloor$ shifts gives $rE_U(\lfloor n/r\rfloor)\ll tS$. The width comparison gives (8), since $d_U\le D/r$.

## The average of the test densities

We recall the [variational and resultant bounds (2)–(3)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials). On the circle in turns write $V(x)=-\ln|2\sin\pi x|$, $`\mathcal B(\rho,\sigma)=\int (V*\rho)\,d\sigma`$, and $\mathcal E(\rho)=\mathcal B(\rho,\rho)=\sum_{j\ge1}|\widehat\rho_j|^2/j$ for bounded real densities. For a polynomial $P$, $\mu_P$ is the sum of the Poisson probabilities at the angles of its roots $z$ with radii $e^{-|\ln |z||}$, using point masses at radius one. At shift count $v$ sufficiently large compared with $d_P$ there is a maximizing density $\nu_P$ and $\delta_P\ge0$ satisfying

~~~math
 \begin{aligned}
   E_P(v)\le\mathcal L_P(v)
      &=\max_{0\le\nu\le v+d_P,\ \int\nu=d_P}
            \left(\mathcal B(\nu,\mu_P)-\tfrac12\mathcal E(\nu)\right)
            \le E_P(v)+d_P/2 ,
   \\ V*\nu_P&\le V*\mu_P+\delta_P,\qquad
   \mathcal L_P(v)= v\delta_P+\tfrac12\mathcal E(\nu_P).
 \end{aligned}                                                        \tag{9}
~~~

For coprime monic integral polynomials $P,J$ the folded resultant bound is $\mathcal B(\mu_P,\mu_J)\le d_P H_J+d_J H_P$. The bounds hold with multiplicities. For any bounded nonnegative density $\rho$ of mass $b$, (9) also gives

~~~math
    \mathcal B(\rho,\mu_P)\ge
       -\sqrt{2\mathcal E(\rho)\mathcal L_P(v)}-b\delta_P.             \tag{10}
~~~

Put $Z=S+E_B(n)$. Use $\nu=\nu_B$ at any $n/2\le v\le n$, so $\delta_B\ll Z/n$. Let $\rho_q$ denote its pushforward under multiplication by $q$. It has mass $d_B$ and is bounded by $v+d_B$, since its density is a preimage average. The identity $\sum_{i=0}^{q-1}V((x+i)/q)=V(x)$ gives

~~~math
                    V*\rho_q\le V*\mu_{B^{[q]}}+q\delta_B .
~~~

Since $B$ has singleton fibers at $q$, applying interleaving to $B$ as in (5) yields $E_{B^{[q]}}(n)\ll Z$. Test (9) for $B^{[q]}$ at $n$ with $\rho_q$ to get

~~~math
  \mathcal E(\rho_q)\le\mathcal B(\rho_q,\mu_{B^{[q]}})+d_B q\delta_B
              \le\tfrac12\mathcal E(\rho_q)+O(Z).
~~~

For $q\ne r$ the two potential estimates and the coprimality proved above bound $\mathcal B(\rho_q,\rho_r)$ from above by $d_B(q+r)(H_B+\delta_B)\ll Z/t$, using $QDs\ll S/t$ and $QD/n\ll1/t$. Consequently

~~~math
       \mathcal E(\rho_q)\ll Z,\qquad
       \mathcal E\left(t^{-1}\sum_q\rho_q\right)\ll Z/t .             \tag{11}
~~~

## Comparing with the same remainder at every prime

Put $R=F/B$ and $R_q=C_q(T^q) A$, so $R=R_q W_q$. By the signed sum estimate for the log moduli of $F$ and $B$ we have $E_R(n)\ll Z$. We show

~~~math
                    \mathcal B(\nu,\mu_R)\ge -O(Z/\sqrt t).           \tag{12}
~~~

First $\mathcal B(\nu,\mu_{U(T^r)})=\mathcal B(\rho_r,\mu_U)$ since the centered log modulus of a substitution is a composition on the circle. By (8), (10) at $n$ and (11), summing over the discarded quotients gives

~~~math
      \mathcal B(\nu,\mu_{W_q})
            \ge -O\left(t\sqrt{ZtS/Q}+t d_B tS/(Qn)\right)
            \ge -O(Z/\sqrt t).
~~~

Indeed $Q\ge t^4$ by (1). This controls the factors which pass the single test at $q$ but fail a different test.

Next $A(T)$ divides $A(T^q)A_{q,0}(T^q)$ by checking orders prime to $q$ and orders divisible by $q$ separately. The quotient is cyclotomic of degree $O(qD)$ and coprime to $B$. Pairing its root measure with $\nu$ costs at most $O(qD(H_B+\delta_B))=O(Z/t)$ by (9) and the resultant bound. Together with the exact substitution for $C_q$ this gives

~~~math
 \begin{aligned}
       \mathcal B(\nu,\mu_{R_q})
          &\ge \mathcal B(\rho_q,\mu_A)+\mathcal B(\rho_q,\mu_{J_q})
                                                    -O(Z/t)
          \\ &\ge \mathcal B(\rho_q,\mu_R)-O(Z/\sqrt Q+Z/t).
 \end{aligned}
~~~

In the last line the $J_q$ term uses (5), (10) and (11). To replace $A$ by $R$, the pairing with $\mu_{R/A}$ is at most $d_B H_{R/A}+d_{R/A}q(H_B+\delta_B)\ll Z/t$, because $B^{[q]}$ is coprime to $F$. The same $R$ now occurs for all $q$. Average and apply (10) with $P=R$ at $n$ and $\rho=t^{-1}\sum_q\rho_q$. Equation (11) and $E_R(n)\ll Z$ give (12).

## The leading coefficient

Take $m=n-D$, $b=\lfloor m/t\rfloor$ and $v=m-b$. We may suppose $t_0$ large and $s$ small, so $v\ge n/2$ and $b\ge\lfloor n/(2t)\rfloor\gg D$. Add the optimizer $\eta$ for $R$ at $b$ to the optimizer $\nu$ for $B$ at $v$. Their masses and caps add. Testing (9) for $F$ at $m$ and using (12) yields

~~~math
 \begin{aligned}
    E_F(m)+D/2
       &\ge E_B(v)+E_R(b)+\mathcal B(\nu,\mu_R)
                                   +\mathcal B(\eta,\mu_B-\nu)
       \\ &\ge E_B(v)+E_R(b)-O(Z/\sqrt t)-d_R\delta_B .
 \end{aligned}
~~~

The width comparison and (3) give $E_R(b)\gg E_R(n)$ when $R\ne1$. By concavity of $E_B$ starting at zero, $E_B(n)-E_B(v)\le (D+b)E_B(n)/n\ll Z/t$. Concavity follows by shifting the preceding monic trial in each orthogonalization. Since $D\ll S/L$, the inequality first gives $Z\ll S$ by absorption. Now $D/2=d_B/2+d_R/2$, with the first term $O(S/\sqrt t)$ and the second absorbed into the lower bound on $E_R(b)$ by (3). Restoring the linear terms costs at most $DH_F\ll s S$. This proves (2).
