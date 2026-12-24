# Simultaneous prime tests for the small height factors

## A restriction on a slow binary prefix

Let $\alpha$ be a nontorsion algebraic unit of degree $d\to\infty$. Put

~~~math
 J=\ln d,\qquad \ell=\ln J,\qquad Z=J/\ell,\qquad X=dJ,\qquad
 n=\lceil X\rceil,\qquad
 S=\ln\left|\sum_{j=0}^{n-1}\{0,\alpha^j\}\right|,\qquad s=S/n .
~~~

Assume the log Mahler measure of $\alpha$ is at most $C Z^{-3}$ for fixed $C$. This includes the leading coefficient $9/4$. Suppose $s\to0$ and put $\lambda=\ln(1/s)$. We give necessary conditions on the polynomial $G$ supplied by the [binary kernel estimates](linear-growth-through-a-shorter-width-from-the-powered-lists.md#choosing-the-prime-interval).

For a monic polynomial $R$ write $`d_R=\deg R`$, $`H_R=\ln M(R)`$ and $`E_R(k)`$ for the log volume of its first $k$ coefficient shifts less $`kH_R`$. Write $`t_w(R)=(w-d_R)H_R+E_R(w-d_R)`$. We only need that $G$ is a monic integral multiple of the minimal polynomial with unit constant term and

~~~math
       D=d_G\ll S/\lambda,\qquad h=H_G\ll s,\qquad E_G(n)\ll S .
                                                                    \tag{1}
~~~

Write $`P_i`$ for its distinct nontorsion irreducible factors, with multiplicities $`b_i`$, degrees $`d_i`$ and log measures $`H_i`$. Put $`f=\sum_i b_i d_i`$. Then

~~~math
 \boxed{\displaystyle
       \frac{X^2}{S\ell}\ll_C f\ll\frac{S h^{1/3}}{\lambda},
       \qquad
       h\gg_C\left(\frac{\lambda}{s^2\ell}\right)^3 .}                \tag{2}
~~~

Moreover, for some absolute $c>0$,

~~~math
 \boxed{\displaystyle
       \sum_{H_i/d_i\le c\ell/(fJ)} b_i d_i
                \ll \frac{S}{\ell}\ll_C s^2 f .}                     \tag{3}
~~~

Thus almost all the nontorsion degree must come from roots with absolute logarithmic Weil height above the displayed threshold. The threshold depends only on the nontorsion degree. The original factor is below it, since $f\le D\ll dJ$ and $`H_\alpha/d\ll_C\ell^3/(dJ^3)`$, where $`H_\alpha`$ denotes the log Mahler measure of $\alpha$.

Equation (2) forces $`S\gg_C X`$ if $h\ll\ell^{-3}$, with dependence also on this last implied constant. With only $h\ll s$ it gives the [three sevenths estimate](a-three-sevenths-bound-for-binary-prefixes.md#two-consequences-for-subset-sums) again. We do not exclude the larger values of $h$ allowed by (1).

## The simultaneous estimate

The following argument uses (1) and $s\to0$ without the bound on $`H_\alpha`$. Put $`D_*=\max(D,S/\ell)`$. In the setting of (2) we have $`D_*=D`$ for large $d$, since $`D\ge f\gg_C X^2/(S\ell)`$. We prove (2) independently below.

For any nonempty subset of the indices take integers $`1\le a_i\le\min(b_i,K)`$ there, where $K=\lfloor\sqrt J/\ell\rfloor$. Define the following sums over the chosen subset.

~~~math
      m=\sum_i a_i^2 d_i,\qquad F=\sum_i a_i d_i,\qquad
      H=\sum_i a_i H_i .
~~~

For a sufficiently large absolute constant $A$ and every $AJ\le Q\le J^2$,

~~~math
 \boxed{\displaystyle
                     m\ll\frac{S J/Q+D_* Q H}{\ell}.}               \tag{4}
~~~

In particular $m\ll S/\ell$ when $`H\le S/(D_*J)`$ by taking $Q=AJ$. Write $`g(t)=\sum_{H_i/d_i\le t} b_i d_i`$. For $1\le R\le J^{1/4}$ we also obtain

~~~math
           g\left(\frac{c\ell}{D_*JR}\right)\ll\frac{S}{R\ell}.
                                                                    \tag{5}
~~~

Indeed take $Q=AJR$ and $`a_i=\min(b_i,K)`$ on the indicated indices. Then $`D_* Q H\le c A\ell F\le c A\ell m`$, so a sufficiently small $c$ allows absorption. The [quadratic multiplicity estimate (6)](../2026-12-18/a-quadratic-cost-for-repeated-roots-in-binary-return-lattices.md#iteration-with-several-marked-roots) applies to $`t_n(G)\ll S`$ with $\ln(n/D)\gg\lambda$. Thus the contribution of all $`b_i>K`$ to $f$ is at most

~~~math
               K^{-1}\sum_i b_i^2d_i\ll S/(K\lambda)=o(S/(R\ell)),
~~~

where here we sum over all factors. For $`b_i\le K`$ the selected degree is at most $m$. This proves (5).

### Keeping distinct powers

Use all $N\asymp Q/\ell$ primes $q\in[Q,2Q]$. At each prime start with the selected factors. Discard $`P_i`$ if it is a polynomial in $T^q$. For each $i$ this happens for at most $`\ln d_i/\ln Q\le (1+o(1))J/\ln Q`$ primes by divisibility of $`d_i`$. By the prime number theorem, choosing $A$ large makes the total discarded weight $`a_i^2 d_i`$ at most $Nm/100$.

Next use the [nonfull collision estimate (1)](../2026-12-23/the-total-degree-lost-to-nonfull-prime-collisions.md#the-loss-at-all-primes-together) on $`\prod_i P_i^{a_i^2}`$. Discard further whole factors at each prime until raising to the $`q`$th power is injective on the remaining distinct roots. This costs $O(m\ell)=o(Nm)$ over all primes. Indeed $m\le KD$ gives $\ln m\le (1+o(1))J$, and every nontorsion unit of degree at most $\max(m,D)$ has log measure $\gg(\ell/J)^3$ by the [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) and finiteness in bounded degree at bounded measure. The numerator in the ratio of the collision estimate counts each log measure once, so is at most $h$.

Write $`B_{iq}`$ for the minimal polynomial on the retained $`q`$th powers from $`P_i`$. It has degree $`d_i`$ and log measure $`qH_i`$. A given output polynomial occurs for at most three primes, and for at most two if it divides $G$. In fact, fix a root $\beta$ of that polynomial. For every such $q$ there is a $`q`$th root $`\gamma_q`$ of $\beta$ in $\mathbb Q(\beta)$ by preservation of degree. For $k$ distinct such primes put $M=\prod q$. Take integers $`e_q`$ with $`\sum_q e_q M/q=1`$. Then $`\gamma=\prod_q\gamma_q^{e_q}`$ belongs to $\mathbb Q(\beta)$ and $\gamma^M=\beta$. This nontorsion unit generates the same field. The log measure of $\beta$ is therefore at least a constant times $Q^k(\ell/J)^3$. For $k=4$ this exceeds $2Qh$, and for $k=3$ it exceeds $h$.

Discard the outputs dividing $G$. They cost at most $2K^2D$ in total weight, since the outputs for a fixed prime are distinct. If $Nm\le 8K^2D$ then $m\ll S J/(Q\ell)$ already. Otherwise the surviving pairs have total weight at least $Nm/3$ for all large $d$.

### The circle pairing

Use the [circle estimates (4), (6), (7)](../2026-12-23/joint-readings-and-fixed-powers-at-the-leading-rate.md#covolumes-and-circle-densities). The pairing $\mathcal B$ has kernel $`V(x)=-\ln|2\sin\pi x|`$ and squared norm $`\|y\|^2=\mathcal B(y,y)`$. For each polynomial $R$ fold its roots into the closed disk by reflection across the circle, and let $`\mu_R`$ be the sum of their Poisson probabilities, using point masses on the circle. At shift width $w$ sufficiently large relative to $`d_R`$ the optimizer $`z_R`$ is nonnegative of mass $`d_R`$, and

~~~math
  V*(\mu_R-z_R)\ge-\delta_R,\qquad
  0\le w\delta_R+\tfrac12\|z_R\|^2\le E_R(w)+d_R/2,\qquad
  \delta_R\ge0 .
~~~

For coprime monic integral unit polynomials $R,B$ the potential inequalities and the folded resultant bound give

~~~math
  \mathcal B(z_R,z_B)
     \le d_B(H_R+\delta_R)+d_R(H_B+\delta_B)
                                  -\ln|\mathop{\mathrm{Res}}(R,B)| .
                                                                    \tag{6}
~~~

Take $`z=z_G`$ at width $n$, so $`\|z\|^2\ll S`$ and $`\delta_G\ll s`$. For each distinct output $B$ use the same optimizer $`\rho_B=z_B`$ at width $n^4$. The Vandermonde bound for squarefree $B$ and $`H_B\le 2Qh=O(J^2)`$ give

~~~math
  \|\rho_B\|^2\ll d_B(J+H_B),\qquad
            \delta_B\ll d_B(J+H_B)/n^4=o(n^{-2}) .
~~~

Put $`T=\sum_{i,q}a_i\rho_{B_{iq}}`$ over surviving pairs. In the squared norm first group identical outputs. Each occurs at most three times, so their diagonal terms cost $O(NmJ+N F QH)$, using $`\sum_i a_i^2d_i H_i\le F H`$. For distinct outputs use (6) and the nonzero integral resultant. The total mass is at most $NF$ and the sum of weighted log measures is at most $2NQH$. Therefore

~~~math
                    \|T\|^2\ll NmJ+N^2F QH .
~~~

The potential errors here cost $o(N^2F/n)$ and are absorbed by $NmJ$. For each surviving pair $`B_{iq}\equiv P_i\bmod q`$ by Frobenius. Multiplication by $`B_{iq}`$ in the integral power basis modulo $`P_i`$ has determinant divisible by $`q^{d_i}`$. Since $`P_i^{a_i}\mid G`$ and $`B_{iq}`$ is coprime to $G$, the corresponding log resultant against $G$ is at least $`a_i d_i\ln q`$. Pairing $T$ with $z$ in (6) gives

~~~math
           \mathcal B(z,T)\le O(NFs+ND QH+N F D/n^2)-c_1Nm\ell
~~~

with $`c_1>0`$. Here $F\le m$ and $D\le n$. Unless (4) already holds from its second term, $D QH$ is smaller than a sufficiently small constant times $m\ell$. Cauchy–Schwarz then gives

~~~math
    N^2m^2\ell^2\ll S(NmJ+N^2mQH),\qquad
    m\ll\frac{SJ}{Q\ell}+\frac{S QH}{\ell^2}.
~~~

This proves (4) since $`D_*\ge S/\ell`$.

## Using the actual log measure of the multiple

Write $L=\ln(1/h)\ge\lambda-O(1)$ and take

~~~math
                W=D+\left\lceil\frac{S L}{h\lambda}\right\rceil .
~~~

The [Tauberian width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) yields $`E_G(W-D)\ll S L/\lambda`$. Indeed, for $W-D\le n$ use monotonicity. Otherwise $\ln(n/D)\gg\lambda$ and $\ln((W-D)/n)\ll L$. Thus $`t_W(G)\ll S L/\lambda`$ and $W\gg D/h$. The [total nontorsion degree theorem](the-total-nontorsion-degree-without-counting-heights.md#a-bound-for-the-entire-nontorsion-part) at this width with budget a fixed large multiple of $S L/\lambda$ has rate comparable to $h$. This proves the upper bound on $f$ in (2).

To use that upper bound we need a density of mass at most $f$ at a width comparable to $n$. Form the [sorted polynomial](the-total-nontorsion-degree-without-counting-heights.md#following-a-root-to-an-output-outside-the-input) $R$ of $G$ for the prime three. Its coefficients lie in a field of $3$-power roots of unity. Let $\sigma$ be complex conjugation and put

~~~math
         I=\gcd(G,\mathop{\mathrm{lcm}}(R,\sigma R)),\qquad
         U=G/I,\qquad w=\lfloor n/3\rfloor .
~~~

The [two conjugate cyclotomic deficits](../2026-12-23/the-cyclotomic-part-after-sorting-prime-rotations.md#the-multiplicities-at-each-step) are coprime. Indeed complex conjugation exchanges the two nonzero residues of the primitive exponent modulo three at every positive depth, and permutes the primitive roots of each order prime to three. Thus $I$ contains the entire cyclotomic part of $G$, giving $`d_U\le f`$. Every positive absolute logarithmic height is tripled on passing from $G$ to either output. Consequently $U$ retains every factor of $G$ of least positive absolute logarithmic height.

Take the mean over the embeddings of the coefficient field. The [sorted volume inequality](../2026-12-23/sorting-the-powered-layers-through-all-cyclotomic-orders.md#iterating-the-sorting-operation) gives $`\langle t_w(R)\rangle\le t_{3w}(G)\ll S`$ and the same for $\sigma R$. The volume argument there applies with torsion roots as well. Two applications of the [gcd and lcm inequality (3)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations) give $`\langle t_w(I)\rangle\ll S`$. Indeed every lcm fits since $3D=o(w)$, and every complementary resultant has nonnegative mean log modulus by integrality.

At cap $w$ subtract the optimizing density for $I$ from the one for $G$. By [monotonicity at a fixed cap](../2026-12-23/monotone-density-increments-at-all-cyclotomic-orders.md#monotonicity-at-a-fixed-cap) the difference $y$ satisfies

~~~math
   y\ge0,\qquad \int y=d_U,\qquad
   V*(\mu_U-y)\ge-O(s),\qquad \langle\|y\|^2\rangle\ll S .
~~~

As in the [prime tests at the least height](a-three-sevenths-bound-for-binary-prefixes.md#applying-the-prime-tests-at-the-least-height), take a factor $`P_*`$ of least positive absolute logarithmic height. Its degree $`d_*`$ and log measure $`H_*`$ satisfy $`H_*/d_*\le H_\alpha/d`$ and $`H_*\gg Z^{-3}`$ by the degree bound. In particular $`d_*\gg_C d`$. Put

~~~math
          V_0=\max(1,f/(dZ)),\qquad Q=c_0 J^2/(\ell V_0),
~~~

with $`c_0>0`$ sufficiently small in terms of $C$. Since $`V_0=O(\ell)`$ by (1), this $Q$ is in the range of (4). Use the construction there for $`P_*`$ alone with weight one. After the deletions $\gg N$ outputs remain, since those meeting $G$ cost at most $`2D/d_*\ll_C J=o(N)`$ primes.

Use $y$ in place of $z$ and $U$ in place of $G$ in (6). The folded resultant bound holds at each embedding. Also $`H_U\le h`$ and $`P_*\mid U`$ at every embedding, so the log resultant gain after averaging is at least $`d_*\ln q`$ per surviving prime by integrality of the complementary resultant. The test sum $T$ therefore satisfies

~~~math
  \begin{aligned}
    \langle\mathcal B(y,T)\rangle
       &\le O(Nd_*s+NfQH_*+Nfd_*/n^2)-c_3Nd_*\ell
         \le -c_4Nd_*\ell ,
    \\ \|T\|^2 &\ll Nd_*J+N^2d_*QH_* .
  \end{aligned}
~~~

Here $`c_3,c_4>0`$ and $`fQH_*/d_*\le Cc_0\ell`$. Since $`J/N\ll_C\ell^2 V_0/J`$ and $`QH_*\ll_C(d_*/d)\ell^2/(JV_0)`$, Cauchy–Schwarz gives

~~~math
                  S\gg \frac{d_*\ell^2}{J/N+QH_*}\gg_C X/V_0.
~~~

Since $S=o(X)$, this gives $`f\gg_C X^2/(S\ell)`$. Combining the two bounds on $f$ proves (2).

## Removing the cyclotomic degree from the height threshold

Keep $I,U,y$ from the preceding section. Let $u(t)$ count roots of $U$ of positive absolute logarithmic height at most $t$, with multiplicity. This number is independent of the embedding. Each positive height counted in $I$ comes from a height one third as large in one of two copies of $G$, with the total multiplicities preserved by sorting. Thus

~~~math
                      g(t)\le u(t)+2g(t/3).                           \tag{7}
~~~

Put $`t_0=c\ell/(fJ)`$ with $c$ sufficiently small, and set $`t_k=t_0/3^k`$, $`g_k=g(t_k)`$, $`u_k=u(t_k)`$. For $`0\le k<k_*=\lceil 20\ln\ell\rceil`$ we claim

~~~math
             u_k\ge g_k/5\quad\Longrightarrow\quad
                       g_k\ll S/(3^k\ell).                           \tag{8}
~~~

Use $Q=AJ3^k$ and all indices with $`H_i/d_i\le t_k`$ and $`b_i\le K`$. We may assume $`g_k>S/(3^k\ell)`$, so the omitted higher multiplicities cost $`o(g_k)`$ by the proof of (5), since $`3^{k_*}\le J^{1/4}`$ eventually. In the deletion argument for (4) use weights $`b_i d_i`$, applying the nonfull collision estimate to $`\prod_i P_i^{b_i}`$. The full and nonfull losses are at most $`Ng_k/100+o(Ng_k)`$. Deleting outputs meeting $G$ costs at most $`2KD=o(Ng_k)`$, using $N\asymp 3^k J/\ell$, $D\ll S$ and $K\le\sqrt J/\ell$.

For each selected $i$ let $`r_i`$ count roots of $U$ coming from $`P_i`$ with multiplicity. Then $`r_i\le b_i d_i`$. The hypothesis of (8) and the deletion bounds imply $`\sum_{i,q}r_i\gg Ng_k`$ on the surviving pairs. For such a pair,

~~~math
            \left\langle\ln|\mathop{\mathrm{Res}}(U,B_{iq})|\right\rangle
                               \ge r_i\ln q.
~~~

Indeed $`B_{iq}\equiv P_i\bmod q`$, so at each of those $`r_i`$ roots the value is divisible by $q$ in the ring of algebraic integers. The other values are integral and the product is nonzero. Apply the norm in a common splitting field.

Take $T$ to be the sum of the surviving $`\rho_{B_{iq}}`$ with **unit** coefficients. The norm bound above applies with $`m,F\le g_k`$ and $`H\le t_k g_k`$, giving

~~~math
                  \|T\|^2\ll Ng_kJ+N^2 g_k^2 Q t_k.
~~~

Use the potential bound for $y$ in place of that for $z$ in (6). The folded resultant inequality holds at each embedding, and averaging gives

~~~math
    \left\langle\mathcal B(y,T)\right\rangle
       \le O(N g_k s+N f Q t_k g_k+N f g_k/n^2)-c_2N g_k\ell .
~~~

Since $`f Q t_k=cA\ell`$, a small enough $c$ leaves a negative term of order $`Ng_k\ell`$. By Cauchy–Schwarz,

~~~math
     N^2g_k^2\ell^2\ll S(Ng_kJ+N^2g_k^2 Q t_k).
~~~

The ratio $`S Q t_k/\ell^2=cA S/(f\ell)`$ is $`O_C(s^2)`$ by (2), so absorption proves (8).

If (8) does not apply then (7) gives $`g_k\le(5/2)g_{k+1}`$. This already proves $`g_0\ll S/\ell`$ if (8) applies at any of the tested levels. Otherwise use (5) at $`R=3^{k_*} f/D`$, which is between one and $J^{1/4}$ since $`D/f\ll_C\ell`$ by (1) and (2). We get

~~~math
       g_0\le(5/2)^{k_*}g_{k_*}
               \ll (5/6)^{k_*}\frac{D}{f}\frac S\ell
               \ll_C\frac S\ell .
~~~

This proves (3). Neither the measure obstruction in (2) nor the distribution bound in (3) rules out a cofactor supported predominantly on the larger heights.
