# A reciprocal sum of binary overlap losses at prime strides

## The finite inequality

Fix an odd prime $p>2^{N-1}$ and $x\in\mathbb F_p^\times$ of order at least $N$. Use natural logarithms. For a multiplier $y$ put

~~~math
 A_w(y)=\sum_{i=0}^{w-1}\{0,y^i\},\qquad
 S_w(y)=\ln|A_w(y)|,\qquad T_w(y)=2S_w(y)-S_{2w}(y).
~~~

The loss $T_w(y)$ compares $|A_w(y)|^2$ with the number of sums obtained by joining the two blocks. Put

~~~math
 S=S_N(x),\quad T=T_N(x),\quad s=S/N,\quad L=\ln(1/s),\qquad
 Q=s^{-4/7}L^{6/7}.
~~~

For each prime $q\le Q$ use the multiples of $q$ in the first $q\lfloor N/q\rfloor$ positions. Write

~~~math
             w_q=\lfloor N/q\rfloor,\quad U_q=S_{w_q}(x^q),\quad
             D_q=T_{w_q}(x^q).
~~~

Take $1\le m\le N$ such that the first $m$ powers have distinct readings on digits $0,\ldots,m^4$. The choice $m=1$ always works.

**Theorem.** For sufficiently small $s$, all $D_q$ above are positive and

~~~math
          \boxed{\displaystyle
            \sum_{q\le Q,\ q\ {\rm prime}}
                    \frac{(U_q/S)^2}{D_q}\ll\frac{T}{m^2 L^2}.}       \tag{1}
~~~

In particular, for every $\epsilon>0$ the number of these prime strides with

~~~math
            D_q\le\epsilon (U_q/S)^2\,\frac{m^2 QL}{T}                 \tag{2}
~~~

is $O(\epsilon Q/L)$. There are $\asymp Q/L$ primes under consideration. The same bound on the number of exceptions holds when restricting attention to $Q/2\le q\le Q$.

For example suppose $m\asymp T s^{1/3}/L$ and $T\asymp S$. At all but $O(\epsilon Q/L)$ primes in the upper half, if $U_q\ge c S$ for fixed $c>0$ then

~~~math
               D_q\gg_c \epsilon\, S s^{2/21}L^{-1/7}.               \tag{3}
~~~

The single-stride degree estimate below gives scale $S s^{4/21}L^{-2/7}$ in that range for bounded degree loss. The improvement comes from charging all the small $D_q$ to one determinant. The loss here is for two consecutive blocks along the same stride. The bound applies even when one block already has many distinct sums. It leaves open the uniform bound $S\gg N$.

## One algebraic input for all the rows

Use the [common lift at the full width](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#choosing-the-recurrence-and-bounding-its-degree). In this note $t_v(F)$ denotes the log Euclidean volume of the $v-\deg F$ fitting coefficient shifts of a monic polynomial $F$. Write $H_F=\ln M(F)$ and $E_F(k)=t_{k+\deg F}(F)-kH_F$.

Let $G$ be the primitive gcd of the greatest-rank minimizing relation lattice at price $\ln\sqrt2$. Take any marked irreducible factor $P$ of $G$, a root $\alpha$, and $d=\deg P$. Write $g=\deg G$. The lift, its [binary count estimate (7)](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients) and the [digit-box norm argument](../2026-12-24/a-power-gain-for-dense-blocks-and-a-spacing-law-for-sparse-ones.md#power-growth-at-one-width) give

~~~math
 G(0)=\pm1,\quad H_G\le s,\quad gL+E_G(N)\ll T,\qquad
 m\ll d\ll T s^{1/3}/L,\qquad S_N(\alpha)\ll S .                       \tag{4}
~~~

Here $G$ is monic integral and $\alpha$ is a nontorsion unit. For $m=1$ use $d\ge1$.

Let $P_q$ be the monic minimal polynomial of $\alpha^q$ and put
$e_q=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]$, so $\deg P_q=d/e_q$. The $P_q$ are pairwise distinct and different from $P$ since their roots have distinct positive absolute logarithmic heights. We will prove the stronger bound

~~~math
           \boxed{\displaystyle
              \sum_{q\le Q,\ q\ {\rm prime}}\frac1{e_q^2 D_q}
                               \ll \frac{T}{d^2 L^2}.}               \tag{5}
~~~

In fact, $1,\alpha,\ldots,\alpha^{e_q-1}$ are independent over $\mathbb Q(\alpha^q)$. Thus the first $e_q$ residue classes modulo $q$, each truncated to $w_q$ positions, give independent choices of readings at $\alpha^q$. Reduction at $x$ gives

~~~math
       e_q U_q\le e_q S_{w_q}(\alpha^q)\le S_N(\alpha)\ll S,\qquad
                     U_q/w_q\ll qs/e_q .                              \tag{6}
~~~

The floors are harmless since $Q=o(N)$ by $Ns\ge\ln2$. Equations (4)–(6) imply (1), and (2) follows by counting terms. For (3) substitute the two assumed comparisons into (2).

Let $F_q$ be the analogous native gcd at width $w_q$ and multiplier $x^q$. The order there is at least $w_q$ and the rate tends uniformly to zero by (6). Padding a coefficient list by zeros at all positions other than $0,q,\ldots,(w_q-1)q$ is an isometry into the full relation problem. By [inclusion of the minimizing lattices](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans), the image of each minimizing row vanishes at $\alpha$. Therefore $P_q\mid F_q$, and it is marked at $x^q$ by reduction. The same lift as in (4) gives

~~~math
 H_{F_q}\ll qs/e_q,\quad (\deg F_q)L+E_{F_q}(w_q)\ll D_q,\qquad
            D_q\gg\frac{dL}{e_q^{2/3}(qs)^{1/3}} .                    \tag{7}
~~~

Here $\ln(e_q/(qs))\gg L$. This proves positivity.

## Compressing the row polynomials

Use the dimensionless quantities

~~~math
   H=\frac{T}{dL},\qquad h_q=\frac{e_q^2D_q}{dL},\qquad
                     M=Q/L,\qquad \rho=Qs .
~~~

The letter $H$ without a subscript is a normalized loss. We have $H\gg s^{-1/3}$, $h_q\gg e_q^{4/3}(qs)^{-1/3}$ and

~~~math
                           M\rho^{4/3}=L .                            \tag{8}
~~~

Our goal is $\sum_q 1/h_q\ll H$. Primes $q\le s^{-1/2}$ cost $O(s^{-1/3})$ in this sum by (7), even summing over integers in that range. Primes with $h_q>M/H$ cost $O(H)$ by the prime number theorem. Retain the others in a set $\mathcal J$, so $\ln q\asymp L$. Suppose for a contradiction that along a sequence with $s\to0$,

~~~math
                R=\sum_{q\in\mathcal J}1/h_q,\qquad R/H\to\infty .
~~~

Then $H=o(M\rho^{1/3})$ by (7).

For a sufficiently small absolute $c>0$ put $u_q=\lfloor c D_q e_q/\rho\rfloor$. This is at most $w_q$ by (6) and $D_q\le U_q$. Also $u_q/\deg F_q\gg L e_q/\rho$ by (7), and $t_{u_q}(F_q)\ll D_q$. The [total nontorsion degree estimate](../2026-12-24/the-total-nontorsion-degree-without-counting-heights.md#a-bound-for-the-entire-nontorsion-part) at this width bounds the nontorsion degree $f_q$ by

~~~math
                       f_q\ll D_q(\rho/e_q)^{1/3}/L .
~~~

Apply [removal of torsion with a marked divisor](../2026-12-24/removing-torsion-by-minimizing-over-marked-divisors.md#the-degree-after-removing-torsion) at $u_q$ keeping $P_q$. Its cost factor is bounded uniformly. Indeed

~~~math
 \frac{f_q}{d/e_q}\ll h_q\rho^{1/3} e_q^{-4/3}
 \ll M s^{1/3}\rho^{1/3}
 =s^{-2/21}L^{1/7},
~~~

so the ratio times the log of twice the ratio is at most $(u_q/\deg F_q)^{1/2}$ eventually. This yields a purely nontorsion divisor $B_q$ of $F_q$ with

~~~math
 P_q\mid B_q,\quad t_{u_q}(B_q)\ll D_q,\quad
    \deg B_q\ll D_q(\rho/e_q)^{1/3}/L,\quad
       \mathrm{mult}_P(B_q)\ll \sqrt{h_q}/e_q.                        \tag{9}
~~~

For the last estimate use the [quadratic multiplicity cost (6)](../2026-12-18/a-quadratic-cost-for-repeated-roots-in-binary-return-lattices.md#iteration-with-several-marked-roots) at width $u_q$, counting all $d$ roots of $P$.

## Weighting the polynomials by the reciprocal losses

Fix a large positive integer $A$ whose value will be chosen last. Take an integer $K\ge\max_{q\in\mathcal J}h_q$ and define

~~~math
       j_q=e_q\lceil K/h_q\rceil,\qquad
       C=\mathop{\mathrm{lcm}}_{q\in\mathcal J} B_q^{j_q},\qquad
               V=\lceil C_0 K d M\rho^{1/3}\rceil .
~~~

Here $C_0$ is a sufficiently large absolute constant independent of $A$. All lcms, including the lcm with $G^{KA}$, fit inside $V$. In fact by (9),

~~~math
       \sum_{q\in\mathcal J} j_q\deg B_q\ll K d M\rho^{1/3},\qquad
                      KA g\ll KA dH=o(KdM\rho^{1/3}).
~~~

We use the [power inequality (5)](../2026-12-18/a-common-algebraic-lift-for-two-slow-power-readings-at-one-prime.md#raising-a-polynomial-and-changing-the-width) and subadditivity in the number of shifts. If $t_u(B)\le D$, $\deg B\le u/2$ and $j\deg B\le V$, then

~~~math
       t_V(B^j)\ll j^2(D+\deg B)+jVD/u .
~~~

Indeed use $\lceil V/j\rceil$ shifts of $B$, splitting into groups of at most $u-\deg B$ shifts. Thus

~~~math
 \begin{aligned}
       t_V(B_q^{j_q})
       &\ll j_q^2 D_q+j_q V\rho/e_q
           \ll K^2 dL/h_q ,
       \\ t_V(G^{KA})&\ll K^2 A^2 T .
 \end{aligned}                                                       \tag{10}
~~~

For the first line use $V\rho\ll K dL$ by (8). For the second use $\lceil V/(KA)\rceil$ shifts of $G$. Their cost is $O(T)$ by (4), since $Vs/(KA)\ll dL/Q\ll T$ and the number of shifts is at most $N$ for small $s$. Also $g\ll T$. The [gcd and lcm inequality (3)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations) bounds $t_V(C)$ by the sum in (10). For $I=\gcd(G^{KA},C)$ it gives

~~~math
       \ln|\mathop{\mathrm{Res}}(G^{KA}/I,C/I)|
                 \ll K^2dL(A^2H+R).                                  \tag{11}
~~~

All constants in (10)–(11) are independent of $A$ once the sequence is sufficiently far along for that fixed $A$.

## The input and output copies that survive

At the input, (9) gives

~~~math
     \mathrm{mult}_P(C)\ll K\max_{q\in\mathcal J}h_q^{-1/2}=o(K).
~~~

So the first polynomial in (11) has at least $KA/2$ copies of $P$. At the output the second polynomial retains at least
$`\max(0,j_q-KA\,\mathrm{mult}_{P_q}G)`$ copies of $P_q$. The weighted loss at all outputs is bounded by

~~~math
  KA\sum_{q\in\mathcal J} (d/e_q)\,\mathrm{mult}_{P_q}G
                        \le KA g\ll KA dH=o(KdR) .                   \tag{12}
~~~

Here the distinctness of the $P_q$ is essential. The original weighted total is at least $KdR$ because $j_q/e_q\ge K/h_q$.

Finally $P_q^{e_q}\equiv P\bmod q$ by applying Frobenius to the roots of $P$, retaining multiplicities. Evaluating at $\alpha$ and taking norms gives
$`|\mathop{\mathrm{Res}}(P,P_q)|^{e_q}\ge q^d`$, since the resultant is nonzero. Multiply these contributions for the surviving pairs. All other resultant factors are nonzero integers. By (12) and $\ln q\asymp L$ we get

~~~math
          \ln|\mathop{\mathrm{Res}}(G^{KA}/I,C/I)|\gg K^2 A dL R .
~~~

Together with (11) this gives $A\ll 1+A^2 H/R$ with an absolute constant. Fixing $A$ large enough and then letting $R/H$ tend to infinity is impossible. This proves (5).
