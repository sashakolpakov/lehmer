# Removing torsion by minimizing over marked divisors

## The degree after removing torsion

Let $G$ be a monic integral polynomial with constant term $\pm1$. Write $G=FC$, where $C$ consists of all cyclotomic factors and $F$ of all nontorsion factors, with multiplicities. For a complex monic polynomial $U$ of degree $d_U$ write $t_W(U)$ for the log Euclidean volume of its first $W-d_U$ coefficient shifts, using the Hermitian norm. Set

~~~math
      D=\deg G,\qquad f=\deg F\ge1,\qquad W\ge2D,\qquad X=t_W(G).
~~~

Mark any irreducible factor $P$ of $F$, put $d=\deg P$, and let $a$ be its multiplicity in $G$. Define

~~~math
      Q_0=\frac fd\ln(2f/d),\qquad
      L(Q)=\left(1+\frac{QD}{W}\right)
                      \frac{\ln(W/D)}{\ln(2+W/(QD))}.
~~~

**Theorem.** There is a monic integral polynomial $B$ such that

~~~math
     \boxed{\displaystyle P^a\mid B\mid F,\qquad
                              t_W(B)\ll X L(Q_0).}                    \tag{1}
~~~

In particular $d\le\deg B\le f$. For fixed $0<\epsilon<1$, the cost is $O_\epsilon(X)$ whenever $Q_0\le(W/D)^{1-\epsilon}$. This includes bounded $f/d$ with a constant depending only on that bound.

There is also a simultaneous version. Let $\mathcal H$ be the set of positive absolute logarithmic Weil heights of the roots of $G$. Put

~~~math
    r=1+\max_{h\in\mathcal H}
       \#\{q\text{ odd prime}: h/q\in\mathcal H\}.
~~~

Then

~~~math
               \boxed{\displaystyle t_W(F)\ll X L(r\ln(2r)).}         \tag{2}
~~~

Thus the full nontorsion part has cost $O_\epsilon(X)$ if $r\ln(2r)\le(W/D)^{1-\epsilon}$. The number of distinct cyclotomic orders and their prime-power depths are unrestricted.

## A divisor at one odd prime

Take a finite nonempty set of odd primes $q\le Q$. Work in a common finite Galois field containing the roots of $G$ and the rotations below. Angle brackets denote averaging over its embeddings. Put

~~~math
        k=\max(KD,\lceil W/Q\rceil),\qquad V=k+D,\qquad
        Z=X(1+QD/W),
~~~

where $K\ge4$ is a sufficiently large absolute integer. We have $D\ll X$. Indeed, in the first $D$ shifts of $G$ the first and last $D$ columns form two triangular matrices of determinant of modulus one. The determinant inequality for the sum of their row Gram matrices gives $t_{2D}(G)\ge(D/2)\ln2$. Equivalently, after making the first Gram matrix the identity by congruence, apply $1+u\ge2\sqrt u$ to the eigenvalues of the second. Monotonicity and subadditivity in the **number of shifts** give

~~~math
                   t_V(G)\le t_{qV}(G)\ll Z                         \tag{3}
~~~

since $qV\ll W+QD$ and $W-D\ge W/2$.

Use the [sorted powered polynomial](../2026-12-23/sorting-the-powered-layers-through-all-cyclotomic-orders.md#iterating-the-sorting-operation) $R_q$. At $y$, sort the multiplicities of the $q$ preimages under powering into columns $0,\ldots,q-1$ in decreasing order. At step $j\ge1$ rotate the roots in column $i$ by $`\zeta_{q^j}^{\,i}`$ for a primitive $q^j$-th root of unity, then sort again at each position. [Eventually](../2026-12-23/the-cyclotomic-part-after-sorting-prime-rotations.md#the-multiplicities-at-each-step) only column zero remains. Its degree is $D$. Its roots are algebraic units and their heights, with multiplicities, are the input heights multiplied by $q$. The interleaving and sorting volume inequalities give

~~~math
                      \langle t_V(R_q)\rangle\le t_{qV}(G).
~~~

These inequalities use all roots, since the interleaving inequality and each gcd and lcm comparison apply also to roots of unity.

With the bar denoting complex conjugation form

~~~math
      I_q=\gcd(G,\mathop{\mathrm{lcm}}(R_q,\overline{R_q})),
                    \qquad A_q=G/I_q .
~~~

We claim $C\mid I_q$. Indeed at a torsion position write its prime-to-$`q`$ component separately. At depth zero there is no deficit in $R_q$. At exact depth $j\ge1$, the [multiplicity calculation (3)](../2026-12-23/the-cyclotomic-part-after-sorting-prime-rotations.md#the-multiplicities-at-each-step) allows a deficit only when the $q$-primary component lies in $\zeta_{q^j}^{-1}\mu_{q^{j-1}}$, with $\mu_b$ the group of $b$-th roots of unity. For the conjugate polynomial the exceptional coset is $\zeta_{q^j}\mu_{q^{j-1}}$. These are disjoint since $q$ is odd. Thus the lcm has at least the required multiplicity everywhere on $C$, proving $A_q\mid F$.

The [gcd and lcm inequality (3)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations) gives

~~~math
                         \langle t_V(I_q)\rangle\ll Z .
~~~

Both lcms in the two comparisons have degree at most $3D\le V$. All complementary resultants are nonzero algebraic integers and have nonnegative mean log modulus.

## Bounding the quotient

For a complex monic polynomial $U$ put $H_U=\ln M(U)$ and $E_U(k)=t_{k+d_U}(U)-kH_U$. We justify the uniform estimate

~~~math
                         \langle t_V(A_q)\rangle\ll Z .             \tag{4}
~~~

Use the [circle maximum and pairing estimates (2) and (3)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials) at $k$ shifts. At each embedding put $g_U(x)=\ln|U(e^{2\pi i x})|-H_U$. For each of $U=G,I_q,A_q$ the maximum $\mathcal L_U$ and its optimizing density $\nu_U$ satisfy

~~~math
  E_U(k)\le\mathcal L_U\le E_U(k)+d_U/2,\qquad
  \mathcal L_U\le-\int\nu_U g_U,\qquad
  \left|\int\nu_U g_J\right|
             \le2\sqrt{\mathcal L_U\mathcal L_J}+3\mathcal L_J
~~~

for each $J$ on the same list. The estimates apply to complex coefficients, including boundary roots, and $k\ge Kd_U$ for every entry. The constant polynomial has zero maximum. Since $g_{A_q}=g_G-g_{I_q}$, testing against $\nu_{A_q}$ and absorbing the square roots gives

~~~math
                 \mathcal L_{A_q}\ll\mathcal L_G+\mathcal L_{I_q}.
~~~

For $G,I_q$ the mean right side is $O(Z)$ by $k+d_U\le V$, (3), the gcd estimate and $D\ll X$. Also $H_{A_q}\le H_G$ at each embedding, and $VH_G\ll Z$ since $(W-D)H_G\le X$. Finally $V-d_{A_q}\le2k$, so subadditivity of the excess gives (4). This argument permits common factors of $I_q$ and $A_q$.

## Minimizing among integral divisors

Take the list of all $A_q$ and all their Galois conjugates, with equal weight on primes and on automorphisms, retaining repetitions. Call its length $N$. Sort the multiplicities at every root in decreasing order by a fixed sorting network, replacing each comparison of polynomials by their monic lcm and gcd. Every intermediate polynomial divides $F$. The output $B_j$ at rank $j$ is integral because its multiplicities are Galois invariant and all roots are algebraic integers.

At every comparison take the average over embeddings of the gcd and lcm inequality. The complementary resultant has nonnegative mean log modulus. The mean over embeddings of the initial total equals the initial total because the list is Galois invariant, and the final entries are integral. Therefore (4) gives

~~~math
                        \sum_{j=1}^N t_V(B_j)\ll NZ .                \tag{5}
~~~

Any specified root that occurs at its full input multiplicity in at least half the list retains that multiplicity in every one of the first $\lceil N/2\rceil$ outputs. Minimizing $t_V$ over those outputs costs $O(Z)$ and keeps all such roots simultaneously.

For (1), take the first $\lceil4f/d\rceil$ odd primes, so their maximum $Q$ is $O(Q_0)$ by the usual bound for the $j$-th prime. Write $h$ for the height of the roots of $P$ and $f_q$ for the total degree in $G$ at height $h/q$. At most $2f_q$ distinct roots of $P$ can lose even one copy in $A_q$, since every lost copy is present in $R_q$ or its conjugate. The heights $h/q$ are distinct and positive, so $\sum f_q\le f$. By transitivity each individual root of $P$ loses a copy in a fraction at most $2f_q/d$ of the conjugates at $q$. Averaging over the chosen primes gives a loss fraction at most $1/2$. The minimizer $B$ above therefore contains $P^a$.

For (2), use the first $2r$ odd primes. For any positive height $h$ in the input, at most $r-1$ primes can remove any copy at that height, even after conjugation. Every root of $F$ is retained at full multiplicity at least half the time. The first half of the sorted outputs are therefore all $F$.

## Returning to the original width

In both cases $B\mid G$ and $t_V(B)\ll Z$. If $k\ge W$ this suffices by monotonicity. Otherwise the [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives, with $b=\deg B$,

~~~math
 E_B(W)\ll \frac{\ln(W/b)}{\ln(k/b)}(E_B(k)+b)
       \ll \frac{\ln(W/D)}{\ln(2+W/(QD))}\,Z .
~~~

Indeed $b\le D$, $k/D\ge\max(K,W/(QD))$, and $E_B(k)\le t_V(B)$. Also $WH_B\le WH_G\le2X$. This proves the two estimates since replacing $Q$ by a constant multiple changes $L(Q)$ by at most a constant factor. The logarithmic ratio in $L(Q)$ is bounded below by an absolute positive constant in the parameter ranges used here.

## One factor lifting all short relations at a prime

Suppose $x\in\mathbb F_p^\times$ and $P(x)=0$ modulo $p$. Use $B$ from (1) and put $b=\deg B$. Let $u\le W-b$ be a positive integer. For every $\lambda\ge0$ with

~~~math
                      t_W(B)+b\lambda<\ln p,                         \tag{6}
~~~

there is a single nontorsion irreducible factor $`P_*`$ of $B$ with $`P_*(x)=0`$ modulo $p$ dividing **all** the integer polynomials $R$ of degree below $u$ satisfying

~~~math
                     R(x)=0\pmod p,\qquad \|R\|_2\le e^\lambda .
~~~

Indeed let $J$ be their monic gcd together with $B$. Modulo $B$ the ideal these rows generate over $\mathbb Q$ is spanned by their shifts of exponents $0,\ldots,b-1$. Thus the $W-b$ shifts of $B$ and a selection of $b-\deg J$ such additional rows span the full space of multiples of $J$ of degree below $W$. They all fit because $u\le W-b$. Their integral span has log volume at most the left side of (6). If $J(x)\ne0$ modulo $p$, evaluation on the lattice of integral multiples of $J$ maps onto $\mathbb F_p$. The selected rows lie in its kernel, so their volume is at least $p$ times the volume of that lattice, which is at least one. This contradicts (6), and a factor of $J$ vanishing at $x$ gives the claim.

For example, if $f/d$ is bounded and $X=o(\ln p)$, we may take $\lambda=(\ln p)/(2f)$ for all sufficiently large inputs. This threshold uses the entire nontorsion degree even if the cyclotomic degree is much larger.
