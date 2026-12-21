# Periodic pieces in coefficients with bounded trajectory loss

## A consequence of a bounded loss per position

Use the [proper digit box](an-exact-counting-exponent-for-arbitrarily-slow-digit-growth.md#a-finite-problem-about-a-box-with-unique-readings). Thus the powers $1,x,\ldots,x^{m-1}$ modulo a prime give distinct readings on $[0,4B^2)^m\cap\mathbb Z^m$, and the order of $x$ is at least $\max(3,m^3)$. The set $W_r$ consists of residues whose first $r+1$ iterates, including time zero, all admit words of length $m$ with digits of magnitude below $B$. We use the primitive transition polynomial $Q=\sum_{j=0}^m q_j X^j$ with positive leading coefficient supplied by the [unique transition argument](an-exact-counting-exponent-for-arbitrarily-slow-digit-growth.md#a-unique-rational-transition) when $r\ge m$ and $W_r$ has a nonzero element. Extend the coefficients by zeros to all of $\mathbb Z$.

**Theorem.** Suppose along a sequence $B,m\to\infty$ and $r\ge m$ that for some fixed $c>0$,

~~~math
                         |W_r|\ge(cB)^m .                             \tag{1}
~~~

After passage to a subsequence there are **fixed** positive integers $a,C$ and integers $L\to\infty$ such that every interval of $L$ consecutive integers contains at most $C$ sites with

~~~math
                             q_{j+a}\ne q_j .                         \tag{2}
~~~

In particular $(1-X^a)Q$ has $o(m)$ nonzero coefficients. The window bound also controls clustering. The shortest interval containing $C+1$ changes must grow without bound, with infinite length by convention when there are fewer changes.

Consequently if for each fixed $a\ge1$ the mismatch count in (2) has positive lower density relative to $m$, then

~~~math
                     \ln B-\frac1m\ln|W_r|\longrightarrow+\infty .   \tag{3}
~~~

Here and below this criterion is for inputs with a transition polynomial. The count one already satisfies (3).

We also prove a version for the coefficients along a varying step. A family of irreducible transition polynomials at the end shows why one cannot replace the local bound by a global bound on the number of changes for a fixed step.

## A common weight for all limiting words

Write $e(t)=\exp(2\pi i t)$, with Lebesgue probability measure on the circle. The [block estimate (1)](consecutive-coefficient-blocks-and-long-runs-of-digit-differences.md#a-saving-from-the-fourier-transforms-of-the-blocks) implies

~~~math
   \sup_{\lambda}\int_0^1
      \ln\left(1+\min\left(B^2,\sum_R\lambda_R|R(e(t))|^2\right)\right)dt
                               \le K                                 \tag{4}
~~~

for some constant $K$ along the sequence. Here $R$ ranges over all consecutive coefficient blocks of length at most $m$, viewed as polynomials starting at degree zero, and $\lambda$ ranges over probability vectors. We may include any placement of zero padding outside the original coefficient word, since this changes the transform of its nonempty part only by a phase. Single coefficients in (4) show that all digits $q_j$ belong to one fixed finite alphabet after discarding finitely many inputs.

We give the argument in a slightly more general form. At index $i$ suppose there is a family of finite integer words, extended by zero, and (4) holds with $B=B_i\to\infty$ for the combined list of their blocks through lengths $h_i\to\infty$. For the theorem there is just one word and $h_i=m$. Choose maximizing weights and write $M_i$ for the corresponding sum under the minimum. Put

~~~math
       w_i=\frac{1_{\{M_i\lt B_i^2\}}}{1+M_i},\qquad
       v_i=\frac1{1+\min(B_i^2,M_i)} .
~~~

The [one-sided derivative argument (9)](consecutive-coefficient-blocks-and-long-runs-of-digit-differences.md#a-common-exceptional-set-of-frequencies) gives

~~~math
                        \int w_i |R|^2\le1                            \tag{5}
~~~

for every block in the list. Also $0\le v_i-w_i\le(1+B_i^2)^{-1}$ and $\int-\ln v_i\le K$. Pass to a weak-star convergent subsequence in the unit ball of $L^\infty$, possible since $L^1$ is separable. Both weights have the same limit $w$, with

~~~math
                 0\le w\le1,\qquad \int-\ln w\le K .                 \tag{6}
~~~

Indeed $-\ln u$ is the supremum of the affine functions $1+\ln t-tu$ over positive rational $t$. Integrate a finite maximum by using the measurable partition into maximizing sets for the limit $w$, and use the same partition at $v_i$. Then increase the finite list, starting with $t=1$. This proves (6) by monotone convergence. In particular $w>0$ almost everywhere.

Take any coordinatewise limit of arbitrary integer translates of words on this subsequence as $i\to\infty$. Each fixed finite block of the limit eventually occurs, so (5) passes to it by weak-star convergence. Thus every such limit belongs to the same compact shift-invariant space $\mathcal X$ of two-sided sequences $u$ on the finite alphabet satisfying

~~~math
               \left\|\sum_{j=l}^k u_j e(jt)\right\|_{L^2(w)}
                         \le1\qquad(l\le k,\ l,k\in\mathbb Z).        \tag{7}
~~~

The position of the block only changes its phase. Compactness here is in the product topology, since each finite constraint is closed.

## Two Fourier halves and a deterministic past

We include the analytic details because the weight can be arbitrarily small. There exists a bounded analytic function on the disk with boundary function $D$, having no negative Fourier coefficients, with $|D|^2=w$ almost everywhere and constant coefficient $D_0>0$. Indeed put $g=\tfrac12\ln w$ and use the outer function

~~~math
       D(z)=\exp\left(\int_0^1 \frac{e(t)+z}{e(t)-z}\,g(t)\,dt\right).
~~~

Its modulus is at most one since the real part in the exponent is the Poisson integral of $g\le0$. At zero its value is $\exp(\int g)>0$. Its Taylor coefficients are square summable by Parseval on smaller circles, so radial dilations converge in $L^2$ to a function $D$. The Poisson averages of $g$ converge in $L^1$ to $g$ by the approximate identity property, first for continuous functions and then by density. Exponentiation is Lipschitz on the negative half-line, so the moduli converge to $\sqrt w$ in $L^1$. This proves the assertions.

For $u\in\mathcal X$ define the two halves by weak limits in $L^2(w)$.

~~~math
   P_u=\lim_{N\to\infty}\sum_{j=0}^N u_j e(jt),\qquad
   N_u=\lim_{N\to\infty}\sum_{j=-N}^{-1}u_j e(jt).
~~~

Both limits exist and depend weakly continuously on $u$. For the positive half, multiplication by $D$ is an isometry from $L^2(w)$ onto ordinary $L^2$. The images of the partial sums are bounded by (7). Each Fourier coefficient eventually stabilizes, with value zero at negative indices and

~~~math
                      \sum_{j=0}^k D_{k-j}u_j
~~~

at index $k\ge0$. These functionals depend on finitely many entries of $u$. Density of trigonometric polynomials and the uniform norm bound prove weak convergence and weak continuity. The negative half works in the same way using $\overline D$. In particular $P_u$ determines the entire nonnegative half of $u$ by triangularity and $D_0>0$.

Set $F_u=P_u+N_u$. By (7) and weak lower semicontinuity of the norm, $`\|F_u\|_{L^2(w)}\le1`$. For the shift $`(Tu)_j=u_{j+1}`$,

~~~math
                             F_{Tu}=e(-t)F_u ,
~~~

by translating the two sums. Thus the compact set $`\mathcal Z=\{u\in\mathcal X:F_u=0\}`$ is invariant in both directions. On this set the negative half uniquely determines the nonnegative half, since $P_u=-N_u$.

The next symbol is determined by a **finite** past on $\mathcal Z$. Otherwise two elements agreeing on arbitrarily long pasts could have different symbols at zero. Taking a limit of such pairs would contradict the determination just proved. Fix a sufficient length. The finite words of this length occurring in $\mathcal Z$ then evolve by a deterministic map on a finite set. Every bi-infinite path in such a graph stays on a cycle, since going far enough into the past gives a repeated state. Hence $\mathcal Z$ consists of finitely many periodic sequences with a common period $a$.

## Uniformly many changes in the limiting words

The compact set $`\mathcal Y=\{u\in\mathcal X:u_0\ne u_a\}`$ misses $\mathcal Z$. There are a finite set of integers $J$ and $\epsilon>0$ such that

~~~math
                \max_{j\in J}|\widehat{wF_u}(j)|\ge\epsilon
                                  \qquad (u\in\mathcal Y).
~~~

Indeed these are continuous functionals on $\mathcal X$ by weak continuity. They separate every nonzero $F_u$ from zero by completeness of the Fourier basis and $w>0$ almost everywhere. Use a finite subcover of $\mathcal Y$, with the claim vacuous when it is empty. We use $`\widehat f(j)=\int f(t)e(-jt)\,dt`$.

Each site $k$ of mismatch in any $u\in\mathcal X$ therefore gives some $j\in J$ with $|\widehat{wF_u}(k+j)|\ge\epsilon$, by applying the estimate to $T^ku$. But

~~~math
               \sum_l|\widehat{wF_u}(l)|^2
                      =\|wF_u\|_2^2\le\|F_u\|_{L^2(w)}^2\le1 .
~~~

Thus there are at most $|J|/\epsilon^2$ such sites in the **entire** limiting sequence. Fix an integer $C$ at least this large.

For each fixed length $L$, all sufficiently late finite words on the subsequence have at most $C$ mismatches in every interval of length $L$. Otherwise translate an offending interval to the origin and take a further coordinatewise limit. More than $C$ mismatches persist on the fixed interval, contradicting the preceding bound. Letting $L$ increase sufficiently slowly gives (2). Covering the support and its translate by these intervals gives $o(m)$ changes for the original word. This proves (3) by contraposition.

## A varying step for sparse supports

Suppose additionally that the support of $Q$ is contained in at most $b$ residue classes modulo a positive integer $s$, where $b$ is fixed while $s$ may grow, and $m/s\to\infty$. Then, after passage to a subsequence, there is a fixed $a\ge1$ such that

~~~math
                 (1-X^{as})Q\quad\text{has }o(m/s)
                         \text{ nonzero coefficients}.               \tag{8}
~~~

In fact each residue word $(q_{v+sj})_{j\in\mathbb Z}$ has the local conclusion (2) with the same $a,C,L$. In particular (8) is a saving relative to the support size whenever that size is comparable to $m/s$.

To see this, take the combined list of blocks of the residue words, up to length $\lfloor(m-1)/s\rfloor+1$. For each such block take the ordinary interval from its first to its last position in the original indexing, intersected with $[0,m]$. The resulting interval has length at most $m$. On the circle its polynomial, up to a phase, decomposes as

~~~math
                         \sum_{v} z^v R_v(z^s),\qquad |z|=1 ,
~~~

where the sum uses at most $b$ residues and one $R_v$ is the selected block up to a phase. Zero blocks may be omitted when maximizing (4).

Take arbitrary weights on the selected blocks and transfer them to their ordinary intervals. Write $M(z)$ for the weighted sum of squared moduli of these ordinary polynomials. For any $|y|=1$ average $M(z)$ over the $s$ solutions $z^s=y$, obtaining $A(y)$. Orthogonality shows that $A(y)$ is the weighted sum over the individual residue pieces of their squared moduli, hence dominates the weighted sum on the selected blocks. Cauchy–Schwarz gives $M(z)\le bA(y)$ for every such $z$. By concavity and monotonicity of $\phi(t)=\ln(1+\min(B^2,t))$,

~~~math
              \mathop{\mathrm{avg}}_{z^s=y}\phi(M(z))
                         \ge b^{-1}\phi(A(y)).
~~~

Indeed for $A(y)>0$ use the chord from $0$ to $bA(y)$ and average. Integration in $y$ proves (4) for the combined list with $bK$ in place of $K$. The argument for families gives the local conclusion, and summing the mismatch counts over the at most $b$ nonzero residue words proves (8).

## Why a fixed step need not control the total number

There are examples satisfying (1) with $r=m$, with **all** the nonzero taps changing under every fixed positive step once the example is sufficiently far along. More generally for each fixed $A\ge1$ they satisfy (1) through $r\le Am$ with a constant depending only on $A$.

For $d$ a positive multiple of six put

~~~math
        P_d(X)=X^d-\sum_{j=1}^{d-1}X^j+1,\qquad
        (X-1)P_d(X)=X^d(X-2)+2X-1 .
~~~

This polynomial $P_d$ is irreducible. First, a root of unity $z$ of $P_d$ would satisfy $z^{d+1}-1=2(z^d-z)$. The left side is either zero or has every conjugate of modulus two, since in the nonzero case its absolute norm in $\mathbb Q(z)$ is at least $2^{[\mathbb Q(z):\mathbb Q]}$. Thus $z^{d+1}=1$ or $-1$. The first case forces $z=1$, which is excluded by $P_d(1)=3-d$. The second gives $z+z^{-1}=1$, impossible for a primitive sixth root when $6\mid d$ and $z^{d+1}=-1$.

On $|z|=1+\eta$ for small $\eta>0$,

~~~math
       \left|\frac{2z-1}{z-2}\right|^2
                   =1+\frac{3(|z|^2-1)}{|z-2|^2}
                   \le1+6\eta+O(\eta^2)<(1+\eta)^{2d}.
~~~

By Rouché's theorem $(X-1)P_d$ has exactly one root outside this circle, counting multiplicities. Let $\eta$ decrease to zero. Every nonconstant monic integral factor of $P_d$ must have a root outside the unit disk by Kronecker's theorem. This proves irreducibility.

For each $d$ take an arbitrarily large prime $s$ such that $Q(X)=P_d(X^s)$ is irreducible. For completeness, if $\beta$ is a root of $P_d$ and $\alpha^s=\beta$, a relative degree $l<s$ would give a unit $u$ in $\mathbb Q(\beta)$ with $u^s=\beta^l$ by taking norms. Bézout then makes $\beta$ an $`s`$th power of a unit in the same field. This is impossible for unbounded $s$, since the possible units have bounded degree and bounded conjugates and so form a finite set, and $\beta$ is nontorsion. Thus $Q$ has degree $m=ds$ and supplies an irreducible polynomial for arbitrarily large $s$.

Take any growing digit sizes $B$. There are primes as large as needed with a root $x$ of $Q$ modulo the prime. Indeed if finitely many primes divided all nonzero integer values, evaluate $Q$ at large multiples of their product and use $Q(0)=1$. Exclude prime divisors of the nonzero norms of all nonzero enlarged word differences at $\alpha$ and of $\alpha^j-1$ for $1\le j<m^3$. This is a finite exclusion for each choice of $d,s,B$. The resulting input is proper and has the required order.

Let $M=\lfloor B/8\rfloor+1$. Take sequences $c_0,\ldots,c_{r+s-1}$ with entries in $[0,M-1]\cap\mathbb Z$. Group them by the $r-m$ values

~~~math
          c_{j+m+s}-2c_{j+m}+2c_{j+s}-c_j
                                \qquad (0\le j\lt r-m).
~~~

Each has at most $6M$ possibilities. Subtract one sequence of a largest group from every sequence in it, writing $v$ for the resulting differences. Put $b_j=v_{j+s}-v_j$, $0\le j<r$. Since $(X^s-1)Q=X^{m+s}-2X^m+2X^s-1$, these satisfy

~~~math
                      \sum_{l=0}^m q_l b_{j+l}=0
                                       \qquad(0\le j\lt r-m).
~~~

There are at least $M^m 6^{m-r}$ distinct sequences $b$, since the first $s$ entries of $v$ determine it given $b$, and have at most $M^s$ choices in the translated group.

These sequences give actual trajectories. Start with $`(g_0)_i=\sum_{l=i+1}^m q_l b_{l-i-1}`$ and iterate $g_{j+1}=Xg_j-b_jQ$. Explicitly the coordinates are

~~~math
        (g_j)_i=
        \begin{cases}
          \displaystyle\sum_{l=i+1}^m q_l b_{j+l-i-1}, & i\ge j,
          \\ \displaystyle-\sum_{l=0}^i q_l b_{j+l-i-1}, & i\lt j .
        \end{cases}
~~~

Substitution gives the formula by induction. The top coefficient before step $j$ is $b_j$, directly for $j<m$ and by the recurrence for $m\le j<r$, so the degree stays below $m$. In each displayed sum the nonzero coefficients occur at consecutive multiples of $s$ and equal $-1$ except possibly at one end. The constant-sign sum telescopes and the end correction gives a total magnitude at most $6(M-1)<B$. Reduction thus gives visits through time $r$. Distinct $b$ give distinct initial readings by uniqueness of signed words at all times and recovery of $b_j$ from the top digit. In particular $|W_r|\ge(B/8)^m6^{m-r}$, and the actual transition polynomial is $Q$ when this exceeds one.

Let $d,s,B$ all tend to infinity. Every fixed step $a$ eventually satisfies $0<a<s$, giving $2(d+1)$ nonzero terms in $(1-X^a)Q$. This rules out a global bound for a fixed step. The example has only four terms after multiplication by $1-X^s$. It gives no obstruction to a fixed proportional saving at times comparable to $m\ln B$, which remains open.
