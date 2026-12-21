# Iterating dense fiber removal

## The nontorsion degree at the first slope

Let $\alpha$ be a nontorsion algebraic unit. Use the [first slope and its gcd](the-first-slope-on-an-arbitrary-set-of-active-positions.md#the-interval-theorem) at width $n$. Thus $t$ is the least log covolume per rank of a nonzero sublattice of the integer coefficient relations of length $n$ on $\alpha$. Take the minimizer of greatest rank and let $G$ be the primitive positive-leading gcd of its rows. Work along sequences with $t\to0$. For a monic polynomial $P$ with unit constant term write $d_P=\deg P$, $H_P=\ln M(P)$, and $E_P(v)$ for the log volume of its first $v$ shifts minus $v H_P$. Put

~~~math
 D=d_G,\quad h=H_G,\quad L=\ln(1/t),\quad Y=n(t-h),
 \qquad T=1+\ln(h/h_D),
~~~

where $h_d$ is the least positive log measure among algebraic units of degree at most $d$. Eventually $G$ is monic with unit constant term and $0<h<t$. Write $`D_*`$ for the total degree of its noncyclotomic factors with multiplicities.

**Theorem.** With absolute constants as $t\to0$,

~~~math
 \boxed{\displaystyle
        \frac{L D_*}{Y}\ll \frac{T}{L^2}+o(1).}                       \tag{1}
~~~

In particular $`D_*=o(Y/L)`$ whenever $\ln(h/h_D)=o(L^2)$. It suffices that $\ln(1/h_n)=o(L^2)$. The marked polynomial need not have distinct powers of its conjugates at any particular stride.

The key is that one can afford order $L$ consecutive cuts while keeping the marked root on the side with **many** preimages. At each cut the cost paid out of the original budget is $O(Y/L)$, even though the error in the symmetric comparison of the two divisors is $O(Y/\sqrt L)$. The product of the branching numbers then costs log measure in the original polynomial.

## A bound on a list of dense fibers

First suppose the gcd of the positive exponents of the minimal polynomial of $\alpha$ is one. For a prime $q$ and a root $z$ of $G$ of multiplicity $f(z)$, count one label $(z,k)$ for each $1\le k\le f(z)$. Write

~~~math
 r_{q,k}(z)=\#\{w:w^q=z^q,\ f(w)\ge k\},\qquad
 U_q=\#\{(z,k):r_{q,k}(z)\ge q^{3/4}\}.
~~~

This includes roots of unity. Consider distinct primes $q_1,\ldots,q_b$ in $[t^{-1/4},1/t]$, no one dividing another minus one. Define

~~~math
 \epsilon=\left|E_G(n)/Y-1\right|+Dt/Y=o(1).
~~~

The estimate follows from the first-slope theorem and $DL\ll Y$. There are absolute constants $c>0,C>0$ such that

~~~math
 \boxed{\begin{aligned}
 b\le c L,\quad
 \min_{i\le b}U_{q_i}\ge
       C\big(\epsilon+L^{-1/2}+b/L\big)Y/L
 \quad\Longrightarrow\quad
 h\ge h_{\deg\alpha}\prod_{i=1}^b q_i^{1/3}.
 \end{aligned}}                                                     \tag{2}
~~~

For example, if $T=o(L^2)$, at most $O(T/L)$ primes in such a collection can have $U_q\ge\eta Y/L$ for fixed $\eta>0$, once $t$ is sufficiently small depending on $\eta$.

### The cost of a cut inside a divisor

Use the [width estimates (5)–(6) and variational inequalities (7)–(8)](removing-dense-fibers-at-one-prime-without-a-degree-cutoff.md#width-bounds) of the one-prime argument. In this section abbreviate $E_P=E_P(n)$. Every divisor $P$ of $G$ satisfies

~~~math
 d_PL\ll E_P,\qquad
 E_P-E_P(\lfloor n/2\rfloor)\ll E_P/L .
~~~

If $P(\alpha)=0$, testing its fitting shifts in the original lattice gives

~~~math
 E_P\ge(n-d_P)(t-H_P)\ge Y+n(h-H_P)-Dt.                               \tag{3}
~~~

Take $F\mid G$ with $E_F\le2Y$. For the current prime $q$ let $F_j$ have at each $y$ the $`j`$th highest multiplicity of $F$ over the $q$ preimages of $y$, counting zeros. By (6) of the one-prime argument,

~~~math
 \sum_{j=1}^q(E_{F_j}+d_{F_j})\ll E_F+d_F\ll Y .
~~~

Choose $q^{1/3}\le j\le q^{2/3}$ with $j(E_{F_j}+d_{F_j})\ll Y/L$ by summing the harmonic weights in this interval. Set

~~~math
       J=F_j,\qquad A(X)=J(X^q),\qquad R=\gcd(F,A),\qquad B=F/R .
~~~

At each multiplicity level, $R$ keeps exactly the fibers of $F$ containing at least $j$ labels at that level. We claim both estimates

~~~math
 \begin{aligned}
 E_R+\tfrac12 E_B&\le E_F+C_1Y/L,
 \\ E_R+E_B&\le E_F+C_1Y/\sqrt L .
 \end{aligned}                                                       \tag{4}
~~~

Here $C_1$ is an absolute constant. Neither estimate requires the current $F$ to be a first-slope gcd.

To see the different errors, use the [interaction across a cut](removing-dense-fibers-at-one-prime-without-a-degree-cutoff.md#the-interaction-across-the-cut) with the optimizer $\nu$ for $B$ at $v=\lfloor n/2\rfloor$. In the notation there, $\mu_P$ sums the Poisson probabilities for $P$, $\mathcal B$ is the pairing with kernel $-\ln|2\sin(\pi x)|$, and $\mathcal E$ is its quadratic form. The potential error satisfies $\delta_B\ll E_B/n$. For $\rho$ the pushforward of $\nu$ by multiplication by $q$,

~~~math
                   \mathcal E(\rho)\ll j E_B .
~~~

Indeed in (9) of that argument the powered layers of $B$ are constant at indices $\ge j$ and the sum of their variational maxima at $n$ is $O(E_B+d_B)=O(E_B)$. The density cap of $\rho$ is $v+d_B$. Thus the bound before absorption is
$\mathcal E(\rho)\ll\sqrt{j E_B\mathcal E(\rho)}+E_B+d_BqE_B/n$, and $qD/n\ll1/L$. This also handles $B=1$ by zero densities.

By substitution, the lower estimate (8) there gives

~~~math
 \mathcal B(\nu,\mu_A)=\mathcal B(\rho,\mu_J)
      \ge -O\left(\sqrt{E_BY/L}+d_B Y/(jnL)\right).
~~~

Since $A/R$ and $B$ are coprime, the folded resultant estimate gives

~~~math
 \mathcal B(\nu,\mu_{A/R})
    \le d_B q t + q D(t+\delta_B)\ll (Y+E_B)/L .
~~~

Subtract and test the sum of $\nu$ and the optimizer for $R$ at $n-v$ in the variational problem for $F$. As in the [sum of optimizers](removing-dense-fibers-at-one-prime-without-a-degree-cutoff.md#using-the-first-slope), the remaining interaction costs at most $d_R\delta_B$. The change of widths and the degree error therefore give

~~~math
 (1-O(1/L))(E_B+E_R)
   \le E_F+O\left(\sqrt{E_B Y/L}+(Y+E_B)/L\right).
~~~

Bound the square-root term including its constant by $E_B/4+O(Y/L)$. This first gives $E_B+E_R\ll Y$. Reinserting this bound, with and without the absorption, proves both lines of (4).

### Retaining the marked root

Start at $F_0=G$. At step $i$ cut $F_{i-1}$ at $q_i$ and put $F_i=R$, $B_i=B$. As long as these steps are defined, (4) gives

~~~math
         E_{F_i}+\tfrac12\sum_{a\le i}E_{B_a}
                         \le (1+\epsilon+C_1 i/L)Y .                  \tag{5}
~~~

Choosing $c$ small enough ensures $E_{F_i}\le2Y$ throughout. If $F_i$ contains $\alpha$, then (3) and (5) give

~~~math
      \sum_{a\le i}\big(L d_{B_a}+nH_{B_a}\big)
                              \ll(\epsilon+i/L)Y .                    \tag{6}
~~~

In particular this uses one error from the first-slope theorem for the entire list.

Inductively assume $F_{i-1}$ contains $\alpha$. Compare its labels to those in $G$ at the current prime. Fix a common $`q_i`$th power and a multiplicity level. If the original fiber had at least $q_i^{3/4}$ labels but now has fewer than $j\le q_i^{2/3}$, it has lost at least half its labels for small $t$. Otherwise a fiber originally this large retains all its remaining labels in $F_i$. Summing at all levels gives

~~~math
       d_{F_i}\ge U_{q_i}-2\sum_{a\lt i}d_{B_a}.
~~~

The comparison uses the surviving initial multiplicities at each root, regardless of which prime was used at an earlier step. By (6) through $i-1$ and the hypothesis in (2), this gives $d_{F_i}\ge U_{q_i}/2$ for $C$ sufficiently large. If $B_i$ contains $\alpha$, the second line of (4), (3) and (5) through $i-1$ give

~~~math
      Ld_{F_i}\ll E_{F_i}\ll(\epsilon+i/L+L^{-1/2})Y ,
~~~

contradicting the same hypothesis after increasing $C$. Thus $\alpha$ stays in $F_i$. This proves the induction.

### Paying for all the ancestors

Put $a=\prod_{i=1}^b q_i$. Start with $\alpha$ in $F_b$ and follow the first multiplicity level backwards. Every root of $F_i$ has at least $q_i^{1/3}$ choices of a root of $F_{i-1}$ with the same $`q_i`$th power. The successive ratios are roots of unity of the distinct prime orders or one. The product uniquely determines all ratios by coprimality. Hence at least $\prod_i q_i^{1/3}$ distinct roots $z$ of $G$ satisfy $z^a=\alpha^a$.

Let $K=\mathbb Q(\alpha^a)$. By the [cyclotomic containment and degree divisibility (4)](../2026-12-18/a-divisor-list-for-all-powers-of-small-log-measure.md#exact-factorization-of-a-stride), $e=[\mathbb Q(\alpha):K]$ divides $2\varphi(a)$ because the exponent gcd is one. Thus $(e,a)=1$. Choose $u,v$ with $ue+va=1$. The unit

~~~math
      \gamma=N_{\mathbb Q(\alpha)/K}(\alpha)^u(\alpha^a)^v
~~~

satisfies $\gamma^a=\alpha^a$, so $\mathbb Q(\gamma)=K$. Each ancestor $z$ has the same absolute logarithmic height as $\gamma$. Its log measure is consequently $[\mathbb Q(z):K]H(\gamma)$, where $H(\gamma)$ denotes the log measure of its minimal polynomial. Exactly $[\mathbb Q(z):K]$ of its conjugates have $`a`$th power $\alpha^a$, by counting embeddings over $K$. Counting once per irreducible factor of $G$ therefore pays at least $H(\gamma)\ge h_{\deg\alpha}$ per distinct ancestor. This proves (2).

## Counting the remaining nontorsion labels

Keep the exponent gcd assumption for now. Take $Q_0=t^{-1/2}$ and a dyadic half $[Q,2Q)$ of $[Q_0,4Q_0)$ with $s\asymp Q_0/L$ primes, using the [elementary prime bounds](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides). Write $\mathcal Q$ for these primes. No prime in the list divides another minus one.

We may suppose $T\le c' L^2$ for a sufficiently small absolute $c'>0$, since otherwise $DL\ll Y$ gives (1). Put $b=\lfloor12(T-1)/L\rfloor+1$. This is at most $cL$ for sufficiently small $c'$ and large $L$. Since $\ln q\ge L/4$, the conclusion of (2) is impossible for this $b$. Thus all but fewer than $b$ primes have

~~~math
         U_q\ll (\epsilon+L^{-1/2}+T/L^2)Y/L .                        \tag{7}
~~~

For a nontorsion root $z$ let $m_z$ be the exponent gcd of its minimal polynomial. If $q\mid m_z$, all $q$ rotations at every level containing $z$ are roots at that level. Such labels count in $U_q$. We next bound the average number of other nontorsion labels.

At each fixed level $k$, apply the [within-stride entropy bound (4)–(6)](../2026-12-19/counting-all-the-degrees-in-a-common-binary-relation.md#losses-within-a-stride) to the distinct nontorsion roots with multiplicity at least $k$. Its parameter $U$ is at most $h/h_D$ since the sum of log measures at any level is at most $h$. Summing over nonempty levels, at most $`D_* (T-1)/\ln 2`$ triples $(z,k,q)$ with $q\nmid m_z$ have another root at that level with the same $`q`$th power.

In each remaining triple, $y=z^q$ generates $\mathbb Q(z)$, since a degree loss would give another conjugate at that level. For fixed $(y,k)$ each prime occurs at most once. If there are $l$ primes, $y$ is a power in its own field of exponent the product of all $l$ primes by Bézout. The root in that field is a unit generating the same field, of degree at most $D$. Hence

~~~math
                  Q^l h_D\le H(y)=q H(z)\le 2Q h .
~~~

In particular $l\ll 1+T/L$.

The number of different $(y,k)$ is at most the degree of the lcm of the first powered layers of $G$ over $\mathcal Q$. Indeed the multiplicity of $y$ in the lcm is the maximum original multiplicity of any preimage at any of these primes. Take $N=\lceil Y/t\rceil\le n$. The log volume $Nh+E_G(N)$ is $O(Y)$ by monotonicity and $DL\ll Y$. By the [successive resultant inequality (2)](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#the-degree-of-the-union-of-the-powered-roots), the smaller of $N/Q$ and the lcm degree is $`O(\sqrt s\,Y/L)`$. Since $N/Q\gg Y/\sqrt t$, it is the degree that satisfies this bound.

Accounting for all triples now gives

~~~math
 D_*\le \frac1s\sum_{q\in\mathcal Q}U_q
       +O\left(\frac{D_* T}{s}+
                 \frac{(1+T/L)Y}{L\sqrt s}\right).
~~~

The error is $o(Y/L)$ uniformly for $T\le c'L^2$. Using (7) and $U_q\le D$ at the exceptional primes proves (1). The same argument bounds the average degree of cyclotomic factors whose order is divisible by the current prime by the average of $U_q$, since at least $q-1$ rotations then have the same order.

## Removing the exponent gcd assumption

Write the minimal polynomial of $\alpha$ as $P(X^m)$ for maximal $m$. Put $\beta=\alpha^m$, $n'=\lceil n/m\rceil$. The [orthogonal splitting into residue classes](the-lattice-cost-of-ordinary-sums-below-the-square-root-of-the-degree-bound.md#when-the-marked-polynomial-is-a-substitution) applies at the first slope as well. The slope is the smallest among the summands and therefore the slope at $\beta$ in width $n'$, by padding. Indeed intersecting any sublattice with the first summand and projecting to the remaining summands can only decrease the product of covolumes. The direct sum of the greatest-rank minimizers at parameter $t$ minimizes at $t$, and is the greatest-rank minimizer by this same rank decomposition. A summand of strictly larger first slope contributes zero.

Let $G'$ be the gcd at $\beta$ in width $n'$. Every shorter summand's minimizing rows at parameter $t$ embed into the longest width's greatest-rank minimizer by [nesting](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). Thus their polynomials are divisible by $G'$. The class containing exponent zero has length $n'$, so taking the gcd over all summands gives exactly $G(X)=G'(X^m)$. In particular $h$ is unchanged, both degrees $`D,D_*`$ are multiplied by $m$, and the smaller-width parameter $T'$ is at most $T$. Since $m\le D\ll nt/L$, we have $mn'/n=1+o(1)$. Applying the primitive case to $\beta$ proves (1) in general.

## Consequences for ordinary binary sums

When $\ln(h/h_D)=o(L^2)$, the degree of the marked unit itself is $o(Y/L)$. If the cyclotomic part of $G$ also has degree $o(Y/L)$, then the ordinary binary log support $S$ and collision entropy $A$ at width $n$ satisfy

~~~math
                         S\sim A\sim nt .
~~~

Indeed $A\sim nt$ by the [collision comparison (3)](the-full-mask-transition-at-the-original-width.md#comparing-the-first-slope-with-the-collision-count). The [projected cube bound](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) on the fitting shifts of $G$ gives $S\le nt+o(Y)+O(D\ln(en/D))$. Here $D=o(nt/L)$ makes the last term $o(nt)$ by monotonicity, while $S\ge A$. Both statements apply also at an eligible prime reading in that comparison via its exact lift, using the gcd at the lift.

The descent does not bound the degree of the cyclotomic factors with orders prime to most of the selected primes. Such factors may have only singleton fibers at all those strides. Nor does (1) give a positive absolute lower bound on $t$.
