# Controlling the cyclotomic degree by sorted layers

## The entire first-slope gcd

Let $\alpha$ be a nontorsion algebraic unit. In the integer lattice of its coefficient relations of length $n$, take the least log covolume per rank $t$ over nonzero sublattices. Take the minimizing lattice of greatest rank and its primitive positive-leading polynomial gcd $G$. As $t\to0$ the [first-slope theorem](the-first-slope-on-an-arbitrary-set-of-active-positions.md#the-interval-theorem) gives a monic $G$ with unit constant term and $0<h=\ln M(G)<t$. Put

~~~math
  D=\deg G,\qquad L=\ln(1/t),\qquad Y=n(t-h),\qquad T=1+\ln(h/h_D),
~~~

where $h_d$ is the least positive log measure of an algebraic unit of degree at most $d$.

**Theorem.** With absolute constants and including all cyclotomic factors and all multiplicities,

~~~math
                 \boxed{\displaystyle \frac{LD}{Y}
                        \ll\frac{T}{L^2}+o(1).}                      \tag{1}
~~~

**Binary consequence.** Read the first $n$ powers starting at exponent zero, either at a nontorsion unit or at $x$ of order at least $n$ modulo an odd prime $p$ with $n=\lceil\log_2 p\rceil$. Write $s$ for the log number of ordinary subset sums divided by $n$ and $a$ for minus the log collision probability of two independent uniform binary words divided by $n$. If $a\to0$ and

~~~math
                        \ln(1/h_n)=o(\ln^2(1/a)),
~~~

then $s\sim a\sim t$, using the first slope of the actual reading. The hypothesis also works with $s$ in place of $a$. This includes every fixed power comparison $h_n\ge a^C$ and allows $\ln(1/h_n)/\ln(1/a)$ to diverge.

The [dense fiber descent](iterating-dense-fiber-removal.md) gives (1) for the nontorsion degree. A cyclotomic factor can have a singleton fiber at every selected prime, with the same powered polynomial every time. We use this repetition twice. Sorting the first powered layers gives one common cyclotomic polynomial of controlled cost. Sorting **all** the powered layers of a second list of nontorsion factors bounds the interaction with that common polynomial.

## Two operations on lists of polynomials

For monic integer $P$ with unit constant term put $d_P=\deg P$, $H_P=\ln M(P)$ and let $E_P(v)$ be the log volume of the first $v$ shifts minus $vH_P$. Write $E_P=E_P(n)$. All three quantities vanish for $P=1$. By the [width bounds](removing-dense-fibers-at-one-prime-without-a-degree-cutoff.md#width-bounds) and the [comparison of widths (7)–(8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error), we have $DL\ll Y\le nt$, $E_G=Y+o(Y)$ and, for $P\mid G$,

~~~math
 \begin{aligned}
 d_P L&\ll E_P,\qquad E_P(n/2)\ge (1-O(1/L))E_P,
 \\ E_P(2n)&\le (1+O(1/L))E_P,\qquad E_P(8n/t)\ll E_P .
 \end{aligned}                                                       \tag{2}
~~~

Round the smaller width down and the larger widths up. If also $P(\alpha)=0$, testing its fitting shifts in the original relation lattice gives

~~~math
                E_P\ge(n-d_P)(t-H_P)\ge Y-Dt=Y-o(Y).                 \tag{3}
~~~

To sort a list $P_i$, replace pairs by lcm and gcd using a fixed sorting sequence, giving $P_i^\downarrow$ with root multiplicities separately sorted in decreasing order. The product is unchanged. At any common width $W$ at least the degree of the lcm of the list, the [gcd and lcm inequality (3)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations) gives

~~~math
 \sum_i E_{P_i^\downarrow}(W-d_{P_i^\downarrow})
      \le \sum_i E_{P_i}(W)
         +\left(\max_i d_{P_i^\downarrow}\right)\sum_i H_{P_i}.      \tag{4}
~~~

Indeed the absolute resultant of each pair of coprime quotients is at least one. Sum the inequalities for the log volumes at common width and subtract $W\sum H_{P_i}$ only at the end. The displayed error bounds the degree correction for the final list. In particular when all inputs divide $G$, one can replace the error by $D\sum_i H_{P_i}$.

For a prime $q$ let $P_{q,j}$ have multiplicity at $y$ equal to the $`j`$th largest multiplicity in $P$ over its $q$ preimages, counting zeros. These are integral by Galois invariance. Their degrees sum to $d_P$ and their log measures sum to $qH_P$. By [interleaving (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials), for $w\ge d_P$,

~~~math
               \sum_{j=1}^q E_{P_{q,j}}(w)
                      \le E_P(2qw)+d_P qH_P.                          \tag{5}
~~~

## Many cuts keeping the sparse side

First assume the exponent gcd of the minimal polynomial of $\alpha$ is one. To prove (1), take any subsequence on which

~~~math
                  LD/Y\longrightarrow \lambda>0,\qquad
                  T/L^2\longrightarrow \tau .
~~~

It suffices to prove $\lambda\ll\tau$, since $LD/Y$ is bounded. Assume instead that $\tau$ is less than a sufficiently small absolute multiple of $\lambda$, including the possibility $\tau=0$.

Use a dyadic half $[Q,2Q)$ of $[t^{-1/4},4t^{-1/4})$ containing $\asymp Q/L$ primes by the [elementary prime bounds](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides). No one divides another minus one. With multiplicities counted by labels $(z,k)$, $`1\le k\le\mathop{\mathrm{mult}}_G(z)`$, put

~~~math
 U_q=\#\{(z,k):\#\{w:w^q=z^q,\ \mathop{\mathrm{mult}}_G(w)\ge k\}
                                                   \ge q^{3/4}\}.
~~~

By [descent (1)–(2)](iterating-dense-fiber-removal.md#a-bound-on-a-list-of-dense-fibers) we have the following estimates, writing $`D_*`$ for the noncyclotomic degree of $G$.

* $`D_*\le D/8`$ for sufficiently small $t$.
* After omitting $O(L)$ primes, $U_q\le D/8$ for every retained prime.

For the second assertion, use $b=\lfloor12(T-1)/L\rfloor+1$ in (2) of the descent. By our choice of $\tau$ this is at most the permitted $cL$, and the required threshold for $U_q$ is at most $D/8$. But $b$ such primes would give $\ln(h/h_D)\ge bL/12>T-1$. Write $\mathcal Q$ for the retained list, $m=|\mathcal Q|\asymp Q/L$.

For each $q$ choose $q^{3/4}\le j_q\le q^{7/8}$ with

~~~math
            j_q(E_{G_{q,j_q}}+d_{G_{q,j_q}})\ll Y/L.
~~~

This follows by (5), (2) and harmonic averaging. Put $R_q=\gcd(G,G_{q,j_q}(X^q))$ and $B_q=G/R_q$. The [one-prime cut (3)](removing-dense-fibers-at-one-prime-without-a-degree-cutoff.md#the-two-divisors-at-one-cut) gives

~~~math
                 E_{B_q}+E_{R_q}\le Y+o(Y)
~~~

uniformly. We have $d_{R_q}\le U_q\le D/8$. If $R_q$ contained $\alpha$, (3) would give $E_{B_q}=o(Y)$, contradicting (2) and $Ld_{B_q}\ge 7LD/8$. Thus $B_q$ contains $\alpha$ and

~~~math
       E_{B_q}=Y+o(Y),\qquad d_{B_q}=D-o(Y/L).                        \tag{6}
~~~

At every $y$ there are fewer than $j_q$ distinct preimages among roots of $B_q$, since only multiplicities strictly above the $`j_q`$th survive. In particular every cyclotomic factor of $B_q$ has order prime to $q$, since at least $q-1$ rotations of a primitive root of order divisible by $q$ have that same order.

## One common cyclotomic polynomial

Write $A_q$ for the cyclotomic part of $B_q$, and $P_q=(B_q)_{q,1}$ for its first powered layer. The cyclotomic part of $P_q$ is exactly $A_q$, since powering permutes each surviving set of primitive roots of the same order. We first bound how often a nontorsion root $y$ can recur in the list $P_q$.

For each occurrence there is $z^q=y$ with $z$ a root of $B_q$. Set $K=\mathbb Q(y)$. The relative degree $e=[\mathbb Q(z):K]$ is less than $j_q<q$ by counting conjugates over $K$. Taking the relative norm of $z$ gives a unit whose $`q`$th power is $y^e$. Since $(e,q)=1$, $y$ is a $`q`$th power in $K$. If $y$ occurs for $l$ primes, Bézout makes it a power of exponent the product of all $l$ primes in $K$. The root is a unit generating $K$, of degree at most $D$. Thus, with $H$ of an individual number denoting log measure,

~~~math
          Q^l h_D\le H(y)\le q H(z)\le 2Q h,\qquad
                         l\ll 1+T/L=O(L).                            \tag{7}
~~~

Sort the list $P_q$ and, separately, the list $B_q$. Write the outputs $P_i^\downarrow,B_i^\downarrow$. By (7), for $m/3\le i\le 2m/3$ the polynomial $P_i^\downarrow$ is purely cyclotomic and equals the cyclotomic part of $B_i^\downarrow$, since those multiplicities were identical in the two lists.

By (5), (2) and (6), $E_{P_q}(2n)\ll Y$. At width $2n$ the total degree of this list is at most $mD=o(n)$. Hence (4) gives

~~~math
                  \sum_i E_{P_i^\downarrow}\ll mY,
~~~

since the correction is at most $mD\cdot 2mQt=o(mY)$. On the original list $B_q$, applying (4) at the same width gives

~~~math
                 \sum_i E_{B_i^\downarrow}\le m(Y+o(Y))
~~~

by (2), (6) and $mDt=o(mY)$. Each $B_i^\downarrow$ divides $G$ and contains $\alpha$, so (3) gives the reverse bound $Y-o(Y)$ individually. We can therefore take a middle index $i$ with

~~~math
         A=P_i^\downarrow,\qquad B=B_i^\downarrow,\qquad
         E_A\ll Y,\qquad E_B=Y+o(Y).                                 \tag{8}
~~~

Indeed all but $o(m)$ indices have the last property with an error tending to zero sufficiently slowly, and a fixed positive proportion of middle indices satisfy the first bound with a large absolute constant. Also $d_B=D-o(Y/L)$ since the sum of all degree deficits $D-d_{B_i^\downarrow}$ is $o(mY/L)$ by (6) and the deficits are nondecreasing.

For each $q$ take

~~~math
               C_q=\gcd(B_q,B)=S_q A'_q ,
~~~

with $S_q$ the noncyclotomic part and $`A'_q`$ the cyclotomic part. The lcm in this comparison is a divisor of $G$ containing $\alpha$. Using (4) at $2n$ on this pair and (2), (3), (6), (8) gives uniformly

~~~math
 \begin{aligned}
    E_{C_q}&\le Y+o(Y),\qquad S_q(\alpha)=0,
    \\ d_{C_q}&\ge d_B+d_{B_q}-D=D-o(Y/L),\qquad d_{A'_q}\ge D/2 .
 \end{aligned}                                                       \tag{9}
~~~

Here we used $`D_*\le D/8`$. Crucially, $A'_q\mid A$ and every order in $`A'_q`$ is prime to $q$. Therefore

~~~math
                            A'_q\mid A(X^q) .                         \tag{10}
~~~

This is why a single sorted layer suffices even though the $A_q$ can differ.

## Averaging the nontorsion tests

Use the normalized circle in turns, kernel $V(x)=-\ln|2\sin(\pi x)|$, pairing $`\mathcal B(\rho,\sigma)=\int(V*\sigma)\,d\rho`$, energy $\mathcal E(\rho)=\mathcal B(\rho,\rho)$, and $\mu_P$ the sum of Poisson probabilities at the arguments of the roots $z$ of $P$ with radii $\exp(-|\ln|z||)$. Allow point masses at radius one. Recall the [variational bounds (7)–(8)](removing-dense-fibers-at-one-prime-without-a-degree-cutoff.md#the-interaction-across-the-cut). At shift count $v$ large compared to $d_P$,

~~~math
 \begin{aligned}
 E_P(v)&\le \mathcal L_P(v)=
 \max_{0\le\nu\le v+d_P,\ \int\nu=d_P}
       \left(\mathcal B(\nu,\mu_P)-\tfrac12\mathcal E(\nu)\right)
              \le E_P(v)+d_P/2,
 \\ V*(\mu_P-\nu_P)&=h_P^{\rm err}-\delta_P,\qquad
 h_P^{\rm err}\ge0,\quad \int h_P^{\rm err}=\delta_P,\qquad
 \mathcal L_P(v)=v\delta_P+\tfrac12\mathcal E(\nu_P)
 \end{aligned}                                                       \tag{11}
~~~

for the optimizer $\nu_P$. For any bounded nonnegative density $\rho$ of mass $d$, Fourier Cauchy–Schwarz gives

~~~math
 -\sqrt{2\mathcal E(\rho)\mathcal L_P(v)}-d\delta_P
  \ \le\ \mathcal B(\rho,\mu_P)
  \ \le\sqrt{2\mathcal E(\rho)\mathcal L_P(v)}+\|\rho\|_\infty\delta_P.  \tag{12}
~~~

Take $\nu_q$ optimizing for $S_q$ at $v=\lfloor n/2\rfloor$, with $\delta_q\ll E_{S_q}/n$ by (2). Let $\rho_q$ be its pushforward by multiplication by $q$. Put

~~~math
        \rho=\sum_q\rho_q,\qquad Z=\sum_q E_{S_q}\ge m(Y-o(Y))
~~~

by (3). We do not assume an upper bound on $Z$. The mass of $\rho$ is at most $mD$ and $`\|\rho\|_\infty\le m(v+D)\le mn`$, since each pushforward averages the preimage densities. We will show

~~~math
                       \mathcal E(\rho)=o(m Z).                       \tag{13}
~~~

For this purpose sort **all** the powered layers $(S_q)_{q,j}$ in a single list. Each $q$ contributes fewer than $j_q\le q^{7/8}$ nonconstant layers. For any root $y$, the primes contributing it are among those counted in (7). Hence the sorted list has at most

~~~math
                        K_0\ll L Q^{7/8}=o(m)
~~~

nonconstant members $U_i$, even with arbitrary multiplicities. Put $w=mn$. We claim

~~~math
                        \sum_i\mathcal L_{U_i}(w)\ll Z .              \tag{14}
~~~

Indeed the total degree is at most $mD=o(w)$. Before sorting, by (5) the energy sum at $2w$ is at most $\sum_q E_{S_q}(4qw)+2mDQt\ll Z$ by (2), since $4qw\le 8n/t$ for small $t$. Apply (4) at $2w$. The correction is at most $2m^2 DQt=o(mY)$ as before. Finally the total degree error from (11) is $O(mD)=o(mY)$. This proves (14).

The identity $\sum_{a=0}^{q-1}V((x+a)/q)=V(x)$ and (11) give

~~~math
                V*\rho\le\sum_i V*\mu_{U_i}+\sum_q q\delta_q .
~~~

Indeed pushing the Poisson measures forward raises roots to their $`q`$th powers with **summed** multiplicities, and sorting leaves their product polynomial unchanged. Integrate against $\rho$ and use the upper bound in (12) on each $U_i$ at $w$. By (14) the sum of the $\delta_{U_i}$ at this width is $O(Z/w)$. Thus

~~~math
       \mathcal E(\rho)
           \ll \sqrt{K_0 Z\mathcal E(\rho)}+Z+mD Q Z/n .
~~~

Since $mD Q/n\ll mQt/L=o(1)$, this gives $\mathcal E(\rho)\ll(1+K_0)Z$ and proves (13).

## The contradiction at the original width

The polynomial $A(X^q)/A'_q$ in (10) is coprime to $S_q$. The [folded resultant bound](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials) gives

~~~math
   \mathcal B(\nu_q,\mu_{A(X^q)/A'_q})
             \le qD(t+\delta_q).
~~~

Its sum over $q$ is $O(mQDt+QD Z/n)=o(Z)$. Substitution gives $\mathcal B(\nu_q,\mu_{A(X^q)})=\mathcal B(\rho_q,\mu_A)$. Summing and applying the lower bound in (12) at $n$ to the common $A$, then (8), (13) and $mY\ll Z$, yields

~~~math
 \begin{aligned}
     \sum_q\mathcal B(\nu_q,\mu_{A'_q})
       &\ge \mathcal B(\rho,\mu_A)-o(Z)
       \\ &\ge -O\left(\sqrt{\mathcal E(\rho)Y}+mD Y/n\right)-o(Z)
        \ge -o(Z).
 \end{aligned}                                                       \tag{15}
~~~

For each $q$ test (11) for $C_q$ at $n$ with $\nu_q$ plus the optimizer for $`A'_q`$ at $n-v$. The masses and density caps add correctly. The cross term besides the one in (15) is at least $-d_{A'_q}\delta_q$ by (11). Using (2) gives

~~~math
   E_{C_q}+D/2\ge
     (1-O(1/L))(E_{S_q}+E_{A'_q})
       +\mathcal B(\nu_q,\mu_{A'_q})-D\delta_q .
~~~

Sum, using $\sum D\delta_q\ll DZ/n=o(Z)$. Equations (9) and (15) imply

~~~math
         m(Y+o(Y))\ge (1-o(1))\left(Z+\sum_q E_{A'_q}\right).
~~~

But $Z\ge m(Y-o(Y))$ and each $E_{A'_q}\gg L D\gg\lambda Y$ by (9) and (2). This is impossible. We obtain $\lambda\ll\tau$ as required, proving (1) for exponent gcd one.

For general exponent gcd $r$, pass to $\alpha^r$ in width $\lceil n/r\rceil$. The [residue class decomposition](iterating-dense-fiber-removal.md#removing-the-exponent-gcd-assumption) preserves $t,h$, divides $D$ by $r$, and reduces $Y$ by the same factor up to relative $o(1)$. Its $T$ is no larger. This proves (1) in full.

## Passage to a prime cycle

The [collision comparison (2)–(3)](the-full-mask-transition-at-the-original-width.md#comparing-the-first-slope-with-the-collision-count) gives $a\le s\le96a$, and as $a\to0$ gives $a\sim t$. In the prime case it also identifies the first slope and minimizer with those at a nontorsion unit reducing to the given $x$ at this same width. Apply (1) to the unit. Since $T\le 1+\ln(1/h_n)$ and $\ln(1/a)\sim L$, the stated hypothesis gives $D=o(Y/L)$, in particular $D=o(nt/L)$.

Every fitting shift of $G$ is an actual relation. The [projected cube bound](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) and the log covolume $nt+o(Y)$ of those shifts give

~~~math
             ns\le nt+o(Y)+O(D\ln(en/D))=nt+o(nt).
~~~

The last step follows by monotonicity of $d\ln(en/d)$ and $D=o(nt/L)$. Together with $s\ge a$ this proves the binary consequence. The argument still allows the rate $t$ to tend to zero. It does not establish a uniform positive exponential growth rate.
