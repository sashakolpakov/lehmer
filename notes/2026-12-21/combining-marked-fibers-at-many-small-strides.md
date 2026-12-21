# Combining marked fibers at many small strides

## Excluding all but the orders one and two

Use the [prime-cycle statistics](robust-centers-of-marked-fibers-in-the-same-prime-cycle.md#a-weaker-order-test). Thus $p$ is prime, $n=\lceil\log_2p\rceil$, and the eligible multipliers in $\mathbb F_p^\times$ have order at least $n$. For the ordinary binary sum on the first $n$ powers of $x$, starting at exponent zero, let $S_x$ be the support, $a(x)$ the negative log collision probability divided by $n$, $s(x)=\ln|S_x|/n$, and $t(x)$ the least log covolume per rank in the integer relation lattice. Write $a_p,s_p,t_p$ for the respective minima.

**Theorem.** Suppose $t_p\to0$ and write $L_p=\ln(1/t_p)$. Put $K=30000000$. It suffices to have at least $3\lceil L_p^6\rceil$ primes $q$ in some $[Q,2Q)$ with

~~~math
                 L_p^8\le Q\le t_p^{-1/(100K)},\qquad
                   p\not\equiv 1,-1\pmod q                           \tag{1}
~~~

to conclude

~~~math
             s_p\sim a_p\sim t_p,\qquad
             \ln|bS_x|\sim nt_p\quad (1\le b\le t_p^{-C})            \tag{2}
~~~

for each fixed $C>0$ at every relative $1+o(1)$ minimizer of any one statistic. Here $bS_x$ denotes the sum of $b$ copies of $S_x$, and the repeated-sum comparison is uniform over these integers and multipliers. All three statistics at each such $x$ are asymptotic to $t_p$.

The [single-prime comparison](robust-centers-of-marked-fibers-in-the-same-prime-cycle.md) uses order greater than $240$ but allows larger $Q$. The additional step here is to work with a product of strides. A preimage outside the prime field can be detected by the coordinates where it differs from the unique prime-field preimage. We bound the number of different sets of such coordinates, even across different outputs and without any assumption on the frequency of an output.

## The comparison and the widths

As in the [single-prime proof](robust-centers-of-marked-fibers-in-the-same-prime-cycle.md#marked-fibers-before-and-after-reduction), work at $t=t(x)\sim t_p$. Use the lifted first-slope gcd $G$, monic integral with unit constant term. For such polynomials $P$ use $d_P=\deg P$, $H_P=\ln M(P)$ and $E_P(v)$ for the log volume of the first $v$ shifts minus $vH_P$. Put $E_P=E_P(n)$ and use zero for the constant polynomial one. Write

~~~math
              D=d_G,\qquad L=\ln(1/t),\qquad
                       h=H_G,\qquad Y=n(t-h).
~~~

We have $0<h<t$, $DL\ll Y$ and $E_G=Y+o(Y)$. Suppose to the contrary of the desired $DL=o(nt)$ that $DL\gg nt$ on a subsequence, so $Y\gg nt$. We use

~~~math
                   n(t-H_P)\le E_P+o(Y)                              \tag{3}
~~~

whenever $d_P\le D$ and $P$ has an eligible root modulo $p$. This is the fitting-shift test at the prime minimum. Fix reduction at one prime of a common splitting field over $p$ and denote it by a bar.

If $\lceil L_p^6\rceil$ of the primes in (1) have $`\mathop{\mathrm{ord}}_q p>240`$, the [single-prime comparison](robust-centers-of-marked-fibers-in-the-same-prime-cycle.md#a-weaker-order-test) already applies. Otherwise retain all the primes of orders $3$ through $240$. Take a product $R$ of at most $K$ distinct retained primes. We have $R\le t^{-1/50}$ eventually. All its prime divisors tend to infinity uniformly. For $d\mid R$, let $P_{d,i}$ have at each output the $`i`$th largest multiplicity of its $d$ complex preimages under the power $d$ in $P$, including zeros. These powered layers are again monic integral with unit constant term. The layer at $d=1$ is $P$ itself.

We use $P$ equal to $G$ or obtained by up to two successive layer operations whose strides have product $d_0\mid R$. For these inputs

~~~math
      d_P\le D,\qquad H_P\le Rt,\qquad E_P(2Rn)\ll Y,\qquad
                         E_P(2Rn)\ll E_P.                            \tag{4}
~~~

Indeed the [interleaving bound (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) with total width $2v$ gives at shift counts $v\ge n$, for $d_0d\mid R$,

~~~math
   \sum_{i=1}^d E_{P_{d,i}}(v)
         \le E_P(2dv)+d_P dH_P,\qquad
   \sum_i d_{P_{d,i}}=d_P,\qquad \sum_i H_{P_{d,i}}=d H_P .           \tag{5}
~~~

In particular $H_P\le d_0t$. Iterating from $2Rn$ back to $G$ costs $O(DRt)=o(Y)$ and uses at most $8R^2n$ shifts of $G$. For any nonconstant polynomial here, $d_P L\ll E_P$ by the [disjoint block estimate](removing-dense-fibers-at-one-prime-without-a-degree-cutoff.md#width-bounds) with $\lfloor t^{-1/2}\rfloor$ blocks, since the linear term costs at most $d_P R\sqrt t=o(d_P)$. Thus the [comparison of widths (7)–(8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives $E_P(8R^2n)\ll E_P$, proving (4). All these bounds are uniform.

## Centers over a composite modulus

Fix $P$ as in (4) and $m$ with $d_0m\mid R$. At any $y$ with a preimage in the roots of $P$ under the power $m$, label the preimages $\zeta^i z$ for a primitive $`m`$th root $\zeta$ and $z^m=y$.
Use positions in $\mathbb Z/m$. Call $y$ marked if $\bar y\in\mathbb F_p$ has order at least $n$. At a marked output the entire multiplicity vector is invariant under the affine Frobenius permutation $i\mapsto pi+b$ of the reduced preimages.

Indeed the [proof by sorting the rotations and preserving ties](robust-centers-of-marked-fibers-in-the-same-prime-cycle.md#marked-fibers-before-and-after-reduction) applies with $\varphi(m)$ cyclotomic embeddings. Its width requirement holds since $mD=o(n)$, and its total log resultant budget is at most

~~~math
     m\varphi(m)\big((n-d_P)H_P+E_P(n-d_P)\big)
              \ll R^2(nRt+Y)=o(\ln p).
~~~

As $\gcd(p-1,m)=1$, Frobenius has a unique fixed point $u$ in the positions. Its preimage reduces into $\mathbb F_p$ with order at least $n$.

Let $S$ be the nonempty support of the multiplicity vector. Suppose first that $S$ has trivial translation stabilizer. Then **every** affine permutation preserving $S$ fixes $u$. Its commutator with Frobenius is a translation, as linear parts commute, and preserves $S$. Thus it commutes with Frobenius and preserves the unique fixed point. Consequently on each affine image $T$ of $S$ there is a well-defined center $u(T)$ transported from $u$ by any affine map carrying $S$ to $T$. Here affine permutations always have invertible linear part. The center of any other marked support in the same affine orbit is obtained by this transport, since its Frobenius has the same linear part and every stabilizer fixes the transported center.

### All the marked support types together

Group the aperiodic marked supports, meaning those with trivial translation stabilizer, by affine orbit $\mathcal A$. For each orbit construct a polynomial $B_{\mathcal A}$ as follows. At every complex output of $P$ at stride $m$, marked or otherwise, let $f$ be its multiplicity vector in the preimage positions and $`X_\lambda=\{i:f(i)>\lambda\}`$. Use the multiplicities

~~~math
         c_{\mathcal A,v}(f)=\int_0^\infty
             {\bf1}_{\{X_\lambda\in\mathcal A,\ u(X_\lambda)=v\}}
                            \,d\lambda
~~~

at position $v$ for $B_{\mathcal A}$. This is integral and equivariant under all affine permutations, hence yields monic integer polynomials with unit constant term, independently of the base preimages. In each fiber, summing the multiplicities over all orbits and all positions costs at most $\max f$. Thus $d_{B_{\mathcal A}}\le d_P$ and $H_{B_{\mathcal A}}\le H_P$. Each has an eligible reduction by the levels $0\le\lambda<1$ at its own marked output.

We claim the simultaneous bound

~~~math
                  \sum_{\mathcal A} E_{B_{\mathcal A}}
                       \le 8 E_P+o(Y).                               \tag{6}
~~~

For nonnegative real vectors with a fixed ordering of the positions, $c$ selects some of the successive differences of ordered coordinates, with a zero appended. No coordinate of $c$ receives two such differences because different prefix sizes have different cardinalities. These linear formulas agree at ties. Summing squares of successive differences and subdividing segments at ordering changes gives $`\|c(f)-c(g)\|_2\le 2\|f-g\|_2`$. As in [the norm extension (9)](robust-centers-of-marked-fibers-in-the-same-prime-cycle.md#detecting-the-same-center-five-times), with $`W(f)=\sqrt{8\|f\|_2^2-\|c(f)\|_2^2}`$, one gets

~~~math
    0\le c(f)\cdot c(g)+W(f)W(g)-8f\cdot g
            \le 8m(\max f)(\max g),
~~~

with the expression zero on the diagonal. In fact on the unit sphere $`W\ge2\ge\|c\|_2`$, so the difference of the $W$ values in absolute value is bounded by the distance between the $c$ vectors. Use homogeneity for general inputs.

Apply the [split-density argument for the angular energies](robust-centers-of-marked-fibers-in-the-same-prime-cycle.md#comparing-the-angular-energies) with $P$ in place of $G$, the rotations by $\zeta$, and $U=P_{m,1}(X^m)$ at cap $n+d_P$. Here $d_U\le mD=o(n)$, $H_U\le mH_P\le Rt$, and the mean error satisfies $n\bar h_U/m\ll Y/L$. Indeed the logarithm of width over degree is $\gg L$ and $E_U(n+d_P-d_U)\le m E_{P_{m,1}}(2n)\ll mY$ by (4)–(5). The sum of all output coefficients for one label is at most $\max f$, so after averaging over rotations the mean and degree errors total $O(D+D\bar h_U+n\bar h_U/m)=o(Y)$ regardless of the number of orbits. In the quadratic form comparing the outputs to eight copies of $P$, add the positive term from $W(f)W(g)$. The off-diagonal bound above and the averaged folded resultant estimate then cost $O(d_U(H_U+\bar h_U))=O(R^2 Dt)=o(Y)$. This proves (6) with no orbit-count factor.

At $P=G$, (3) and (6) imply that at most **eight** different aperiodic marked support types occur at any one stride $m\mid R$. Indeed each has $E_{B_{\mathcal A}}\ge Y-o(Y)$, and $E_G=Y+o(Y)$. If $P$ is another polynomial from (4) with an aperiodic marked support, taking even one orbit gives

~~~math
               n(t-H_P)\le 8 E_P+o(Y).                              \tag{7}
~~~

At stride one we can use (3) directly.

### Allowing a translation stabilizer

For $P=G$ or $P=G_{d,i}$ with $dm\mid R$, suppose just that it has a marked output at stride $m$. Then

~~~math
                     n(t-H_P)\le C_0 E_P+o(Y)                        \tag{8}
~~~

as a one-sided bound, with an absolute constant on $E_P$.

Indeed let the translation stabilizer of its support at that output have order $e$. The support consists of full cosets of this subgroup. Therefore **every** layer $P_{e,j}$, $1\le j\le e$, has the same support in the quotient fiber at stride $m/e$, obtained by sending each preimage to its $`e`$th power. The quotient support has trivial translation stabilizer, since any stabilizing translation lifts to one preserving the union of full cosets. Apply (7) or (3) to each layer. Summing the uniform errors and dividing by $e$ gives

~~~math
       n(t-H_P)\le \frac8e\big(E_P(2en)+d_P e H_P\big)+o(Y)
                     \le C_0 E_P+o(Y)
~~~

by (4)–(5), since $d_P H_P\le DRt=o(Y)$. This proves (8), including for a full support.

## No nearly full coset

Take a marked output $y$ at stride $R$ in $G$, and its support $S\subseteq\mathbb Z/R$. Let $d>1$ divide $R$. If some coset of the subgroup of order $d$ contains $l$ points of $S$, then every layer $G_{d,i}$ for $1\le i\le l$ has the marked output $y$ at stride $R/d$. By (8), (4) and (5),

~~~math
              lnt\le ndh+O(Y)+o(dY).
~~~

As $d\to\infty$ uniformly and $Y\gg nt$, for some $c>0$ along our subsequence

~~~math
                         l\le(1-c)d.                                \tag{9}
~~~

In particular every marked support at stride $R$ is aperiodic. This rules out a large nearly full coset even if none of the points in that coset individually reduces to the prime field.

## A uniform bound independent of the number of strides

Write $a=p\bmod R$. For any marked support $S$ at stride $R$, there exist two affine images $T,T'$ with different transported centers and $|T\triangle T'|<20$.
Indeed the [five-center test (7)–(10)](robust-centers-of-marked-fibers-in-the-same-prime-cycle.md#detecting-the-same-center-five-times) uses only the affine equivariance of the center and the fact that its preimage reduces to an eligible element. Both were proved above. If the images were separated, the five level tests there would have squared Lipschitz constant two. Their angular bound is $4 E_G+o(Y)$ by the argument of (6), with total mean cost now at most $5n\bar h_U/R$. Each output has an eligible reduction and log measure at most $h$, contradicting (3).

Both images are invariant under the affine maps of linear part $a$ fixing their respective centers. Composing one map with the inverse of the other gives a translation $v\ne0$, since $1-a$ is a unit. Hence

~~~math
        |T\triangle(T+v)|\le 2|T\triangle T'|<40,\qquad
                      |T\triangle(T+av)|<40                          \tag{10}
~~~

by conjugation for the second estimate. Write $V=\langle v\rangle$ and $d=|V|$. Every nonempty coset section of $T$ by $V$ is proper by (9), which is invariant under affine permutations. Thus each nonempty section contributes at least two to the first symmetric difference. There are fewer than twenty such sections.

Translate any such section into $V$ and let $A$ be the smaller of this section and its complement in $V$, with $s=|A|$. Put

~~~math
        F=\{(i+ja)v:-1000\le i,j\le1000\},\qquad b=80000.
~~~

For all sufficiently large inputs these $(2001)^2$ translations are distinct. Indeed a coincidence would imply $i'+j'a=0\bmod d$ for some pair of bounded integers not both zero. Reduce at a prime $q\mid d$. Since $q\to\infty$, both coefficients must be nonzero. Along a subsequence fix these integers and the order $l\in[3,240]$ of $p$ modulo $q$. The divisibility $q\mid (-i')^l-(j')^l$ forces equality over the integers. Thus $a=\pm1\bmod q$, contradicting (1).

By (10), $|A\triangle(A+u)|\le b$ for every $u\in F$. Both translations in (10) preserve each coset of $V$ and replacing a section by its complement preserves the size of its symmetric differences. Suppose $s\ge 2b$. Put $k=\lfloor s/(2b)\rfloor\ge s/(4b)$. Every $u\in kF$ satisfies $|A\cap(A+u)|\ge 3s/4$. Summing over $V$ gives

~~~math
                        |kF|\le 4s/3\lt d .
~~~

On the other hand $F$ is symmetric, contains zero and generates $V$. In its Cayley graph choose a shortest path from zero to a point outside $kF$. It has length greater than $k$. The translates of $F$ centered at path distances $0,3,6,\ldots$ through $k-1$ are disjoint and contained in $kF$. Thus

~~~math
              (k/3)|F|\le |kF|,\qquad
                |F|\le4s/k\le16b<(2001)^2,
~~~

a contradiction.

We conclude $s<160000$. Since $d$ tends to infinity uniformly, (9) implies that the section itself is the smaller side eventually. With fewer than twenty sections this proves

~~~math
                            |S|<3200000.                             \tag{11}
~~~

The bound is independent of the number of prime factors of $R$.

## Counting the prime coordinates of an obstruction

Call a retained prime $q$ bad if some nontorsion root $w$ of $G$ satisfies

~~~math
                  \bar w\notin\mathbb F_p,\qquad
                         \bar w^q\in\mathbb F_p.
~~~

Suppose there are at least $K$ bad primes. Take $R$ to be the product of $K$ of them. For each such $q$ choose a witness $w_q$. The order of $\bar w_q$ is $\gg n/t$, even outside $\mathbb F_p$. Indeed for order $l$ the nonzero norm of $w_q^l-1$ is divisible by $p$ and bounded in absolute value by $2^D\exp(lh)$. Thus $w_q^R$ is a marked output.

For each marked support $S$ at stride $R$ with center $u$, record at each $i\in S$ the set of prime coordinates

~~~math
                     I(i)=\{q\mid R:q\text{ prime},
                                         \ i\ne u\bmod q\}.
~~~

The collection of sets $I(i)$ depends only on the affine orbit of $S$, since differences from the center are multiplied by a unit under affine changes.

In the fiber of $w_q^R$, let $z$ be the preimage at the fixed center. Then $\bar z\in\mathbb F_p^\times$. The quotient $\bar w_q/\bar z$ is an $`R`$th root of unity outside $\mathbb F_p$, and its $`q`$th power is in $\mathbb F_p$. Since $\gcd(R,p-1)=1$, this $`q`$th power must be one. The quotient has order exactly $q$. Reduction preserves the order of $`R`$th roots of unity, so the position of $w_q$ records precisely the singleton $`\{q\}`$.

By (6) and (9) there are at most eight marked support types, and (11) permits fewer than $3200000$ different sets per type. This would give

~~~math
                         K<8\cdot3200000,
~~~

contrary to the choice of $K$. Hence fewer than $K$ retained primes are bad.

## Returning to one prime cycle

Discard the bad primes. At least $\lceil L_p^6\rceil$ retained primes remain eventually. For these primes every nontorsion root of $G$ with its $`q`$th power reducing into $\mathbb F_p$ itself reduces into $\mathbb F_p$. Since $\gcd(q,p-1)=1$, two such roots with equal $`q`$th powers must coincide. Indeed they reduce to the same preimage in $\mathbb F_p$ and reduction is injective on the $`q`$th roots of unity. In particular every marked nontorsion root survives the first cut of the [two-cut argument](robust-centers-of-marked-fibers-in-the-same-prime-cycle.md#the-two-cuts-and-the-number-of-exceptions), and every competing preimage at another retained stride of the same output is marked. These are the two properties required there. The range of $Q$ in (1) lies inside the range used for those cuts. The resulting degree contradiction proves $DL=o(nt)$, and the same projected cube and collision comparison yield (2).

This argument leaves the case where almost all available primes have $p\equiv1$ or $-1$ modulo them. In the first case the affine Frobenius may be the identity and in the second the two directions in (10) coincide up to sign. The proof does not give a uniform positive growth rate.
