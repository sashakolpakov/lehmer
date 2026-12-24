# All binary collisions before coverage at almost every prime

## A single compatible choice for all lengths

Let $p$ be an $n$-bit prime, $x\ne0\bmod p$, and

~~~math
     A_m(x;p)=\sum_{i=0}^{m-1}\{0,x^i\},\qquad
     S_m=\ln|A_m(x;p)|,\qquad s_m=S_m/m,\qquad L_m=\ln(1/s_m).
~~~

A collision is a pair of binary words with equal readings. A split occurs when the readings differ at a specified lift. We allow **every order** of $x$.

**Theorem.** There are absolute constants $`C,s_0>0`$. Outside an $O(n^{-2})$ fraction of $n$-bit primes, the following holds simultaneously for every $x$. There is one choice of $`y_a\bmod p^a`$ with $`y_1=x`$ and $`y_{a+1}\equiv y_a\bmod p^a`$, usable at **every** length $m$ with $`s_m\le s_0`$ and $`A_m(x;p)\ne\mathbb F_p`$.

1. The total gain in log count over **all** digits is bounded by

~~~math
       0\le\sup_{a\ge1}\ln\frac{|A_m(y_a;p^a)|}{|A_m(x;p)|}
                            \le C S_m/L_m .                           \tag{1}
~~~

2. If additionally

~~~math
            \boxed{\ln p-S_m\ge C(S_m/L_m+\ln n),}                  \tag{2}
~~~

then **every** collision at this length persists to **every** depth. In particular the left side of (1) is zero. The $\ln n$ in (2) can be omitted for $m\le n^{10}$ after increasing $C$.

There is no test on frequencies. The construction works even if $p-1$ different residues are already hit in (1). When a length as in the theorem exists, the same monic irreducible unit polynomial $P$ works at all such lengths. It has a simple root $x$ modulo $p$, and the $`y_a`$ are its root lifts. Its degree $d$ and log measure $H$ satisfy

~~~math
                        d\ll S_m/L_m,\qquad H\ll s_m .               \tag{3}
~~~

For order greater than $p^{1/3}$ it is noncyclotomic. At a length satisfying (2) equality of readings modulo $p$ is exactly equality at a complex root of $P$.

### A positive bound from the first split

At each retained prime take any $m\ge K n$ for a sufficiently large absolute $K$. If **each** lift modulo $p^2$ has a split by $m$, possibly using different pairs, then

~~~math
  \boxed{\displaystyle
     \ln |A_m(x;p)|\ge
           \ln p-O\left(\frac{n}{\ln(m/n)}+\ln n\right).}          \tag{4}
~~~

In particular at $m/n\to\infty$ the count must be $p^{1-o(1)}$. For a sufficiently large **fixed** $K$, even a single split at the selected lift by $Kn$ forces at least $p^{1/2}$ readings there at the first digit and at least $p^{1/(2K)}$ at the original $n$ positions. Here use an integer $K$ and concatenate $K$ blocks. If full coverage has occurred, these lower bounds hold without testing any lift. The statements follow since $`s_m\le(\ln p)/m`$ and (2) is incompatible with a split at the selected lift.

The [uniform linear split test](one-binary-polynomial-constant-on-the-lifts-of-a-residue.md#one-new-value-suffices) for orders greater than $p^{1/3}$ remains open. The estimate goes from just one split at the selected lift to a lower bound on the ordinary count.

## A polynomial selected by a missing residue

We prove the following part at **every prime**. Suppress the subscript $m$ in $S,s,L$. Suppose $`s\le s_0`$ and $`S<\ln p`$. Then some monic irreducible $P$ with $P(x)=0\bmod p$ satisfies (3), and with $\alpha$ any of its roots,

~~~math
       \ln\left|\sum_{i=0}^{m-1}\{-\alpha^i,0,\alpha^i\}\right|
                                  \le S+C_0 S/L .                   \tag{5}
~~~

Thus it is the **number of distinct differences** that stays close on the log scale, including in the range where the difference set at $x$ might already fill the group.

Take fixed small positive constants $\delta,\lambda$. Use $\delta$ sufficiently small for the oblique cube estimate and $\lambda$ sufficiently small for the Lewis coordinate bounds in the [coverage proof](binary-coverage-from-the-number-of-distinct-algebraic-sums.md#a-volume-bound-for-the-finite-quotient). Then take $`s_0`$ sufficiently small. On intervals of $v$ positions use the lattice

~~~math
       \Lambda_v=\{u\in\mathbb Z^v:\sum_{i=0}^{v-1}u_i x^i=0\bmod p\}.
~~~

Minimize $`\ln\det R+\lambda(v-\mathrm{rank}\,R)`$ on sublattices of $`\Lambda_v`$, taking greatest rank at ties. On $\delta m\le v\le2\delta m$ the minimum is at most $48S$ by the [binary lattice comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md). Here $\lambda\le\ln\sqrt2$. The codimension is at most $`48S/\lambda<\delta m/10`$.

Use the [short interval argument](full-binary-coverage-at-the-degree-threshold-for-every-multiplier.md#a-short-interval-for-the-integer-correction) without deletions. Its choice $`\lambda=C_2s`$ is only needed there for a stronger endpoint estimate. The codimension bound above and the fixed small $\lambda$ suffice here. The two translates nest in the next optimizer, so some consecutive widths $l,l+1$ have the same codimension $D$. If $D=0$, the oblique cube argument on the full modular lattice gives every residue, contrary to hypothesis. If $D>0$, the optimizers are primitive even in the ambient integer lattices because their log determinants are below $\ln p$. By growth by one under shifting they consist of all fitting multiples of a primitive integral $Q$ of degree $D$ with $Q(x)=0\bmod p$. The two endpoint coefficients are units by the bound $e^\lambda$ on the last orthogonalized shift in either order. Normalize $Q$ to be monic.

The dual and increment bounds [(3) of the coverage proof](binary-coverage-from-the-number-of-distinct-algebraic-sums.md#a-recurrence-usable-at-every-later-width) hold by the same optimality comparison with kernels and the shorter optimizer. We have

~~~math
 (l-D)\ln M(Q)\le\ln\det T_Q(l)\le48S,\qquad
       \tfrac D2\ln\lfloor l/D\rfloor\le\ln\det T_Q(l).
~~~

The first bound uses Jensen on successive shifts. For the last, $`T_Q(l)`$ has the covolume of the power remainder rows by complementary minors. Each consecutive block of $D$ columns is unimodular since the variable acts by a unimodular companion matrix. Apply concavity of log determinant to the average of the Gram matrices on disjoint full blocks, then add any remaining columns. Consequently

~~~math
                      \ln M(Q)\ll s,\qquad D\ll S/L,                 \tag{6}
~~~

since the initial bound $D\le48S/\lambda$ implies $\ln(l/D)\gg L$.

### Forcing a marked divisor

Use the notation and equations (4)–(9) of the [volume argument](binary-coverage-from-the-number-of-distinct-algebraic-sums.md#passing-to-a-shift-invariant-space) with this $Q$, $j=1$ and the evaluation homomorphism $`\mathbb Z[T]/Q\to\mathbb F_p`$ at $x$. These steps need (3) of that argument with $l/m$ sufficiently small, and no factorization assumption on $Q$. In particular $\ln q=\ln p$ in those formulas. They give

~~~math
       S=\ln p+\min_U\Psi_0(U)+O(D),\qquad
           \Psi_t(U)=h_w(U)+t\dim U-e(U).
~~~

For an invariant space $`V_F`$ of a divisor $F\mid Q$, $`e(V_F)=\ln p`$ when $F(x)=0$ and $`e(V_F)=0`$ otherwise. Indeed in the second case a multiple of $F$ corrects any prescribed residue. Call the first case marked.

Take $`t=-c_2`$ with $`c_2`$ and $\lambda$ as in the [full coverage step](binary-coverage-from-the-number-of-distinct-algebraic-sums.md#every-residue-above-the-threshold). The minimum of $`\Psi_t`$ must be strictly negative. Otherwise (12) there would cover the quotient and the binary rounding (4) would give every residue. Closing a minimizer under the shift as in (9) there gives a divisor $F$ of positive degree $r$ with

~~~math
           \Psi_{-c_2}(V_F)\le\min_U\Psi_{-c_2}(U)+c_0r .
~~~

This divisor is marked since otherwise the integral minor bound $`h_w(V_F)\ge(c_2+c_0)r`$ contradicts strict negativity of the minimum. Thus

~~~math
        h_w(V_F)\le\ln p+\min_U\Psi_0(U)+(c_2+c_0)r
                       \le S+O(D) .
~~~

Take any irreducible factor $P$ of $F$ vanishing at $x$. Equation (6) gives (3). Every signed reading at $\alpha$ is determined by the integer remainder modulo $F$. The latter count is at most $`\exp(h_w(V_F)+O(D))`$ by the cell packing in (10) of the coverage proof with $j=2$, translating the three digits. This proves (5).

## Keeping the same root as the length varies

In the preceding construction we may assume $D\le n$ and $\ln M(Q)\le1/2$ by choosing $`s_0`$ small. Consider **all** monic irreducible unit polynomials of degree at most $n$ and log measure at most $1/2$, before choosing $p$. The [bounded-measure count (3)](../2026-12-17/how-many-multipliers-at-one-prime-have-a-small-ordinary-subset-sumset.md#counting-irreducibles-with-a-varying-measure-cap) bounds the list of noncyclotomic polynomials through degree $d$ by $\exp(O(d/\ln(2d)))$. The cyclotomic list has at most $2d^2$ entries through degree $d$ by the elementary totient bound.

Exclude the primes at which a listed polynomial has a repeated root or two different listed polynomials share a root. The discriminants and pairwise resultants are nonzero integers of log absolute value $O(n^2)$, by the root bound $`|z|\le e^{1/2}`$. Thus the number of excluded primes is $\exp(o(n))$. At every remaining prime the factor $P$ is unique for each $x$ occurring in the construction, **across all the lengths**. Its root is simple. If the order exceeds $p^{1/3}$ it cannot be cyclotomic since this would require an order at most $2n^2$.

Lift this root successively by the linear correction using $P'$. If $x$ never occurs, take any compatible lifts. Two words agreeing at $\alpha$ have difference divisible by $P$, hence agree at every $`y_a`$. The binary count at $\alpha$ is at most the signed count in (5). This proves (1).

### The prime exclusion for exact equality

Here restrict the list to $H\le1/50$, allowed by taking $`s_0`$ smaller in (6). For each remaining $P$ of degree $d$, take the last positive width $v\le2^n$ at which the number of distinct signed readings at $\alpha$ is at most

~~~math
                   B_d=2^{n-1}e^{-Kd} n^{-7},
~~~

with $K$ a sufficiently large absolute constant. Ignore $P$ if no such width exists. Each nonzero signed reading here has log absolute norm at most

~~~math
                         vH+d\ln v\ll n^2 .
~~~

Indeed $`vH\le\ln B_d`$ by [contracting volume](../2026-12-21/an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) for $`0<H\le1/50`$, since signed words include the binary ones. For cyclotomic $P$ the term $vH$ is zero.

Exclude all $n$-bit prime divisors of these nonzero norms. There are $O(n)$ per norm. Summing over the list by degree, then dividing by the number of primes in the dyad, gives an excluded fraction of $O(n^{-5})$, since $K$ dominates the exponential rate of the list. There is no sum over the word lengths or the possible residue roots.

For any $m$ as in the theorem, $`m<p`$ since adding a nonzero step strictly enlarges every proper nonempty subset of a prime cycle until coverage. By (3) and (5), condition (2) puts the signed count at $\alpha$ below $`B_d`$ when $C$ is sufficiently large. Hence $m\le v$, and every signed reading at length $m$ vanishing modulo $p$ vanishes at $\alpha$, by padding with zeros and the exclusions. This proves equality of the partitions and the assertion at every depth. Finally for $m\le n^{10}$, when $S\ge(\ln p)/2$ we have $S/L\gg n/\ln n$, absorbing $\ln n$. When $`S<(\ln p)/2`$ one may reserve half the deficit for $\ln n$ and use the other half in (2), increasing the constant. This completes the proof.

## Selecting the lift by one short collision

At the same cost in exceptional primes there is a choice using only **one** binary collision. Put $w=\lfloor3n/5\rfloor$. If the first $w$ positions at $x$ have no collision, there are already $2^w$ different readings at length $n$. Otherwise take the difference $U$ of **any** two different words colliding there, regarded as a signed integer polynomial. Compute the smallest $i\ge1$ with

~~~math
           U^{[i]}(x)\ne0\bmod p,\qquad
           U^{[j]}(T)=[V^j]U(T+V).
~~~

Put $G=U^{[i-1]}$. Then $G(x)=0$ and $G'(x)=iU^{[i]}(x)\ne0\bmod p$. Use the root lifts of $G$, beginning with

~~~math
    y_2=x_0+pt,\qquad
      t\equiv-\frac{G(x_0)}p\,G'(x)^{-1}\pmod p                    \tag{7}
~~~

for any integer representative $`x_0`$. **This choice satisfies (1) and (2) for every qualifying length**, independently of how the short pair was chosen. Even if there are no qualifying lengths the formula is well-defined. In that case we claim no independence of the choice.

To see this, use the same list through log measure $1/2$. For each $P$ on the list and each nonzero signed $U$ on $w$ sites, write $U=P^i W$ over the integers with $P\nmid W$, allowing $i=0$. Exclude every prime dividing the nonzero resultant of $P$ and $W$. Its log absolute value is $O(n^2)$, since the roots of $W$ have modulus at most two by the signed leading coefficient of $U$ and the remaining coefficients, and the roots of $P$ have modulus at most $e^{1/2}$. We excluded at most

~~~math
                   3^w\exp(o(n))\,O(n^2)=o(2^n/n^3)
~~~

primes because $`(3/5)\ln 3<\ln2`$. If a qualifying length exists, the common $P$ selected above is simple at $x$ and $W(x)\ne0\bmod p$. Thus $i$ in the factorization is precisely the computed multiplicity. Also $P\mid U^{[i-1]}$ since in the expansion of $P(T+V)^i W(T+V)$ every term of $V$-degree below $i$ retains a factor $P(T)$. The simple root lifts of $G$ therefore coincide with the chosen lifts of $P$.

In particular one can run the positive growth test using (7) and just **one** later pair that separates there. For a fixed sufficiently large integer $K$, at each retained prime and each $x$, both absence of a short pair and a split at (7) by length $Kn$ are individually sufficient to prove $`|A_n(x;p)|\ge p^{1/(2K)}`$. If uniform exponential growth fails then for every such $K$ there are long words with no such split at large orders, by the [fixed unit obstruction](one-binary-polynomial-constant-on-the-lifts-of-a-residue.md#one-new-value-suffices). Indeed use a fixed $P$ of log measure below $(\ln 2)/(4K)$ and at most $1/50$. On a positive fraction of primes it has a root of order greater than $p^{1/3}$. The binary log count at width $w$ is at most $`wH+O_P(\ln w)`$ by norm packing, so a short pair exists. By the same resultant exclusions (7) selects its root lift. The nonzero norm bound $`KnH+O_P(\ln n)<\ln p`$ precludes a split there.

## A lower bound from a split at every prime

At every sufficiently large $n$-bit prime let $x$ have order greater than $p^{1/3}$. Suppose each lift of $x$ modulo $p^2$ has a split at width $m$. If $`s=S_m/m`$ is sufficiently small, writing $L=\ln(1/s)$, then

~~~math
             \ln p\le S_m+
                  O\left(\frac{S_m}{L}(1+s^{1/3}\ln m)\right).         \tag{8}
~~~

In particular for any fixed positive integer $K$, if the splits occur by $Kn$ then at the **original** bit length

~~~math
          \boxed{\displaystyle
             \ln|A_n(x;p)|\gg_K n
                      \left(\frac{\ln\ln n}{\ln n}\right)^{3/4}.}      \tag{9}
~~~

The power $3/4$ applies with a split hypothesis. The coefficient of $n$ in (9) still tends to zero.

Indeed (8) is immediate under full coverage. Otherwise take $P$ from the every-prime assertion (5). Its root $\alpha$ is nontorsion since $d\le n$ and the order at the prime exceeds $2n^2$. Contracting volume gives $`mH\le S_m+O(S_m/L)`$. The [fourth-root bound (1)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md) applied at $\alpha$ and the upper bound (5) give

~~~math
       d(m/d)^{1/4}\ln^{3/4}(m/d)\ll S_m,
        \qquad d\ll S_m s^{1/3}/L .
~~~

Here $m/d\gg L/s$ by (3). If $x$ is a multiple root then $p$ divides the discriminant of $P$, so $\ln p\le d\ln d+2(d-1)H$ by the Vandermonde bound. If $x$ is simple, use a pair splitting at the root lift. Its difference cannot vanish at $\alpha$ since then it would be divisible by $P$. The nonzero norm is divisible by $p$ and its log absolute value is at most $mH+d\ln m$. Both cases prove (8). Thus in the simple case it suffices to have the split at just this one lift.

For $m=Kn$, a rate bounded below already gives (9) by concatenation. Otherwise (8) forces $`s^{4/3}\ln n\gg_K L`$. If $s\ge(\ln n)^{-1/2}$ the result follows directly. Below that cutoff $L\ge(\ln\ln n)/2$, proving the stated exponent since $`S_{Kn}\le K S_n`$.
