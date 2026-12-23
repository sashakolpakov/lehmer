# Extra factors in the binary partition

## The estimates

At width $`n=2^i`$ take any [minimizing binary partition](three-position-relations-on-the-binary-partition.md#what-the-first-closure-remembers). Let $F$ be the monic gcd of its nonzero word differences. Write $S=ns$ for the log number of parts, $`s=s_i`$, $\ell=\ln(1/s)$ and $`\Delta_i=s_i-s_{i+1}`$. Work at sufficiently large indices and sufficiently small rates. For a monic integral polynomial $Q$ with unit constant term write $`d_Q=\deg Q`$, $`H_Q=\ln M(Q)`$ and $`S_Q(n)`$ for the log number of binary remainders. Factor

~~~math
      F=\prod_Q Q^{a_Q},\qquad
      F^*=\prod_{H_Q>0} Q^{a_Q},\qquad
      k_i=\sum_{H_Q>0}a_Q
~~~

over distinct monic irreducibles. Thus $`F^*`$ removes precisely the cyclotomic part, retaining multiplicities. Call the index exceptional for this choice when $`k_i\ge2`$. There is always at least one nontorsion factor.

For **each** nontorsion factor $Q$,

~~~math
     \boxed{a_Q d_Q\ell\ll s^{1/3}n\Delta_i.}                         \tag{1}
~~~

At an exceptional index every such factor also satisfies $`d_Q\gg S/\ln n`$, even if one of the log measures exceeds $s/2$.

For **all** factors, including cyclotomic factors, there is an absolute $`\rho>0`$ such that

~~~math
    \boxed{\ell\sum_Q a_Q^{2-\theta}d_Q
                  \ll s^{\rho\theta}n\Delta_i
                    \qquad(0\le\theta\le1).}                         \tag{2}
~~~

The quadratic bound uses a local estimate for the roots at the endpoints of intervals where the extremal density is saturated.

Here and below sums start at a sufficiently large fixed index and only include rates below the fixed cutoff. Under failure of uniform exponential growth this includes the whole tail. For $`0<\theta\le1`$, $`0\le\eta<\rho\theta`$ and $`0\le\gamma<1/3`$ we obtain

~~~math
 \boxed{\begin{aligned}
  \sum_{i\ {\rm exceptional}}\frac{\ell_i}{i s_i^\eta}
          \sum_{H_Q>0}a_Q^{2-\theta} &<\infty ,
       \\ \sum_{i\ {\rm exceptional}}\frac{\ell_i}{i s_i^\gamma}
           \max_{H_Q>0}a_Q &<\infty .
 \end{aligned}}                                                       \tag{3}
~~~

Moreover $`\sum_{i\le I}\ln k_i\ll(\ln I)^2`$. Thus outside $`O((\ln I)^2)`$ indices through $I$, the nontorsion part is a single irreducible of multiplicity one. These statements allow independent choices of partitions at every index, including a choice maximizing $`k_i`$. The estimates do not rule out infinitely many exceptional indices under failure.

## Properties of each factor

By the [transfer of the minimum](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#the-minimum-over-units), $S$ is the minimum of $`S_Q(n)`$ over the minimal polynomials of nontorsion units. The partition modulo $F$ is the given one. Each nontorsion factor $Q$ has $`S_Q(n)\le S_F(n)=S`$, hence equality and precisely the same partition.

In particular no such $Q$ can have the form $`Q_0(T^b)`$ with $b\ge2$. Indeed $`Q_0`$ would again be irreducible with a nontorsion unit as a root. The residue classes of the exponents modulo $b$ give independent readings modulo $`Q_0`$ of lengths $\lfloor n/b\rfloor$ and $\lceil n/b\rceil$. This follows directly by decomposing the polynomial ring as a free module over $`\mathbb Z[T^b]`$. Since $`b\le d_Q<n`$, all lengths are positive. Reading instead at $`Q_0`$ on consecutive blocks of these same lengths gives at most the same count. The inequality is strict. There is a collision at the longest length because $`S<n\ln 2`$. Take its nonzero ternary difference, remove any initial zeros and place its first nonzero coefficient at the last site of the first block, with a longest block second. The two binary words obtained from its positive and negative parts differ in their first block readings by a signed unit, yet coincide on the full reading at $`Q_0`$. This contradicts minimality.

In fact the roots of $F$ cannot contain a full set of $`b`$th roots of a nontorsion number for any $b\ge2$. Otherwise let $`Q_0`$ be the minimal polynomial of that number, which is a unit. Conjugating the full set gives $`Q_0(T^b)\mid F`$. Its binary count lies between that of any one of its irreducible factors and that of $F$, hence equals the minimum. The preceding argument with consecutive blocks again contradicts minimality.

For the lattice estimates use the [fitted gcd](a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#a-bound-for-one-recurrence) at penalty $u=\ln\sqrt2$. For a recurrence $R$ with the same binary partition denote this gcd by $`G_R`$ and put $`X_R=S-nH_{G_R}`$. For any fixed nontorsion factor $P$ of $F$ we have

~~~math
     F\mid G_F,\qquad G_P\mid G_F,\qquad
     0\lt X_F\le X_P\ll n\Delta_i,\qquad H_F\le H_{G_F}\lt s .             \tag{4}
~~~

The second divisibility follows by [nesting](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) from inclusion of the kernel lattices. The last estimate on $`X_P`$ is the [two-block bound (1)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) and $`S_P(2n)\ge 2n s_{i+1}`$.

Let $`f_R(v)`$ be the log covolume of the first $v$ shifts of $R$ and $`E_R(v)=f_R(v)-vH_R`$. Abbreviate $`G=G_F`$, $`D=d_G`$, $`X=X_F`$. We use

~~~math
                D+E_G(n)\ll X.                                       \tag{5}
~~~

In fact the lattice minimum at $u$ is at most $`S+O(s^{1/20}X)`$ by monotonicity and the [growing penalty bound (1)](a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#a-bound-for-one-recurrence). Subtract $`nH_G`$ and apply the [return to the full shift lattice](the-lattice-cost-above-the-fitted-measure.md#returning-to-the-full-shift-lattice). This gives (5). The excess $`E_G`$ is nonnegative and nondecreasing by Jensen on each orthogonalized monic shift.

## A repeated factor in the fourth-root bound

We use the following extension of the [fourth-root determinant estimate (2)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md). Suppose $Q$ is the minimal polynomial of a nontorsion unit, with no expression $`Q_0(T^b)`$ for $`b>1`$, and $`Q^a\mid G`$. Put $`d=a d_Q`$. For $v/d$ sufficiently large,

~~~math
        D+f_G(v)\gg d(v/d)^{1/4}\big(\ln(v/d)\big)^{3/4}.             \tag{6}
~~~

Here are the changes verifying uniformity in $a$. In the cited proof use $G$ as the input multiple and $v$ as the width. Keep the degree drop $e$ of a root of $Q$ under $`z\mapsto z^q`$ for prime $q$, and the same $`h_q`$ from the [single-prime construction (7)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#the-polynomials-for-a-single-prime). Replace its specified squarefree divisor $`U_q`$ by $`U_q^a`$. When $e=1$, the maximum multiplicity over each relevant fiber is at least $a$. When $`e>1`$, the first $e$ sorted layers each have multiplicity at least $a$ on the conjugates of the powered root. Thus the chosen layer with $`e/2<j\le e`$ retains these multiplicities. Taking maximum multiplicities in the next powering and substituting $`T^q`$ still retains at least $a$ on every root of $`U_q`$. The auxiliary polynomial $`V_q`$ is unchanged and contains the new divisor of degree $`d h_q`$.

These specified divisors are pairwise coprime across primes as before. The [resultant inequality (8)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#allowing-common-roots-at-every-step) uses only $`G,V_q,D,h_q`$ and the auxiliary exponent on $G$, with no squarefreeness assumption on $`V_q`$. In the [width argument](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#the-choice-of-width-and-a-large-individual-degree) and the final telescoping sum the only required properties of the specified divisors are $`\deg V_q\ge d h_q`$ and a total degree at least $`d\sum_q h_q`$ in the final lcm if every selected prime is used. Both hold with the new $d$. This proves (6).

Take $v=\lceil X/s\rceil\le n$. Then $v/d\gg1/s$ by (5), and $`D+f_G(v)\ll X`$ by (4) and (5). Substituting in (6) gives $`X\gg d^{3/4}(X/s)^{1/4}\ell^{3/4}`$. This proves (1) by (4).

## Charging squared multiplicities

For a distinct complex root $z$ of $G$ let $`m_z`$ be its multiplicity and let $`r_z=|\ln|z||`$. We prove

~~~math
                       \ell\sum_z m_z^2\ll X .                        \tag{7}
~~~

Set $v=\lceil X/(s\ell)\rceil\le n$ and $b=v+D$. Then $v/D\gg1/(s\ell)$, $\ln(v/D)\gg\ell$ and $bs\ll X/\ell$ by (5).

Work on the circle of length one. Fold each root into the closed unit disk by reflection, then contract by a common factor $`e^{-\epsilon}`$ with $`\epsilon>0`$. Let $\mu$ be the sum of their Poisson densities with multiplicities. Thus a root at angle $`x_z=\arg(z)/(2\pi)`$ contributes $`m_z`$ times a Poisson probability density centered at $`x_z`$ with radial parameter $`e^{-r_z-\epsilon}`$. Use the [circle potential (3), (4) and contact estimate (6)](../2026-12-18/the-gram-increments-of-every-factor-from-one-short-block.md#a-circle-potential) at width $v$. They supply a continuous $h\ge0$ and a density $0\le\nu\le b$ such that

~~~math
      2|D_x|h=\mu-\nu,\qquad
      \int\frac{h(x)}{\mathop{\mathrm{dist}}(x,y)^2}\,dx\ll b
                                 \quad\text{if }h(y)=0 .
~~~

Here $`|D_x|`$ has Fourier multipliers $`|j|`$. For the components $I$ of $`\{h>0\}`$ let $`L_I`$ be their lengths. They sum to at most $D/b$. The [energy bound for saturated intervals (4)–(5)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#an-energy-gain-from-the-saturated-intervals) gives

~~~math
            b^2\ell\sum_I L_I^2\ll E_{G,\epsilon}(v)+D,
~~~

where the smoothed excess tends to $`E_G(v)`$ as $\epsilon\downarrow0$.

At any zero $y$ of $h$ we claim

~~~math
           \mu\{x:\mathop{\mathrm{dist}}(x,y)\le t\}\ll bt
                                \qquad(0\lt t\le 1/8).                  \tag{8}
~~~

Test the equation for $h$ against a nonnegative smooth bump $\phi$ which is one through distance $t$, vanishes beyond $2t$ and is scaled from a fixed bump. The function $`|D_x|\phi`$ is nonpositive outside its support by the positive Poisson semigroup and is $O(1/t)$ everywhere by summing the Fourier bound $`|\widehat\phi(j)|\ll t(1+t|j|)^{-3}`$. Self-adjointness, the bound on $\nu$ and the contact estimate give

~~~math
        \int\phi\mu\le O(bt)+O(1/t)
                  \int_{\mathop{\mathrm{dist}}(x,y)\le2t}h(x)\,dx
                    \ll bt ,
~~~

proving (8).

For $`0<u\le1/8`$ a Poisson probability density with radial parameter $`e^{-u}`$ puts at least an absolute positive mass within distance $u$ of its center, by its explicit formula. Fix a sufficiently small absolute $`c>0`$ and take $\epsilon\le c/b$. For each root with $`r_z\le c m_z/b`$, put $`t_z=2c m_z/b`$. Its own density contributes $`\gg m_z`$ within distance $`t_z`$ of $`x_z`$. If a zero of $h$ were within that same distance, (8) at radius $`2t_z`$ would give $`m_z\ll c m_z`$, impossible. Thus $`x_z`$ lies inside a component $I$ with $`L_I\ge t_z`$. Applying (8) at an endpoint with radius $`2L_I`$ gives

~~~math
            \sum_{x_z\in I,\ r_z\le c m_z/b}m_z\ll bL_I .
~~~

The radii qualify since $D/b=o(1)$. Square this estimate and sum over the components. For the other roots use $`m_z^2\le c^{-1} b m_z r_z`$. Since the constant term is a unit, $`\sum_z m_z r_z=2H_G`$. Consequently

~~~math
         \sum_z m_z^2\ll (E_{G,\epsilon}(v)+D)/\ell + bH_G .
~~~

Let $\epsilon\downarrow0$ and use (4), (5) and $bs\ll X/\ell$ to obtain (7).

By divisibility $`\sum_Q a_Q^2 d_Q\le\sum_z m_z^2`$. At the other endpoint we use the [degree bound for the full binary gcd (2)](the-determinant-loss-on-passing-to-an-additive-image.md#the-full-gcd-of-the-binary-differences),

~~~math
                \ell\sum_Q a_Q d_Q\ll s^\rho X_P .
~~~

Hölder interpolation and (4) give (2).

## The exceptional indices

Suppose $`k_i\ge2`$. For a nontorsion factor $Q$ with $`H_Q\le s/2`$, norm packing gives $`S\le nH_Q+d_Q\ln(6n)`$, whence $`d_Q\gg S/\ln n`$. Indeed for any length $L$ the reading at a conjugate $z$ lies in the disk of radius $`L\max(1,|z|)^L`$. Divide each real coordinate range into intervals of length at most $1/2$, keeping both coordinates of one conjugate in each nonreal pair. Distinct remainders differ in some box coordinate since otherwise all conjugate differences would have modulus less than one, contradicting the integral nonzero norm. There are at most $`(6L)^{d_Q}e^{LH_Q}`$ boxes.

If $`H_Q>s/2`$ there must be a distinct nontorsion factor $R$, by (4) and additivity. Then $`S_Q(n)=S_R(n)=S_{QR}(n)=S`$. This implies $`E_Q(n)\gg S`$. Otherwise along a sequence with $s\to0$ and $`E_Q(n)=o(S)`$, the [product estimate (1)](removing-one-factor-from-a-joint-binary-reading.md#the-product-estimate) with the removed factor equal to $Q$ would give $S=2S+o(S)$. Indeed the fitted gcd for $QR$ contains $QR$, so after removing $Q$ it still contains $R$. For the irreducible $Q$ we have

~~~math
               E_Q(n)\le (d_Q-1)H_Q+\tfrac12 d_Q\ln(n+d_Q).
~~~

To see this, put $`L=n+d_Q`$. The $`d_Q`$ evaluation rows of the powers from $0$ to $L-1$ at the distinct roots have joint volume $`e^{f_Q(n)}`$ times the absolute Vandermonde determinant on the first $`d_Q`$ sites. Indeed the first $`d_Q`$ coordinate vectors together with the shifts form a unimodular basis. Project the coordinate vectors off the shift span and take volumes. The Vandermonde determinant has magnitude at least one by the nonzero integral discriminant and Hadamard bounds the row volume by $`L^{d_Q/2}e^{(L-1)H_Q}`$. This gives the stated inequality, hence $`d_Q\gg S/\ln n`$ in this case too.

Using this lower bound in (1) and (2) bounds the summands in (3) by constant multiples of $`s_i^{a-1}\Delta_i`$, with $a=\rho\theta-\eta$ and $a=1/3-\gamma$, respectively. We can take $`\rho<1`$. For $`0<a<1`$,

~~~math
         s_i^{a-1}\Delta_i\le \int_{s_{i+1}}^{s_i} v^{a-1}\,dv .
~~~

The intervals have disjoint interiors by concatenation, proving (3). At the quadratic endpoint the same argument gives, for every $`\epsilon>0`$,

~~~math
     \sum_{i\ {\rm exceptional}}
       \frac{\sum_{H_Q>0}a_Q^2}{i(\ln\ell_i)^{1+\epsilon}}<\infty
~~~

by integrating $`1/(v\ln(1/v)(\ln\ln(1/v))^{1+\epsilon})`$ near zero.

Finally some nontorsion factor $Q$ has $`H_Q\le s_i/k_i`$. Its degree is at most $S/\ln 2$ by independence of the first $`d_Q`$ sites. Testing this factor at width $`2^h n`$ gives

~~~math
             \frac{s_{i+h}}{s_i}
                \le\frac1{k_i}+O\big((i+h)2^{-h}\big).
~~~

For $i\le I$ choose $`h=\lceil6\log_2 I\rceil`$. The [unit degree lower bound (3)](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#the-minimum-over-units) gives $`s_{I+h}\gg(\ln I/I)^3`$. The error is $`O(I^{-5})`$. Since $`s_i\le\ln 2`$ we get $`\ln k_i\le\ln(s_i/s_{i+h})+O(I^{-2})`$. Summing over $i\le I$ telescopes into at most $h$ initial and $h$ final terms, proving $`\sum_{i\le I}\ln k_i\ll(\ln I)^2`$.

The distinction between the two parts of $F$ matters. For instance, if $P$ is any nontorsion factor and $`|P(1)|>n`$, every ternary multiple of $P$ of length $n$ must vanish at one, since its value there is divisible by $P(1)$. More generally a cyclotomic polynomial $C$ is forced into $F$ whenever $`|\mathrm{Res}(P,C)|>n^{d_C}`$. Indeed evaluating a ternary multiple of $P$ on the roots of $C$ gives a resultant divisible by $\mathrm{Res}(P,C)$ and of magnitude at most $`n^{d_C}`$. The estimates above leave open both the removal of the exceptional indices and the summability of the three-position losses.
