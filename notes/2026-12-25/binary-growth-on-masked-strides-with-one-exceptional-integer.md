# Binary growth on masked strides with one exceptional integer

## A bound in the original prime field

Let $p$ be an odd prime, $N=\lceil\log_2 p\rceil$ and $x$ of order at least $N$ modulo $p$. For $I\subseteq[0,N)\cap\mathbb Z$ write

~~~math
 S_I=\ln\left|\sum_{i\in I}\{0,x^i\}\right|,\qquad
 A_I=-\ln\max_y\Pr\left(\sum_{i\in I}B_i x^i=y\right),
~~~

where the bits are independent and fair. Write $S=S_{[0,N)}$, $s=S/N$ and $L=\ln(1/s)$. Suppose $s$ is sufficiently small. Let $1\le m\le N$ be such that the first $m$ powers give distinct sums with digits $0,\ldots,m^4$. Put

~~~math
 b=\max\{1,Ss^{1/3}/(mL)\},\qquad
 V=\begin{cases}
 Ls^{-1/3} & (b\le s^{-1/2}),
 \\ L & (b>s^{-1/2}).
 \end{cases}
~~~

The following assertion includes arbitrary composite strides with repetitions of prime factors. Write $\omega(q)$ for the number of **distinct** prime divisors.

**Theorem.** There is a single integer $1\le a\ll bm$ with the following property. For each integer $k\ge1$ there is an integer $E_k\ge1$ with

~~~math
                     \ln E_k\ll k^4 b^3\ln\ln(10N) .                    \tag{1}
~~~

For every $q\ge1$ with $\omega(q)\le k$ and $\gcd(q,E_k)=1$, put

~~~math
               h=c\min\{V,\ q s/(kb)^3\}                              \tag{2}
~~~

for an absolute $c>0$. Choose any one residue $u_i\bmod q$ independently for each $0\le i<a$. Take **any** subset $I$ of the positions

~~~math
       i+a j\in[0,N),\qquad 0\le i\lt a,\qquad j\equiv u_i\bmod q .
~~~

Then, simultaneously for all these choices,

~~~math
 \boxed{\begin{aligned}
       S_I\ge A_I&\gg |I|\min(1,h),
       \\ |I|\ln2-A_I&\ll |I|(1+h)e^{-2h}.
 \end{aligned}}                                                       \tag{3}
~~~

If $|I|<e^{2h}$ the subset sums are all distinct. More generally every integer relation lattice on $I$ at $x$ has log covolume at least $h$ times its rank.

This is an ordinary row modulo $q$ when $a=1$. For any $a$ one can take all positions of a single ordinary row modulo $r$ whenever $q$ divides $r/\gcd(a,r)$. Indeed in each class modulo $a$ the condition on $j$ is either empty or one class modulo $r/\gcd(a,r)$. Also the displayed selection always allows at least $N/q$ positions in total by taking a largest class in each row. The integer $a$ accounts for a possible pure substitution in an irreducible polynomial and is fixed before any stride is chosen.

At stride one there is also a [lower bound on increases](#increases-between-any-two-prefixes) of the log count itself. At the fourth root scale it gives a positive fraction of $S$ on every interval of lengths comparable to $N$.

The [count of good strides](how-often-masked-strides-give-almost-all-binary-sums.md#the-proportion-of-strides) gives a positive proportion of integers at every fixed positive logarithmic power above the inverse rate when $b$ is bounded. In the same regime (1) for $k=1$ excludes only $O_\epsilon(1)$ primes above $(\ln N)^\epsilon$ for each $\epsilon>0$. The whole interval still requires a uniform positive lower bound on $s$.

## A lattice on the shorter list

For a list of weights let $\Lambda$ be its lattice of integer relations. At price $u\ge0$ use the minimum of

~~~math
                 \ln\det M+u(\text{length}-\mathrm{rank}\,M)
                         \qquad (M\subseteq\Lambda),
~~~

where determinant means Euclidean covolume in the span. We use the minimizer of greatest rank. The [binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) puts the minimum at $\ln\sqrt2$ between half the log count and $48$ times the negative log peak. By [inclusion of minimizing lattices](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans), padding by zeros into a longer list and increasing the price takes the old minimizer into the new one.

The [lift on every mask (2)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md) gives one nontorsion unit $\alpha$ reducing to $x$ for which the minimizing lattices agree at all subsets of $[0,N)$ through price $V$. Indeed the price there is of order $L/s$ by binary comparison. In particular the log binary count at $\alpha$ is $O(S)$.

Let $P$ be the minimal polynomial of $\alpha$ and $d=\deg P$. By the [kernel estimates (5)](a-short-prefix-bound-from-inverse-roots-and-degree-drops.md#setting-up-a-failed-bound) there is a monic unit multiple of $P$ of log shift volume $O(S)$ and nontorsion degree $O(Ss^{1/3}/L)$. Its log measure is $O(s)$ by Jensen. The [digit packing argument](../2026-12-24/a-power-gain-for-dense-blocks-and-a-spacing-law-for-sparse-ones.md#power-growth-at-one-width) applies because $\alpha$ reduces to $x$. Thus

~~~math
                        m\ll d\ll Ss^{1/3}/L .
~~~

Take $a$ maximal such that $P(T)=P_0(T^a)$ and put $\beta=\alpha^a$. Then $P_0$ is irreducible of degree $d'=d/a$. The classes modulo $a$ give independent readings over $\mathbb Q(\beta)$ since $1,\alpha,\ldots,\alpha^{a-1}$ are linearly independent over that field. At

~~~math
              n=\lceil N/a\rceil,\qquad Y=S/a,\qquad Y/n\asymp s
~~~

the log binary count at $\beta$ is $O(Y)$. First shorten each class to $\lfloor N/a\rfloor$, then add at most one bit. Here $Y\gg d'L s^{-1/3}$. Apply the kernel estimates at $n$ to $\beta$, obtaining $G_0$ divisible by $P_0$. For a monic unit polynomial $F$ write $D_F=\deg F$, $f_F$ for its nontorsion degree with multiplicities, $H_F=\ln M(F)$ and $t_w(F)$ for the log volume of its $w-D_F$ fitting coefficient shifts. We have

~~~math
     t_n(G_0)\ll Y,\qquad D_{G_0}\ll Y/L,\qquad
                  f_{G_0}\ll Y s^{1/3}/L\ll b d'.                    \tag{4}
~~~

If $b\le s^{-1/2}$ use [removal of torsion (1)](../2026-12-24/removing-torsion-by-minimizing-over-marked-divisors.md#the-degree-after-removing-torsion) keeping $P_0$. Indeed $(f_{G_0}/d')\ln(2f_{G_0}/d')\ll s^{-1/2}L$ and $n/D_{G_0}\gg L/s$, so the cost factor is bounded. Call the resulting divisor $R$. For $b>s^{-1/2}$ take $R=G_0$. In both cases $P_0\mid R$, $t_n(R)\ll Y$ and $D_R V\ll Y$.

### Keeping all short relations of small determinant

Let $M$ be the minimizing lattice at $\beta$ on $n$ positions at price $V$. Define $G$ as the monic gcd of $R$ and all rows of $M$ written as polynomials. Then

~~~math
       P_0\mid G,\qquad G\mid R,\qquad
           t_n(G)\le t_{n+D_R}(R)+V(D_R-D_G)\ll Y .                  \tag{5}
~~~

To prove this start at width $n+D_R$ with all fitting shifts of $R$. Adjoin the lattices $T^i M$ for $0\le i<D_R$ in succession. For a rank increase $j$, the increase of log covolume is at most $Vj$. Indeed the orthogonal projection of the added lattice off the preceding span factors through an orthogonal quotient of $M$ of rank $j$. Such a quotient has covolume at most $e^{Vj}$ by comparing the minimum with its sublattice in the kernel of the projection. Enlarging the lattice in the preceding span only decreases volume.

Modulo $R$ these shifted rows span the ideal generated by the rows of $M$ over $\mathbb Q$, since $1,\ldots,T^{D_R-1}$ span the quotient ring. Thus the final span consists of all multiples of $G$ fitting the width. Its integral lattice of all multiples has covolume no larger than that of the generated lattice, by monic division. This proves (5) by monotonicity and subadditivity in the number of shifts. In particular every mask minimizer for $\beta$ through price $V$ pads into multiples of this same $G$.

## Removing full fibers at several primes

A factor is called full at a prime $l$ if its irreducible polynomial is a polynomial in $T^l$. The mark $P_0$ is never full by maximality of $a$.

We include in $E_k$ all primes $l\le C_0 b$, with $C_0$ a sufficiently large absolute constant, and all primes $l$ for which $\mu_l\subset\mathbb Q(\beta)$, where $\mu_l$ denotes the group of $l$-th roots of unity. For the latter inclusion and a further exclusion below we use the [abelian subfield estimate (1)](../2026-12-19/abelian-subfields-and-the-relations-at-all-later-powers.md#the-height-estimate). Every nontorsion root $z$ of $G$ has log measure of its minimal polynomial at most $H_G\ll s<1$ by (5). Thus

~~~math
       \sum_{\substack{l\ {\rm prime}\\\mu_l\subset\mathbb Q(z)}}
                    \ln(l-1)\ll\ln\ln(10N).                           \tag{6}
~~~

Indeed the product of those $l-1$ is the degree of the compositum of the prime cyclotomic fields in $\mathbb Q(z)$, and is $O((\ln(2N))^3)$ by that estimate.

Here is a field observation. If an algebraic unit $z$ has no full factor at any prime dividing $q$ (meaning its minimal polynomial is never full there), and its field contains no $\mu_l$ for those primes, then $\mathbb Q(z)=\mathbb Q(z^q)$. To see this consider the splitting field of $T^q-z^q$ over $\mathbb Q(z^q)$. Its Galois group acts by affine transformations on the labels of $z\mu_q$. A nontrivial translation subgroup would give a translation of prime order $l\mid q$, making every point of $z\mu_l$ conjugate to $z$. Applying all embeddings then makes the minimal polynomial full at $l$. Thus the group embeds into the abelian group of units modulo $q$. Now $\mathbb Q(z)$ is Galois over $\mathbb Q(z^q)$, so a distinct conjugate would give a nontrivial root of unity of order dividing $q$ in $\mathbb Q(z)$, again impossible. In particular the $q$-power map is injective on **all** such roots, even from different factors. Two roots with the same power would generate the same field as that power.

For every prime $l$ outside the initial exclusions we claim there is a divisor $A_l$ of $G$ containing $P_0$, having no full factor at $l$, and with $t_n(A_l)\ll Y$. To see this, for each nonidentity $\zeta\in\mu_l$ let $G^\zeta$ be the monic normalization of $G(\zeta T)$, and form

~~~math
               I_\zeta=\gcd(G,G^\zeta),\qquad B_\zeta=G/I_\zeta .
~~~

Every full factor disappears with all copies. The average over $\zeta$ of $t_n(B_\zeta)$ is $O(Y)$. Indeed $t_n(G^\zeta)=t_n(G)$, and the [gcd and lcm volume inequality (3)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations) bounds the average cost of $I_\zeta$ by $2t_n(G)$ since the complementary resultants have nonnegative mean log modulus over embeddings. The [quotient estimate (4)](../2026-12-24/removing-torsion-by-minimizing-over-marked-divisors.md#bounding-the-quotient) applies at $n-D_G$ shifts, followed by subadditivity, since $D_G=o(n)$.

The $l$-th powers of the $d'$ conjugates of $\beta$ are distinct by the field observation. Each corresponding fiber in $G$ contains at most $f_G/d'\ll b$ distinct roots, by transitivity. Thus each marked conjugate survives with its full multiplicity in at least half the $B_\zeta$ by the choice of $C_0$. Sort this Galois invariant list by replacing pairs with their lcm and gcd as in the [sorting argument (5)](../2026-12-24/removing-torsion-by-minimizing-over-marked-divisors.md#minimizing-among-integral-divisors). The sorted entries are integral as each root multiplicity is an order statistic. All intermediate polynomials divide $G$ and the total cost averaged over embeddings does not increase. The first half of the sorted list retains $P_0$, so one of those entries supplies $A_l$.

## A lower bound for the surviving measure

For $q$ with $\omega(q)\le k$ avoiding the initial exclusions, put $A=\gcd_{l\mid q} A_l$ over prime divisors, taking $A=G$ if $q=1$. The gcd and lcm bound gives $t_n(A)\ll kY$. We have

~~~math
     P_0\mid A,\qquad D_A\ll Y/L,\qquad
                         H_A\gg \frac{s}{(kb)^3}.                      \tag{7}
~~~

For the last assertion write $h_0=H_A>0$. If $h_0\ge s/k$ we are done. Otherwise set $\ell=\ln(1/h_0)$ and $W=\lceil kY\ell/(Lh_0)\rceil$. Replace $W$ by $\max(W,n)$ to cover rounding. This changes it by at most a bounded factor. We have $\ell\ge L+\ln k$ and $\ln(W/n)=O(\ell)$. The [comparison of shift excesses (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives

~~~math
          t_W(A)\ll WH_A+(t_n(A)+D_A)
                 \frac{\ln(W/D_A)}{\ln(n/D_A)}
                       \ll kY\ell/L .
~~~

Use this last upper bound with a sufficiently large absolute constant as budget. Its ratio to $W$ is comparable to $h_0$. The [total nontorsion degree bound (1)](../2026-12-24/the-total-nontorsion-degree-without-counting-heights.md#a-bound-for-the-entire-nontorsion-part) yields

~~~math
           d'\le f_A\ll kY h_0^{1/3}/L .
~~~

Since $Y s^{1/3}/L\ll b d'$, this proves (7).

For each prime $l$ let $M_l$ be the sum of the log measures of the nontorsion irreducible factors of $G$ whose root fields contain $\mu_l$, counted with multiplicity. By (5)–(6),

~~~math
              \sum_{l\ge3} M_l\ln l\ll s\ln\ln(10N).
~~~

Include in $E_k$ all primes with $M_l\ge c_1 s/(k^4 b^3)$, for a small enough absolute $c_1$. Taking the product of all exclusions gives (1), using also $\sum_{l\le C_0 b}\ln l=O(b)$ over primes. From $A$ remove its cyclotomic part and all factors counted by these $M_l$ for $l\mid q$. Call the result $D$. The lost log measure is at most $c_1 s/(kb)^3$. Thus by (7) the polynomial on the $q$-th powers of the roots of $D$, retaining their multiplicities, satisfies

~~~math
                    H_{D^{[q]}}=q H_D\gg q s/(kb)^3 .                 \tag{8}
~~~

The field observation makes these powers distinct for distinct original roots. This is why the sum of the log measures in (8) can be used even when no individual factor accounts for a fixed share.

## Passing to every selection of positions

Use price $h$ in (2), taking $c$ small enough that $h\le V$ and $h\le H_{D^{[q]}}$. By the lift, the minimizing lattice on $I$ at $x$ is the one at $\alpha$. In each of its rows the parts in the classes $i\bmod a$ must vanish separately at $\beta$, by linear independence. The minimum is the sum of the class minima. Indeed the relation lattice is a direct sum, so the direct sum of class minimizers gives the upper bound. Any sublattice has cost at least the sum of the class minima by taking the kernel of projection to one class and its image there, then iterating. Orthogonal projection can only decrease the covolume of the complementary quotient. We use the direct sum of class minimizers to compute the minimum.

In each class the polynomials of the minimizing lattice pad into $M$ and are divisible by $G$ by (5). They have the form $T^{u_i}F(T^q)$ with $0\le u_i<q$. Therefore $D^{[q]}\mid F$ by injectivity on the distinct roots of $D$ and preservation of multiplicities at nonzero roots. Removing the zero positions preserves Euclidean volumes. By the [echelon and Jensen bound (9)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#all-masked-strides-from-one-unit) a rank-$`j`$ minimizing lattice in the class has log covolume at least $j H_{D^{[q]}}$. Indeed the same proof works for every monic common divisor, since each orthogonal residual is still divisible by it and has nonzero integral leading coefficient. Thus the minimum at price $h$ equals $h|I|$, proving the claimed determinant lower bound.

This gives the first estimate in (3) by binary comparison at $\ln\sqrt2$ and monotonicity of the minimum, using the determinant bound also at smaller prices. For the second, $e^{-h}\Lambda_I$ is weakly stable, meaning that every sublattice has covolume at least one. Subtracting one representative of a binary fiber maps it injectively into the vectors of $\Lambda_I$ of norm at most $\sqrt{|I|}$. The [Gaussian estimate (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) gives for every $u>0$ a log fiber bound

~~~math
        |I|\big(u-\ln(1-\exp(-c_2 u e^{2h}))\big)
~~~

with an absolute $c_2>0$. Take $u=2(1+h)e^{-2h}/c_2$ to prove (3). The rank-one determinant test excludes any nonzero difference at all when $|I|<e^{2h}$.

## Increases between any two prefixes

For integers $j\ge1$ write

~~~math
       S_w(j)=\ln\left|\sum_{i=0}^{w-1}\{0,x^i,\ldots,jx^i\}\right| .
~~~

For all $0\le v\le w\le N$ and $1\le j\le\exp(V/4)$ we have, with absolute constants,

~~~math
      \boxed{ S_w(j)-S_v(j)\ge c(w-v)s/b^3-C S/L .}                  \tag{9}
~~~

In particular if $b\le B$ for a fixed $B$, then $S_w(j)-S_v(j)\gg_B (w-v)s$ whenever $w-v\ge C_B N/L$. This includes every pair of lengths in the last half separated by a fixed positive fraction of $N$.

To see this let $B_w(u)$ denote the modular lattice minimum at price $u$. At stride one (7) gives $H_G\gg s/b^3$. For every $1\le u\le V$,

~~~math
              B_w(u)-B_v(u)\ge(w-v)\min\{u,H_G\}.                     \tag{10}
~~~

Indeed compute $B_w(u)$ at $\alpha$ by the simultaneous lift and take the direct sum of the class minimizers as above. Their rows are divisible by $G$ in the corresponding $\beta$ coordinates. In each class first take a basis for the kernel of restriction to the positions beyond the shorter prefix. Extend it to a basis in echelon form on those extra positions. If the rank increase is $r$, Gram–Schmidt on the last $r$ rows contributes at least $r H_G$ to the log covolume by the same leading coefficient argument. Each additional position beyond this rank increase costs $u$. The initial kernels give a trial at the shorter prefix. Summing proves (10).

We record an upper bound for the shorter support at an arbitrary price,

~~~math
                  S_v(j)\le B_v(u)+C v j^2 e^{-2u}.                  \tag{11}
~~~

For a minimizing lattice of codimension $r$ use the [projected cube argument](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#counting-the-projected-cube). Write $D$ for its covolume and $D_0$ for that of its saturation in the whole integer lattice. The projected lattice has covolume $1/D_0$ and the projected unit cube has volume at most $\sqrt{\binom vr}$ by Cauchy–Schwarz on the maximal minors of the orthonormal projection rows. Counting with a parallelepiped from independent projected columns bounds the number of projected points by $D_0(j+1)^r\sqrt{\binom vr}$. Each point admits at most $D/D_0$ readings. For $r>0$ the log count therefore exceeds the trial cost by at most

~~~math
        \frac r2\ln\left(\frac{e v(j+1)^2 e^{-2u}}{r}\right)
                      \le \tfrac12 v(j+1)^2e^{-2u}.
~~~

At $r=0$ no error is needed. This proves (11).

If $w<N/L$, (9) follows by monotonicity. Otherwise put $\sigma=S_w(1)/w$ and $\ell=\ln(1/\sigma)$. Subadditivity and monotonicity give $s/2\le\sigma\le Ls$, so $\ell\sim L$. The [lattice approximation at every digit cap (1)](../2026-12-24/a-larger-price-at-every-digit-cap-by-separating-cyclotomic-directions.md#an-approximation-by-the-lattice-minimum) gives

~~~math
        S_w(j)=B_w(u)+O(S/L),\qquad
        u=\ln j+\tfrac12(\ell+\ln\ell).
~~~

Here $1\le u\le V$ since $V\ge L$ and $\ln j\le V/4$. Also $v j^2 e^{-2u}\le w\sigma/\ell\ll S/L$. Subtract (11) and use (10) to obtain (9).
