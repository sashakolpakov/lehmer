# The exact first slow steps on a prime cycle

For certain finite inputs the generating function for the first occurrence of a slow set of binary sums is exactly periodic through a positive fraction of the word. We determine the steps themselves. The period can be arbitrarily large if uniform exponential growth fails.

## The finite count

Use the first $n$ powers starting at exponent zero, and let $S(I)$ be the natural logarithm of the number of distinct binary sums on positions $I\subseteq[0,n)$. Take a prime $q>n$. For each nonzero step $a\bmod q$ let $`J_a`$ be the least $j$ for which some nonempty $I$ satisfies

~~~math
       I\bmod q\subseteq u+a[0,j)\bmod q,\qquad S(I)\le w|I|
~~~

for some translate $u$. Intervals denote integer points. Allow arbitrary erasures. Use infinity for a missing first occurrence and omit infinite exponents. Define

~~~math
       A_n(z)=\sum_{a\ne0} z^{J_a},\qquad N_q(t,w)=\#\{a:J_a\le t\}.
~~~

We first work with powers of a nontorsion algebraic unit $\alpha$ of degree $d$ and log Mahler measure $H$. Assume no quotient of two distinct conjugates is a root of unity. Thus for every nonzero integer $r$ the degree of $\alpha^r$ is $d$ and its log measure is $`|r|H`$. The conclusions hold verbatim for sums modulo a prime whenever the equality partition of the binary words agrees with the one at $\alpha$. We give such finite inputs below.

For $r\ge1$ let $`L_r`$ be the least **span** $\max I-\min I$ of a nonempty finite set of nonnegative integers on which the powers of $\alpha^r$ satisfy $`S_{\alpha^r}(I)\le w|I|`$. Put $`L_r=\infty`$ if necessary. For $`w<\ln2`$ a finite span is positive.

Fix $`0<\eta<1/4`$. For $w>0$ sufficiently small in terms of $\eta$ put

~~~math
       v=(1+\eta)w,\qquad \tau=\ln\frac1{1-e^{-2v}} .
~~~

**Theorem.** If $H>v$ there are no occurrences. Otherwise for every integer

~~~math
       2\le t\le \frac{nH}{512v}\min\left(1,\frac{\tau}{d}\right)       \tag{1}
~~~

the steps with $`J_a\le t`$ and their first lengths are exactly

~~~math
 \boxed{\displaystyle
   a=\pm r/s\bmod q,\qquad J_a=1+s L_r,\qquad
   1\le r\le v/H,\quad s\ge1,\quad (r,s)=1,\quad s L_r\le t-1 .}       \tag{2}
~~~

No step occurs twice. Consequently

~~~math
 \boxed{\displaystyle
 A_n(z)\equiv 2z
   \sum_{\substack{1\le r\le v/H\\L_r<\infty}}
   \frac{\sum_{1\le s\le r,\ (s,r)=1}z^{sL_r}}{1-z^{rL_r}}
                      \pmod {z^{t+1}} .}                               \tag{3}
~~~

In particular $`N_q(t,w)\le 8v^2 t/(dH\tau)`$. The same statements hold if throughout we use minus the log of the largest probability for independent fair bits.

## A polynomial forced by a short progression

We record the inputs from the [shifted lattice proof of (13)](the-sharp-abel-constant-for-progressions-after-arbitrary-erasures.md#an-unconditional-bound-in-terms-of-the-prefix-length). On any slow mask there is a positive-rank lattice of integer relations with log covolume per rank at most $v$. Indeed the [scalar estimate (3)](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#a-scalar-estimate-on-arbitrary-subsets), at integer parameter $\lfloor1/w\rfloor$, gives

~~~math
 \min_\Lambda \left(\ln\det\Lambda+
        \sqrt w (|I|-\mathop{\mathrm{rank}}\Lambda)\right)\le v |I|.
~~~

Here the covolume is taken in the span and the rank-zero covolume is one. The Fourier comparison uses $`|\cos(y/2)|\le\exp(-(1-\cos y)/4)`$ as in [the proof of (3) for shuffled positions](the-sharp-abel-constant-after-shuffling-and-erasing.md#reducing-the-set-of-possible-witnesses). The negative log peak is at most the log support. Since $\sqrt w>v$, the claim follows. The [Jensen lower bound (9)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#all-masked-strides-from-one-unit) gives $H\le v$, and applied to the definition of $`L_r`$ gives $rH\le v$ whenever $`L_r`$ is finite.

Suppose a mask occurs in a progression of length at most $t$ as in (1). Represent its positions uniquely as $i=u+ea+qj$ with $`0\le e<t`$, fixing integer representatives of $u,a$. Encode them as $Z^e T^j$. Choose a relation lattice of minimum log covolume per rank on the mask. The shifted lattice proof cited above applies since

~~~math
                   \ln M(\alpha^q)=qH>2vt .
~~~

In particular its gcd over $\mathbb Q(T)[Z]$ has a primitive irreducible factor $F$ over the Laurent integers in $T$ with

~~~math
    F(\alpha^q,\alpha^a)=0,\qquad
    1\le D=\deg_Z F\le\frac{4vt}{\tau},\qquad m(F)\le v .             \tag{4}
~~~

Here $m$ denotes log Mahler measure on the appropriate torus. In that proof the codimension after adjoining shifts gives the degree bound. If the gcd did not vanish, specialization would force a one-variable lattice of relations at $\alpha^q$ with slope at most $2vt$ in the limit. The factor measure bound follows by Jensen on the original lattice. The argument uses only the displayed inequality for $\ln M(\alpha^q)$ and the slope bound. A factor in $T$ alone is a unit in $\mathbb Q(T)$.

## Identifying the factor

By (1) and (4), $dD\le nH/128$. Put $B=\lfloor qH/(8dv)\rfloor$, so $`1\le B<q`$. The shortest circular gap among $0,a,\ldots,Ba$ modulo $q$ gives integers

~~~math
     sa=\ell q+r,\qquad 1\le s\le B,\qquad
     0<|r|\le q/(B+1)<8dv/H .
~~~

Divide out any common factor of $s,r$, which also divides $\ell$ because $q$ is prime and $`s<q`$. Now $(s,r)=(s,\ell)=1$.

Write $`P_r`$ for the monic minimal polynomial of $\alpha^r$. Then

~~~math
                 G(T,Z)=P_r(T^{-\ell}Z^s)
~~~

vanishes at the same point as $F$ and is irreducible in $\mathbb Q(T)[Z]$. Indeed the monomial is a primitive Laurent coordinate by $(s,\ell)=1$. Complete it to an integral unimodular change of variables, then localize in $T$ and use the nonzero constant term in $Z$.

If $`R(T)=\mathop{\mathrm{Res}}_Z(F,G)`$ is nonzero, it is an integral Laurent polynomial vanishing at $\alpha^q$, so $m(R)\ge qH$. On the other hand,

~~~math
 \begin{aligned}
   m(R)&\le ds\,m(F)+D|r|H+dD\ln2
       \\ &\le qH/8+qH/16+qH/128\lt qH .
 \end{aligned}                                                       \tag{5}
~~~

For the first inequality use the product formula for the resultant at almost every $`|T|=1`$. For each root $z$ of $F(T,\cdot)$ and each root $\beta$ of $`P_r`$ bound the corresponding difference by $`2\max(1,|z|)^s\max(1,|\beta|)`$. Include the leading coefficient of $F$ to power $ds$ and integrate. The second line uses $dD\le nH/128$.

Thus the two irreducibles are associates. Both are primitive over $\mathbb Z[T,T^{-1}]$ up to sign and a monomial, so Haar invariance gives

~~~math
           D=ds,\qquad m(F)=m(G)=|r|H,\qquad
           |r|\le v/H,\qquad s\le\frac{4vt}{d\tau}.                 \tag{6}
~~~

## Splitting every binary collision

The lattice used to obtain (6) might account for only some relations. We now split **every** equality between binary sums. Label position $i=u+ea+qj$ by the integer $h=e\ell+sj$, so

~~~math
                         si=su+er+qh .
~~~

For each label the indices $e$ are in one residue class modulo $s$. There are at most $K=1+t/s$ positions in a label, of physical span at most $`t|r|/s`$. Successive labels in increasing order are separated by a gap at least $g=q/(2s)$, since $`t|r|<q/2`$. Each span is at most $g$.

Take a signed difference of binary sums vanishing at $\alpha$. If some label has nonzero value, take the highest such label and divide its sum by the power at its lowest position. The result $U$ is a nonzero algebraic integer. Higher labels vanish at all conjugates. At a conjugate $\beta$ with $`g\ln|\beta|\ge1`$, use the negative of the lower labels to get

~~~math
            |U(\beta)|\le K\sum_{j\ge1}|\beta|^{-jg}
                       \le 2K|\beta|^{-g}.
~~~

At every other conjugate the top label itself gives $`|U(\beta)|\le eK`$, where $e$ here denotes Euler's number. It follows that

~~~math
                   1\le |N(U)|\le (e^2 K)^d \exp(-gH).
~~~

This is impossible. Indeed put $y=t/s$ and $`y_0=d\tau/(4v)`$. By (1) and (6),

~~~math
    y\ge y_0,\qquad \frac{gH}{d}
      \ge \frac{256v}{d}\max(1,d/\tau)y
      > 2+\ln(1+y).
~~~

For the strict inequality it suffices to check $`y=y_0`$, since $(2+\ln(1+y))/y$ decreases. There the middle expression is $64\max(d,\tau)$ and $\ln(1/v)\le\tau+\ln2$.

Thus equality holds separately on each label. The log support and the negative log peak both add over labels. One nonempty label must therefore have rate at most $w$. In that label each increment of $s$ in $e$ corresponds to an increment of $r$ in the physical index. Reversing order if needed and translating gives a mask for $`\alpha^{|r|}`$. A progression of actual length $`j_0\le t`$ consequently satisfies $`s L_{|r|}\le j_0-1`$.

Conversely, for each positive $r,s$ in (2), translate a minimizing mask for $`L_r`$ to start at zero. Its positions $k$ give physical positions $`rk<n`$ since $`r L_r\le vt/H<n`$. They lie in the progression with step $r/s$ at times $sk$. Negating the step just reverses the progression with a change of translate. Finally $`2tv/H<q`$, so equality of two signed fractions in (2) modulo $q$ forces equality over the rationals by cross multiplication. This proves (2) including minimality. Summing over reduced denominators proves (3). Counting the possibilities in (6) gives the claimed bound for $`N_q(t,w)`$.

## When powers lose degree

For a general nontorsion algebraic unit put $`d_r=\deg(\alpha^r)`$, $`e_r=d/d_r`$ and $`H_r=|r|H/e_r`$ for $r\ne0$. The last number is the log measure of $\alpha^r$ by counting embeddings. The same formulas (2) and (3) hold with $1\le r\le v/H$ replaced by $`r\ge1,\ H_r\le v`$, provided

~~~math
      q>d,\qquad d_q=d,\qquad
      2\le t\le \frac{nH}{512dv}.                                   \tag{7}
~~~

For fixed $\alpha$ the degree condition holds for all sufficiently large primes $q$, since a degree drop requires a quotient of conjugates of exact order $q$.

Indeed (4) still holds. In (5) the three terms are now $`d_r s\,m(F)`$, $`D H_r`$ and $`d_r D\ln2`$, each at most the original bound. We obtain $`D=d_r s`$, $`H_r\le v`$, $`|r|\le dv/H`$ and $`s\le 4vt/(d_r\tau)`$. In the splitting argument use $`y_0=\tau/(4v)`$ and $gH/d\ge256 v y$ to get the same contradiction. The last placement and distinctness arguments use $`2tdv/H<q`$. This proves the extension.

## What remains after cancelling the pole

Take $q$ to be the first prime greater than $n$. Write $`B_n(z)=A_n(z)/z`$ and let $\mathcal R$ be the set of positive $r$ with $`L_r<\infty`$. It is finite since $r\le dv/H$. If $\mathcal R$ is nonempty it contains $1$, by multiplying all positions of any witness for $r$ by $r$. Define

~~~math
       B(z)=2\sum_{r\in\mathcal R}\sum_{h\mid r}
                       \mu(h)\frac{z^{hL_r}}{1-z^{hL_r}},
~~~

where $\mu$ is the Möbius function. This is (3) divided by $z$, by inclusion and exclusion. For fixed $\alpha,w$ the coefficients agree with $`B_n`$ through degree $c n$ for some $c>0$ and all sufficiently large $n$, by (7). In particular the limiting coefficients $`b_j=[z^j]B`$ for $j\ge1$ are periodic. Their mean is

~~~math
        \rho=2\sum_{r\in\mathcal R}\frac{\varphi(r)}{rL_r}.
~~~

This also gives $`N_q(t,w)=\rho(t-1)+O_{\alpha,w}(1)`$ through this range by counting multiples. On the open unit disk $`B_n\to B`$ locally uniformly, since the remaining polynomial has coefficient sum at most $`q-1<2n`$ and the infinite series has bounded coefficients.

The ordinary Abel residue $`\lim_{z\uparrow1}(1-z)B(z)=\rho`$ depends on all the spans. The following difference at two radii has an integer limit. Put

~~~math
  \mathcal D_n(u)=B_n(e^{-u})-2B_n(e^{-2u}).
~~~

For any $`u=u_n\to0`$ with $nu/\ln n\to\infty$,

~~~math
 \boxed{\displaystyle
    \mathcal D_n(u)=
      2\sum_{r\in\mathcal R}\sum_{h\mid r}
                \frac{\mu(h)}{e^{u hL_r}+1}+o(1)
       \longrightarrow {\bf1}_{\mathcal R\ne\varnothing}.}            \tag{8}
~~~

Indeed the error from the tails is $`O_{\alpha,w}((n+1/u)e^{-cnu})`$. The identity follows by subtracting two geometric series. For each $r$ the limit is $`\sum_{h\mid r}\mu(h)`$, which vanishes unless $r=1$. Equivalently the meromorphic continuation satisfies
$`B(z)+B(1/z)=-2{\bf1}_{\mathcal R\ne\varnothing}`$. This inversion identity uses rationality. No modular transformation law is assumed.

There is an ordinary finite sum giving the very same answer. Define

~~~math
     V_n(T)=\sum_{a:J_a<\infty}
                 \left(1-\frac{J_a-1}{T}\right)_+ .
~~~

For $T\to\infty$ with $T=o(n)$,

~~~math
        V_n(2T)-2V_n(T)
          ={\bf1}_{\mathcal R\ne\varnothing}+O_{\alpha,w}(1/T).       \tag{9}
~~~

For a progression of multiples of $k$, sum the triangle explicitly to get
$`\sum_{j\ge1}(1-jk/T)_+=T/(2k)-1/2+\{T/k\}(1-\{T/k\})k/(2T)`$.
Apply this to $`k=hL_r`$. The error is exactly zero whenever $T$ is a common multiple of all $`rL_r`$ in the finite list. For instance $T=\lfloor\ln\ln n\rfloor!$ is eventually such a multiple for every fixed input unit and fixed rate, and is $n^{o(1)}$. Thus the triangular difference then equals the limiting integer exactly.

At the same multiples even the weights can be removed. Counting $j$ with $`1\le j<T`$ divisible by each $`k=hL_r`$ gives $T/k-1$. Consequently when $2T$ is in range,

~~~math
   N_q(T,w)=\rho T-2{\bf1}_{\mathcal R\ne\varnothing},\qquad
   \boxed{N_q(2T,w)-2N_q(T,w)=2{\bf1}_{\mathcal R\ne\varnothing}.}     \tag{9a}
~~~

## A Tauberian converse for a moving input

Let $`U_n(x)`$ count the steps with $`J_a-1\le x`$, $`F_n(x)=U_n(2x)-2U_n(x)`$ and $`C_n(T)=V_n(2T)-2V_n(T)`$. Direct integration gives

~~~math
    C_n(T)=T^{-1}\int_0^T F_n(x)\,dx,\qquad
    \mathcal D_n(u)=2u\int_0^\infty e^{-2ux}F_n(x)\,dx .
~~~

Suppose $q\le2n$, $T\to\infty$, $T\ln n=o(n)$, and $`F_n`$ is bounded below by $-K$ on $[0,cn]$ for some fixed $c,K>0$. If $`\mathcal D_n(k/(2T))\to b`$ for every positive integer $k$, then $`C_n(T)\to b`$. An upper bound instead of a lower bound works by changing sign.

Indeed push $`(F_n(x)+K)e^{-x/T}dx/T`$ on that interval to $y=e^{-x/T}$. These measures are positive and their moments of order $m\ge0$ tend to $(b+K)/(m+1)$ by the integral formula and the tail estimate $`O_K(n e^{-cn/T})`$. Polynomial approximation gives weak convergence to $(b+K)dy$ on $[0,1]$. Integrate $`\mathbf1_{[1/e,1]}(y)/y`$, whose only discontinuity has zero limiting mass, and subtract $K$. This proves the assertion. Periodicity gives the one-sided bound in the fixed-unit setting by decreasing $c$ to keep both lengths in the initial range. The bound is an extra hypothesis for general moving inputs.

## A finite prime-field consequence with no specified unit

Let $p$ run through $n$-bit primes, $x$ through residues of order at least $n$, and use the same definitions with sums in $`\mathbb F_p`$. Fix a sufficiently small $w>0$ and a positive integer $C$. Suppose there is a slow set of positions of **ordinary integer span** at most $C$. Then uniformly on all such inputs, (8) tends to one and the differences in (9) and (9a) are exactly one and two respectively for the factorial choice for all sufficiently large $n$.

To see this, translate the set to start at zero. Since $`w<\ln2`$ there is a nontrivial binary collision. Removing initial zero coefficients and adjusting sign gives a monic polynomial of degree at most $C$ with coefficients $0,\pm1$ and unit constant term having $x$ as a root modulo $p$. Choose an irreducible factor over the integers with that property. A root $\alpha$ of the factor is a unit. All choices belong to a fixed finite list. Torsion is excluded by the order hypothesis for large $n$. All binary collisions through span $C$ agree at $x$ and $\alpha$ for large $p$, since there are only finitely many nonzero integer norms of differences to exclude. Thus $`L_1\le C`$ and $`H\le v<\ln2`$.

Now **all** binary partitions through width $n$ agree. Indeed any nonzero difference at $\alpha$ has nonzero integer norm of absolute value at most $`n^d e^{nH}<p`$ for large $n$, hence cannot vanish at $x$. Uniformity follows from finiteness of the list. This argument also works for the negative log peak.

## The implication for uniform growth

Suppose uniform exponential growth fails. There exist nontorsion units of arbitrarily small positive log measure by the [common lift (2)–(4)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md). For each degree cutoff choose a unit attaining the minimum positive log measure through that degree, of least possible degree among ties. The minimum exists by the coefficient bounds at bounded degree and bounded measure. No positive power of this unit loses degree. Otherwise the norm down to the field of the power is a nontorsion unit of smaller degree and log measure at most the same minimum, by multiplying over the fibers of embeddings. It is nontorsion since its power is a nonzero power of the original unit.

Fix any sufficiently small $w>0$ and $\eta$ as above. Starting with these units of measures tending to zero, take a positive integer power so that the resulting log measure $H$ satisfies

~~~math
                       v/2 < H < w .
~~~

This is possible because the measures in logs of successive powers are equally spaced. Their degrees $d$ still tend to infinity. For each resulting unit $\alpha$, the ordinary full word of length $m$ has log support at most $`mH+O_\alpha(\ln(2m))`$. Indeed the algebraic integers lie in the embedding box of radii $`m\max(1,|\beta|)^m`$ over the conjugates $\beta$. Cover the box by small cubes of fixed side such that two points in one cube differ by less than one at every embedding. A nonzero integral norm precludes this. Hence $`L_1<\infty`$, and $`L_1\ge d`$ since the first $d$ powers are linearly independent. Here $`\mathcal R=\{1\}`$ by $2H>v$.

For each such fixed unit and every sufficiently large $n$, a positive proportion of the $n$-bit primes admit a reduction $x$ of order exceeding $\sqrt p$ by the [degree-one prime count](../2026-12-21/recovering-the-collision-radius-at-the-full-prime-width.md#keeping-the-probability-after-reduction), since $`2H<1`$. The proportion may depend on the unit. The norm bound gives exact binary partitions for all these inputs. Consequently, for each sufficiently small fixed $w$, there are arbitrarily large **fixed** integers $L$ for which, at every sufficiently large bit length and some eligible input,

~~~math
       A_n(z)\equiv\frac{2z^{1+L}}{1-z^L}
                \pmod {z^{1+\lfloor c_L n\rfloor}}
                  \qquad(c_L>0).                                    \tag{10}
~~~

The nonzero coefficients come precisely from $\pm 1/s$ at lengths $1+sL$. The residue $2/L$ can be arbitrarily small. The difference (8) tends to one in every such family.

Conversely, uniform exponential growth excludes every slow mask at large $n$ for sufficiently small fixed $w$, by the [covering argument](the-sharp-abel-constant-after-shuffling-and-erasing.md#reducing-the-set-of-possible-witnesses). Thus any one of the following would suffice for uniform growth, using only the finite prime-field counts.

* For one sufficiently small fixed $w>0$ and infinitely many $n$, exclude the integer **two** for $`N_q(2T,w)-2N_q(T,w)`$ on every eligible pair at $T=\lfloor\ln\ln n\rfloor!$.
* For one such $w$ and infinitely many $n$, exclude the value **one** for $`V_n(2T)-2V_n(T)`$ on every eligible pair at $T=\lfloor\ln\ln n\rfloor!$.
* For one such $w$ and some $\epsilon>0$, bound $`\mathcal D_n(1/\sqrt n)\le1-\epsilon`$ on every eligible pair for infinitely many $n$.

The exclusions remain open. The estimates for a fixed unit are not uniform in its degree or in the spans. In particular substituting $u=0$ in a finite polynomial would give a different value from (8).
