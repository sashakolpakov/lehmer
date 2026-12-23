# The volume of the projected cube from the radial lengths

## The radial term with both inequalities

Let $F$ be a monic integral polynomial of degree $D\ge1$ and constant term $\pm1$, with log Mahler measure $`H=H_F\le1`$. List its roots $`z_i`$ with multiplicities. In $n\ge D$ places write $`V_F(n)`$ for the matrix of remainders of $1,T,\ldots,T^{n-1}$ modulo $F$ in the power basis. Let $`Z_F(n)`$ denote the volume of the image of the unit cube by this matrix and $`W_F(n)`$ the volume of the **orthogonal projection** of the cube onto its row space.

Let $`f_F(v)`$ be the log covolume of the first $v$ coefficient shifts, $`E_F(v)=f_F(v)-vH`$ and $`E=E_F(n-D)`$. Use $1/0=\infty$, and put

~~~math
 b_i=\min\{n,1/|\ln|z_i||\},\qquad R=R_F(n)=\sum_i\ln^+(b_i/D).
~~~

Then, with absolute constants,

~~~math
 \boxed{\begin{aligned}
    \ln W_F(n)&=\tfrac12 R+O\big(D\ln(2+E/D)\big),
    \\ \ln Z_F(n)&=(n-D)H+E+\tfrac12 R+O\big(D\ln(2+E/D)\big).
 \end{aligned}}                                                       \tag{1}
~~~

The upper bound and $R\le2E+O(D)$ are [the radial estimates (7)](../2026-12-19/the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#an-upper-bound-from-the-recurrence-space). The two log volumes differ by $`f_F(n-D)`$ by the complementary Gram identity (9) there. We prove the lower bound, allowing repeated roots. The error does not involve $\ln(n/D)$ separately. This matters at a minimum whose excess is very small compared with the full count.

## Truncation on a sublist of roots

Take a submultiset of the roots, defining a monic divisor $B$ of degree $b\ge1$ over $\mathbb C$. In this section define log volumes by Hermitian Gram matrices and log Mahler measure by the sum of positive log moduli. Then for $n\ge m\ge D$,

~~~math
      0\le E_B(n-b)-E_B(m-b)\le E_F(n-D)-E_F(m-D).                     \tag{2}
~~~

Here the complementary Gram identity also holds over $\mathbb C$ by taking squared absolute values of complementary minors. The excess is nondecreasing and concave from zero by Jensen on the monic residuals and translation of the previous predictor.

Use the complex row spaces at lengths $n,m$. Each consists of restrictions of sequences spanned by $j^r z^j$, for each root $z$ and $r$ from zero up to one less than its multiplicity. Indeed the derivative evaluations factor through remaindering, and they are independent on polynomials of degree below $D$ by divisibility. Restricting to the first or the last $m$ coordinates gives two isomorphisms, denoted by $L$ and $U$. Both are contractions. We take absolute determinants in orthonormal coordinates. Using the power remainder rows as bases shows that

~~~math
          -\ln|\det L|= f_F(n-D)-f_F(m-D).
~~~

The same applies to $L$ on the subspace for $B$ with $b$ in place of $D$.

Filter the spaces first by the modes of $B$, then by adjoining the remaining modes with $`|z|>1`$, and finally all others. Repeated roots are taken in order of increasing $r$. Both maps preserve the corresponding filtrations and are contractions on the successive orthogonal quotients. On each quotient the absolute determinant of $U$ divided by that of $L$ is the product of $`|z|^{n-m}`$ over the newly included modes. This follows because $U$ is $L$ followed by translation of the sequences by $n-m$, triangular on the stated bases. Hence on the second quotient the negative log determinant of $L$ is at least $`(n-m)(H_F-H_B)`$, and on the third it is nonnegative. Multiplying along the filtration proves (2).

## A bound on each column of a suitable basis

Assume $n\ge8D$, since for smaller $n$ the lower bound in (1) follows from $R=O(D)$ and $`W_F(n)\ge1`$ by Cauchy–Binet. For $D\le t\le n$ take $B$ on the modes with $`b_i\ge t`$. We claim that every diagonal entry of the orthogonal projection onto its length-$`n`$ row space is at most

~~~math
                         C(D/t+E/n).                                  \tag{3}
~~~

The empty list is immediate. To test one position retain a consecutive interval of length $m=\lfloor n/2\rfloor$ on which it is an endpoint. The squared norm of coordinate evaluation on the row space can only increase under this restriction, since the norm of the sequence only decreases. By translation the restricted space is the row space for $B$ at length $m$.

At the last position, deleting this column from orthonormal rows multiplies their Gram determinant by one minus the squared evaluation norm. Equivalently the multiplier is the squared determinant of restriction to the first block to length $m-1$. Its negative half logarithm equals

~~~math
      H_B+E_B(m-b)-E_B(m-1-b).
~~~

At the first position the expression has $`H_B-\ln|B(0)|`$ in place of $`H_B`$, by the ratio for $U,L$. Both measure terms are at most $D/t$. The excess increment is at most $E/(m-D)$ by concavity and (2) between $D$ and $m$. Now $1-e^{-2x}\le2x$ proves (3).

Choose orthonormal basis rows adapted to the nested subspaces in (3), starting with the longest radial lengths. Write $A$ for this matrix. For each $j\ge0$, multiply every row added at the group $`2^jD\le b_i<2^{j+1}D`$ by

~~~math
                  c_j=\frac{2^{j/2}}{(1+j)\sqrt{1+E/D}} .
~~~

Leave the rows for $`b_i<D`$ unchanged. In each column the contribution to its new squared norm from group $j$ is $O((1+j)^{-2})$ by (3), since $2^jD\le n$ for every nonempty group. All column norms are therefore bounded by an absolute constant. The log product of the row multipliers is at least

~~~math
                       R/2-O\big(D\ln(2+E/D)\big).
~~~

Indeed the sum of the group indices counted with multiplicity is at most $R/\ln2$, so Jensen bounds the sum of the $\ln(1+j)$ terms by $D\ln(1+R/(D\ln2))$. Use $R\le2E+O(D)$.

By Hadamard, every maximal minor of $A$ thus has modulus at most $\exp(-R/2+O(D\ln(2+E/D)))$. The squared moduli sum to one. Their absolute sum is $`W_F(n)`$ by the zonotope formula, since passing from real to complex orthonormal rows only changes a common phase. This proves (1).

## Changing the length

For $n\ge 8D$ and $0\le h\le n$, (1) gives

~~~math
 \begin{aligned}
   -O\big(D\ln(2+E/D)\big)
    &\le \ln Z_F(n+h)-\ln Z_F(n)-hH
    \\ &\le O\left(\frac{h(E+D)}{n\ln(n/D)}
                           +D\ln(2+E/D)\right).
 \end{aligned} \tag{4}
~~~

Indeed $R$ increases by at most $D\ln2$. For $t=n-D$, the [angular comparison (4), (6), (7)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives
$`E_F(t+h)-E_F(t)\le D/2+O(h(E+D)/(t\ln(t/D)))`$ by comparing the capped maxima at these two widths. The inequalities apply before removing the radial smoothing, then pass to the finite Gram determinants by continuity. This also bounds $`E_F(t+h)`$ by $O(E+D)$ in the error of (1).

## Passing through the quotient at a minimum

Use a nontorsion algebraic unit of minimal binary count at length $n$, with minimal polynomial $P$ of degree $d$. Equivalently take any winning input at a prime of $n^3$ bits with order at least $n^3$, using the [partition transfer](a-supporting-line-at-every-ordinary-minimum.md#a-single-polynomial-and-its-quotient-volume). Write $`S_v`$ for the log binary count at the same unit in $v$ places. Set

~~~math
           S=S_n,\qquad s=S/n,\qquad \ell=\ln(1/s),\qquad
           Z=2S-S_{2n}.
~~~

All statements below are uniform for sufficiently small $s$. At $v=n,2n$ use the kernel of the reading at $P$, and write $`G_v,k_v`$ for the primitive gcd and codimension of its ordinary greatest-rank optimizer at price $u=\ln\sqrt2$. Let $`F_v`$ be the primitive gcd of the [weighted optimizer at the same price](a-submodular-formula-for-all-alphabets.md#exact-submodularity-and-shift-inclusion), normalized to have positive leading coefficient. Define

~~~math
  X_v=S_v-v H_{G_v},\qquad
  F=F_n,\quad D=\deg F,\quad Y=S-nH_F,\quad
  \Delta=n(H_F-H_{F_{2n}}).
~~~

In particular $`P\mid F_{2n}\mid F`$ and $`F_v\mid G_v`$, by nesting under translated inclusion and containment of the ordinary optimizer. These are monic unit polynomials. Put $`k=k_n`$. For some absolute $\rho>0$ the [ordinary rank estimate (4)](a-summable-doubling-bound-at-every-ordinary-minimum.md#from-an-ordinary-minimizer-to-a-polynomial) gives

~~~math
        d\le D\le k,\qquad k_{2n}\le k,\qquad
        k\ell\ll s^\rho X_n,\qquad 0\lt X_n\ll Z .
~~~

Here $`k_{2n}\le k`$ follows by taking both shifted copies at each step. In particular $`H_F\le s`$ and $`Y\ge X_n`$. The [weighted divisor formula (1), (8)](a-submodular-formula-for-all-alphabets.md#one-chain-of-polynomial-divisors) gives

~~~math
      S_v=\ln Z_{F_v}(v)+O(k+s^{1/48}X_v)\qquad(v=n,2n).              \tag{5}
~~~

Indeed $`S_{2n}/(2n)\le s`$, so the general formula applies at $2n$ even though the chosen unit need not minimize there. The use of the weighted gcd in (5) ensures the estimate is for the **actual count modulo $P$**. For any other length $`w\ge\deg F_v`$, we will use only the upper bound

~~~math
                         S_w\le\ln Z_{F_v}(w)+k\ln2 .
~~~

This follows by passing from the remainders modulo $`F_v`$ to those modulo $P$. For each distinct integral remainder at $`F_v`$ translate the initial half-open unit cell by it. The cells are disjoint and fit in twice the zonotope since its first columns are the identity.

The estimates we need are

~~~math
 \boxed{\begin{aligned}
      E_F(n-D)+R_F(n)&\ll Y\le(1+O(1/\ell))Z,
      \\ S_{n+h}-S&\le h H_F+
            O\left(\frac{hZ}{n\ell}+s^\eta Z\right)\quad(0\le h\le n),
      \\ S_{2n}-S&\ge n H_{F_{2n}}-O\left(s^\eta(Z+\Delta)\right)
 \end{aligned}}                                                       \tag{6}
~~~

for some absolute $\eta>0$. First $`W_F(n)\ge1`$ and (5) imply $`E_F(n-D)\ll Y`$, and the radial estimate gives $`R_F(n)\ll Y`$. We have $D\ln(2+Y/D)\ll s^\eta Y$ since $D\ll s^\rho Y$, taking $\eta$ sufficiently small. Now (4), the upper bound at $n+h$ and (5) prove the middle line with $Y$ in place of $Z$, since $\ln(n/D)\gg\ell$. At $h=n$ it gives $Z\ge (1-O(1/\ell))Y$, proving the first two lines.

At the other end,

~~~math
  0\lt X_{2n}\le S_{2n}-2n H_{F_{2n}}
                   =2Y-Z+2\Delta\ll Z+\Delta .
~~~

Here positivity follows from the [ordinary two-block estimate (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept). Thus (5) bounds the shift excess of $`F_{2n}`$ at $`2n-\deg F_{2n}`$ by $O(Z+\Delta)$, and hence also at $`n-\deg F_{2n}`$. Since $`\deg F_{2n}\le k\ll s^\rho Z`$, the lower side of (4) applied to this polynomial, together with (5) at $2n$ and the volume upper bound at $n$, gives the last line.

## Products with no error proportional to the square root of the length

Use the [adjacent overlaps and products (1)](two-products-of-adjacent-block-overlaps-and-the-abel-sum.md#a-fixed-percentage-that-would-suffice) at the winning prime. Thus $`A_v`$ is the ordinary binary support at length $v$, and

~~~math
   D(a,b)=\big(x^{-a}(A_a-A_a)\cap(A_b-A_b)\big)\setminus\{0\},
   \qquad Z(a,b)=S_a+S_b-S_{a+b}.
~~~

For any $1\le m\le n$ and $`n\le a_i,b_i\le2n`$,

~~~math
      \ln\left|\prod_{i=1}^m D(a_i,b_i)\right|
         =\sum_{i=1}^m Z(a_i,b_i)+O(m s^\eta Z\ln(2m)),               \tag{7}
~~~

decreasing $\eta$ as needed. We detail the improvement to the [factorization estimate (8)](two-products-of-adjacent-block-overlaps-and-the-abel-sum.md#multiplication-and-the-cancellation-of-the-interior-terms).

For a nonzero member of an overlap, its representations on the negative and nonnegative sites agree at the unit by the norm test there. At the embedding taking that unit to $`z_i`$, use the negative representation for $`|z_i|>1`$ and the nonnegative one otherwise. The absolute value is at most $`C b_i'`$ with $`b_i'=\min(n,1/|\ln|z_i||)`$, by geometric summation and $`H_P\le s`$ (also $`|\ln|z_i||\le H_P`$ since the constant term is a unit). Here the roots are those of $P$. The same upper bound holds for overlaps with a gap between the two lists, provided the negative positions remain negative and the nonnegative positions remain nonnegative, each side has at most $2n$ sites and the equality has been lifted. Consequently the log absolute norm is at most

~~~math
         d\ln(C D)+R_F(n)\ll d\ln(2D)+Z,                              \tag{8}
~~~

since $P\mid F$ and (6) holds at the full width. For products the crude bound $(2n)^m$ at each embedding still guarantees exact reduction of equality tests since $`d(\ln2+m\ln(2n))<\ln p`$.

The number of prime ideal factors of norm above $\sqrt d$ in a product, counted with multiplicity, is at most

~~~math
     O\left(m\frac{d\ln(2D)+Z}{\ln d}\right)
       \ll m(D+s^{1/3}Z)\ll m s^\eta Z .
~~~

Indeed $d\ge2$, $d\ln(2D)/\ln d\ll D$ and $1/\ln d\ll s^{1/3}$ by the [degree bound (3)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md#a-determinant-estimate-with-variable-width) and $`H_P\le s`$. As in the cited factorization proof, in each factor we may retain a subset of log size at least $`Z(a_i,b_i)-O(s^\eta Z)`$ with the same small prime valuations and each archimedean absolute value varying by a factor of at most two. There are at most $m$ choices per large prime ideal occurrence. With the principal ideals fixed there are at most $5^d$ possible generators per position by packing the unit ratios. This proves the lower side of (7). The upper side follows from the [individual overlap bound (7)](two-products-of-adjacent-block-overlaps-and-the-abel-sum.md#growth-of-each-factor-under-addition).

## A necessary loss of a nontorsion factor

Take any $h\mid n$ with $M=n/h\le s^{-\eta/3}$, and form

~~~math
        U=\prod_{t=1}^M D(n,n+th),\qquad
        V=\prod_{t=1}^M D(n+h,n+(t-1)h).
~~~

Then for some absolute $c>0$,

~~~math
   \boxed{\displaystyle
       -O(s^c Z)\le\ln\frac{|V|}{|U|}
             \le\min\{Z-Y,\ \Delta\}+O(Z/\ell).}                      \tag{9}
~~~

By (7) and cancellation of equal total lengths,

~~~math
                \ln\frac{|V|}{|U|}
                  = M(S_{n+h}-S)-(S_{2n}-S)+O(s^c Z).                \tag{10}
~~~

The first upper bound follows from the middle line in (6). If $`\Delta<Z`$, combining the last two lines there proves the second. For $\Delta\ge Z$ the first suffices.

For the lower bound take any integer $v$ with $v-r,v+r$ in $[n,2n]$, $r\ge1$. Then

~~~math
               |A_{v+r}|\,|A_{v-r}|\le |2A_v|^2 .
~~~

Indeed choose a decomposition $z=u+w$ with $`u\in A_v`$ and $`w\in x^r A_v`$ for each output in $`A_{v+r}`$. For each $`t\in x^r A_{v-r}`$ send the pair to $(u+t,w-t)$. These pairs recover $z$ and then $t$, and the two destination sets have size $`|2A_v|`$ by central symmetry. By the [alphabet estimate (6)](two-products-of-adjacent-block-overlaps-and-the-abel-sum.md#growth-of-each-factor-under-addition), $`2S_v\ge S_{v-r}+S_{v+r}-O(s^\eta Z)`$. The chord from $n$ to $2n$ lies at most $O(s^\eta Z)$ above $`S_v`$ throughout. At a positive maximum of chord minus count, use the midpoint inequality with the nearer endpoint to bound that maximum by half itself plus $O(s^\eta Z)$. Apply this at $n+h$ in (10).

If $`F/F_{2n}`$ is cyclotomic or a product of cyclotomic factors, including the empty product, then $`\ln(|V|/|U|)=o(Z)`$ uniformly as $s\to0$. This includes the case $`s<2h_n`$ where $`h_n`$ is the least positive log measure of a unit of degree at most $n$. Indeed both weighted polynomials contain $P$, and a further nontorsion factor would cost at least $`h_n`$ in addition to $`H_P\ge h_n`$. Since $`\ln|D(n,n)|=(1+o(1))Z`$, any fixed positive percentage gain in (10) would therefore require the disappearance of one or more nontorsion factors of total log measure at least that percentage times $Z/n$ up to $o(Z/n)$. This restriction leaves open the required uniform growth bound.

## Disappearance forces a fixed drop in two doublings

Write $r(v)$ for the minimum of $`S_v/v`$ over nontorsion algebraic units, so $r(n)=s$. There are absolute constants $c,C>0$ such that

~~~math
 \boxed{\begin{aligned}
   H_F>H_{F_{2n}} &\quad\Longrightarrow\quad r(4n)\le(1-c)s,
   \\ C Y/s\le v\le n &\quad\Longrightarrow\quad
                  G_v/F\text{ is a product of cyclotomic factors}.
 \end{aligned}}                                                       \tag{11}
~~~

Here $`G_v,F_v`$ are computed for the same unit as at $n$, even if other units win at $v$. In the second line the empty product is allowed, and the conclusion also holds for $`F_v/F`$ since $`F\mid F_v\mid G_v`$. In particular a loss of a nontorsion factor from $`F_{n/2}`$ to $`F_n`$ for even $n$ requires $Y\gg S$, hence $Z\gg S$ and already $r(2n)\le(1-c)s$. There is no order requirement on roots within the polynomials.

We need a comparison for a polynomial quotient. For monic unit polynomials $A,B$ with $B\mid A$, at a common width $w$ greater than a sufficiently large absolute multiple of $\deg A$,

~~~math
              E_{A/B}(w)\ll E_A(w)+E_B(w)+\deg A .                     \tag{12}
~~~

This is the [signed sum consequence of (3)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials). For clarity let $`g_J(t)=\ln|J(e^{2\pi i t})|-H_J`$ for each polynomial $J$, let $`\mathcal L_J`$ be the capped maximum there, and $`\nu_J`$ a maximizing density. At this width $`E_J(w)\le\mathcal L_J\le E_J(w)+\deg J/2`$. For $Q=A/B$ we have $`g_Q=g_A-g_B`$ almost everywhere. Thus

~~~math
 \mathcal L_Q\le-\int\nu_Q g_Q
     \le 2\sqrt{\mathcal L_Q}\big(\sqrt{\mathcal L_A}+\sqrt{\mathcal L_B}\big)
                    +3(\mathcal L_A+\mathcal L_B).
~~~

Absorbing the square root proves (12). The absolute integral estimate used here requires no coprimality.

For the first line of (11) set $`Q=F/F_{2n}`$ and $W=Y+\Delta$. By (5)–(6) and concavity of the shift excess, $`E_F(n)+E_{F_{2n}}(n)\ll W`$. Indeed $`E_F(n)\le 2E_F(n-D)`$ and $`n\le2n-\deg F_{2n}`$. We have $D\ll W$ and $D=o(n)$, so (12) gives $`E_Q(n)\ll W`$. If $`H_Q>0`$ take a nontorsion root of $Q$. By minimality at $n$ and the [recurrence volume upper bound](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width),

~~~math
                    S\le nH_Q+O(E_Q(n)+D)\ll W .
~~~

Thus $`W\ge c_0 S`$ for an absolute $`c_0>0`$. If $`Z\ge c_0 S`$ use $`4n r(4n)\le2 S_{2n}=4S-2Z`$. Otherwise $`S_{2n}-2nH_{F_{2n}}=2W-Z\ge c_0 S`$. Here $W=O(S)$ since $`H_F\le s`$. At the polynomial $`F_{2n}`$, (4) from $2n$ to $4n$ and (5) give

~~~math
        4n r(4n)\le S_{4n}\le S_{2n}+2nH_{F_{2n}}+o(S)
                            \le 2S_{2n}-c_0 S+o(S).
~~~

The errors are uniform since the degree is at most $k\ll s^\rho S$ and the excess at $2n$ is $O(S)$. This proves the forward implication.

For the backward assertion initially take $Y/s\le v\le n$. We have $v\gg D$ with $D/v=o(1)$. The same recurrence volume bound at $F$ gives $`S_v\le vH_F+O(Y)`$ since $`E_F(v)\le E_F(n)\ll Y`$. Thus $`S_v/v=O(s)`$. By nesting of the ordinary optimizers and containment at $n$, we have $`F\mid G_n\mid G_v`$. Apply the [native estimates (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) at $v$. We get

~~~math
 \begin{aligned}
    0\lt X_v=S_v-v H_{G_v}&\ll Y,\qquad v(H_{G_v}-H_F)\ll Y,
    \\ E_{G_v}(v)+\deg G_v&\ll Y .
 \end{aligned}
~~~

Since $Y\le vs$, formula (12) at width $v$ gives $`E_{G_v/F}(v)\ll Y`$. If this quotient has a nontorsion root, its log count in $v$ positions is $O(Y)$ by the recurrence volume bound. Concatenating at most $\lceil n/v\rceil$ blocks gives $S\ll nY/v$ by minimality at $n$. Hence $v\ll Y/s$. Taking $C$ sufficiently large proves (11).

In particular whenever $r(4n)>(1-c)s$, the product ratio in (9) satisfies $`|\ln(|V|/|U|)|\ll Z/\ell`$. At dyadic lengths $n=2^i$ the number of indices through $j$ where the first implication can apply is $O(\ln(2j))$. Indeed each costs a fixed positive amount in $\ln(r(2^i)/r(2^{i+2}))$, and the [degree lower bound](../2026-12-21/the-second-term-in-the-fourth-root-bound.md) gives $r(2^j)\gg j^{-3}$ at small rates. This counts indices and leaves open the share of the total decrease they can carry.
