# A summable doubling bound at every ordinary minimum

## The finite counts

For an $n^3$-bit prime $p$ and $x$ of order at least $n^3$ modulo $p$, form the set of ordinary subset sums

~~~math
 A=A_n(x)=\sum_{i=0}^{n-1}\{0,x^i\}\subset\mathbb F_p,\qquad
 D_n=\min_{p,x}|A_n(x)|,\qquad r(n)=\frac{\ln D_n}{n}.
~~~

Write $jA$ for the sum of $j$ copies with repetitions allowed. It uses each digit from zero to $j$. The minimization only uses binary words. Put $s=r(n)$ and $\ell=\ln(1/s)$.

**Theorem.** There are absolute constants $`s_0>0`$ and $`0<\delta<1`$ such that for all sufficiently large $n$ with $`s\le s_0`$, every minimizing input and every pair of integers $b>a\ge1$ satisfy

~~~math
 \boxed{\displaystyle
    0\le\ln\frac{|bA|}{|aA|}
       \ll s^\delta\left(1+\frac{\ln(b/a)}{\ell}\right)
                         n\big(r(n)-r(2n)\big).}                     \tag{1}
~~~

For $a=1$ we have the stronger estimate

~~~math
     \boxed{\displaystyle
      \ln\frac{|bA|}{|A|}\ll
              \frac{s^\delta\ln b}{\ell}\,n\big(r(n)-r(2n)\big).}     \tag{2}
~~~

In fact the logarithmic factor $\ln b/\ell$ in (2) can be replaced by $\ln(b/a)/\ell$ for $`|bA|/|aA|`$ when $b/a\ge2$. The bounds also hold after applying any additive homomorphism to a minimizing algebraic reading, keeping the original $s$ and rate difference on the right.

In particular take $`n_i=2^i`$, $`s_i=r(n_i)`$, $`\ell_i=\ln(1/s_i)`$. At each sufficiently large $i$ let

~~~math
 K_i=\max_{|A|=D_{n_i}}\ \sup_{b\ge2}
         \frac{\ln(|bA|/|A|)}{\ln b}
~~~

with the supremum over integers. For $`0\le\eta<\delta`$ and all sufficiently large $J$,

~~~math
 \boxed{\displaystyle
   \sum_{\substack{i\ge J\\s_i\le s_0}}
           \frac{\ell_i K_i}{n_i s_i^{1+\eta}}
                    \ll_\eta s_J^{\delta-\eta}.}                     \tag{3}
~~~

This is unconditional. It includes all sufficiently late indices if uniform exponential growth fails.

## From an ordinary minimizer to a polynomial

The [transfer of the minimum](the-relative-drops-carried-by-two-ordinary-readings.md#finding-a-short-interval-with-little-decrease) and the [partition lift](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#the-minimum-over-units) give, for all large $n$,

~~~math
       S=\ln D_n=\min_P S_P(n),
~~~

where $P$ runs through the minimal polynomials of nontorsion algebraic units, and $`S_P(n)`$ is the log number of ordinary remainders modulo $P$ in $n$ positions. Every winning prime reading is an additive image of one of these winning algebraic readings. Indeed it has a collision and one can take the factor of the word difference vanishing at $x$. Reduction of the quotient ring by evaluation at $x$ works for **all** alphabets. The binary partition is preserved by the lift. For larger alphabets we can allow extra modular coincidences.

Fix such a minimizing $P$. Use the greatest-rank sublattice $M$ of the kernel of the algebraic reading minimizing

~~~math
         B_u(n)=\ln\det M+uk,\qquad k=n-\mathrm{rank}\,M,\qquad
                               u=\ln\sqrt2 .
~~~

Let $`G_0`$ be its primitive polynomial gcd with positive leading coefficient. For a monic unit polynomial $F$ write $`d_F=\deg F`$, $`H_F=\ln M(F)`$ for its log Mahler measure and $`f_F(v)`$ for the log covolume of its first $v$ coefficient shifts. Put $`E_F(v)=f_F(v)-vH_F`$. These excesses are nondecreasing and concave from zero by Jensen and translation of the preceding approximation in orthogonalization. Call $F$ eligible if at least one of its roots is nontorsion. With $`X=S-nH_{G_0}`$ the [two-block bound (1) and native estimates (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) give

~~~math
     k\ell\ll X,\qquad 0\lt X\ll 2S-S_P(2n)\le 2n(s-r(2n)).
~~~

Also $`G_0`$ is monic with unit constant term. We will prove the stronger estimate

~~~math
                  k\ell\ll s^\rho X                                  \tag{4}
~~~

for an absolute $\rho>0$. This is a bound on the full codimension, which may exceed $`d_P`$.

At widths between $n/2$ and $n$ take the analogous minimizers for this same $P$ at $u$. By the [growing penalty bound (1)](a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#a-bound-for-one-recurrence), monotonicity in the penalty and width, their costs are at most $`B_u(n)\le S+O(s^{1/20}X)`$. Their codimensions are $O(ns)$ and nonincreasing by the two shift inclusions. At the last $`i<n`$ with equal codimensions $D$ at $i,i+1$ we have $n-i\le D+1$. Such an $i$ exists since the codimensions are $o(n)$ as $s\to0$.

By the [consecutive width argument](a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#a-polynomial-multiple-at-the-full-width), the lattice at $i$ consists of the fitting shifts of a monic unit polynomial $G$ of degree $D$. By nesting $`P\mid G_0\mid G`$ and $`d_P\le k\le D`$. Write

~~~math
                 h=H_G,\qquad Y=E_G(n).
~~~

Since $i-D=n-O(D)$ and $`f_G(i-D)\le B_u(n)=O(ns)`$, concavity gives $`f_G(n)-f_G(i-D)=O(sD)`$. In particular $h=O(s)$ and

~~~math
      nh+Y+uD\le S+O(sD+s^{1/20}X).
~~~

Thus $Y\ll X$ by $`h\ge H_{G_0}`$. Also $D\ell\ll Y$ by the [disjoint block estimate](../2026-12-22/a-summable-degree-cost-at-the-minimum-shift-determinant.md#at-a-minimizing-polynomial). Indeed $L=\lfloor s^{-1/2}\rfloor$ consecutive blocks of $D$ powers fit, and $`Y\ge E_G((L-1)D)\ge(D/2)\ln L-LDh`$.

Two comparisons will matter. First, for $P\mid F\mid G$ use the shifts of $F$ as a trial in the original kernel at $i$. This gives

~~~math
   nh+Y+uD\le f_F(i-d_F)+u d_F+O(sD)
                   \le nH_F+E_F(n)+u d_F+O(sD),
      \qquad E_F(n)\ge Y-O(sD).                                      \tag{5}
~~~

Second, at **any** eligible polynomial $F$ of degree at most $n$, the [uniform zonotope bound (1)](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width) at one nontorsion root and minimality give

~~~math
                  S\le nH_F+O(E_F(n)+d_F).                            \tag{6}
~~~

If $Y\le s^{1/40}X$, (4) already follows. Otherwise the upper estimate for $nh+Y+uD$ and (6) at $G$ imply

~~~math
              (1-o(1))Y\le S-nh\ll Y,\qquad 0\lt h\lt s .                  \tag{7}
~~~

All limiting estimates below refer to $s\to0$.

## When the excess is a power fraction of the count

For some absolute $`\delta_0>0`$ the [comparison of minima (4)](a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#comparing-two-global-minima) gives $`f_F(n)\ge S-O(s^{\delta_0}S)`$ at every eligible $F$ of degree at most $n$. Fix

~~~math
        c=\min(1/20,\delta_0)/4.
~~~

Suppose $Y\ge s^c S$ and put $Z=S-nh\asymp Y$. Then $D\ell\ll Z$ and

~~~math
     E_G(n)\le Z+O(D+s^{2c} Z),\qquad
     E_F(n)\ge n(s-H_F)-O(D+s^{2c} Z)
~~~

for every eligible $F$ of degree at most $D$. This is the [degree comparison allowing errors](../2026-12-22/a-summable-degree-cost-at-the-minimum-shift-determinant.md#a-comparison-allowing-errors) with $t=s$, size $Z$, and $2c$ in place of the input error exponent $0.03$.

Here are the exponent checks. We can assume $D\ell\ge s^\theta Z$ for $\theta=\min(0.01,c)$, since otherwise we are done. In the [proof of injectivity](../2026-12-22/injectivity-at-power-sized-primes-for-global-minima.md#the-powered-layers) the input error is $o(Z)$ for the estimate on the number of occupied layers and the contradiction when $Z/(ns)\to0$. In the [last comparison of quadratic terms](../2026-12-22/injectivity-at-power-sized-primes-for-global-minima.md#comparing-the-quadratic-terms) it gives

~~~math
      D\ell\ll D+(s^{2c}+s^{1/8})Z=o(D\ell),
~~~

again impossible. After injectivity the only change is that the gap from the least capped cost among eligible divisors is $O(D+s^{2c} Z)$. Thus the right side of (3) in the degree comparison becomes $O(m(D+(s^{2c}+s^\kappa)Z))$ for the same absolute $\kappa>0$ and number $m$ of primes. The residual degree estimate $O(s^{0.03}mZ)$ is unchanged. Absorb $O(D)$ into $D\ell$ after dividing by $m$. This proves $D\ell\ll s^{\min(\theta,\kappa)}Z$, as required.

## When the excess is smaller

Now $`Y<s^c S`$. We do not have a global shift comparison accurate to $o(Y)$. We will keep one **fixed** root of $P$ in the divisor comparison (5). Put

~~~math
      t=s^c,\qquad L=\ln(1/t)=c\ell,\qquad Q=t^{-1/4}
~~~

and use all $m\asymp Q/L$ primes in $[Q,4Q)$. We have $`h<s<t`$, $DL\ll Y\le nt$ and $QY=o(S)$.

### Injectivity at a single prime

For each such prime $q$ sort the multiplicities of $G$ over each fiber of $z\mapsto z^q$ in decreasing order, giving $q$ monic integral layers $`G_i`$ on the images. As in the [powered layer bounds (2)–(3)](../2026-12-22/injectivity-at-power-sized-primes-for-global-minima.md#the-powered-layers),

~~~math
 \sum_i d_{G_i}=D,\qquad \sum_i H_{G_i}=qh,\qquad
                     \sum_i E_{G_i}(2qn)\ll Y.                       \tag{8}
~~~

For clarity, only $h\le t$, $D L\ll Y\le nt$ and $`E_G(n)=Y`$ are used here. At $w=\lfloor n/q^3\rfloor$ the block estimate gives $`d_{G_i} L\ll E_{G_i}(w)`$ since $w/D\gg L t^{-1/4}$ and $`H_{G_i}\le qt`$. Width comparison bounds $`E_{G_i}(2qn)`$ by a constant times $`E_{G_i}(w)`$ and $`E_G(4q^2n)`$ by $O(Y)$. Interleaving gives the last bound in (8), with additional cost at most $Dqh$.

Let $l$ be the largest number of distinct nontorsion roots of $G$ in one fiber. If $l=q$, all the layers are eligible. Summing (6) on them gives $q(S-nh)\ll Y$, contradicting (7).

If $`2\le l<q`$ the [center construction (5)](../2026-12-22/injectivity-at-power-sized-primes-for-global-minima.md#a-center-in-each-fiber-with-a-strict-gap) gives an eligible polynomial $B$ with

~~~math
                   d_B\le D/l,\quad H_B\le h/l,\quad E_B(n)\ll Y.
~~~

We detail why the last estimate needs no global lower comparison. In that construction use $r=l$, cap $n+D$ and the same $w$ as above. The selected center in each strict gap is the mean position of the top $l$ points modulo $q$, taken with multiplicity the gap. The [estimates (7)–(10)](../2026-12-22/injectivity-at-power-sized-primes-for-global-minima.md#the-smaller-cap-and-the-average-of-the-means) use (8) and give $n\bar h\ll qY/L$ for the mean potential error and $`\|\omega_i\|_V^2\ll qY`$ for every layer. The degree and mean cost after averaging is $O(D+Y/L)$. In the quadratic comparison the replacement costs $O(q^2Dt+qD\bar h)=O(D)$, since $Y\le nt$. The only negative square left is $`-\|\omega_l-\omega_{l+1}\|_V^2/(2q)\ge -C Y`$. Thus $`E_G(n)-E_B(n)\ge -O(Y)`$. This uses the part of the proof before the lower comparison at $B$. Now (6) gives $S\le nh/2+O(Y)$, impossible since $`nh<S`$ and $Y=o(S)$. This proves injectivity on distinct nontorsion roots at every chosen prime.

### Two different primes cannot give the same nontorsion image

Suppose $z,w$ are nontorsion roots of $G$ with $z^q=w^r$ for two distinct chosen primes. Since $\gcd(q,r)=1$ we have $z=\xi^r$ and $w=\xi^q$ for some $\xi$. Indeed take $\xi=z^a w^b$ for $ar+bq=1$. Thus

~~~math
                B=\gcd(G(T^q),G(T^r))
~~~

is eligible. On the nontorsion roots of $B$ the map $\xi\mapsto\xi^r$ is injective. Equal $`r`$th powers would make the two $`q`$th powers roots of $G$ with equal $`r`$th powers. The single-prime conclusion makes those $`q`$th powers equal too. Also the multiplicity at $\xi$ is at most the multiplicity at $\xi^r$ in $G$. Consequently $`rH_B\le h`$.

At ambient width $2n$ use the [gcd and lcm inequality (3)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations) on $G(T^q)$ and $G(T^r)$. Their lcm has degree at most $(q+r)D=o(n)$. The log resultant term is nonnegative. The excess of the fitting shifts of $G(T^q)$ is at most $qY$, by splitting shifts according to their residue modulo $q$ into lists of at most $n$ shifts. The same holds with $r$. The terms $2nH$ cancel by additivity, the degree corrections cost $O((q+r)Dh)$, and the lcm excess is nonnegative. Since $`2n-d_B\ge n`$,

~~~math
     E_B(n)\le (q+r)Y+O((q+r)Dh)\ll QY .
~~~

But now (6) yields $S\le nh/r+O(QY)=o(S)$. This contradiction proves the assertion.

### Keeping the original root through a cut

Fix any root $\alpha$ of $P$. At each $\alpha^q$ the combined list of images of roots of $G$ at all selected primes has only one positive entry, counting a multiplicity as one entry. Let $`V_j`$ put the $`j`$th largest multiplicity at each image. Then $`V_j(\alpha^q)\ne0`$ for every $j\ge2$.

Use the capped maximum $`\mathcal L_F(n)`$ of the [forward decay estimate (1)–(4)](../2026-12-22/forward-decay-with-unequal-widths.md#a-cut-retaining-the-marked-root). Since $`E_F(n)\le\mathcal L_F(n)\le E_F(n)+d_F/2`$ for divisors of $G$, (5) gives

~~~math
          0\le\mathcal L_G(n)-
             \min_{P\mid F\mid G}\mathcal L_F(n)\ll D.
~~~

Apply forward decay to identical inputs $G$ at the $m$ strides with exponents $0.04,0.08$, size $Y$ and relative error $O(D/Y)$. The [size check in the degree comparison](../2026-12-22/a-summable-degree-cost-at-the-minimum-shift-determinant.md#a-comparison-allowing-errors) applies since $Y\le nt$, $DL\ll Y$ and $`E_G(n)=Y`$. The retained factors contain $\alpha$ because there is a unique positive entry at each marked image. For some $t^{-0.04}\le j\le t^{-0.08}$ put

~~~math
           R_q=\gcd(G,V_j(T^q)),\qquad U_q=G/R_q .
~~~

By the block estimate on divisors and forward decay, for an absolute $\kappa>0$,

~~~math
        L\sum_q d_{R_q}\ll\sum_q E_{R_q}(n)
                                \ll m(D+t^\kappa Y).
~~~

After subtracting the $`j`$th multiplicity at each image, with a floor at zero, the sorted outputs of the $`U_q`$ have fewer than $j$ nonconstant layers. Each divides the lcm of the first powered layers of $G$ at these primes. As in the same degree comparison, the [successive resultant estimate (2)](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#the-degree-of-the-union-of-the-powered-roots) at $v=\lceil Y/t\rceil\le n$ bounds the degree of this lcm by $O(\sqrt m Y/L)$. Here $`f_G(v)\ll Y`$ and $v/Q\gg Yt^{-3/4}$. Hence

~~~math
        L\sum_q d_{U_q}\ll j\sqrt m Y\ll t^{0.03}mY .
~~~

Add and divide by $m$. Absorbing $O(D)$ into $DL$ gives $D\ell\ll s^{c\min(\kappa,0.03)}Y$. Together with the preceding cases this proves (4).

## The summation and its limit

By the [common cube formula (2)](one-volume-formula-for-all-images-of-an-ordinary-binary-word.md#a-single-projected-cube), on any additive image of the minimizing reading,

~~~math
           0\le\ln\frac{|bA|}{|aA|}
                          \le k\ln(b/a)+O(s^{1/48}X).
~~~

Take $\delta$ positive and strictly smaller than $\min(\rho,1/48)$. Equations (1) and (2) follow from (4) and the two-block bound. For (3) the dyadic rates are eventually nonincreasing by the unit transfer and concatenation. The summand is bounded by a constant times

~~~math
        s_i^{\delta-\eta-1}(s_i-s_{i+1})
           \le \int_{s_{i+1}}^{s_i} v^{\delta-\eta-1}\,dv .
~~~

The intervals have disjoint interiors, giving (3). In particular for arbitrary choices of winning inputs and integers $`1\le b_i\le\exp(\ell_i s_i^{-\eta})`$, the series

~~~math
       \sum_{i:\,s_i\le s_0}
        \frac{\ln(|b_i A_i|/|A_i|)}{\ln D_{n_i}}\,z^i
~~~

converges absolutely even at $z=1$, starting at a sufficiently large index. Here $`A_i`$ denotes the chosen set at width $`n_i`$.

The series whose boundedness would prove uniform growth has coefficients $`1-s_{i+1}/s_i`$. Indeed their sum is finite exactly when the product of the successive ratios is positive, and the [unit criterion](../2026-12-22/a-summable-comparison-on-a-single-prime-cycle.md#identifying-the-minima) identifies this with uniform growth at the original bit lengths. For these nonnegative coefficients the Abel limit is the ordinary sum, possibly infinite. The comparison just proved goes from the rate drops to the alphabet costs. A reverse estimate strong enough to bound the rate drops remains open.

## Slightly larger binary counts

The degree bound (4) also holds with the same exponent for any eligible irreducible $P$ with small $`s=S_P(n)/n`$ satisfying

~~~math
                   0\le S_P(n)-nr(n)\le s X .                        \tag{9}
~~~

Here $S,X,k$ refer to $P$. To check this, the two-block comparison becomes $X\ll n(r(n)-r(2n))+sX$, so absorb the last term. All estimates on the lattices and (5) are for the individual recurrence. In (6) add $sX$ on the right. We only use it after removing $Y\le s^{1/40}X$, so $sX=o(Y)$ and (7) still follows. In the large-excess comparison the lower bound on $`f_F(n)`$ loses at most $sX$, which is within the allowed error since $r(n)\sim s$. In the small-excess case each application of (6) costs $o(Y)$ more, including at most $`q\,o(Y)`$ when all $q$ layers are eligible. This leaves both contradictions intact. Thus (4) and $X\ll n(r(n)-r(2n))$ hold also in (9).

This stability is useful at the [original prime size](the-original-prime-size-and-the-same-minimizing-partitions.md), where a single modular class can contain several different algebraic readings.
