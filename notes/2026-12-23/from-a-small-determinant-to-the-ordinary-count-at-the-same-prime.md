# From a small determinant to the ordinary count at the same prime

## The local conclusion

Let $p$ be an $N$-bit prime, $P=\ln p$, $x$ of order at least $2N^2$ modulo $p$, $m=qN$ with $q$ a positive integer. Take an integer matrix $A$ of side $m$ with

~~~math
               A_{ij}\equiv \xi x^{i+j}\pmod p,\qquad
               0\le i,j\lt m,\qquad \xi\ne 0\pmod p .
~~~

Put $F=\tfrac12\ln\det(I+AA^{\mathsf T}/p^2)$ and let $`h_N`$ be the least positive log Mahler measure of an algebraic unit of degree at most $N$.

**Theorem.** There is an absolute constant $\eta>0$ such that the following holds as $N,q\to\infty$ with $`\ln(1/h_N)\le q^\eta`$. Uniformly over the indicated inputs,

~~~math
     F\lt P/2\quad\Longrightarrow\quad
      \boxed{\displaystyle
      \ln\left|\sum_{i=0}^{m-1}\{0,x^i\}\right|
                    \le \frac{P+F}{2}+O(P/\ln q)\le\frac34 P+O(P/\ln q).}          \tag{1}
~~~

In particular this holds unconditionally when $`q\ge(\ln\ln N)^{A_*}`$ for a sufficiently large **fixed** absolute $`A_*`$, by the [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution), which gives $`h_N\gg (\ln\ln N/\ln N)^3`$. The conclusion uses the original multiplier, prime and width. The integer entries on a given antidiagonal can differ.

The difficulty is that a space of $O(P/\ln q)$ linear constraints can cost order $P$ when passing from a volume to the number of binary readings. We reduce the number of constraints to $O(P/(\ln q)^2)$ by retaining divisors of a polynomial several times. At each step the retained roots have many preimages under a collection of power maps. Distinct prime lists at successive steps allow those counts to multiply.

## Obtaining one marked factor

Write $`d_U=\deg U`$, $`H_U=\ln M(U)`$ and let $`f_U(v)`$ be the log covolume of the first $v$ coefficient shifts of a monic integral polynomial $U$ with unit constant term. Write $`E_U(v)=f_U(v)-vH_U`$. These functions vanish for $U=1$. Both $`f_U`$ and $`E_U`$ are nonnegative, nondecreasing and concave from zero, by orthogonalizing the shifts, using Jensen's inequality on the monic multiplier and shifting the previous approximant. We use the [disjoint bases bound (5)](../2026-12-21/the-binary-support-at-the-width-of-the-determinant-excess.md#an-estimate-using-the-actual-determinant)

~~~math
           f_U(v)\ge\tfrac12 d_U\ln\lfloor (v+d_U)/d_U\rfloor
                                  \qquad (d_U>0).                     \tag{2}
~~~

Put $L=\ln q$ and minimize $`\ln\det M+(w-\mathrm{rank}\,M)/L`$ on sublattices of the modular kernel at width $w$. The determinant is the Euclidean covolume in the span. At width $m$, [the minors and variable price bounds (3)–(4)](an-integer-matrix-test-for-growth-on-prime-cycles.md#a-bound-at-a-variable-price) give real rank $`r<3N`$ for $A$ and minimum cost at most

~~~math
                      (P+F)/2+r/L\lt P .
~~~

Use the [last equal codimensions in the proof of (5)](an-integer-matrix-test-for-growth-on-prime-cycles.md#a-bound-at-a-variable-price). Indeed $P L=o(m)$, so the last $\lfloor PL\rfloor+1$ widths suffice. At some $`w<m`$ the greatest-rank minimizing lattice consists of the fitting multiples of a primitive polynomial $G$ with nonzero endpoints, of degree $k\le PL$, with $m-w\le k$ and $G(x)=0$ modulo $p$. Jensen gives $`H_G\le P/(w-k)=O(1/q)`$, forcing both endpoints to be units. Choose $G$ monic. By (2) and $w/k\gg q/L$ we get $k\ll P/L$. Concavity then gives

~~~math
                 f_G(m-k)+k\le(P+F)/2+O(P/L).                        \tag{3}
~~~

In fact the change from $w-k$ to $m-k$ costs $O(Pk/m)$. A cyclotomic factor vanishing at $x$ would have index at least $2N^2$ and degree at least $N$ by $\varphi(j)\ge\sqrt{j/2}$. Since $k=o(N)$, an irreducible factor $B$ of $G$ with $B(x)=0$ modulo $p$ is nontorsion.

## Removing a substitution

For a monic unit polynomial $U$, let $`T_U(n)`$ be the integer lattice of fitting multiples in $n$ coefficient positions. Let $`b_U(n)`$ be the minimum of $`\ln\det M+n-\mathrm{rank}\,M`$ over its sublattices, taking greatest rank in ties. The trial $`T_G(m)`$ shows $`b_B(m)\le(P+F)/2+O(P/L)`$.

Write $`B(T)=B_0(T^a)`$ with $a$ maximal, and choose a root $\alpha$ of the irreducible polynomial $`B_0`$. The lattice $`T_B(m)`$ is the orthogonal direct sum of $`T_{B_0}(n)`$ over the $a$ residue classes of exponents, with lengths $n=\lfloor m/a\rfloor$ or $\lceil m/a\rceil$. This follows by splitting the multiplier of $B$ into residue classes. The minima add in direct sums. For two summands, intersect a trial with the first summand and project it onto the second. The sum of the ranks is unchanged and the product of the two covolumes does not exceed the original, by orthogonal projection. The reverse inequality follows by taking a direct sum of optimizers.

Put $t=1/q$ and $X=nt$ at one such length $n$. We have $X\asymp N/a\gg L$, since $a\le k$. The two costs $`b_{B_0}(n)`$ differ by at most one by zero padding and intersection with a coordinate hyperplane. Consequently each is $O(X)$.

By [nesting at consecutive widths](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans), at a width $`n'<n`$ with $n-n'\le D$, the optimizer is $`T_U(n')`$ for a primitive multiple $U$ of $`B_0`$ of degree $D=O(X)$. Indeed just as in the modular case, the last $`\lfloor b_{B_0}(n)\rfloor+1`$ widths have positive codimensions at most $`b_{B_0}(n)`$ and nonzero spans. Here the kernel is already saturated since the target is torsion free. The two end coordinates are active by shifting. Jensen gives $`H_U=O(t)`$ so $U$ can be taken monic with unit constant term. By (2), $D L\ll X$. Concavity gives

~~~math
                  f_U(n)\le b_{B_0}(n)+O(tD).                         \tag{4}
~~~

## A cut with many preimages

Call the monic divisors of $U$ vanishing at $\alpha$ marked. We use the [capped maximum and circle pairing](../2026-12-22/forward-decay-with-unequal-widths.md#widths-and-sorting)

~~~math
   \mathcal L_D(w)=
      \max_{0\le\nu\le w+d_D,\ \int\nu=d_D}
         \{\mathcal B(\nu,\mu_D)-\mathcal E(\nu)/2\}.
~~~

Here $V$ is the kernel $`-\ln|2\sin\pi x|`$ on the circle in turns, $`\mathcal B(f,g)=\int(V*f)\,dg`$, and $\mathcal E(f)=\mathcal B(f,f)$. The measure $`\mu_D`$ is the sum of the Poisson probabilities at roots folded to $`z/\max(1,|z|)^2`$, using point masses on the boundary. Write $`\mathcal L_1(w)=0`$. In the range $`w/d_D\to\infty`$ the cited (4) gives

~~~math
       E_D(w)\le\mathcal L_D(w)\le E_D(w)+d_D/2,\qquad
       V*(\mu_D-\nu)\ge-\mathcal L_D(w)/w
~~~

for a maximizing density $\nu$. Write $`\mathcal L_D=\mathcal L_D(n)`$. By (4) of the present note, $`\mathcal L_U\ll X`$.

Let $B'$ be a marked divisor with

~~~math
           d_{B'}\ge X/L^2,\qquad
           \mathcal L_{B'}\le\mathcal L_U+X,\qquad
           \mathcal L_{B'}=\min_{D\mid B',\ D(\alpha)=0}\mathcal L_D .
~~~

In particular $`H_{B'}\ll t`$, $`d_{B'}\ll X/L`$ and $`\mathcal L_{B'}\ll X`$ with absolute constants. Take any set $\mathcal P$ of $s$ primes in $[t^{-1/4},2t^{-1/4})$ with $t^{-0.23}\le s\le t^{-1/4}$. We claim that for some $u\in\mathcal P$ there is a marked divisor $`R_u`$ of $B'$ satisfying

~~~math
           \mathcal L_{R_u}\le\mathcal L_{B'}+O(t^\kappa X)
~~~

with an absolute $\kappa>0$, such that every root $z$ of $`R_u`$ has at least $t^{-0.04}$ distinct pairs

~~~math
              (v,y),\qquad v\in\mathcal P,\quad B'(y)=0,
                                 \qquad y^v=z^u .                     \tag{5}
~~~

At every image point sort the multiplicities of roots $y$ of $B'$ over all incoming pairs $(v,y)$ in decreasing order, with zero padding. Let $`V_i`$ be the monic polynomial of the $`i`$th multiplicities. Galois invariance gives integral coefficients. For an integer $j\ge1$ put

~~~math
       R_u=\gcd(B',V_j(T^u)),\qquad S_u=B'/R_u
                                   \qquad(u\in\mathcal P).
~~~

For $j\ge t^{-0.04}$ every root of $`R_u`$ satisfies (5). The sorted outputs for the list of the $`S_u`$ are $`V_i/V_j`$ for $`i<j`$, followed by ones. Indeed we subtract the same multiplicity at every preimage with a floor at zero.

### Few strides can lose the marked root

First allow **any** sublist of size $s'\ge t^{-0.20}$ and form all these polynomials using only that sublist. The [successive resultant bound (2)](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#the-degree-of-the-union-of-the-powered-roots) gives

~~~math
          \min(n t^{1/4}, d_{V_1})\ll\sqrt{s'}
               (d_{B'}+f_{B'}(n)/L)\ll\sqrt{s'}\, X/L=o(nt^{1/4}).
~~~

As each remaining layer for the $`S_u`$ divides $`V_1`$, for $j\le t^{-0.09}$ we have

~~~math
             \sum_{u}d_{S_u}\le j d_{V_1}\ll t^{0.01}s'X/L.           \tag{6}
~~~

We will also use two [bounds for divisors from (5) of the forward decay argument](../2026-12-22/forward-decay-with-unequal-widths.md#widths-and-sorting). For $D\mid B'$ and $v=\lfloor n t^{1/4}\rfloor$ they give

~~~math
      d_D L\ll E_D(n),\qquad
      \mathcal L_D(v)\gg\mathcal L_D,\qquad
      \mathcal L_D(n-v)\ge (1-t^{1/4})\mathcal L_D .
~~~

Indeed the cited first two estimates use an even smaller width $\lfloor n\sqrt t\rfloor$. For the last, mix the maximizing density with the constant $`d_D`$ in proportions $1-v/n,v/n$.

Return to the full list and set $`j_*=\lfloor t^{-0.08}\rfloor`$. Call a stride $u$ bad if $`V_{j_*}(\alpha^u)\ne0`$. Suppose the sublist of bad strides has size $s'\ge t^{-0.20}$. On restricting to this sublist the number of incoming pairs at each image can only decrease. Hence for every bad stride the restricted $`V_j`$ is nonzero at $\alpha^u$ for **all** $t^{-0.08}\le j\le t^{-0.09}$. Apply the [forward decay theorem (1)–(3)](../2026-12-22/forward-decay-with-unequal-widths.md#a-cut-retaining-the-marked-root) on that sublist with all inputs $B'$, exponents $0.08,0.09$, and zero error in the minimum. The last hypothesis holds by the choice of $B'$. For some such $j$ it gives $`\sum_u E_{R_u}(n)\ll t^{\kappa'} s'X=o(s'X/L)`$ for some absolute $\kappa'>0$. But (6) and $`d_{B'}\ge X/L^2`$ imply $`\sum_u d_{R_u}\ge s'X/(2L^2)`$, contradicting the divisor bound above.

Thus fewer than $t^{-0.20}$ strides are bad, at most a fraction $t^{0.03}$. At every $`j\le j_*`$ and every good stride, $`R_u`$ is marked. This is the only part of the cut where the degree lower bound is used.

### The error when retaining the large part

Use the full list and write $w=2sn$,

~~~math
      W_i=E_{V_i}(w)+d_{V_i},\quad T_1=\sum_i W_i,\quad
      \Gamma=sX,\quad Z=\sum_u\mathcal L_{S_u},\quad
      D_*=\sum_{u\ {\rm good}}(\mathcal L_{R_u}-\mathcal L_{B'}).
~~~

By [sorting and interleaving (6)](../2026-12-22/forward-decay-with-unequal-widths.md#widths-and-sorting), $`T_1\ll\Gamma`$. The proof there takes $X=nt$, degrees $O(X/L)$, total log measure per input $O(t)$ and strides at most $4t^{-1/4}$, as here. Both $Z$ and $`D_*`$ are nonnegative. We claim for $`t^{-0.04}\le j\le j_*`$ that

~~~math
        D_*+Z\ll \sqrt{W_j}\sum_{i\le j}\sqrt{W_i}
                  +jW_j+\sqrt{T_1 W_j}+t^{0.03}\Gamma.               \tag{7}
~~~

We keep width $n-v$ for $`R_u`$ and $v$ for $`S_u`$, where $v=\lfloor n t^{1/4}\rfloor$. Let $`\omega_u,\nu_u`$ optimize for these respective polynomials at their assigned widths. These widths swap the roles in the [interaction estimate](../2026-12-22/forward-decay-with-unequal-widths.md#interaction-at-the-selected-rank), so we check the errors. For $`Z_1=\sum_{i\le j}\sqrt{W_i}`$ the estimate we need is

~~~math
 \sum_u \mathcal B(\nu_u,\mu_{R_u})
  \ge -O\left(\sqrt{W_j}Z_1
                  +jW_j+\sqrt{T_1 W_j}+t^{1/4}(\Gamma+Z)\right).
~~~

In detail, the pushforward sum $`\rho=\sum_u(\pi_u)_*\nu_u`$ under multiplication by $u$ on the circle has density at most $w$ and mass at most $`s d_{B'}`$. The potential errors are at most $`\mathcal L_{S_u}/v`$, so the pushforward of the potential inequality, using the sorted outputs for $`S_u`$, gives

~~~math
     V*\rho\le\sum_{i\lt j}V*\mu_{V_i}-(j-1)V*\mu_{V_j}
                                      +O(t^{-1/4} Z/v).
~~~

This uses $`\sum_{a=0}^{u-1} V((y+a)/u)=V(y)`$. For a density $f$ of mass at most $w$ and cap at most $2w$, the pairing estimate from the same reference gives

~~~math
         |\mathcal B(f,\mu_{V_i})|
             \ll \sqrt{\mathcal E(f)W_i}+W_i .
~~~

For the negative term in the preceding potential bound, the sharper lower bound at $f=\rho$ is $`-\sqrt{2\mathcal E(\rho)W_j}-(s d_{B'}/w)W_j`$. Integrating the potential bound against $\rho$, putting $`U_1=\sqrt{\mathcal E(\rho)}`$, we obtain

~~~math
     U_1^2\ll U_1(Z_1+j\sqrt{W_j})+T_1+jW_j+t^{1/4}Z
~~~

since $`s d_{B'} t^{-1/4}/v\ll t^{1/4}`$. Absorb half the square and use the pairing bound again at $`V_j`$. The result is the desired lower bound for $`\mathcal B(\rho,\mu_{V_j})=\sum_u\mathcal B(\nu_u,\mu_{V_j(T^u)})`$. To replace $`V_j(T^u)`$ by $`R_u`$, its quotient by $`R_u`$ is coprime to $`S_u`$, with degree at most $`2t^{-1/4}s d_{B'}`$ and log measure $O(st^{3/4})$. Thus the [folded resultant estimate](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials) bounds the sum of the subtracted pairings from above by

~~~math
   O\left(s d_{B'}s t^{3/4}
      +s t^{-1/4}d_{B'}(s t+ Z/v)\right)
                      \ll t^{1/4}(\Gamma+Z).
~~~

The density $`\nu_u+\omega_u`$ is admissible at $n$ for $B'$ since its caps and masses add. Its objective is the sum of the separate objectives plus

~~~math
           \mathcal B(\nu_u,\mu_{R_u})
                +\mathcal B(\omega_u,\mu_{S_u}-\nu_u).
~~~

The last term is at least $`-d_{B'}\mathcal L_{S_u}/v`$. Summing, the two separate objectives contribute at least

~~~math
       (1-t^{1/4})\big((\#\text{ good})\mathcal L_{B'}+D_*\big)
                       +c_0 Z
~~~

for an absolute $`c_0>0`$. The bad strides have cost at most $O(t^{0.03}\Gamma)$ in the missing baseline. Absorbing the terms $O(t^{1/4}Z)$ gives (7) with an absolute implied constant.

### Decay toward the first layers

With $`M_h=\sum_{2^h\le i<2^{h+1}} W_i`$ set

~~~math
    C_h=\sum_{a=0}^h 2^{(a-h)/2} M_a,\qquad H_h^*=\sum_{a=0}^h M_a .
~~~

On each whole dyadic interval inside $`[t^{-0.04},j_*]`$ take $j$ minimizing $`W_j`$. Then $`jW_j\le2M_h`$, $`\sqrt{T_1 W_j}\le 2^{-h/2}T_1`$ and

~~~math
       \sqrt{W_j}\sum_{i\le j}\sqrt{W_i}
            \le\sum_{a=0}^h2^{(a-h)/2}\sqrt{M_h M_a}\ll C_h
~~~

by Cauchy–Schwarz on each interval. Thus (7) gives

~~~math
                 D_*+Z\ll C_h+t^{0.02}\Gamma .
~~~

To recover the early layers, write $`V_i=(V_i/V_j)V_j`$ for $`i<j`$. We use

~~~math
              \mathcal L_{AB}(w)\ll\mathcal L_A(w)+\mathcal L_B(w)
                                \qquad(d_A+d_B\le s d_{B'}).
~~~

Indeed test the optimizer for $AB$ against the two measures separately. Its cap is at most $2w$ and its mass at most $w$. The same pairing estimate used above, with $`W_i`$ replaced by the corresponding capped maximum, gives an upper bound $O(\sqrt{eY}+Y)-e/2$ for its objective, where $e$ is its energy and $Y$ the sum of the two maxima. This is $O(Y)$.

The sorted outputs for the $`S_u`$ are the quotients $`V_i/V_j`$ for $`i<j`$. Applying the sorting bound again, now to these inputs, gives

~~~math
  \sum_{i<2^h} W_i\ll
       \sum_{i\lt j}(E_{V_i/V_j}(w)+d_{V_i/V_j})+j W_j
           \ll \sum_u E_{S_u}(n)+j W_j\ll Z+C_h .
~~~

Consequently $`H_h^*\le K(C_h+t^{0.02}\Gamma)`$ with an absolute $K\ge1$ throughout these dyadic intervals.

Choose a fixed integer $k$ with $K2^{-k/2}\le1/2$. For $h\ge k$ we have

~~~math
          C_h\le H_h^*-H_{h-k}^*+2^{-k/2}H_h^*,
      \qquad
          H_{h-k}^*\le (1-1/(2K)) H_h^*+t^{0.02}\Gamma .
~~~

Start at the last whole interval and iterate backwards in steps of $k$, stopping at the first possible whole interval in that progression. There are $\gg L$ steps since the endpoints have exponents $0.04,0.08$. From $`H_h^*\le T_1\ll\Gamma`$ initially we get $`H_h^*\ll t^\kappa\Gamma`$ at the stopping interval for an absolute $\kappa>0$. Hence $`C_h\le H_h^*`$ there and $`D_*\ll t^\kappa\Gamma`$, decreasing $\kappa$ if needed. Since almost all strides are good, some good stride has $`\mathcal L_{R_u}-\mathcal L_{B'}\ll t^\kappa X`$. This proves the cut.

## Multiplication of the preimage counts

Choose $`0<\eta<\min(\kappa/2,0.01)`$ in the theorem and take

~~~math
            b=\left\lceil 50\left(1+\frac{\ln(1/h_N)}{L}\right)
                               \right\rceil=O(t^{-\eta}).
~~~

Partition the primes of the indicated interval into $b$ disjoint lists as equal in size as possible. By the prime number theorem their sizes are $\asymp t^{-1/4}/(bL)$, within the required range for large inputs.

Choose a marked divisor $`G_0`$ of $U$ minimizing $\mathcal L$ among those divisors. At step $i\le b$ apply the cut to $`B'=G_{i-1}`$ on list $i$, with selected prime $`u_i`$. Take $`G_i`$ to be a marked divisor of $`R_{u_i}`$ minimizing $\mathcal L$ among its marked divisors. In particular it minimizes among its own marked divisors, and **each** of its roots still satisfies (5) in $`G_{i-1}`$. The total increase in the maximum through these steps is at most $O(b t^\kappa X)=o(X/L)$. Thus the upper bound $`\mathcal L_{G_i}\le\mathcal L_U+X`$ is preserved uniformly. Stop successfully at any stage including stage zero if $`d_{G_i}<X/L^2`$.

Suppose all $b$ cuts are made. Put $`U_*=\prod_i u_i`$.

Start with each of the $d=[\mathbb Q(\alpha):\mathbb Q]$ conjugates of $\alpha$ in $`G_b`$. Following (5) backwards gives at least $d t^{-0.04 b}$ paths

~~~math
             z_i^{u_i}=z_{i-1}^{v_i},\qquad
             G_i(z_i)=0,\qquad v_i\text{ in list }i,
                         \qquad 1\le i\le b.
~~~

A fixed initial-polynomial root $`z_0`$ occurs in at most $`e_*=[\mathbb Q(\alpha):\mathbb Q(\alpha^{U_*})]`$ such paths. Indeed the absolute logarithmic height of $`z_0`$ is

~~~math
             \frac{H_{B_0}}{d}\prod_{i=1}^b\frac{u_i}{v_i}>0 .
~~~

It determines $`\prod_i v_i`$, hence every $`v_i`$ by unique factorization and disjointness of the lists. Also $`z_b^{U_*}=z_0^{\prod_i v_i}`$ leaves at most $`e_*`$ possible conjugates $`z_b`$. With the two endpoints and all primes fixed, each intermediate $`z_i`$ is determined by its powers of exponents $`\prod_{j\le i} u_j`$ and $`\prod_{j>i} v_j`$, which are coprime. This verifies the path count even when $`u_i=v_i`$.

By [cyclotomic containment (1)](../2026-12-18/the-cyclotomic-field-between-a-unit-and-its-powers.md), $`e_*`$ divides $`\varphi(U_*)`$ because $`B_0`$ has exponent gcd one. The selected primes are odd and in $[t^{-1/4},2t^{-1/4})$, so $`\gcd(U_*,\varphi(U_*))=1`$. The norm $\xi$ of $\alpha$ down to $`\mathbb Q(\alpha^{U_*})`$ satisfies $`\xi^{U_*}=(\alpha^{U_*})^{e_*}`$. Take integers $i,j$ with $`i e_*+j U_*=1`$. Then $`\xi^i(\alpha^{U_*})^j`$ is a unit in that field whose $`U_*`$th power is $`\alpha^{U_*}`$. It generates the field and has the same absolute logarithmic height as $\alpha$. Its degree is $`d/e_*\le N`$, so

~~~math
                         H_{B_0}/e_*\ge h_N .
~~~

Sum absolute logarithmic heights over the roots of $`G_0`$. With multiplicities that sum is $`H_{G_0}`$, by grouping conjugate roots. Each of the distinct $`z_0`$ obtained contributes at least $`2^{-b}H_{B_0}/d`$. Consequently

~~~math
          O(t)\ge H_{G_0}\ge
                    2^{-b} t^{-0.04 b} H_{B_0}/e_*
                       \ge 2^{-b} t^{-0.04 b}h_N,
~~~

which is impossible since $`0.04 b L\ge2L+2\ln(1/h_N)`$ and $b\ln 2=o(bL)$. Thus a marked divisor $`G_i`$ with $`d_{G_i}<X/L^2`$ was found before all cuts were made.

## Returning to ordinary sums

Write $`D=G_i`$, $`d'=d_D`$. Since $`H_D\le H_U`$ and $`\mathcal L_D\le\mathcal L_U+o(X/L)`$, we have

~~~math
        f_D(n)\le n H_U+\mathcal L_U+o(X/L)
              \le f_U(n)+d_U/2+o(X/L)\le b_{B_0}(n)+O(X/L)
~~~

by (4) and $`d_U\ll X/L`$. The [projected cube bound (5)](../2026-12-21/the-binary-support-at-the-width-of-the-determinant-excess.md#an-estimate-using-the-actual-determinant) gives

~~~math
   \ln\left|\sum_{i=0}^{n-1}\{0,\alpha^i\}\right|
      \le f_D(n-d')+O(d'\ln(2n/d'))
      \le b_{B_0}(n)+O(X/L).
~~~

Indeed $d'\ln(2n/d')\le (X/L^2)\ln(2L^2/t)\ll X/L$ since $`d'<X/L^2`$ and $n=X/t$.

At $x^a$ modulo $p$ the count is no larger since $`B_0(x^a)=0`$. Sum the log bounds over the $a$ residue classes of the original positions. Multiplying each class by its starting power preserves its count, the costs sum to $`b_B(m)`$, and the scales $X$ sum to $m/q=N$. Now (3) proves (1).

The argument uses the bound on $`h_N`$ when multiplying the preimage counts. It does not establish (1) for arbitrary slowly growing $q$ or decide the fixed-multiplier matrix test.
