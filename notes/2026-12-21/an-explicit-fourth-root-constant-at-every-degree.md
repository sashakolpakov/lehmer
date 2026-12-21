# An explicit fourth root constant at every degree

Let $\alpha$ be any nontorsion algebraic unit of degree $d$ and log Mahler measure $H$. Write $`A_n`$ for minus the log of the largest atom of the sum of independent fair binary digits times $1,\alpha,\ldots,\alpha^{n-1}$. Let $`S_n`$ be its support. Put

~~~math
            R=n/d,\qquad c_* = \frac1{2\cdot12^{1/3}} .
~~~

**Theorem.** Uniformly as $R\to\infty$,

~~~math
     \boxed{\displaystyle
       \ln |S_n|\ge A_n\ge (24^{-1/4}-o(1))dR^{1/4}(\ln R)^{3/4}.}      \tag{1}
~~~

As $H\to0$, put $X=dH^{-1/3}\ln(1/H)$. If $nH/X\to a$ for a fixed $`a\ge c_*/3`$, then

~~~math
                      A_n\ge nH+(c_*-o(1))X.                          \tag{2}
~~~

For the support in particular, **every** $`N\ge(c_*/3)X/H`$ satisfies

~~~math
                \boxed{\displaystyle
                 \ln|S_N|\ge NH+(c_*-o(1))X .}                       \tag{3}
~~~

These bounds use neither a lower measure bound at smaller degrees nor restrictions on the conjugates. They give the constant from the [degree record calculation](ordinary-binary-sums-at-the-scalar-maximum-without-a-next-degree-hypothesis.md) with the generality of the [fourth root theorem](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md). Optimality of the constants for actual units is unknown.

## A volume bound allowing extra factors

For a monic integer polynomial $F$ with unit constant coefficient put $`d_F=\deg F`$, $`H_F=\ln M(F)`$ and let $`f_F(v)`$ be the log volume of its first $v$ coefficient shifts, zero at $v=0$. Write

~~~math
         E_F(v)=f_F(v)-vH_F,\qquad V_w(F)=f_F(w-d_F)
                       \quad(w\ge d_F).
~~~

All costs vanish for $F=1$. The excess is nonnegative and nondecreasing by Jensen and Parseval applied to successive orthogonal residuals.

First suppose the minimal polynomial $P$ of $\alpha$ has no form $`P_0(T^r)`$ with $r>1$. Take $h\to0$ and set

~~~math
        m=h^{-1/3},\quad L=\ln(1/h),\quad Y=m^2 L,\quad Z=d m L,
        \qquad n\asymp Z/h .
~~~

We prove that every monic integer multiple $G$ of $P$ with unit constant coefficient and $`H_G\le h`$ satisfies

~~~math
                         E_G(n)\ge(c_*-o(1)) Z.                       \tag{4}
~~~

We can assume $`E_G(n)=O(Z)`$. Put $D=\deg G$ and let $`R_2(F)`$ denote the sum of the squares of the multiplicities at the distinct complex roots of $F$. Then

~~~math
                     D\le R_2(G)\ll Z/L=d m.                         \tag{5}
~~~

Indeed $`f_G(n)=O(Z)=o(n)`$. If $D\ge n$, concavity of $`f_G`$ by successive orthogonalization and the disjoint block bound $`f_G(D)\ge(D/2)\ln2`$ give a contradiction. Otherwise monotonicity gives $D\ll Z$. The [quadratic multiplicity estimate (6)](../2026-12-18/a-quadratic-cost-for-repeated-roots-in-binary-return-lattices.md#iteration-with-several-marked-roots) at total width $n+D$ now gives (5).

We use three finite inequalities. For positive integers $u$ and $`w\ge u d_F`$ the [Toeplitz power inequality (5)](../2026-12-18/a-common-algebraic-lift-for-two-slow-power-readings-at-one-prime.md#raising-a-polynomial-and-changing-the-width) gives

~~~math
                   V_w(F^u)\le u^2(V_{\lceil w/u\rceil}(F)+d_F/2).   \tag{6}
~~~

At zero shifts this follows directly. For a prime $q$ write $`F_i`$ for the $`i`$th powered layer at $q$, placing at each nonzero $y$ the $`i`$th largest multiplicity among $x^q=y$, including zeros. These are monic integral polynomials by Galois invariance. The sums of degrees, squared multiplicities and log measures are $`d_F,R_2(F),qH_F`$ respectively. The [interleaving inequalities (7)–(8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) give

~~~math
      V_w(F_1)\le V_{qw}(F)\quad(w\ge d_{F_1}),\qquad
      \sum_i E_{F_i}(v)\le E_F(2qv)+q d_F H_F
                       \quad(v\ge d_F).                              \tag{7}
~~~

For the first inequality the proof by remainder minors only requires $`w\ge\max_i d_{F_i}=d_{F_1}`$. Alternatively, intersect the lattice of multiples of $F$ at width $qw$ with the coordinate space of the powers divisible by $q$. Its covolume cannot increase because the projected lattice on the other coordinates is integral. The intersection identifies isometrically with the multiples of $`F_1`$ at width $w$ by checking multiplicities.

Finally, adjoining $B$ to $C$ with $J=\gcd(C,B)$, $C'=\mathrm{lcm}(C,B)$, gives the [shift index inequality (3)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations)

~~~math
    \ln|\mathrm{Res}(C/J,B/J)|\le V_w(C)+V_w(B)-V_w(C')
                      \qquad(w\ge\deg C').                           \tag{8}
~~~

## Auxiliary polynomials with controlled loss

Write $`P_j`$ for the minimal polynomial of $\alpha^j$. Use odd primes $q$ with $Y/L\le q\le Y$. Put $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]$. The [prime square lemma (3)](../2026-12-18/a-degree-uniform-power-bound-on-the-largest-binary-atom.md#a-degree-drop-at-an-odd-prime) gives $`e<q`$ and $`\deg P_{q^2}=d/e`$ if $e>1$. Define

~~~math
      r_q=\begin{cases}1 & e=1,\\ q/e & e>1,\end{cases}
      \qquad U_q=\begin{cases}P_q & e=1,\\ P_{q^2}(T^q)&e>1.\end{cases}
~~~

These are squarefree of degree $`d r_q`$ and pairwise coprime since the absolute logarithmic height of each root is $qH/d$.

Use $\eta=L^{-1/10}$. For $e=1$ take $`B_q=G_1`$, $`K_q=qh`$, and put $`J_q(v)=E_G(qv)`$. For $e>1$ take any $\max(2,\lceil\eta e\rceil)\le i\le e$. Use $`G_i`$ at $q$, then its first powered layer $`A=(G_i)_1`$ again at $q$. Put

~~~math
      B_q=A(T^q),\qquad K_q=qH_{G_i},\qquad J_q(v)=qE_{G_i}(v+q).
~~~

In each case $`U_q\mid B_q`$. In the second case this holds because all the first $e$ layers contain $`P_q`$. Write $`v_q=\deg B_q`$. In both cases

~~~math
  v_q\le r_qD/\eta,\qquad R_2(B_q)\le r_q R_2(G)/\eta,
  \qquad K_q\le r_q qh/\eta,\qquad
  V_w(B_q)\le w K_q+J_q(w)\quad(w\ge v_q).                            \tag{9}
~~~

The first three estimates follow by nesting of the layers. For the last one use (7) directly when $e=1$. Otherwise split the width $w$ into $q$ residue classes of lengths $`w_j\ge\deg A`$ with sum $w$. In these orthogonal classes the log volumes are $`V_{w_j}(A)\le V_{qw_j}(G_i)\le qw_j H_{G_i}+E_{G_i}(w+q)`$. Thus (9) holds even when the second powering has further coincidences.

Now start a chain with $G^\ell$ and adjoin powers $`B_q^u`$ by taking least common multiples. In a single application of (8) take $`B=B_q^u`$, $G^\ell\mid C$ and put $g=\deg(B/J)$. We claim

~~~math
 \ln|\mathrm{Res}(C/J,B/J)|\ge
      (1-\eta)\ell\ln q\left(g-\frac{u^3 R_2(B_q)}{\eta^2\ell^2}\right).
                                                                         \tag{10}
~~~

Retain in $`G_0\mid G`$ one copy of each irreducible factor at whose roots $x$ the multiplicity in $J$ is at most $\eta\ell$ times that in $G$. Then $C/J$ contains $`G_0^{\lceil(1-\eta)\ell\rceil}`$, since its multiplicity there is at least $(1-\eta)\ell$ times that in $G$.

For $e=1$, every root $y$ of $B/J$ has some $x^q=y$ attaining its multiplicity $a$ in $`B_q`$ as multiplicity at $x$ in $G$. If such an $x$ survives, the minimal polynomial of $y$ modulo $q$ divides that of $x$ by Frobenius, so the resultant with $`G_0`$ is divisible by $q$ to the degree of that minimal polynomial. Otherwise $`u\,\mathrm{mult}_{B_q}(x)>\eta\ell a`$. The unpaid multiplicity at $y$ is at most $`ua\le u^3\mathrm{mult}_{B_q}(x)^2/(\eta\ell)^2`$, using $a\ge1$. Distinct $y$ use distinct $x$.

For $e>1$, a root $y$ of $B/J$ arises from some $w$ with $w^q=y^q$ and multiplicity $`a=\mathrm{mult}_{G_i}(w)=\mathrm{mult}_{B_q}(y)`$. There are at least two distinct roots $x$ of $G$ with $x^q=w$ and multiplicity at least $a$. If two survive, one of them has minimal polynomial modulo $q$ divisible by that of $y$. Indeed let $K=\mathbb Q(w)$. If either has degree $q$ over $K$, use it since $`y\in K(\zeta_q)`$. Otherwise $w$ has a $`q`$th root in $K$ by the relative norm of one root and Bézout. At least one surviving root differs from this root in $K$ and thus generates $`K(\zeta_q)`$ over $K$. In both cases the chosen $x$ has degree at least the degree of $y$. Since $x^{q^2}=y^q$, the two reduced minimal polynomials are powers of the reduced minimal polynomial of $y^q$, with exponents the respective degrees divided by $[\mathbb Q(y^q):\mathbb Q]$. This follows by applying Frobenius to the two lists of conjugates, with repetitions retained.

For any $w$ with fewer than two surviving roots, one removed $x$ gives $`u\,\mathrm{mult}_{B_q}(x)>\eta\ell a`$. This multiplicity in $`B_q`$ has the same value $b(w)$ at all $q$ roots of $T^q-w$. Such a $w$ can account for at most $qua\le q u^3 b(w)^2/(\eta\ell)^2$ unpaid degree, counting multiplicities. Summing this costs at most $`u^3 R_2(B_q)/(\eta\ell)^2`$. In each case the resultant divisibility applies to every copy of the corresponding irreducible factor of $B/J$ by taking the norm at its root. All other factors have nonzero integral resultant. This proves (10).

## Choosing the multiplicities

Put $`c=12^{-1/3}=2c_*`$, $a=2/(3c)$, $`z=2\sqrt{c/3}<1`$, $\mu=z/3$ and

~~~math
        f(x)=\frac2z(1-x/z)_+\quad(x\ge0),\qquad
        B=L^4,\quad \ell=\lfloor aBm\rfloor,\quad
        b_q=\tfrac23 B f(q/Y),\quad w_0=\lceil B d m^2 L^2\rceil .
~~~

The aim is to give the marked polynomial $`U_q`$ an effective degree near $`b_qd`$. The factor $`r_q`$ in its degree may be larger than $`b_q`$, so we use a random integer multiplicity to select a deterministic list.

We claim there are choices of layers as above and nonnegative integers $`u_q=O(B)`$ such that

~~~math
 \begin{aligned}
  \sum_q u_q r_q&=(1+o(1))B m^2,\qquad
  \sum_q u_q K_q\le(\mu+o(1))B m L,
  \\ \sum_q u_q^2(J_q(w_0)+v_q)&\le
      B^2m^2\left(\frac{8}{9z} E_G(n)+o(Z)\right).
 \end{aligned}                                                       \tag{11}
~~~

The prime number theorem, using $\ln Y\sim2L/3$, gives

~~~math
    \sum b_q\sim Bm^2,\qquad
    \sum b_q q h\sim \mu B m L,\qquad
    \sum b_q^2\sim \frac{8}{9z} B^2 m^2 .
~~~

Indeed the integrals of $f,xf,f^2$ are $1,z/3,4/(3z)$. The omitted initial interval $[0,Y/L)$ is negligible.

Independently for each $q$, round $`b_q/r_q`$ to one of the two adjacent integers with that mean. Thus $`\mathbb E u_q^2\le b_q^2/r_q^2+b_q/r_q`$. For $`2\le e<1/\eta`$ fix $i=e$. For larger $e$ independently choose $i$ uniformly from the permitted interval. In all cases $`\mathbb E K_q\le(1+O(\eta))r_q qh`$ since $`\sum_i H_{G_i}=qH_G`$ and $`eH_{G_e}\le qH_G`$. Each $`u_qr_q`$ is bounded by $O(B+Y)$ and each $`u_q K_q`$ by $O((B+Y)Yh/\eta)$. These are little-oh of $Bm^2$ and $BmL$, respectively. The variance of each sum is bounded by the maximum summand bound times the expected sum. Thus the first line of (11) holds with probability tending to one, with suitable errors tending to zero.

The [width estimate (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives uniformly

~~~math
             E_G(2q(w_0+q))\le E_G(n)+o(Z),
~~~

since $`2q(w_0+q)\ll n L^6`$, $D=O(Z/L)$ and $\ln(n/D)\gg L$. By (7),

~~~math
 \sum_i E_{G_i}(w_0+q)\le E_G(n)+o(Z),
~~~

using $D qh=o(Z)$. For $e\ge1/\eta$ this gives $`\mathbb E J_q(w_0)\le(1+O(\eta))r_q(E_G(n)+o(Z))`$, also true for $e=1$ directly. For $`2\le e<1/\eta`$ the upper bound is $`e r_q(E_G(n)+o(Z))`$. In this latter range $`e/r_q=e^2/q=o(1)`$ and $e/B=o(1)$. Consequently the expected sum of $`u_q^2J_q(w_0)`$ is at most the right side in (11), by the second moment bound on the rounding. Also

~~~math
         \sum_q\mathbb E(u_q^2 v_q)
          \ll (D/\eta)\sum_q (b_q^2+b_q)=o(B^2m^2 Z).
~~~

Condition on the first line of (11). Nonnegativity and the probability estimate increase these expectation bounds by a factor at most $1+o(1)$. Some choice realizes the last inequality, proving (11).

## The degree of the final polynomial

For that choice start with $G^\ell$ and use each $`B_q^{u_q}`$ with $`u_q>0`$ once, in any order, in (8). Let $w$ be the degree of the final least common multiple. The increases $`g_q`$ sum to $w-\ell D$. Since it contains all the $`U_q^{u_q}`$ and these have disjoint roots,

~~~math
              w-\ell D\ge d\sum_q u_q r_q-O(BD)
                              \ge(1-o(1))B d m^2.                    \tag{12}
~~~

Indeed the portion of their degree already present in $G^\ell$ is at most $`D\max_q u_q`$ since the $`U_q`$ are squarefree. The total exceptional degree from (10) is at most

~~~math
     \frac{R_2(G)}{\eta^3\ell^2}\sum_q u_q^3 r_q
          \ll \frac{B R_2(G)}{\eta^3}=o(Bdm^2)
~~~

by (5), (9) and (11). Summing (8) at this single total width $w$, using (10) and $\ln q\sim 2L/3$ uniformly, gives

~~~math
  (2/3-o(1))\ell L(w-\ell D)\le
                      V_w(G^\ell)+\sum_q V_w(B_q^{u_q}).              \tag{13}
~~~

Terms with $`u_q=0`$ are omitted. By (6) and (9), the sum on the right is at most

~~~math
        w\sum_q u_q K_q
           +\sum_q u_q^2\big(J_q(w)+v_q/2+K_q\big).                  \tag{14}
~~~

The extra $`K_q`$ pays for rounding $`w/u_q`$ up. Its weighted sum is $O(B^2 m L)=o(B^2 m^2 Z)$ by (11).

First $`w\le\ell D+\sum_q u_q v_q\ll B m^2D/\eta=o(n)`$ by (5). For $e=1$ the width estimate gives $`J_q(w)\ll E_G(n)+D`$ since $qw\le Yn$. For $e>1$, it gives

~~~math
      J_q(w)\ll J_q(w_0)+q d_{G_i}
                        \le J_q(w_0)+r_qD/\eta .
~~~

Indeed $`\ln(w_0/D)\gg L`$, $`\ln((n+q)/w_0)=O(L)`$, and $`d_{G_i}\le D/i`$. This error summed with weights $`u_q^2`$ is $O(B^2m^2D/\eta)=o(B^2m^2 Z)$. For $e=1$ we have $`\sum u_q^2=O(B^2m^2)`$ by (11). Finally (6) gives $`V_w(G^\ell)\le w\ell h+O(\ell^2 Z)`$. Inserting these estimates in (13)–(14) and using $`\mu=a/6<2a/3`$ yields

~~~math
                 w\ll \ell D+B m Z/L\ll B d m^2 .
~~~

Thus $`w\le w_0`$, and we can apply (11) directly to (14).

## The gain from disjoint windows at the first polynomial

Put $v=\lceil w/\ell\rceil$, so $D\le v\ll d m$. Take $k=\lfloor n/(v L^2)\rfloor$. We have $\ln k\ge(1-o(1))L$. The power basis remainder matrix modulo $G$ on $kv$ columns splits into $k$ blocks of length $v$. Each block is obtained from the first by a unimodular matrix, since $G$ has unit ends. The determinant inequality for the sum of their row Gram matrices and [complementary minors (4)](../2026-12-18/a-quadratic-cost-for-repeated-roots-in-binary-return-lattices.md#the-parity-inequality) give

~~~math
      V_v(G)+(D/2)\ln k\le V_{kv}(G)
                     \le E_G(n)+kvh\le E_G(n)+o(Z).
~~~

Thus (6) gives $`V_w(G^\ell)\le\ell^2(E_G(n)-DL/2+o(Z))`$. This saves enough to pay for the initial degree even when $D$ is comparable to $dm$.

Use this in (13), with (11), (12) and (14). After moving the term $`w\sum_q u_qK_q`$ to the left and writing $w=(w-\ell D)+\ell D$ we get

~~~math
 \begin{aligned}
  (2a/3-\mu-o(1))B^2 m^2 Z
    &\le B^2m^2\big((a^2+8/(9z))E_G(n)+o(Z)\big)
     \\&\quad +\ell D\big((\mu+o(1))BmL-\ell L/2\big).
 \end{aligned}
~~~

The last term is nonpositive since $\mu=a/6$. The quotient $(2a/3-\mu)/(a^2+8/(9z))$ is $`c_*`$, proving (4).

In fact $(a/2-\mu)a/(a^2+8/(9z))=2/9$, so the proof gives

~~~math
                E_G(n)\ge c_* Z+(2/9) D L-o(Z).                      \tag{15}
~~~

This holds whenever $`E_G(n)=O(Z)`$ under the hypotheses of (4), with the ratio bounds fixed. It includes every multiplicity and cyclotomic factor in $D$.

## Optimizing the actual binary cost

Return to the notation of the theorem, including its parameter $a$ in (2). Still exclude pure substitutions. Write

~~~math
      t_0=(\ln R/R)^{3/4},\qquad X_0=nt_0=d R^{1/4}(\ln R)^{3/4}.
~~~

To prove (1) we can assume $`A_n=O(X_0)`$. The same assumption suffices for (2), since in its range $`X\asymp nH\asymp X_0`$. The ordinary negative log collision probability lies between $`A_n`$ and $`2A_n`$, by comparing the sum of squared atom masses with the peak and its square. Use the [ordinary comparison (1) and peak bound (9)](a-quadratic-bound-for-the-cost-of-binary-collisions-at-every-order.md#the-ordinary-cost-and-the-cost-of-higher-derivatives) with defining polynomial $P$. They supply a monic unit polynomial $G$ divisible by $P$ with $`D=\deg G<n`$ and

~~~math
        H\le H_G\ll t_0,\quad D=o(X_0),\quad
        A_n\ge nH_G+E_G(n)-o(X_0).
~~~

Indeed the comparison gives $`E_G(n-D)=O(X_0)`$, $`D\ln(1/t_0)\ll X_0`$, and the errors there are $`o(X_0)`$. Concavity of $`E_G`$ and $D=o(n)$ allow changing $n-D$ to $n$.

Put $`x=H_G/t_0`$. Pass to a subsequence where $x$ converges. If the limit were zero, use (4) with $`h=\epsilon t_0`$ for any fixed $\epsilon>0$. Its width condition holds since

~~~math
          d (\epsilon t_0)^{-1/3}\ln(1/(\epsilon t_0))
                   \sim (3/4)\epsilon^{-1/3}X_0 .
~~~

This contradicts the bounded ratio $`E_G(n)/X_0`$ by taking $\epsilon$ small. Thus $x$ stays bounded away from zero. Applying (4) with $`h=H_G`$ now gives

~~~math
            A_n/X_0\ge x+\tfrac34 c_* x^{-1/3}-o(1).
~~~

The minimum occurs at $`x=(c_*/4)^{3/4}`$ and equals $24^{-1/4}$. This proves (1). For (2), instead write $`y=H_G/H\ge1`$, bounded in that range. We have

~~~math
                 (A_n-nH)/X\ge a(y-1)+c_* y^{-1/3}-o(1).
~~~

The right side without the error is increasing for $y\ge1$ when $`a\ge c_*/3`$, proving (2).

If $`P(T)=P_0(T^r)`$ with $r$ maximal, use $\beta=\alpha^r$ of degree $d/r$ and log measure $H$. The powers $1,\alpha,\ldots,\alpha^{r-1}$ are independent over $\mathbb Q(\beta)$ by degree. Hence the binary reading determines the readings on all $r$ independent residue classes. Each class has at least $\lfloor n/r\rfloor$ positions, and adding an independent bit cannot increase the peak. Apply the bounds there to $\beta$ and add. The width ratio is $R+O(1)$, the parameter $X$ is divided by $r$ and the total rounding loss in the linear term of (2) is at most $rH=o(X)$.

Finally take $`n=\lceil(c_*/3) X/H\rceil`$. By the [preservation inequality (2)](../2026-12-19/an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md#preserving-the-earlier-support), at every $N\ge n$,

~~~math
                  \ln|S_N|\ge (N-n)H+\ln|S_n|-d\ln64 .
~~~

Use $`\ln|S_n|\ge A_n`$ and $d=o(X)$ to obtain (3).
