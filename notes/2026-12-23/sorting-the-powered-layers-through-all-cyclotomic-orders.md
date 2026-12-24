# Sorting the powered layers through all cyclotomic orders

We give a construction for a nontorsion polynomial $F$ and an odd prime $q$. A single output controls the substitutions needed at every prescribed $q$-adic depth. It also gives the full Frobenius contribution against $F$ if the two root sets are disjoint. Both statements allow arbitrary degree drops, including arbitrarily many successive full substitutions.

We then prove a mixed estimate for the [two prime intervals in the doubling argument](a-logarithmic-factor-between-power-loss-and-doubling.md#averaging-with-repeated-and-distinct-factors). For this estimate we restrict the **number** of distinct $q$-adic valuations of the cyclotomic orders. Their values can be arbitrarily large.

## One polynomial for a prime

All polynomials are monic with nonzero constant term. Write $`d_B`$ for degree, $`H_B=\ln M(B)`$ for log Mahler measure and $B^{[k]}$ for the polynomial on the $`k`$th powers of all roots, with repetitions. Let $`t_W(B)`$ be the log Euclidean volume of the first $`W-d_B`$ coefficient shifts, in the Hermitian metric for complex coefficients. Thus

~~~math
                   t_W(B)=(W-d_B) H_B+E_B(W-d_B)
~~~

with $`E_B`$ the shift excess. Both summands are nonnegative for polynomials with unit leading coefficient by Jensen and Parseval.

Let $F$ be integral with constant term $\pm1$ and only nontorsion roots. Put $`f=d_F`$. For any nonnegative integer $A$, the construction below gives $R$ with coefficients integral over $\mathbb Z$ in a cyclotomic field. We write $\langle\cdot\rangle$ for the uniform average over its embeddings, or over a larger cyclotomic field. Write $R^\sigma$ for the embedded polynomial. We have

~~~math
 \begin{aligned}
      d_R&\le f,\qquad H_{R^\sigma}\le q H_F,\qquad
          \langle t_W(R^\sigma)\rangle\le t_{qW}(F)\quad(W>f),
      \\ F^{[k]}&\mid (R^\sigma)^{[k]}(T^q)
                      \qquad(k=q^j,\ 0\le j\le A).
 \end{aligned} \tag{1}
~~~

Every root of $R^\sigma$ is the $`q`$th power of a root of $F$ times a root of unity of $q$-power order. In particular the absolute logarithmic height of that root is multiplied by $q$.

### Iterating the sorting operation

Start with the $q$ [powered layers](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) $`L_i^0`$, numbered $`0\le i\lt q`$. At a point $y$ their multiplicities are the multiplicities in $F$ at all $q$ preimages of $y$, sorted in decreasing order, including zeros. Their product is $F^{[q]}$. The interleaving inequality (7) there gives

~~~math
                         \sum_i t_W(L_i^0)\le t_{qW}(F).
~~~

Run stages $j=1,\ldots,A$. At stage $j$ multiply the roots in column $i$ by $`\zeta_{q^j}^{\,i}`$, for a fixed primitive $`q^j`$th root of unity. Sort the resulting list by decreasing multiplicity separately at every point to obtain $`L_i^j`$. Equivalently apply a fixed sorting network with each comparison replaced by monic lcm and gcd. These operations preserve algebraic integrality and the coefficient field containing the inputs. The sum of the degrees stays $f$ and the sum of the log measures stays $`q H_F`$ at every embedding.

The [comparison of volumes (3)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations) applies at each comparison since the lcm has degree at most $f$. The extra log resultant of the coprime quotients has nonnegative average over the embeddings by the integral norm. Rotations preserve the volumes. Thus the sum of the averaged costs never increases. Take $`R=L_0^A`$. This proves the first line of (1), with no loss depending on $A$.

Column zero is never rotated and only gains multiplicities. The divisibility at $k=1$ follows from its initial multiplicities. For $j\ge1$, set $k=q^j$. For any $y$ look at the points $w$ with $w^{k/q}=y$. The total of their multiplicities over all columns just before stage $j$ equals $`\mathop{\mathrm{mult}}_{F^{[k]}}(y)`$ because earlier rotations preserve these powers. At stage $j$ the $q$ columns move these points into disjoint sets according to the value of $`(\zeta_{q^j}^{\,i}w)^{k/q}`$. All moved points have $`k`$th power $y^q$. The new first column therefore contains at least that total multiplicity over the fiber of $y^q$. This argument works at each embedding and proves the second line of (1).

## The resultant with all multiplicities

For the following conclusion enlarge $A$ if necessary. For each monic irreducible factor $B$ of $F$ write

~~~math
          B(T)=P(T^{q^a}),\qquad P\notin\mathbb Z[T^q].
~~~

Use $A\ge a+1$ for all these factors. Suppose $F,R$ are coprime. Then

~~~math
         \boxed{\displaystyle
            \left\langle\ln|\mathop{\mathrm{Res}}(F,R^\sigma)|\right\rangle
                              \ge f\ln q .}                         \tag{2}
~~~

This is an average of logarithms. At an individual embedding the output can have nonrational coefficients.

### A single irreducible factor

The construction is monotone for divisibility. Increasing input multiplicities can only increase each order statistic, and the rotations use the same choices. Apply the construction first to $B$ alone. The polynomial $P$ is irreducible. For a root $\theta$ of $P$, let $Q$ be the minimal polynomial of $\theta^q$ and $e=\deg P/\deg Q$. By the [prime square lemma (3)](../2026-12-18/a-degree-uniform-power-bound-on-the-largest-binary-atom.md#a-degree-drop-at-an-odd-prime),

~~~math
          e\lt q,\qquad e>1\quad\Longrightarrow\quad
                      \mathbb Q(\theta^{q^2})=\mathbb Q(\theta^q).
~~~

The proof at that prime only needs $P\notin\mathbb Z[T^q]$.

For $a=0$ the initial layers are $e$ copies of $Q$ followed by constants. For $a>0$ the initial layers are $q$ copies of $P(T^{q^{a-1}})$. They are unchanged through stage $a-1$. At stage $a$ the $q$ rotations of the roots of $P$ in the variable $T^{q^{a-1}}$ cover every $`q`$th root of every root of $Q$ exactly $e$ times. Thus after this stage there are $e$ copies of $Q(T^{q^a})$ followed by constants, agreeing with the description for $a=0$.

At stage $a+1$ these $e$ copies separate. In fact in the variable $T^{q^a}$ their roots are the roots of $Q$ multiplied by $e$ distinct $`q`$th roots of unity. When $e>1$ they are disjoint by the degree preservation in the prime square lemma. All the roots now occur in column zero, and later stages leave it unchanged. The output for $B$ is $D(T^{q^a})$, with $D$ of degree $\deg P$ and roots of the form $`y=\xi\theta_i^q`$ with $\xi^q=1$ and $`\theta_i`$ conjugate to $\theta$.

### The modular divisibility

For each such $y$ its field has degree at most $\deg P$. For $e=1$ this follows immediately. Otherwise, with $`E=\mathbb Q(\theta_i^q)`$, the $`e`$th power of $`\theta_i^q`$ is a $`q`$th power in $E$ by the relative norm. Since $`e\lt q`$, Bézout gives a $`q`$th root of $`\theta_i^q`$ in $E$. It differs from $`\theta_i`$, so $`\mathbb Q(\theta_i)`$ contains all $`q`$th roots of unity and contains $y$.

Let $`P_y`$ denote the minimal polynomial of $y$. Raising the roots of a monic integral polynomial to the $`q`$th power preserves its reduction modulo $q$. As $`y^q=\theta_i^{q^2}`$, both $`P_y`$ and $P$ therefore reduce to powers of the same reduction of the minimal polynomial of $`\theta_i^{q^2}`$. The exponents are proportional to the respective degrees. It follows that $`P_y\bmod q`$ divides $P\bmod q$. Their resultant is nonzero by the coprimality hypothesis and divisible by $`q^{\deg P_y}`$, by multiplication by $P$ on the free module $`\mathbb Z[T]/(P_y)`$.

Averaging $`\ln|P(y)|`$ over all embeddings of a splitting field therefore gives at least $\ln q$. Summing this over the roots of $D$ gives an averaged log resultant at least $(\deg P)\ln q$. The substitution $T\mapsto T^{q^a}$ in both polynomials multiplies the log resultant by $q^a$. This proves the gain $(\deg B)\ln q$ for $B$ against its own output.

For the full list, that output divides $R$ by monotonicity, and the complementary resultant against $B$ has nonnegative log average. Factor the resultant in its first argument over all factors of $F$ with repetitions. This proves (2) even if the separate outputs have common roots.

## A mixed estimate with a bound on the number of levels

Here are the exact hypotheses for the application. Let $s\downarrow0$, $L=\ln(1/s)$, $X\to\infty$, $g\asymp X/s$. Let $C$ be a product of cyclotomic polynomials with $`a=d_C`$. Suppose

~~~math
   f+a\ll X/L,\qquad H_F\ll s,\qquad E_{FC}(g)\ll X.
~~~

All constants may depend on the fixed constants in these hypotheses. Put $v=g-\lfloor gs^{1/3}/L\rfloor$. At this width let $\nu$ be the optimizing density for $F$ and put $`Z=\mathcal L_F(v)`$, $`Y=E_C(g)`$. We use the [circle notation and formulas (6)](a-logarithmic-factor-between-power-loss-and-doubling.md#averaging-with-repeated-and-distinct-factors). Specifically, $`\mu_B`$ sums the Poisson probabilities for the roots folded into the closed disk. The pairing $\mathcal B$ has kernel $`V(x)=-\ln|2\sin\pi x|`$ and $`\|u\|^2=\mathcal B(u,u)`$. For width $w$ large compared to the degree, the optimizer $\gamma$ has mass $`d_B`$, cap $`w+d_B`$, and

~~~math
 \begin{aligned}
   E_B(w)&\le \mathcal L_B(w)
       =\mathcal B(\mu_B,\gamma)-\tfrac12\|\gamma\|^2
       =w\delta_B+\tfrac12\|\gamma\|^2\le E_B(w)+d_B/2,
   \\ V*(\mu_B-\gamma)&=h_B-\delta_B,\qquad h_B\ge0,\qquad \int h_B=\delta_B .
 \end{aligned}                                                       \tag{3}
~~~

This [analytic estimate](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#an-energy-gain-from-the-saturated-intervals) uses a complex monic polynomial and the Hermitian coefficient metric. The roots can include boundary points by the [limiting argument](../2026-12-18/removing-the-largest-spacing-ranks-by-rotating-the-capped-density.md#resultants-after-imposing-the-density-bound). We use integral widths. For any nonnegative density $\psi$ of mass $m$,

~~~math
       -m\delta_B\le\mathcal B(\mu_B-\gamma,\psi)
                               \le\|\psi\|_\infty\delta_B .            \tag{4}
~~~

The lower bound also applies to a positive measure using the everywhere potential inequality. If $B,D$ have no common root, folding gives

~~~math
      \mathcal B(\mu_B,\mu_D)
           \le d_B H_D+d_D H_B-\ln|\mathop{\mathrm{Res}}(B,D)|.
~~~

Over different fields take one common Galois extension and average. For monic polynomials with algebraic integer coefficients the last negative term then has nonpositive average.

For an irreducible factor of $F$, its weight is its log measure divided by its degree. Suppose there are $\gg s^{-1/3}$ primes $q$ in $[Q,2Q]$, $Q=Ls^{-1/3}$, with the following properties.

* For distinct selected primes $q,r$ and all weights $`w_i,w_j`$ of $F$, one has $`qw_i\ne rw_j`$.
* For each selected $q$ the orders $l$ for which $`\Phi_l\mid C`$ have at most $M=\lceil s^{-1/8}\rceil$ distinct valuations $`v_q(l)`$.

Then

~~~math
 \begin{aligned}
      Z+Y&\ll X,
      \\ \mathcal B(\nu,\mu_C)
          &\ge -O\left(\sqrt{Y(Xs^{1/3}+f)}+Xs^{1/3}\right)-o(Y).
 \end{aligned}                                                       \tag{5}
~~~

The only height separation used in (5) concerns distinct primes. The proof needs no degree assumption at any power. For $C=1$ the claim is immediate, so assume $a>0$. We have $Y\gg aL$ by disjoint consecutive power bases, as in [the degree estimate preceding (5)](a-logarithmic-factor-between-power-loss-and-doubling.md#separating-the-nontorsion-factors).

### Completing the cyclotomic factors

Fix one selected prime and write $`C=\prod_l\Phi_l^{c_l}`$. Define

~~~math
        C^{(i)}=\prod_l\Phi_l^{c_{q^i l}},\qquad
        D_j=\prod_{q\nmid l}\Phi_l^{c_{q^j l}},\qquad k_j=q^j,\qquad
        B_j(T)=D_j(T^{k_j}).
~~~

The nonconstant $`B_j`$ are exactly the occupied levels. We have

~~~math
        C^+=\prod_j B_j=C\,C^-,\qquad C^-=\prod_{i\ge1}C^{(i)},
        \qquad d_{C^-}\ll a/q,\qquad d_{C^+}\le2a .
~~~

Indeed a root of order $q^i l$ with $q\nmid l$ receives multiplicity $`\sum_{j\ge i}c_{q^j l}`$. At each step the degree of $C^{(i)}$ decreases by at least a factor $q-1$. Furthermore,

~~~math
             \mathcal L_{C^-}(g)\ll Y/q,\qquad
             \mathcal L_{C^+}(g)\ll Y .                               \tag{6}
~~~

To see this, the [powered layer estimate (11)](binary-min-entropy-modulo-small-ideals-and-the-frobenius-congruences.md#orders-divisible-by-the-averaging-prime) gives $`(q-2)E_{C^{(i+1)}}(g)\le E_{C^{(i)}}(2qg)`$. The [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) and (3) bound the latter by $`O(\mathcal L_{C^{(i)}}(g))`$, uniformly since $\ln(g/a)\gg L$ and $\ln q=O(L)$. For a product of factors of total degree at most $2a$, its cost at $g$ is at most a constant times the square of the sum of the square roots of the factor costs. Indeed test the sum of the root measures against the optimizer of the product and use (4) on each factor and Fourier Cauchy–Schwarz. The geometric series proves (6).

### A width for every occupied level

Take $b=\lfloor gs^{1/3}/M\rfloor$. For an occupied level write $`k=k_j`$, $`a_j=k d_{D_j}`$ and let $`\gamma_j`$ optimize $`D_j`$ at width $\lfloor b/k\rfloor$. This width is large compared to $`d_{D_j}`$ since $`a_j\le2a=o(b)`$. Put

~~~math
        Z_j=k\mathcal L_{D_j}(\lfloor b/k\rfloor),
        \qquad \psi_j(x)=k\gamma_j(kx).
~~~

Then $`\psi_j`$ has mass $`a_j`$ and cap at most $`b+a_j`$. By the sine product identity, $`V*\mu_{B_j}(x)=(V*\mu_{D_j})(kx)`$ and $`V*\psi_j(x)=(V*\gamma_j)(kx)`$. Hence the trial $`\psi_j`$ for $`B_j`$ has objective $`Z_j`$, squared norm at most $`2Z_j`$ and potential error $`\delta_j=\delta_{D_j}\ll Z_j/b`$.

We claim $`Z_j\ll Y`$ uniformly, even if $k$ is larger than every fixed power of $1/s$. Let $i$ attain the maximum $`Z_*`$ of the $`Z_j`$. Test $C^+$ at width $g$ with $`\psi_i`$ plus the constant needed to complete its mass. The cap fits and constants have zero potential. For $`j\lt i`$ the mixed term is

~~~math
 \mathcal B(\psi_i,\mu_{B_j})
   =k_j\mathcal B(\gamma_i,\mu_{D_j})
   \ge -O\left(q^{-(i-j)/2} Z_*+a_i Z_*/b\right).
~~~

Here multiplication by $q$ permutes the roots of $`D_j`$, and we used (4). For $j>i$ write $u=q^{j-i}$ and let $`T_u`$ denote pushforward by multiplication by $u$ on the circle. Then

~~~math
           \mathcal B(\psi_i,\mu_{B_j})
                       =k_i\mathcal B(T_u\gamma_i,\mu_{D_j}).
~~~

The pushforward has the original mass and cap. Also $`V*(\mu_{D_i}-T_u\gamma_i)\ge-u\delta_i`$ by summing the potential bound over the preimages. Testing (3) at the original width therefore gives

~~~math
       \|T_u\gamma_i\|^2\le 2Z_i/k_i+2u d_{D_i}\delta_i .
~~~

By (4) the mixed term is now at least $`-O((u^{-1/2}+\sqrt{a_i/b}+a_i/b)Z_*)`$. Summing all these lower bounds costs $`o(Z_*)`$ since $M\sqrt{a/b}\ll M^{3/2}s^{1/3}/\sqrt L=o(1)$. The trial and (6) prove the claim.

### Transferring a level through the sorted output

For the chosen prime take the output $R$ in (1) with $A$ at least all occupied levels. Let $w=\lfloor X\rfloor$ and let $\tau$ optimize $R^\sigma$ at width $w$. We suppress $\sigma$ on $R$ in the intermediate formulas. In particular $f=o(w)$. At the common column width $W=\lfloor v/q\rfloor$ we have $W\gg X/(s q)$, so $W\ge w+f$ eventually. By (1),

~~~math
   \left\langle \mathcal L_R(w)\right\rangle
         \le t_{qW}(F)+f/2\ll Z+X,\qquad
   \langle\delta_R\rangle\ll 1+Z/X .                                \tag{7}
~~~

Indeed $`E_R(w)\le t_W(R)`$ by monotonicity, and $qW\le v$. This uses no comparison of widths for a polynomial over a number field.

For each $`k=k_j`$ define the monic quotient $`V_j(T)=R^{[k]}(T^q)/F^{[k]}(T)`$ from (1). Its degree is at most $qf$, its log measure at most $`kqH_F`$, and its roots are nontorsion. Using (4) and averaging the resultant bound against $`D_j`$ gives

~~~math
   \langle\mathcal B(\mu_{V_j},\gamma_j)\rangle
                 \le a_j q H_F+q f\delta_j .
~~~

On the other hand,

~~~math
 \begin{aligned}
   \mathcal B(\mu_F,\psi_j)
       &=\mathcal B(\mu_{F^{[k]}},\gamma_j)
       \\ &=\mathcal B(\mu_R,k(T_q\gamma_j)(k\,\cdot))
                            -\mathcal B(\mu_{V_j},\gamma_j).
 \end{aligned}
~~~

The potential error for $`k(T_q\gamma_j)(k\,\cdot)`$ against $`\mu_{B_j}`$ has nonnegative part before centering of integral $`q\delta_j`$, since $`T_q\mu_{D_j}=\mu_{D_j}`$. Apply (4) first to $R$ and then this last potential comparison to get

~~~math
 \mathcal B(\mu_R,k(T_q\gamma_j)(k\,\cdot))
       \ge \mathcal B(\tau,\mu_{B_j})-a_j\delta_R-(w+f)q\delta_j .
~~~

The left side of the preceding identity with $F$ is bounded above by

~~~math
 \mathcal B(\mu_F,\psi_j)
      \le \mathcal B(\nu,\mu_{B_j})+(b+a_j)\delta_F+f\delta_j
~~~

by (4). Summing over $j$ and averaging over embeddings, using $`\delta_F\le Z/v`$ and (7), therefore gives

~~~math
 \mathcal B(\nu,\mu_{C^+})
     \ge \langle\mathcal B(\tau,\mu_{C^+})\rangle
          -O\left(Mb Z/v+a(1+Z/X+qs)+q X M Y/b\right).              \tag{8}
~~~

In passing back to $C$, the correction on the left costs at most $`d_{C^-}(H_F+\delta_F)`$ by the coprime resultant bound. On the right it costs $O(\sqrt{(Z+X)Y/q}+fY/(gq))$ by (4), (6), (7) and Cauchy–Schwarz. We have $Mb/v\ll s^{1/3}$ and

~~~math
                      q X M/b\ll L M^2s^{1/3}=o(1).
~~~

### Averaging the outputs

Take $\bar\tau$ to be the average of $\tau$ over both embeddings and selected primes. For two distinct primes the transformed polynomials have disjoint roots at every embedding by the weight hypothesis. By (4) and the norm of the resultant, the average of their optimizer pairing is at most $O(f(Qs+1+Z/X))$. Here one can average independently over the two sets of embeddings. Indeed the product of all those cross resultants is a nonzero rational integer by Galois invariance. For equal primes bound the squared norm of the embedding average by the average squared norm in (7). Thus

~~~math
          \|\bar\tau\|^2\ll s^{1/3}(Z+X)+f(1+Z/X).
~~~

Pair $\bar\tau$ with $`\mu_C`$ using (4) at $g$ and the bound $`\mathcal L_C(g)\ll Y`$. From (8) and the correction estimates,

~~~math
 \mathcal B(\nu,\mu_C)\ge
  -O\left(
        \sqrt{Y(s^{1/3}(Z+X)+f(1+Z/X))}
        +s^{1/3} Z + a(1+Z/X)+fY/g
     \right)-o(Y).                                                  \tag{9}
~~~

The cost here is $o(X+Z+Y)$ because $a+f\ll X/L$. Test $FC$ at $g$ with $\nu$ plus the optimizer of $C$ at $g-v$. As in the [two-energy comparison (10)](a-logarithmic-factor-between-power-loss-and-doubling.md#controlling-the-two-energies-together), the objective is at least $`Z+cY+\mathcal B(\nu,\mu_C)-a\delta_F`$ for some absolute $c>0$. The upper bound on $`E_{FC}(g)`$ gives $Z+Y\ll X$. Substitution into (9) proves (5).

## The resulting degree comparison

In addition to the hypotheses of (5), suppose there are $\gg s^{-2/3}$ primes $q$ in the interval $`[Q_1,2Q_1]`$ with $`Q_1=Ls^{-2/3}`$, satisfying the same weight separation among themselves and also $`qw_i\ne w_j`$ for all weights. No valuation condition on $C$ is needed in this second interval. Then

~~~math
                       f\ll Xs^{1/3}/L.                              \tag{10}
~~~

Indeed choose $A$ large enough for (2). Use $W=\lfloor v/q\rfloor$ and now let $\tau$ optimize $R^\sigma$ at width $\lfloor W/2\rfloor$. Since $`W/f\gg L/(sQ_1)\to\infty`$, the proof of (7) gives average squared norm $O(X)$ and average potential error $`O(Q_1s)`$. The same averaging argument gives

~~~math
                 \|\bar\tau\|^2\ll Xs^{2/3}+f Q_1 s .
~~~

For the pairing against $\nu$, retain the resultant in (2) to obtain

~~~math
        \left\langle\mathcal B(\nu,\tau)\right\rangle
              \le O(f Q_1 s)- f\ln q\le-c fL .
~~~

Cauchy–Schwarz and $`\|\nu\|^2\ll X`$ give $f^2L^2\ll X(Xs^{2/3}+fLs^{1/3})$, proving (10).

If $G=FC$ is the minimizing multiple in the [doubling comparison](a-logarithmic-factor-between-power-loss-and-doubling.md#a-recurrence-at-a-fraction-of-the-available-length), we also obtain $a\ll Xs^{1/3}/L$. In fact optimality against $F$ gives $`E_G(g)\le E_F(g+a)`$, and concavity gives $`E_F(g+a)-Z\ll Xs^{1/3}/L`$. Insert (5) and (10) in the two-energy test following (9) and use $Y\gg a L$. Absorbing the square root yields $Y\ll Xs^{1/3}$ as needed.

Thus under the two stated prime-list hypotheses the proof of the [ordinary doubling inequality (1)](a-logarithmic-factor-between-power-loss-and-doubling.md#the-finite-statement) goes through without an upper bound on $\ln n$ in terms of $s$. The sorting construction and its Frobenius gain require neither prime list. The restrictions in this application are the separation of heights across selected primes and, in the first interval only, the number of distinct valuations among the cyclotomic orders. For example the height condition holds for both intervals when the number of distinct weights is $o(s^{-1/3})$, by the [spanning forest argument](a-logarithmic-factor-between-power-loss-and-doubling.md#averaging-with-repeated-and-distinct-factors). The error $q X M Y/b$ in (8) does not give the required absorption for unrestricted $M$.
