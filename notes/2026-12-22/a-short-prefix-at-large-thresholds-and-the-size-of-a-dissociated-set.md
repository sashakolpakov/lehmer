# A short prefix at large thresholds and the size of a dissociated set

Take the first $n$ powers starting at $1$ of a multiplier $x$ of order at least $n$ modulo an $n$-bit prime. Write $S$ for the natural log of the number of binary sums. Write $r$ for the largest number of positions whose subset sums are all distinct. Let $`h_n`$ be the least positive log Mahler measure among algebraic units of degree at most $n$. Put

~~~math
 \ell=\ln(n/S),\qquad T=1+\ln(1/h_n),\qquad
 R=\min\{\ell,\sqrt{T\ln(2+\ell/\sqrt T)}\}.
~~~

For sufficiently large $n$, with absolute constants,

~~~math
 \boxed{\qquad r\gg S/R .\qquad}                                     \tag{1}
~~~

One can replace $T$ here by $1+\ln\ln n$, up to an absolute change of constants, by the [degree lower bound for log measure](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#choosing-the-weights). For example if $S/n\le(\ln n)^{-a}$ for any fixed $a>0$, then $`r\gg_a S/\sqrt{\ell\ln(2+\ell)}`$. The elementary bound from the binary Sauer inequality is of order $S/\ell$.

There is also a fixed margin in the [split of a sample into two halves](two-conditional-draws-from-one-peak-fiber.md). Write $N(I)$ for the largest size of a class of equal binary sums on $I$, and $M(I)$ for the expected size of the class of a uniform word. For a uniform ordered pair $U,W$ of disjoint $m$-sets, define

~~~math
 \Gamma_Q=m\ln2-\mathbb E\ln\frac{Q(U\cup W)}{Q(U)Q(W)}
                    \qquad (Q=N,M).
~~~

For some absolute $c,c'>0$,

~~~math
     \boxed{\qquad 1\le m\le c S/R
           \quad\Longrightarrow\quad \Gamma_N,\Gamma_M\ge c'm .\qquad}   \tag{2}
~~~

In fact the mean increase in negative log collision probability from $m$ to $2m$ is $\gg m$ on the same range. This extends the [fixed margin](the-active-codimension-during-thinning-of-ordinary-powers.md#application-to-a-single-peak-split) up to order $S/\ell$ whenever $T=o(\ell^2)$. The argument still leaves the critical size $m\ln2\sim S$ open.

## A degree bound with the threshold included

For a nontorsion unit $\alpha$ write $`C_v(w)`$ for the minimum of log covolume plus $v$ times codimension over sublattices of the integer relations on $1,\alpha,\ldots,\alpha^{w-1}$. Denote the codimension of the greatest-rank minimizer by $`k_v(w)`$. Put $u=\ln\sqrt{2}$.

We prove the following estimate, uniform over its stated threshold range. Suppose $w\le n$, $u\le v\le 2L^2$, $`C_v(w)\le Z`$, $L=\ln(w/Z)$ sufficiently large, and $`T\le c_0 L^2`$ for a sufficiently small absolute constant. Then

~~~math
 \boxed{\quad
 (L+v) k_v(w)\ll Z\left(\frac1{\sqrt L}+\frac T{L^2}\right).
 \quad}                                                             \tag{3}
~~~

The term $v$ on the left allows integration up to thresholds much larger than $L$. We give the changes to the [dense fiber argument](../2026-12-21/iterating-dense-fiber-removal.md) and the [sorted layer argument](../2026-12-21/controlling-the-cyclotomic-degree-by-sorted-layers.md), keeping quantitative errors. Throughout this proof degrees count multiplicities.

First suppose the gcd of the positive exponents of the minimal polynomial of $\alpha$ is one. On $[w/2,w]$ we have $`k_v(a)\le Z/v=o(w)`$ by monotonicity of cost. The [consecutive width argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) gives decreasing or equal codimensions and a pair $a,a+1$ with equal codimensions. At $a$ the minimizer consists of all fitting integer multiples of one primitive integral polynomial $G$ with nonzero end coefficients. Saturation uses the torsion-free target. Write $`D=\deg G=k_v(a)`$ and $`H=H_G=\ln M(G)`$, with $M(G)$ now denoting Mahler measure. Jensen on orthogonalized shifts gives $(a-D)H\le Z$, so both ends are units. Normalize to make $G$ monic. We have $G(\alpha)=0$, since a fitting multiple is $G$ itself.

For a monic integral polynomial $P$ with unit constant coefficient use $`d_P=\deg P`$, $`H_P=\ln M(P)`$ and $`E_P(b)`$ for the log volume of its first $b$ shifts minus $`bH_P`$. Abbreviate $`E_P=E_P(a)`$, with zero for $P=1$. The [width estimates (5)–(6)](../2026-12-21/removing-dense-fibers-at-one-prime-without-a-degree-cutoff.md#width-bounds) give, for $P\mid G$,

~~~math
 \begin{gathered}
 d_P L\ll E_P,\qquad
 E_P-E_P(\lfloor a/2\rfloor)\ll E_P/L,\qquad
 E_P(2a)\le(1+O(1/L))E_P,\qquad
 E_P(8ae^L)\ll E_P .
 \end{gathered}                                                     \tag{4}
~~~

Round up nonintegral widths. These estimates use only $D/a,H\ll e^{-L}$, first taking $\lfloor e^{L/2}\rfloor$ disjoint blocks of $`d_P`$ powers and then comparing widths. In particular $`E_G\le Z+O(Z/L)`$ and $(L+v)D\ll Z$. Put $`Y=E_G`$. For any divisor $P$ containing $\alpha$ the trial of its fitting shifts gives

~~~math
 E_P\ \ge\ Y+(v-H)(D-d_P)+(a-d_P)(H-H_P)-O(Z/L)
       \ \ge\ Y+\tfrac12v(D-d_P)-O(Z/L).                            \tag{5}
~~~

Indeed the minimized cost is exactly $`(a-D)H+E_G(a-D)+vD`$. Use (4) to replace $`E_G(a-D)`$ by $Y$ and monotonicity to bound $`E_P(a-d_P)`$ above by $`E_P`$. This comparison retains the price of **every** lost degree.

## Cutting off dense fibers

Take a dyadic interval $[Q,2Q)$ inside $[e^{L/4},4e^{L/4})$ with $s\asymp Q/L$ primes, by the [elementary prime estimates](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides). For a polynomial $F$, the layer $`F_{q,i}`$ puts at $y$ the $`i`$th largest multiplicity at its $q$ preimages, counting zeros. The $q$ layers are integral. In $G$ count labels $(z,k)$ with $k$ at most the multiplicity of $z$ and $k\ge1$. Let $`U_q`$ count the labels for which at least $q^{3/4}$ distinct roots of multiplicity at least $k$ have the same $`q`$th power as $z$.

For $F\mid G$ with $`E_F\le 2Z`$, take a cut

~~~math
 R_F=\gcd(F,F_{q,j}(X^q)),\qquad B_F=F/R_F.
~~~

In either range $[q^{1/3},q^{2/3}]$ or $[q^{3/4},q^{7/8}]$ we can choose $j$ with

~~~math
 \begin{aligned}
 E_{R_F}+\tfrac12 E_{B_F}&\le E_F+O(Z/L),
 \\ E_{R_F}+E_{B_F}&\le E_F+O(Z/\sqrt L).
 \end{aligned}                                                       \tag{6}
~~~

This is the [cut inside a divisor, (4)](../2026-12-21/iterating-dense-fiber-removal.md#the-cost-of-a-cut-inside-a-divisor). To check the parameters, interleaving gives $`\sum_i(E_{F_{q,i}}+d_{F_{q,i}})\le E_F(2qa)+d_F(1+qH_F)\ll Z`$ by (4). Thus $`j(E_{F_{q,j}}+d_{F_{q,j}})\ll Z/L`$ in either range by harmonic averaging. The cited proof before absorption gives
$`(1-O(1/L))(E_{B_F}+E_{R_F})\le E_F+O(\sqrt{E_{B_F}Z/L}+(Z+E_{B_F})/L)`$.
It only uses these layer bounds, (4), $qD/a\ll1/L$, $qH\ll1$ and $D\ll Z/L$. Absorbing the square root first with $`E_{B_F}/4`$ gives the first line and $`E_{B_F}\ll Z`$. Reinsertion gives the second.

Put

~~~math
 \eta=L^{-1/2}+T/L^2,\qquad b=\lfloor 12 T/L\rfloor+1.
~~~

We claim that except at fewer than $b$ primes,

~~~math
                     (L+v)U_q\ll\eta Z .                            \tag{7}
~~~

Indeed, if $b$ primes violate (7) with a sufficiently large constant, iterate the first range of (6) starting at $F=G$, keeping $`R_F`$ each time. Write $`F_i`$ for the successive retained polynomials and $`B_i`$ for the discarded ones. By the first line,

~~~math
 E_{F_i}+\tfrac12\sum_{j\le i} E_{B_j}
                   \le Y+O(i Z/L).
~~~

Here $b/L\ll\eta$ and choosing $`c_0`$ sufficiently small keeps every $`E_{F_i}\le2Z`$. As long as $`F_i(\alpha)=0`$, (4)–(5) give $`(L+v)(D-d_{F_i})\ll (i+1) Z/L`$. Before step $i$ the [label comparison](../2026-12-21/iterating-dense-fiber-removal.md#retaining-the-marked-root) therefore gives
$`d_{F_i}\ge U_{q_i}-2(D-d_{F_{i-1}})`$, as a formerly large fiber falling below $`q_i^{2/3}`$ has lost at least half its labels. If $\alpha$ were discarded at this step, apply (5) to $`B_i`$ and the second line of (6) to obtain $`(L+v)d_{F_i}\ll\eta Z`$. This contradicts the choice of primes, proving the induction.

The [ancestor count](../2026-12-21/iterating-dense-fiber-removal.md#paying-for-all-the-ancestors) now gives $`H\ge h_n\prod_i q_i^{1/3}>1`$. It applies because $\alpha$ has exponent gcd one, its degree is at most $n$, and no prime in the dyadic interval divides another minus one. This contradicts $H\ll e^{-L}$.

Let $`D_*`$ be the degree of the nontorsion part of $G$. We have

~~~math
                     (L+v)D_*\ll\eta Z.                             \tag{8}
~~~

For clarity, at each multiplicity level use the [within-stride entropy estimate (4)–(6)](../2026-12-19/counting-all-the-degrees-in-a-common-binary-relation.md#losses-within-a-stride) on its distinct nontorsion roots. Its parameter $U$ is at most $`H/h_n`$. Hence apart from labels in $`U_q`$ there are at most $`O(TD_*)`$ occurrences in all primes and levels together having a second root at that level with the same power. Here a prime dividing the exponent gcd of a root's minimal polynomial produces a full fiber and is already counted in $`U_q`$. For an isolated label, $y=z^q$ generates the same field as $z$. A given $(y,k)$ occurs for at most $O(1+T/L)$ primes, since for $j$ such primes Bézout makes $y$ a power in that field with exponent their product, giving $`Q^j h_n\le H(y)\le 2QH`$. The number of possible $(y,k)$ is at most the degree of the lcm of the first layers. The [successive resultant bound (2)](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#the-degree-of-the-union-of-the-powered-roots) with $a$ shifts bounds this degree by $`O(\sqrt s\,Z/L)`$, since $D\ll Z/L$, $a H+Y\ll Z$, and $a/Q\gg Ze^{3L/4}$. Thus

~~~math
 D_*\le s^{-1}\sum_q U_q+
            O\left(T D_*/s+(1+T/L)Z/(L\sqrt s)\right).
~~~

Use (7), $`U_q\le D`$ on the exceptions and $v,T=O(L^2)$ to get (8).

## Keeping the price in the cyclotomic comparison

We detail the errors in the [sorted layer proof](../2026-12-21/controlling-the-cyclotomic-degree-by-sorted-layers.md#one-common-cyclotomic-polynomial). We may assume $(L+v)D$ exceeds a sufficiently large multiple of $\eta Z$, since otherwise (3) holds already. Discard the exceptions in (7) and let $s$ now count the remaining primes. Apply the second range of (6) to $G$ for each such prime, putting $`B_q=B_G`$. The complementary polynomial has degree at most $`U_q`$. If it contained $\alpha$, (4)–(6) would give $`(L+v)d_{B_q}\ll\eta Z`$, contrary to our assumption. Hence

~~~math
 B_q(\alpha)=0,\quad (L+v)(D-d_{B_q})\ll\eta Z,\quad
                   E_{B_q}\le Y+O(\eta Z).
~~~

Put $`P_q=(B_q)_{q,1}`$. The cyclotomic parts of $`P_q,B_q`$ agree since every order in the latter is prime to $q$. Indeed each fiber of $`B_q`$ has fewer than $q^{7/8}$ distinct members, whereas a primitive root of order divisible by $q$ has at least $q-1$ rotations of the same order. A nontorsion $y$ occurs in $`P_q`$ for at most $O(1+T/L)=O(L)$ primes. A preimage $z$ has degree less than $q$ over $\mathbb Q(y)$ by the fiber bound, so taking the relative norm and using Bézout makes $y$ a $`q`$th power in its own field. The previous product argument applies.

Sort the lists of $`B_q`$ and $`P_q`$ separately by decreasing root multiplicity, as in the [sorting inequality (4)](../2026-12-21/controlling-the-cyclotomic-degree-by-sorted-layers.md#two-operations-on-lists-of-polynomials). In the middle third the sorted $`P_q`$ are precisely the cyclotomic parts of the corresponding sorted $`B_q`$. Sorting at common width $2a$ costs an additive $O(s^2 DQH)=O(sZ/L)$ in the energy sums, using $sD=o(a)$ and $sQH=o(1)$. The total energies at $a$ of the sorted lists are at most $s(Y+O(\eta Z))$ and $O(sZ)$ respectively, by (4), the bound for $`E_{B_q}`$ and interleaving to bound $`E_{P_q}(2a)`$. Each entry of the first list divides $G$ and contains $\alpha$, so its energy is at least $Y-O(Z/L)$ by (5). The sum of its degree deficits from $D$ is unchanged. Averaging in the middle third therefore supplies one pair $B',A$ with $A$ the cyclotomic part of $B'$ and

~~~math
 E_{B'}\le Y+O(\eta Z),\quad
 (L+v)(D-d_{B'})\ll\eta Z,\quad E_A\ll Z.
~~~

Write $`C_q=\gcd(B',B_q)=S_q A_q`$ with $`S_q`$ the nontorsion part. Then $`S_q(\alpha)=0`$, $`A_q\mid A(X^q)`$ since all its orders are prime to $q$, and

~~~math
 E_{C_q}\le Y+O(\eta Z),\qquad
                (L+v)(D-d_{A_q})\ll\eta Z.                           \tag{9}
~~~

Indeed the lcm divides $G$ and contains $\alpha$, so sorting the pair and using (4)–(5) gives the first bound. The degree bound uses (8) and both degree deficits.

Here are the quantitative details of the last averaging step. Write $`Z'=\sum_q E_{S_q}`$. Use the [variational notation (11)–(12)](../2026-12-21/controlling-the-cyclotomic-degree-by-sorted-layers.md#averaging-the-nontorsion-tests) for the folded root measure $\mu$, the logarithmic pairing $\mathcal B$, energy $\mathcal E$ and variational maximum $\mathcal L$. Let $`\nu_q`$ optimize for $`S_q`$ at $\lfloor a/2\rfloor$, and let $\rho$ be the sum over $q$ of the pushforwards of $`\nu_q`$ by multiplication by $q$ in turns. We have

~~~math
        \mathcal E(\rho)\ll (1+K)(Z'+sZ/L),\qquad
                   K=O(L Q^{7/8}).                                 \tag{10}
~~~

In detail, sort all powered layers $`(S_q)_{q,i}`$ at common width $2sa$. There are at most $K$ nonconstant outputs $`U_i`$, since any root occurs for $O(L)$ primes and in fewer than $q^{7/8}$ layers at each prime. Interleaving and (4) give total input energy at most $O(Z'+s DQH)$, since $4qsa\le8ae^L$. Sorting costs $O(s^2 DQH)$ and passing to $\mathcal L$ costs $O(sD)$. Hence $`\sum_i\mathcal L_{U_i}(sa)\ll Z'+s Z/L`$. The [pushforward calculation before (14) and after it](../2026-12-21/controlling-the-cyclotomic-degree-by-sorted-layers.md#averaging-the-nontorsion-tests) uses the mass $sD$ and the sup norm $sa$ as upper bounds on $\rho$. It gives

~~~math
 \mathcal E(\rho)\ll
  \sqrt{K(Z'+sZ/L)\mathcal E(\rho)}+Z'+sZ/L+sD Q Z'/a ,
~~~

proving (10). This bound needs no lower estimate for $Y$.

By the [resultant and substitution step (15)](../2026-12-21/controlling-the-cyclotomic-degree-by-sorted-layers.md#the-contradiction-at-the-original-width), using (10),

~~~math
 \begin{aligned}
 \sum_q\mathcal B(\nu_q,\mu_{A_q})
 &\ge -O\left(\sqrt{\mathcal E(\rho)Z}+sD Z/a+sQD H+QD Z'/a\right)
 \\ &\ge -O((Z'+sZ)/L).
 \end{aligned}
~~~

Indeed $`A(X^q)/A_q`$ is coprime to $`S_q`$ and $K/s\ll L^2 Q^{-1/8}$. The test by the sum of optimizers at the two half widths in that same step gives

~~~math
 \sum_q E_{C_q}+sD/2\ \ge
       \ (1-O(1/L))\left(Z'+\sum_q E_{A_q}\right)-O(sZ/L).
~~~

On the right use (4) and (5) to get
$`E_{A_q}\gg Ld_{A_q}`$ and $`E_{S_q}\ge Y+\tfrac12 v d_{A_q}-O(Z/L)`$. Thus (9) implies $`(L+v)\sum_q d_{A_q}\ll s\eta Z`$. By (9) again $(L+v)D\ll\eta Z$, as required.

For a general exponent gcd $e$ use the [orthogonal splitting into residue classes](../2026-12-21/the-lattice-cost-of-ordinary-sums-below-the-square-root-of-the-degree-bound.md#when-the-marked-polynomial-is-a-substitution) at threshold $v$. We have $e\le\deg\alpha\le Z/u$, since a nonzero minimizing relation exists at width $w$ and codimension is at least $\deg\alpha$. Each summand for $\alpha^e$ has width $`w_i`$ equal to $\lfloor w/e\rfloor$ or $\lceil w/e\rceil$, cost at most $2Z/e$ by monotonicity and subadditivity, and $`\ln(w_i/(2Z/e))=L-O(1)`$. The primitive proof above works unchanged with $v\le 3L^2$ since the only use of this bound was absorption against exponentially many primes. Decreasing $`c_0`$ initially allows the estimate on every summand. Adding their codimensions proves (3).

## Integrating the price on one prefix

Return to the prime. Write $`B_v(a)`$ for the lattice cost at $x$, $`B=B_u(n)`$ and $b=B/n$. The [binary comparison and exact lift (1)–(4)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md) give $S\le 2 B\le96 S$. We can assume $\ell$ sufficiently large. There is then a nontorsion unit $\alpha$ of degree at most $n$, $H(\alpha)\le b$, with $`B_v(a)=C_v(a)`$ for every $a\le n$ and $0\le v\le 2\ell$. In particular $T\ge\ell-O(1)$.

By the [binary Sauer bound (4)](../2026-12-19/sampling-powers-by-successive-lattice-costs.md#a-weighted-bound), $r\gg S/\ell$. Thus we may assume $`R<\ell/(3A)`$, where $A$ is a sufficiently large absolute constant. Take

~~~math
       w=\lceil B e^{A R}\rceil,\qquad v_*=u+\tfrac12\ln(n/w).
~~~

We have $`8192r\le w<n`$ since $r\ln2\le S$. By the [dual sampling comparison (9)](../2026-12-19/a-linear-error-on-the-initial-block-by-dual-sampling.md#comparing-every-longer-initial-block),

~~~math
                         B_{v_*}(w)=B+O(r).                         \tag{11}
~~~

Fix a large absolute $C$ so $Z=CB$ bounds all $`C_v(w)`$ for $`u\le v\le v_*`$. Then $L=\ln(w/Z)=AR+O(1)$, $`v_*\le 2 L^2`$ and $`T\le c_0 L^2`$ for $A$ large. The function $`v\mapsto C_v(w)`$ is piecewise linear with right derivative $`k_v(w)`$ by taking the lower envelope of the finitely many ranks. Hence (3) gives

~~~math
 \begin{aligned}
  B_{v_*}(w)-B_u(w)
       &\ll Z\left(L^{-1/2}+T/L^2\right)\ln(1+2\ell/L)
        \ \le B/2 .
 \end{aligned}                                                       \tag{12}
~~~

Indeed $L\gg A\sqrt T$, $T\ge\ell-O(1)$ and the term from $T/L^2$ after multiplication by the logarithm is $O(A^{-2})$. The other term tends to zero. Choose $A$ after $C$ and then let $\ell$ be sufficiently large.

Applying the binary Sauer bound at width $w$ yields

~~~math
 B\ll r+B_u(w)\ll r\big(1+R+\ln(1+B/r)\big).
~~~

Absorb the logarithm by $\ln(1+y)=o(y)$ as $y\to\infty$. This proves (1). For bounded $\ell$ it follows directly from Sauer since $\ell\ge\ln(1/\ln2)>0$.

### How much of the log count is on that prefix

Suppose $\ell\to\infty$, $T=o(\ell^2)$ and $r=o(S)$. For any $w\le n$ with $\ln(w/S)/R\to\infty$ we get

~~~math
                         S_w\sim S ,
~~~

where $`S_w`$ counts the log support on the first $w$ sites. Indeed now $R=o(\ell)$, and (11)–(12) hold with an error $o(B)$ by choosing $A\to\infty$ sufficiently slowly to fit inside the prescribed prefix. Thus $`B_u(w)\sim B`$ by monotonicity. The [full peak estimate (2)](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md) applied at width $w$ gives $`S_w\ge(1-o(1))B`$. For the upper bound apply (3) with $Z=B$, $v=u$ at width $n$, where $L=\ell+O(1)$. By the exact lift the minimizing codimension $k$ at the prime is $o(B/\ell)$. Thus the [projected cube inequality (10)](the-frequency-band-at-a-nearly-sharp-collision-split.md#from-this-band-to-rank-and-support) gives $S\le B+k\ln2+\tfrac12\ln\binom nk=B+o(B)$, proving the assertion.

## A split controls every dissociated set

This last step works for every finite abelian group and every list of consecutive elements $`y_i=\phi^i(y_0)`$ in the orbit of a nonzero element under an automorphism $\phi$. Write $`A_j`$ for mean negative log collision probability on a uniform $j$-set, and set $`\Delta=(A_{2m}-A_m)/m`$. We claim

~~~math
                \Delta\lt c_1\qquad\Longrightarrow\qquad r\ll m          \tag{13}
~~~

for an absolute $`c_1>0`$. To see this, write $`I_0(U)`$ for the collision probability. Choose $U$ so the mean over $W$ of $`\ln(I_0(U)/I_0(U\cup W))`$ is at most $m\Delta$. For a character $\chi$ put $`f_i=|1-\chi(y_i)|^2/4`$ and let $\mu$ have density $`\prod_{i\in U}(1-f_i)/I_0(U)`$ relative to uniform character measure. This is a probability by Fourier inversion. With $a$ the average of $`f_i`$ outside $U$, the [frequency band argument](the-frequency-band-at-a-nearly-sharp-collision-split.md#the-abel-deficit-enters-linearly) gives

~~~math
 e^{-m\Delta}\le
      \mathbb E_W\frac{I_0(U\cup W)}{I_0(U)}
       =\mathbb E_\mu\mathbb E_W\prod_{i\in W}(1-f_i)
       \le\mathbb E_\mu e^{-ma}.
~~~

The inequalities use Jensen and the elementary symmetric mean inequality. For $\Delta>0$ the event $a\le2\Delta$ has probability at least $1/(1+e^{m\Delta})$ by bounding the integrand above by $e^{-2m\Delta}$ outside the event. For $\Delta=0$ we have $a=0$ almost surely. The conditional character law $\nu$ thus has density at most $2\exp(m\ln2+m\Delta)$ since $`I_0(U)\ge 2^{-m}`$.

Take a dissociated set of size $r$ and retain at least half of it inside a consecutive interval of length $\lceil n/2\rceil$. Translate it to fit in the list. Averaging over at least $n/2$ translates, each position occurs at most $r$ times. Delete sites in $U$ from each translate. Thus there is a dissociated set $J$ with $`|J|\ge r/2-m`$ and

~~~math
               \mathbb E_\nu\sum_{i\in J}|1-\chi(y_i)|^2\ll r\Delta.
~~~

For uniform character measure the nonnegative product
$`\prod_{i\in J}(1+\tfrac12\Re\chi(y_i))`$ has mean one by dissociation. The logarithm of each factor is at least $`\ln(3/2)-C|1-\chi(y_i)|^2`$ by the mean value theorem. Jensen and the density bound therefore give

~~~math
       (\tfrac r2-m)\ln(3/2)-O(r\Delta)
               \le m\ln2+m\Delta+\ln2.
~~~

This proves (13). It follows from (1) and (13) that $`A_{2m}-A_m\gg m`$ for $m\le c S/R$ with sufficiently small $c$. We have $`\Gamma_M=m\ln2-A_m+A_{2m}-A_m\ge A_{2m}-A_m`$. For $m\ge2$ apply the [two conditional draws estimate (1)](two-conditional-draws-from-one-peak-fiber.md) to deduce the same fixed margin for $`\Gamma_N`$. For $m=1$ in the prime case, the powers are distinct, and only opposite pairs can cause a collision, with probability at most $1/(n-1)$. This proves (2).
