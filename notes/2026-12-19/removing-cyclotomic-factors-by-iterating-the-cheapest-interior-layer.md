# Removing cyclotomic factors by iterating the cheapest interior layer

If the first $N$ powers give $e^S$ different subset sums, they contain a set of

~~~math
                  \gg \frac{S}{1+\ln(1+\ln\ln(3N))}
~~~

sites on which **all** binary sums are distinct. This holds at every eligible prime and at every nontorsion algebraic unit. At the smallest currently allowed rates this replaces the factor of order $\ln\ln N$ in the direct binary Sauer bound.

The main step builds a polynomial of small degree and small shift volume **without any roots of unity**. At a prime stride we can either separate the marked root from all roots of unity or pass to a power at almost no extra cost. In the latter case the cost decreases by a factor of at least $q-2$ at stride $q$. This is enough to pay for the eventual substitution back into the original variable over the entire iteration.

## Statement

Take $N\ge2$ and use one of the following readings, starting with the zeroth power.

* In $\mathbb F_p$, use a nonzero $x$ of order at least $N$ at an odd prime with $N\le\lceil\log_2 p\rceil$.
* In characteristic zero, use a nontorsion algebraic unit $x$.

Write $S_b(N)$ for the natural log of the number of distinct sums with digits in $`\{0,\ldots,b-1\}`$ on the first $N$ powers. Put $S=S_2(N)$ and let $r$ be the largest number of sites with all binary sums distinct. Define

~~~math
 \begin{aligned}
  H_N^*&=\min\{\ln M(\alpha):\alpha\text{ a nontorsion algebraic unit},
                                      \ \deg\alpha\le N\},
  \\ T&=10+\ln^+(1/H_N^*),\qquad R=N/S,\qquad L=\ln R .
 \end{aligned}
~~~

Here $M$ is Mahler measure and $\ln^+ y=\max(0,\ln y)$. The [degree estimate (7)–(8)](../2026-12-18/an-early-return-in-one-pair-of-ordinary-binary-words.md#two-rates-with-different-degree-cutoffs) gives $T\ll 1+\ln\ln(3N)$.

**Theorem 1.** At every such reading,

~~~math
                         \boxed{S\ll r\ln T .}                          \tag{1}
~~~

**Theorem 2.** Suppose $R$ is sufficiently large and $R^{2/3}\ge C T L$ for a sufficiently large absolute constant $C$. Put

~~~math
                     B=1+T/L,\qquad K=R^{1/3}L/\sqrt B .
~~~

There is a monic integer polynomial $A$ with unit constant coefficient, $A(x)=0$ in the given reading, and **no cyclotomic factor**, such that

~~~math
         \boxed{\deg A\ll S/K,\qquad \ln T_A(N)\ll S .}                \tag{2}
~~~

Here $T_A(w)$ is the Euclidean volume of the coefficient rows of the first $w$ shifts of $A$, with $T_A(0)=1$. Consequently, simultaneously for every integer $b\ge2$,

~~~math
                  \boxed{ S_b(N)\ll S(1+(\ln b)/K) .}                  \tag{3}
~~~

In particular if $T=O(L)$ and $R$ tends to infinity, the log count stays within a factor depending only on this comparison for all $\ln b\le R^{1/3}\ln R$. The degree in (2) then has the same order of upper bound as the [fourth-root bound for a single irreducible factor](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md). Here the bound controls a whole polynomial with small volume. Neither the factorization of a minimizing polynomial nor a hypothesis on the ratios of conjugates is prescribed.

## Beginning at a primitive exponent list

For monic $F$ with unit constant coefficient write $D=\deg F$, $H_F=\ln M(F)$ and

~~~math
       Z_w(F)=D+\ln T_F(w-D)\quad(w\ge D),\qquad
       E_F(w)=\ln T_F(w)-wH_F .
~~~

Use zero costs for $1$. The log volume is nondecreasing and subadditive in the number of shifts. Each new orthogonalized monic shift has norm at least $M(F)$ by Jensen and Parseval. In particular $H_F\le Z_w(F)/(w-D)$ for $w>D$.

First, in either reading with $R$ large there is a nontorsion unit $\alpha$ whose minimal polynomial vanishes at $x$ and for which the log binary support at width $N$ is $O(S)$. To see this, let $\lambda$ be the minimum of log covolume per rank among nonzero relation lattices on the word. The [binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives $\lambda\le48 S/N$ since the cost at threshold $\ln\sqrt2$ is at least $N\min(\ln\sqrt2,\lambda)$, taking $\lambda=\infty$ for no relations. Take the primitive positive-leading gcd $F$ of the rows at the greatest-rank minimum slope. The [shift calculation (8)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#a-comparison-at-the-original-multiplier) gives

~~~math
            F(0)\ne0,\qquad \ln T_F(2N-D)\le 2N\lambda .
~~~

Thus $H_F$ is small, so $F$ is monic with unit constant term. The [disjoint block bound](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#a-multiple-with-one-prescribed-factor) gives $D\ll S$ since $2N\ge2D$.

In the native case take $\alpha=x$. In the prime case use the [marking argument for (4)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#an-ordinary-prime-field-estimate-with-no-totient-condition). Its saturation inequality $e^{(2N-2)\lambda}<p$ holds here. A cyclotomic factor vanishing at $x$ would have to be the polynomial of its actual order, and padding the minimizing lattice to that order would contradict the slope bound $(\ln2)/3$ there. Thus $F$ has a nontorsion irreducible factor vanishing at $x$. Take $\alpha$ a root of this factor. In both cases the first $N-D$ shifts of $F$ give relations at $\alpha$ and the binary comparison gives the claimed support bound.

Write the minimal polynomial of $\alpha$ as $P_0(X^m)$ for maximal $m$. The polynomial $P_0$ is irreducible and the gcd of its positive exponents is one. For $\gamma=\alpha^m$, the powers $1,\alpha,\ldots,\alpha^{m-1}$ are independent over $\mathbb Q(\gamma)$ by the degree ratio. Hence at $w_0=\lfloor N/m\rfloor$ the log binary count at $\gamma$ is $O(S/m)$ by splitting the original sites modulo $m$. Here $m\le D\ll S$, so $w_0\asymp N/m$. The same minimum slope and shift construction at $\gamma$ gives a monic $F_0$ with unit constant term and

~~~math
                    F_0(\gamma)=0,\qquad Z_{w_0}(F_0)\ll S/m .         \tag{4}
~~~

This step uses the native reading at $\alpha$ even if the original reading was modular.

## Counting the factors which are not full substitutions

We prove the following estimate at a general stage of the construction. Take a monic integer polynomial $F$ with unit constant coefficient, of degree $1\le D\le w\le N$, and suppose

~~~math
                  Z=Z_w(F)\le C_0 w/R                                  \tag{5}
~~~

for a fixed absolute $C_0$ chosen to allow twice the starting bound in (4) after scaling. Then

~~~math
             D\ll Z/L,\qquad H_F\ll1/R,\qquad \ln T_F(w)\ll Z
~~~

by the disjoint block bound at ambient width $w$, Jensen and subadditivity. Indeed $D\le Z$ first gives $\ln(w/D)\ge L-O(1)$.

Set $Q=c_0 R^{2/3} L$ with $c_0$ a sufficiently small absolute constant. Use the primes in one of $[Q,2Q)$ and $[2Q,4Q)$ with the larger count. Denote this set by $\mathcal Q$ and its size by $s$. The [prime estimates](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides) give $s\asymp Q/\ln Q\asymp c_0 R^{2/3}$ for large $R$.

Write the nontorsion part of $F$ as $\prod_j P_j^{v_j}$ with distinct irreducibles, $d_j=\deg P_j$ and $m_j$ the gcd of the positive exponents in $P_j$. For at least half the primes in $\mathcal Q$ we have

~~~math
                  \boxed{D(q):=\sum_{j:q\nmid m_j}v_j d_j
                                      \ll Z/K .}                       \tag{6}
~~~

Here the primes with $q\mid m_j$ need no arithmetic estimate at factor $j$. We will cancel their complete fibers by division.

For each prime $q$ let $G_{i,q}$ be the polynomial putting at each $y\ne0$ the $i$-th largest multiplicity in $F$ among the $q$ preimages under the power map, including zero multiplicities. These are monic integral with unit constant coefficients by Galois invariance. For every sublist $\mathcal J\subseteq\mathcal Q$ the [successive resultant bound (2)](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#the-degree-of-the-union-of-the-powered-roots) gives

~~~math
             \deg\mathop{\rm lcm}_{q\in\mathcal J}G_{1,q}
                         \ll \sqrt{|\mathcal J|}\,Z/L .                \tag{7}
~~~

Indeed the alternative cut at $w/Q$ exceeds the upper estimate even for the full list, since $`Q\sqrt s\, Z/(wL)\ll C_0 c_0^{3/2}`$. Use degree zero for the empty list.

Consider separately the sets $Z_l$ of roots of the nontorsion factors with $v_j\ge l$, without multiplicities in each set. For a nonempty set put $`U_l=\sum_{j:v_j\ge l} H_{P_j}/H_{d_j}^*`$. We have $`1\le U_l\le H_F/H_N^*`$, so $\ln U_l\le T$. For each $q$ count the pairs $(z,q)$ in this set with $q\nmid m_j$ for the factor of $z$. Discard any such pair sharing its $q$-th power with another root of $Z_l$ at the same stride. The [within-stride entropy estimate (5)–(6)](counting-all-the-degrees-in-a-common-binary-relation.md#losses-within-a-stride) bounds the number discarded over all the primes by $|Z_l|\ln U_l/\ln2$. Summing over $l$ costs $O(DT)$.

For a fixed $l$ and a fixed output $y=z^q$, there are at most $J=O(B)$ remaining pairs. Indeed these pairs use distinct primes. Each retained $z$ generates the same field as $y$ by absence of a collision with any conjugate. Every other retained prime for $y$ makes $z$ a power of that order in this field by Bézout. The [product bound (3)](counting-all-the-degrees-in-a-common-binary-relation.md#an-estimate-before-taking-determinants) bounds their product by $`H_{P_j}/H_{d_j}^*\le e^T`$. We may take $J=1+\lceil T/\ln Q\rceil$.

Independently retain primes with probability $1/J$ to form $\mathcal J$. An output with $b\le J$ remaining pairs at a given level survives with probability $1-(1-1/J)^b\ge b/(2J)$. The sum over levels of the numbers of surviving outputs is at most the degree in (7). In fact appearance at level $l$ gives multiplicity at least $l$ in that least common multiple. Taking expectations and using concavity of the square root gives

~~~math
    \sum_{q\in\mathcal Q}D(q)
          \ll DT+J\sqrt{s/J}\, Z/L
          \ll \frac ZL\left(T+\sqrt{sB}\right) .
~~~

By $R^{2/3}\ge C T L$ we have $T^2\ll s B$. Averaging proves (6). The sampling argument avoids paying the full factor $B$ for coincident powers.

## One step with a marked root

Suppose (5) holds and $F(\beta)=0$ for a nontorsion unit $\beta$. Choose a prime $q$ satisfying (6) for which $\beta$ is not a $q$-th power in $\mathbb Q(\beta)$. This is possible since $H(\beta)\le H_F<1$. As above, the product of all exceptional primes is at most $`H(\beta)/H_N^*`$, so $O(T/\ln Q)$ primes are excluded, fewer than $s/2$.

Abbreviate $G_i=G_{i,q}$ and put $w'=\lfloor w/q\rfloor$. We have $w'/D\gg R^{1/3}$ since $D\ll w/(RL)$. The [interleaving inequality (7)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials), with the identity $\sum_i\deg G_i=D$, gives

~~~math
                  \sum_{i=1}^q Z_{w'}(G_i)
                         \le Z_{qw'}(F)\le Z .                       \tag{8}
~~~

Choose $i$ minimizing this cost among $2\le i\le q-1$. If $G_i(\beta^q)=0$ we can continue with

~~~math
                  (\beta^q,G_i,w'),\qquad Z_{w'}(G_i)\le Z/(q-2).    \tag{9}
~~~

Otherwise form the quotient in lowest terms

~~~math
          \frac{U(X)}{V(X)}
                =\frac{F(X)G_i(X)^2}{G_1(X)G_q(X)G_i(X^q)},
                  \qquad A_0=\gcd(F,U) .                            \tag{10}
~~~

We claim

~~~math
    \boxed{ A_0(\beta)=0,\quad A_0\text{ has no roots of unity},
                   \quad \deg A_0\ll Z/K,\quad \ln T_{A_0}(w)\ll Z .} \tag{11}
~~~

First $X^q-\beta$ is irreducible over $\mathbb Q(\beta)$. Otherwise a root of relative degree $j<q$ would have relative norm with $q$-th power $\beta^j$, so Bézout would make $\beta$ a $q$-th power. Thus the $q$ preimages of $\beta$ have equal multiplicities in $F$ and $G_1,G_i,G_q$ have the same multiplicity at $\beta$. Since $G_i(\beta^q)\ne0$, (10) retains the full multiplicity of $\beta$ in $F$.

At a primitive root of order $h$ write $a_h$ for its multiplicity in $F$. If $q\nmid h$, the preimage multiplicities are one $a_h$ and $q-1$ copies of $a_{qh}$. If $q\mid h$ all are $a_{qh}$. Thus $G_i$ has multiplicity $a_{qh}$ in either case. The sum for $G_1,G_q$ is respectively $a_h+a_{qh}$ or $2a_{qh}$, and $G_i(X^q)$ contributes respectively $a_{qh}$ or $a_h$. All torsion cancels. This generalizes the [three-class identity (5)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#three-residue-classes-remove-the-cyclotomic-contribution) to any interior index.

If $q\mid m_j$, all $q$ rotations of every root of $P_j$ have the same multiplicity $v_j$ in $F$. At these roots $G_i(X^q)$ already cancels the entire contribution of $F$. Consequently

~~~math
                 \deg A_0\le D(q)+2\deg G_i
                             \ll Z/K+Z/(q-2)\ll Z/K .
~~~

To bound the volume, all factors on the right of (10) have degree $O(Z)$, including $q\deg G_i\le q Z/(q-2)$. Their log measures are at most $q H_F\ll Q/R=o(1)$, by the sum over layers and invariance under substitution. Their excesses at $w$ are $O(Z)$ as well. For $G_j$ use the [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) starting at $w'-\deg G_j$, since $w'/D\gg R^{1/3}$ and $\ln q=O(L)$. In detail the initial excess plus degree is at most $Z_{w'}(G_j)$, and the ratio of the two log widths relative to degree is bounded. Constant polynomials cost zero. For $G_i(X^q)$ split the shifts into $q$ orthogonal classes. Their lengths are at most $w'+1$, so by subadditivity

~~~math
                 \ln T_{G_i(X^q)}(w)
                     \le 2q Z_{w'}(G_i)\ll Z .
~~~

Apply the [signed quotient estimate (4)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials) at $w$ to (10). Its degree times log measure errors are $O(Z)$ since reduction only removes factors. This gives $\deg U+E_U(w)\ll Z$. Apply the [gcd consequence (7)](the-nontorsion-factors-at-a-minimum-and-their-overlap-at-every-short-power.md#estimates-for-taking-a-quotient) to $F,U$ to get $\deg A_0+E_{A_0}(w)\ll Z$. The linear term is $wH_{A_0}\le wH_F\ll Z$ because $A_0\mid F$. This last intersection matters since the powered polynomials could have much larger linear terms. This proves (11).

## Iterating without a fixed factor per step

Begin at (4), using the same $R,T,Q$ throughout. After $j$ continuations (9), let $a$ be the product of the primes used, with $a=1$ initially. The state has

~~~math
  \beta=\gamma^a,\qquad w=\lfloor N/(ma)\rfloor,\qquad
  Z_w(F)\le\frac{Z_{w_0}(F_0)}a\prod_{\text{steps}}\frac q{q-2}.       \tag{12}
~~~

At any state satisfying (5) the [power bound (2)](../2026-12-18/a-divisor-list-for-all-powers-of-small-log-measure.md#exact-factorization-of-a-stride) gives

~~~math
               1>H_F\ge H(\gamma^a)\ge H_N^*\sqrt{a/2}
~~~

because $P_0$ has exponent gcd one. Thus $\ln a\le 2T+\ln2$ and $j=O(T/L)$, even allowing repetitions. The product in (12), **including one proposed next step**, is bounded by

~~~math
            \exp\big(O((1+T/L)/Q)\big)=1+o(1)
~~~

by $R^{2/3}\ge C T L$. To check the induction precisely, if a continuation is selected then $w'\gg R^{1/3}D\ge c R^{1/3}$, so $w'$ is positive and differs from $N/(maq)$ by less than one. Equation (12) therefore gives (5) at the next step with $C_0$ fixed sufficiently large in terms of (4). We never compound a floor error. Since $a$ grows by at least $Q$ each time, (11) must eventually occur.

Put $A(X)=A_0(X^{ma})$ at that step. Its roots are all nontorsion, and it vanishes at $\alpha$, hence also at the given $x$. By (11)–(12), $\deg A\ll S/K$. The $N$ shifts divide into $ma$ orthogonal classes of size at most $w+1$. Therefore $\ln T_A(N)\le 2ma\ln T_{A_0}(w)\ll S$, proving (2).

For $b$ digits, the [projected cube proof](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#counting-the-projected-cube) bounds the log count by $(\deg A)\ln b+2\ln T_A(N-\deg A)$. Indeed the projected points now lie in $(b-1)$ times the binary zonotope, and adding the same fundamental parallelepiped puts the translates in $b$ times the zonotope. This proves (3).

## Reading the full count from a short prefix

For a prefix of length $v$ let $\Lambda_v$ be its integer relation lattice. Write

~~~math
              B_t(v)=\min_{M\subseteq\Lambda_v}
                       ((v-\mathrm{rank}\,M)t+\ln\det M),
                 \qquad u=\ln\sqrt2 .
~~~

Use covolume in the span and $\det0=1$. The [binary Sauer bound](../2026-12-18/what-survives-independent-hints-about-every-binary-position.md#sparse-samples-and-all-signed-relations) gives

~~~math
                    S_2(v)\le r(1+\ln(1+v/r)),\qquad v\le N .
~~~

Also $S\gg N e^{-T}$ by the minimum slope construction at the beginning, since $`H_N^*\le H(\alpha)\ll S/N`$ when $R$ is large. These inequalities give $\ln(N/r)=O(T)$ by taking logarithms and absorbing $\ln(1+\ln(1+N/r))$.

Take $v=\lceil C_1 r T^8\rceil$ for a sufficiently large absolute $C_1$. If $v>N$, Sauer already gives (1). Otherwise $S'=S_2(v)\ll r\ln T$. The ratio $R'=v/S'$ satisfies

~~~math
                  \frac{C_1 T^8}{1+\ln(2+C_1 T^8)}
                  \le R' .
~~~

For the application below, write $L'=\ln R'$. We have $(R')^{2/3}\ge C T L'$ and

~~~math
                    \frac{(R')^{1/3} L'}{\sqrt{1+T/L'}}\gg T
~~~

by the lower bound alone. Indeed both $(R')^{2/3}/L'$ and the last expression increase for large $R'$. The parameter at $v$ is at most $T$. Thus (2) at width $v$ gives a relation polynomial of degree $O(S'/T)$ and log shift volume $O(S')$. Testing its fitting shifts gives $B_t(v)\ll S'$ at $t=u+\tfrac12\ln(N/v)=O(T)$.

Now $v\ge8192r$ and [dual sampling (9)](a-linear-error-on-the-initial-block-by-dual-sampling.md#comparing-every-longer-initial-block) gives

~~~math
                       S\le2B_u(N)\le 2B_t(v)+O(r)\ll r\ln T .
~~~

This proves (1). The prime-field argument only used a prefix of the original word, so it applies at its actual bit length without changing the prime.

## Consequences for small binary counts

At the bit length of the prime, suppose for fixed $C_2$ and large $N$ that

~~~math
                 S\le C_2 N(\ln\ln N/\ln N)^3 .
~~~

Then for **every fixed** $a>0$ the alphabet of size $\lceil N^a\rceil$ still gives log support $O_{C_2,a}(S)$. Indeed $T=O(\ln\ln N)$ and $R^{1/3}\gg_{C_2}\ln N/\ln\ln N$, so $B=O_{C_2}(1)$ and $K\gg_{C_2}\ln N$. More generally put $Y$ equal to the set of binary sums. For an integer $l\ge1$, the $l$-fold sumset $lY$ consists of exactly the sums with digits from zero to $l$. Thus (3) controls simultaneous additive growth of the actual set at the original multiplier.

There is also a consequence for the [random parity coefficients](the-next-entropy-drop-and-a-zero-count-for-the-parity-series.md#a-loss-at-a-single-index) at **every** large $j$. In that notation $N=2^{j+1}$, $b_j$ is the minimum binary entropy rate and $d_j$ the $j$-th root of the parity coefficient. We have

~~~math
                   \frac{b_j}{1+\ln\ln j}\ll d_j\ll b_j .             \tag{13}
~~~

In fact the full log support is at least $N b_j$. At least half the sites in a dissociated set lie in one of the two halves, and translation places them in the first half without changing dissociation. Now (1) and $T=O(\ln j)$ bound the dissociated fraction in that half below, and the cited parity comparison finishes the proof. This includes the indices of abrupt entropy decrease.

Finally, (2) supplies a polynomial for the [simultaneous cyclotomic resultant estimate (1)](the-size-of-many-cyclotomic-resultants-at-one-small-binary-count.md#the-determinant-estimate) at **any** reading satisfying the hypotheses of Theorem 2. Take $F=A$ and $E=C_3 S$ with $C_3$ absolute and sufficiently large. At a prime choose an irreducible factor $P$ of $A$ vanishing at $x$ modulo $p$. Every such factor is nontorsion. In characteristic zero take the minimal polynomial. With the primes and indicators $I_m$ defined in that estimate, we get

~~~math
       \sum_{m\in\mathcal M}
             \frac{I_m\ln^2|\mathrm{Res}(P,\Phi_m)|}{\varphi(m)}
                \ll S R^{-2/3}\ln(2N)
       \quad\text{if}\quad
        \sum_{m\in\mathcal M}\varphi(m)
                \le c\, S\ln(2N)/L^2 .
~~~

Here $R=N/S$ as throughout this note. In particular a lower bound of order $(\deg P)\ln(2N)$ on the left would imply $S\gg(\deg P)^{3/5}N^{2/5}$ in this range. No such lower bound or uniform positive lower bound on $S/N$ is established here.
