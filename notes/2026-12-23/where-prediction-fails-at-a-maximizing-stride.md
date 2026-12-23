# Where prediction fails at a maximizing stride

At each earlier stride limit $r$ we find one power of the multiplier for which exponential lists of guesses fail, even with all the original readings through $r$ disclosed. The power can be chosen on the same input for every $r$. At a typical index with largest passing stride $t$, a choice of maximizing input gives powers of order at most $\sqrt{t/r}$ up to an absolute factor. For $r$ near $t$ we can use the square itself for a lower bound on log support.

## Quantities and bounds

Use the [fixed cutoff test](one-multiplier-and-a-fixed-cutoff-for-every-stride.md#the-finite-counts). Write $B=2^n$ and $\lambda=(\ln2)/150$. At a prime $`2^{B^3}<p\le2^{B^6}`$ use a multiplier $x$ of order at least $`\lceil\log_2 p\rceil`$. On independent uniform bits $`b_0,\ldots,b_{B-1}`$ put

~~~math
   U_i(y)=\left(\sum_{j\ge0,\ a+ij\lt B}b_{a+ij}y^j\bmod p\right)_{0\le a\lt i},
   \qquad R_r=(U_i(x))_{i\le r}.
~~~

Positive strides start at one. Use $S$ for log support and $\mathsf H$ for entropy in natural units. The largest passing $t$ at index $n$ is $`T_n`$, so $`S(R_t)\le\lambda B`$ for at least one admissible input when $`t=T_n>0`$. Define

~~~math
       n^+=n+\lceil 10\log_2(n+2)\rceil,\qquad M=T_{n^+}+1,
        \qquad A_{q,r}=(U_i(x^q))_{1\le i\le qr,\ i\ {\rm odd}} .
~~~

Consider **any** input passing through $t$, along a sequence $t\to\infty$. These are finite estimates conditional on a pass. They do not assume such sequences exist.

**Theorem.** For every $1\le r\le t$ there is a power of two $q\ge2$ with $q\le 320 M/r$ such that

~~~math
   \boxed{\begin{aligned}
      \mathsf H(A_{q,r}\mid R_r)&\ge (9/16)\lambda B,
      \\ S(R_r,A_{q,r})-S(R_r)&\ge (1/50-\lambda-O(t^{-1/2}))B .
   \end{aligned}}                                                     \tag{1}
~~~

In fact for any rule giving a list $\mathcal L(u)$ of at most $e^{cB}$ guesses at each value $u$ of $`R_r`$,

~~~math
       \boxed{\displaystyle
          \Pr(A_{q,r}\in\mathcal L(R_r))
                 \le \exp\big(-(9\lambda/16-c)B\big).}               \tag{2}
~~~

There exists an input at the **same width passing the same $t$** for which (1) and (2) hold with

~~~math
                       q\le 36\sqrt{M/r}                              \tag{3}
~~~

simultaneously for all $r$, allowing $q$ to depend on $r$. This preserves actual maximality when $`t=T_n`$ and first passage if this was the first successful index for $t$. For this input the ordinary square also satisfies

~~~math
      \boxed{\displaystyle
          S(R_r,A_{2,r})-S(R_r)\ge
                    \lambda B\left((3-o(1))r/M-1\right).}            \tag{4}
~~~

The error terms are uniform in $r$. For $`t=T_n\to\infty`$ one has $M/t\to1$ outside a set of indices of natural density zero. Thus on such indices the right side of (4) is at least $(1/2-o(1))\lambda B$ for $r\ge t/2$. This includes the largest dyadic stride limit at or below $t$.

## A lower bound on the log measure at any pass

The [exact lifting argument](one-multiplier-and-a-fixed-cutoff-for-every-stride.md#a-strict-margin-at-every-passing-input) gives a nontorsion algebraic unit $\alpha$ with monic minimal polynomial $P$ vanishing at $x$ modulo $p$. Write $d=\deg P$, $H=\ln M(P)$ where $M(P)$ denotes Mahler measure, and $`Q_t=\prod_{i\le t}P(X^i)`$. We have $d\le B$, $`tH<\lambda`$ and the partition by $`R_t`$ is exactly the partition by binary remainders modulo $`Q_t`$ over the integers.

At the next index $n^+$ the stride count $M$ fails at **every** input. Apply [the upper estimate (4)](one-multiplier-and-a-fixed-cutoff-for-every-stride.md#a-strict-margin-at-every-passing-input) there with this same $P$ and width $B'=2^{n^+}$. Since $M\ll(n/\ln n)^3$ by the unconditional bound in the same reference, we have $M\le B'$ and

~~~math
             \lambda\lt MH+\frac{dM(M+1)}{2B'}\ln(8B')
                     \le MH+O(n^{-3}).                               \tag{5}
~~~

Here $B'/B\ge(n+2)^{10}$. This bound holds without any requirement on loss of degree under powering.

## A choice of input with small loss under every dyadic power

If squaring $\alpha$ loses degree, its minimal polynomial is $`P_*(X^2)`$ where $`P_*`$ is the minimal polynomial of $\alpha^2$. This operation preserves the log measure. Iterating until squaring preserves degree gives $`P(X)=P_0(X^e)`$ for a power of two $e\le d$, with $`P_0`$ the minimal polynomial of $\alpha^e$. Put $`Q_0=\prod_{i\le t}P_0(X^i)`$. As $e\mid B$, the $e$ residue classes in a word read independently modulo $`Q_0`$ at length $B/e$, by decomposing both polynomial and quotient into residues modulo $e$. Thus

~~~math
        S_{Q_0}(B)\le e S_{Q_0}(B/e)=S_{Q_t}(B)\le\lambda B ,
~~~

where $`S_F(l)`$ denotes log support of length-$`l`$ binary remainders modulo $F$. The inequality is concatenation. Take an admissible prime and root at width $B$ for $`P_0`$ by the [same prime construction](one-multiplier-and-a-fixed-cutoff-for-every-stride.md#a-strict-margin-at-every-passing-input). Divisibility by $`Q_0`$ gives equality of all the modular readings, so this new input passes. We may now rename $`P_0,\alpha^e`$ as $P,\alpha$.

We claim that if $\mathbb Q(\alpha^2)=\mathbb Q(\alpha)$, then

~~~math
              [\mathbb Q(\alpha):\mathbb Q(\alpha^{2^j})]\le2
                                      \qquad(j\ge1).                 \tag{6}
~~~

In a normal extension containing all the conjugates and a primitive $`2^j`$th root of unity $\zeta$, consider the group fixing $\alpha^{2^j}$. Each element acts by $\zeta\mapsto\zeta^a$ and $\alpha\mapsto\zeta^b\alpha$ with $a$ odd. For $j\ge2$ the elements with $a\equiv1\pmod4$ form a subgroup of index at most two. Each fixes $\alpha$. Indeed if $b$ is nonzero modulo $2^j$, iterate $`2^{j-1-v_2(b)}`$ times. The exponent on $\zeta$ multiplying $\alpha$ becomes $`b(1+a+\cdots+a^{2^{j-1-v_2(b)}-1})`$ with valuation exactly $j-1$, since every doubling adds a factor congruent to two modulo four. This gives the forbidden conjugate $-\alpha$. Thus the orbit has size at most two, proving (6), with $j=1$ immediate.

## Forcing a large output at one power

For the original or the replaced input let $`P_q`$ be the monic minimal polynomial of $\alpha^q$ and $`H_q=\ln M(P_q)`$. For a dyadic $q$,

~~~math
    H_q=\frac{qH}{[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]},
                   \qquad H_q\in\{H_{q/2},2H_{q/2}\}\quad(q\ge2).
~~~

In particular $`H_q\ge H`$ always and $`H_q\ge qH/2`$ after the replacement. Set $u=\ln\sqrt2=75\lambda$. Choose the least dyadic $q\ge2$ such that

~~~math
                           (qr/2)H_q\ge u .                           \tag{7}
~~~

By (5) it suffices to reach $160 M/r$ or, after replacement, $18\sqrt{M/r}$. Rounding up to a power of two proves the indicated bounds on $q$. Since $rH\le\lambda$, the left side of (7) is at most $4u$ by minimality and the doubling rule. Also $`H_q\le q\lambda/t`$ gives $q^2r\ge 2ut/\lambda$. Hence

~~~math
                          H_q\le 8u/(qr)\ll t^{-1/2}.                 \tag{8}
~~~

The target $`A_{q,r}`$ detects exactly divisibility of ternary word differences by

~~~math
                    F=\prod_{i\le qr,\ i\ {\rm odd}}P_q(X^i).
~~~

Indeed $`P_q(x^q)=0`$ modulo $p$ by substitution. Every row difference $f$ vanishing at $x^q$ vanishes at $\alpha^q$ since a nonzero absolute norm has log at most $`d\ln B+BH_q<\ln p`$ and would be divisible by $p$. Conversely a native zero gives a finite zero. Decomposing by residues at each stride gives the divisibility by each indicated factor. These factors are pairwise coprime since the absolute logarithmic heights of roots of distinct substitutions are different. The same proof works with $q=2$ and with every subset of the strides. For $`R_r`$ use $`Q_r`$ by the same argument.

Every rank-$`l`$ sublattice of the integer kernel of remainders modulo $F$ has log determinant at least $l\ln M(F)\ge lu$. In fact in a basis with increasing highest indices, the Gram–Schmidt residuals are real polynomial multiples of the monic $F$ with nonzero integral leading coefficient, so Jensen and Parseval give the claim. The minimum of log determinant plus $u$ times codimension is therefore $Bu$, attained by the zero lattice. By the [binary lattice comparison (1)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md), the largest atom of the target distribution is at most

~~~math
                        \exp(-Bu/48)=\exp(-B\ln2/96).
~~~

Here the comparison is on the additive group of native remainders, whose binary equality partition is the finite one. This argument also applies when $\deg F>B$. There are at most $e^{\lambda B}$ values of $`R_r`$. A union bound over those values and their lists proves (2), without any independence assumption between the target and the original array. Subtracting the entropy bound $`\mathsf H(R_r)\le\lambda B`$ from the negative log peak gives the entropy estimate in (1).

For the log support choose $`\lfloor (1/50)/H_q\rfloor`$ of the odd strides in $F$, possible by (7), and take their product $F'$. Its log measure lies in $`[1/50-H_q,1/50]`$. The [contracting volume estimate (5)](../2026-12-21/an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) gives $`S_{F'}(B)\ge B\ln M(F')`$, by using the contracting roots together. The roots are simple and the vector of ones is cyclic by interpolation. Subtracting $`S(R_r)\le\lambda B`$ proves the other inequality in (1) by (8).

For the replaced input, the union of $`Q_r`$ and the $r$ odd factors at $q=2$ in $`A_{2,r}`$ is pairwise coprime. The heights $H/(id)$ and $2H/(jd)$ cannot agree for odd $j$. Hence the joint reading has polynomial of log measure $`3rH\le3\lambda<1/50`$. Apply the same volume bound to it and subtract $`S(R_r)\le\lambda B`$. This proves (4) by (5).

## Consecutive squares and first passages

At any $r$ set $`V_0=R_r`$ and $`V_j=(R_r,A_{2,r},A_{4,r},\ldots,A_{2^j,r})`$. If $q=2^k$ is chosen by (7), the conditional entropy gains

~~~math
                \sum_{j=1}^k \mathsf H(A_{2^j,r}\mid V_{j-1})
                                  \ge (9/16)\lambda B
~~~

telescope by the chain rule and (1). The log support increments $`S(V_j)-S(V_{j-1})`$ sum to at least the second lower bound in (1). Thus at least one successive squaring contributes at least the respective lower bound divided by $k\ll1+\ln(M/r)$. The maximizing step may differ between the two bounds. At later steps the preceding multiplier has only its odd strides in $`V_{j-1}`$.

Finally suppose $`T_n`$ is unbounded. The number of indices $n\le N$ for which $`T_{n^+}+1>(1+\epsilon)(T_n+1)`$ is

~~~math
                           O(\ln^2(2N)/\ln(1+\epsilon)).
~~~

Indeed sum the logarithmic increments of $`T_j+1`$ over $[n,n^+]$. Each increment appears $O(\ln(2N))$ times, and the total logarithmic increase is $O(\ln(2N))$ by monotonicity and the polynomial bound. Taking $\epsilon=1/\ln(2N)$ on successive dyadic ranges proves $`M/T_n\to1`$ off a set of density zero.

In particular there is a sequence of endpoints $`m=T_n\to\infty`$ with this property. Write $`n_t`$ for the first index at which $t$ passes. For every fixed $`0<\eta<1`$ and all $\eta m\le t\le m$, we have $`n_t\le n`$ and $`T_{n_t^+}+1\le M\le (1+o(1))t/\eta`$. Therefore the bounds (1)–(3) apply at **every such first passage** with $`q=O_\eta(t/r)`$ on each incoming witness or $`q=O_\eta(\sqrt{t/r})`$ on the replaced witness.

These bounds exclude simultaneous prediction throughout the indicated range of powers. The argument allows the first substantial gain to occur after the first squaring when $r$ is small relative to $t$. A lower bound at the first squaring with divergent sum over dyadic $r$ in the [conditional criterion](predicting-powered-readings-inside-a-common-stride-fiber.md#a-sufficient-inequality-involving-just-the-square) remains open.

## A sharp law from interlacing with degree loss

At a near equality in the original count, one can compute the increase in log support for several powers jointly. We use the [interlacing argument](predicting-powered-readings-inside-a-common-stride-fiber.md#recovering-several-powers-in-each-row), with a change when a power loses degree. In that case **more rows can be decoded at once**, exactly compensating the decrease in log measure of the powered factors.

Fix $1\le u\le t$ and an integer $q\ge2$. For each divisor $k$ of $q$ put

~~~math
       e_k=[\mathbb Q(\alpha):\mathbb Q(\alpha^k)],\qquad
       H_k=kH/e_k,\qquad
       I_k=\{1\le i\le uk/q:\gcd(i,k)=1\}.
~~~

On a single length-$`B`$ word define, for $0\le c\lt q$,

~~~math
   W_c=(U_i(x^k):k\mid q,\ i\in I_k,\ c\lt e_k q/k),
   \qquad
   h_c=\sum_{k\mid q,\ c\lt e_k q/k}|I_k|H_k.
~~~

Write $`\Delta_u=S(R_u)-BuH`$ and take $`R_0`$ empty. If $`h_0\le1/50`$, then

~~~math
   \boxed{\displaystyle
        S(W_c)\ge B h_c,\qquad
        \sum_{c=0}^{q-1}(S(W_c)-B h_c)\le q\Delta_u .}              \tag{9}
~~~

In particular $quH\le1/50$ suffices, since $`\sum_{k\mid q}|I_k|=u`$. The upper estimate on the sum holds even without a restriction on $`h_0`$ for the native readings at $\alpha$.

To prove (9), work first at $\alpha$ over the number field. Each pair $(k,i)$ corresponds to one stride $d'=(q/k)i\le u$. This correspondence is bijective since $q/k=\gcd(q,d')$. Each stride contributes $`H_k`$ to exactly $`e_k q/k`$ rows, giving

~~~math
                         \sum_{c=0}^{q-1}h_c=quH.                    \tag{10}
~~~

Each $`W_c`$ detects divisibility by the product of the $`P_k(X^i)`$ for its pairs, with $`P_k`$ the minimal polynomial of $\alpha^k$. The factors are pairwise coprime by the distinct root heights $kH/(id)$, since $k/i$ is reduced and $d=\deg P$. The product has log measure $`h_c`$. Thus $`S(W_c)\ge B h_c`$ by the contracting volume bound when $`h_0\le1/50`$, with an empty product harmless.

Interlace $q$ length-$`B`$ words in rows $c$, putting position $j$ of row $c$ at position $qj+c$. Read all strides through $u$ on the interlaced word. We claim that given all rows after $c$, the readings determine $`W_c`$ on that row.

Indeed fix a pair $(k,i)$ in $`W_c`$ and put $g=q/k$, so the stride is $gi$. Subtract all rows after $c$. Write $`c=c_0+g l_0`$ with $`0\le c_0\lt g`$ and $`0\le l_0\lt e_k`$. The residue $`c_0+g b`$ with $0\le b\lt i$ sees only rows $`c_0+g l`$ with $`0\le l\le l_0`$. For such a row let $`0\le a_l\lt i`$ solve $`k a_l+l\equiv b\pmod i`$ and put $`s_l=(k a_l+l-b)/i`$. The residual value in this coordinate is

~~~math
       \sum_{l=0}^{l_0}\alpha^{s_l} z_l,\qquad
       z_l=\sum_{j\ge0,\ a_l+ij\lt B}
                       b_{c_0+gl,\ a_l+ij}(\alpha^k)^j ,
~~~

where $`b_{c',j}`$ is bit $j$ of row $c'$. The $`z_l`$ belong to $\mathbb Q(\alpha^k)$. Over this field the $`e_k`$ conjugates of $\alpha$ have the form $\zeta\alpha$ for distinct $`k`$th roots of unity $\zeta$. The conjugate equations have coefficient columns $`\alpha^{s_l}\zeta^{s_l}`$. For $k>1$, choose $v$ inverse to $i$ modulo $k$. Since $`s_l\equiv v(l-b)\pmod k`$, dividing out nonzero row and column factors leaves the Vandermonde matrix $`((\zeta^v)^l)_{\zeta,l}`$. It has full column rank as $`l_0\lt e_k`$. For $k=1$ there is just one coefficient. Thus $`z_{l_0}`$ is recovered, and varying $b$ gives all requested entries.

In each row use one representative word for every value of $`W_c`$. Decode from the last row to the first, recovering each representative from its value. The number of different interlaced outputs is therefore at least $`\prod_c\exp S(W_c)`$. It is at most $`\exp(q S(R_u))`$ by concatenation of $q$ length-$`B`$ blocks. Subtract (10) times $B$ to obtain the upper bound of (9).

Only the length-$`B`$ counts need to agree with the finite ones. This follows by the same norm test used for (8), since $`H_k\le h_0`$ for each nonempty $`I_k`$ and $`d\ln B+BH_k\lt\ln p`$. There is no need to lift a word of length $qB$.

### The first and last rows

One can arrange that $P$ is not a polynomial in $X^l$ for **any** $l>1$, preserving the width, log measure and passing stride. Indeed if $`P=P_*(X^l)`$, then $`P_*`$ is the minimal polynomial of $\alpha^l$, and the $l$ residue lengths $`B_j`$ in the word sum to $B$. With $`Q_*=\prod_{i\le t}P_*(X^i)`$, independent residue splitting and concatenation give

~~~math
                  S_{Q_*}(B)\le\sum_{j=0}^{l-1}S_{Q_*}(B_j)
                               =S_{Q_t}(B).
~~~

Repeat by degree descent and use the same prime construction as before. The residue lengths need not be equal. After this replacement $`e_k\lt k`$ for every $k>1$, since equality would give $`P=P_k(X^k)`$ by divisibility and degree.

Put $r=\lfloor u/q\rfloor$. The last row now reads precisely $`R_r`$, and the first reads $`R_r`$ together with every $(k,i)$ in the displayed lists. By (9),

~~~math
 \boxed{\displaystyle
  \left|S(W_0)-S(R_r)-B\sum_{k\mid q,\ k>1}|I_k|H_k\right|
                 \le q\Delta_u .}                                   \tag{11}
~~~

The difference $`S(W_0)-S(R_r)`$ is the logarithm of the average number of distinct powered outputs in a fiber, with equal weight on the distinct original outputs. The same estimate holds without replacement if $`e_k\lt k`$ for all divisors $k>1$ of $q$.

For example take $`t=T_n\to\infty`$, $M/t\to1$, and start with any maximizing input, making the replacement just described. Then $tH\to\lambda$ by (5), and $`\Delta_t=o(B)`$. For every **fixed** $q\ge2$ choose a fixed integer $a\ge0$ with $q\lambda/2^a\le1/50$, and take $u=\lfloor t/2^a\rfloor$. Applying (9) for the square at each preceding halving gives $`\Delta_u\le 2^a\Delta_t`$. In particular (11) gives the sharp law

~~~math
         \frac{S(W_0)-S(R_{\lfloor u/q\rfloor})}{B}
            =\frac{\lambda}{2^a q}
               \sum_{k\mid q,\ k>1}\frac{k\varphi(k)}{e_k}+o(1),     \tag{12}
~~~

since $`|I_k|=u\varphi(k)/q+O_q(1)`$. The degrees $`e_k`$ in this formula may vary with the input. Even for a composite power, no assumption that powers preserve degrees is needed. For the square at $u=t$ the right side is $\lambda+o(1)$. In that case $`W_0`$ is exactly the original list through $\lfloor t/2\rfloor$ together with every odd stride through $t$ at the square.

This computes positive gains at a fixed proportion of the maximizing stride. Along successive halvings the main terms for the square decay geometrically, so this law does not give the divergent lower bound in the conditional criterion.
