# Residue distribution inside a large collision coefficient

## A strict exponential saving for biased sets

Take a nontorsion algebraic unit $\alpha$ of degree $d$ and log Mahler measure $H\to0$. Set $L=\ln(1/H)$. Suppose $d\ln(6n)=o(nH)$. Take $`F=\{0,\ldots,n-1\}`$ and let $C_U$ be the probability of equal sums of powers at two independent uniform subsets of $U\subseteq F$. Use either $\alpha$ or its reduction $x$ at any $n$-bit prime $p$. In the prime case the absolute norm of a nonzero difference is at most $n^d e^{nH}<p$ eventually, so the equalities coincide. In particular $x$ has order at least $n$.

Fix $A>0$. Allow **every** modulus $2\le q\le A L/H$ with $\alpha^q$ of degree $d$, including composite moduli. For a set $U$ and a list of shifts $h_1,\ldots,h_l$, define

~~~math
     T(U)=\{i\in J:i+h_j\in U\text{ for all }1\le j\le l\},
     \qquad
     D_q(T)=\frac1n\sum_{a\bmod q}
            \left|\#(T\cap(a+q\mathbb Z))-\frac{|T|}{q}\right|.
~~~

Here $J$ is any subinterval of $F$ and $l$ is fixed. Shifts are integers and may vary with the inputs. The tests include site counts, pairs at any distance, and every fixed finite translated pattern. Maxima over tests use all allowed moduli, intervals and shifts, with empty maximum zero.

Fix $c>0$, $0<\xi<1$. Take positive integers $b$ with $bH\to c$ and integers $k$ with $k/n\to\xi$. Write $h_2(z)=-z\ln z-(1-z)\ln(1-z)$ with continuous endpoint values. Set

~~~math
         P=\max_{\xi\le u\le1}\{u h_2(\xi/u)-cu\}.
~~~

**Theorem.** For every fixed $\epsilon>0$ there is $\gamma>0$ depending only on $A,c,\xi,l,\epsilon$ such that eventually

~~~math
 \boxed{\begin{aligned}
      \sum_{|U|=k} C_U^b &=\exp(nP+o(n)),
      \\ \sum_{\substack{|U|=k
                 \\ \max D_q(T(U))\ge\epsilon}} C_U^b
                              &\le\exp(n(P-\gamma)).
 \end{aligned}}                                                        \tag{1}
~~~

These are coefficients in the expansion of the [collision polynomial](the-zeros-of-a-generating-function-of-collision-counts.md#two-positive-expansions) about one. In particular for $bH\to\ln2$ and $0<\xi<1/2$, the full exponent is zero. A fixed residue bias makes the exponent strictly negative, even if it occurs only for a pattern of several sites at a selected distance. By inclusion and exclusion the conclusion extends to prescribing both occupied and unoccupied sites.

The hypotheses retain the inputs used to reach the [maximal Abel limit if uniform growth fails](an-abel-test-in-one-fixed-annular-sector.md#reaching-the-maximizing-scale-at-every-large-bit-length). Those units retain degree under every power, and the bit length may be taken arbitrarily large at each unit. A strict saving for the unrestricted coefficient remains open. For example, the lower bound in the first line of (1) comes from all $k$-subsets of a suitable prefix, and the prefix itself has no fixed residue bias.

## Near equality forces balanced counts

For any finite set $I$ of integer sites use the lattice cost at the unit

~~~math
      K(I)=\min_{M\subseteq\Lambda_I}
       \{\ln\det M+\sqrt H(|I|-\mathop{\mathrm{rank}}M)\},
      \qquad R(I)=K(I)-H|I| ,
~~~

where $\Lambda_I$ consists of integer relations. The [lattice inequalities](the-first-slope-and-the-extra-factors-at-shorter-widths.md#comparing-an-active-set-with-the-whole-interval) make $K$ increasing and $R$ nonnegative, submodular and translation invariant. Indeed intersection and sum of padded minimizers give submodularity, and the echelon estimate gives nonnegativity. In particular

~~~math
                      R(I\cap J)\le R(I)+R(J) .                       \tag{2}
~~~

Write $B(I)=-\ln C_I$. The [scalar estimate (3)](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#a-scalar-estimate-on-arbitrary-subsets) with auxiliary integer $\lfloor1/H\rfloor$ gives $B(I)\ge(1-O((\ln L)/L)) K(I)$. For intervals $J$ of length at most $n$ the [embedding bound](an-exact-abel-extremum-and-its-sharp-cutoff-for-paired-prime-strides.md#a-simultaneous-lift-at-every-prime) gives $B(J)\le H|J|+d\ln(6n)$. Thus $R(J)=o(nH)$, and $a=B(F)/n\sim H$.

We claim that for any sequence $U\subseteq F$,

~~~math
              R(U)=o(nH)\quad\Longrightarrow\quad
                             \max D_q(T(U))=o(1).                    \tag{3}
~~~

By (2) it suffices to show $D_q(U)=o(1)$. Otherwise use a violating sequence of moduli. By the [omitted class estimate (1)](the-cost-of-missing-residue-classes-at-a-large-stride.md#a-strict-gain-from-an-omitted-fraction), for any fixed $0<\delta<1$ there is $\kappa=\kappa(A,\delta)>0$ such that for any integer set $W$ and any set $D$ of at most $(1-\delta)q$ residues,

~~~math
        K(W)\ge K(W_D)\ge (1+\kappa)H|W_D|,
        \qquad W_D=\{i\in W:i\bmod q\in D\}.                         \tag{4}
~~~

This holds since $\sqrt H\ge(1+\kappa)H$ eventually.

For a fixed positive integer $r$, take $W$ to be the intersection of $U$ with $r-1$ translates of $U$ by multiples of $q$. Then $R(W)\le rR(U)$. Sum (4) over each translating multiple $qj$ for $-\lfloor n/q\rfloor\le j\le\lfloor n/q\rfloor$. With $p_i=q|U\cap(i+q\mathbb Z)|/n$ we obtain

~~~math
              (1+\kappa)\sum_{i\in D}p_i^r
                       \le\sum_{i\bmod q}p_i^r+o(q).                 \tag{5}
~~~

Indeed the unnormalized intersection count in each class sums to the $`r`$th power of its size. Every ordered tuple occurs once by taking differences from its first site. Since $nH/\ln n\to\infty$ gives $L\le\ln n$ eventually, $q/n=o(1)$. The normalized error is at most $3^{r-1}r q R(U)/(nH)$.

The $p_i$ are in $[0,1+o(1)]$. If their mean absolute deviation is bounded below, pass to a subsequence with positive fractions at most $z$ and at least $w$, for some fixed $z<w$. This follows by taking a weak limit of the empirical distributions. Omit all the low classes, retaining the others as $D$. Then (5) requires $\kappa\eta w^r\le z^r+o(1)$ with $\eta>0$ the lower bound on the fraction of high classes. Taking $r$ sufficiently large gives a contradiction, proving (3). This argument uses (2) on the integer line at the unit even when the counts of interest are at a prime.

## Transferring the estimate to a weighted random set

Use the [covering theorem (1)](covering-small-collision-costs-by-a-few-sets-of-positions.md#a-small-subset-determines-a-larger-set). It applies at the unit as well. In the proof replace the finite frequency group by the character torus of $\mathbb Z[\alpha]$, with Haar probability. The substitution $(s,t)\mapsto(s+t,s-t)$ still preserves product Haar probability by surjectivity on that torus, and the scalar and projection estimates also hold there. Every $U$ lies in one of $\exp(o(n))$ sets $V$ satisfying

~~~math
            B(U)\le B(V)\le(1+o(1)) B(U).
~~~

Assign one such $V$ to each $U$. We have $B(V)\le B(F)$ by Fourier positivity of the collision factors and $B(V)\ge H|V|-o(nH)$. Writing $u=|V|/n$ and $k\le|V|$, the weight assigned to $V$ is at most

~~~math
          \binom{|V|}{k}\exp(-b B(V)+o(n))
            \le\exp\left(nu h_2(k/|V|)-bB(V)+o(n)\right).             \tag{6}
~~~

Thus the full log sum is at most $nP+o(n)$. Taking all $k$-subsets of a prefix of length $\max(k,\lfloor un\rfloor)$ for a maximizing $u$, the interval bound on $B$ and Stirling give the reverse bound.

Suppose the second line of (1) fails with every fixed saving. Along a sequence approaching the full exponent on the restricted sum, a single $V$ must then receive restricted weight $\exp(nP+o(n))$. By (6) this forces $B(V)=H|V|+o(nH)$, hence $R(V)=o(nH)$. Thus (3) applies to $V$.

Sample a uniform $k$-subset $U$ of $V$. For $l'$ distinct shifts in the test, at every site of $T(V)$ the chance of retention in $T(U)$ is the same ratio $\binom{k}{l'}/\binom{|V|}{l'}$. For any subset $D$ of the rows modulo $q$ consider the statistic

~~~math
        |T(U)_D|-\frac{|D|}{q}|T(U)|.
~~~

Its expectation is $o(n)$ uniformly by (3). Replacing one sampled site by another changes the statistic by at most $2l$ since each changed site belongs to at most $l$ tested patterns. In the martingale exposing the $k$ draws the differences are bounded by $2l$ by coupling completions via a transposition. Thus the probability of a deviation of size $\epsilon n/4$ is at most $\exp(-\Omega_{l,\epsilon}(n))$ by bounded differences. There are $\exp(o(n))$ tests including the choices of $D$, since $q=o(n)$ and only shifts of magnitude below $n$ can give nonempty counts. Twice the maximum absolute statistic over $D$, divided by $n$, is $D_q(T(U))$. Therefore the fraction of $k$-subsets of $V$ passing the bias cutoff is exponentially small. Inserting that fraction into (6) gives the required contradiction.

The contradiction is uniform in the stated parameters. If no fixed $\gamma$ worked, choose inputs in successively smaller asymptotic tolerances with loss tending to zero. They give precisely the forbidden sequence.

## A formulation using only counts at the prime

Here are sufficient hypotheses for (1) involving no choice of lift. Let $p$ be an $n$-bit prime and let $x$ have order at least $n$. Put $m=\lfloor\sqrt n\rfloor$, $a=-(\ln C_F)/n$. Assume that

~~~math
      \frac1m\ln\#\left\{\sum_{j\lt m}e_j x^j:e_j\in\{0,1\}\right\}
                                        \longrightarrow0.
~~~

Use $ba\to c$ in (1). Test all moduli $2\le q\le A\ln(1/a)/a$ passing this one inequality with $w=\lfloor n/q\rfloor$,

~~~math
        \ln\#\left\{\sum_{j\lt w}e_j x^{qj}:
                    e_j\in\mathbb Z,\ |e_j|\le n^2\right\}
                            \ge \tfrac34 n a.                         \tag{7}
~~~

Then (1) holds, with a possibly different $\gamma$. In particular when $ba\to\ln 2$ and $0<\xi<1/2$, the weight of all sets showing a fixed bias for even one of these moduli decays exponentially.

Indeed the [common lift (1)–(2)](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#statement) applied to that prefix gives a unit reducing to $x$ with $H\to0$ and log support $o(m)$ on the prefix. Hence its degree $d$ is below $m$, since the initial $d$ powers are independent. The [lower degree bound](a-radial-saving-in-the-powered-discriminant-bound.md#consequences-for-the-radii-and-ordinary-sums) gives $H\gg(\ln\ln n/\ln n)^3$, so $d\ln(6n)=o(nH)$. Thus all the binary equalities lift and $a\sim H$.

If the degree at $q$ drops by a factor $e\ge2$, the log measure of $\alpha^q$ is $qH/e$. The [embedding box argument](an-exact-abel-extremum-and-its-sharp-cutoff-for-paired-prime-strides.md#a-simultaneous-lift-at-every-prime) with coordinate radii multiplied by $n^2$ bounds the left side of (7) by

~~~math
                 wqH/e+d\ln(6n^3)\le nH/2+o(nH).
~~~

Reduction can only decrease the count. Thus (7) ensures degree preservation, and the tested moduli lie in the range of (1) with $2A$ in place of $A$.

For clarity, this restriction can retain **every** modulus in the indicated range on sequences witnessing failure of uniform growth. Choose the units of degree preserved under all powers from the [construction at each small scale](when-one-power-becomes-hard-to-detect-in-random-order.md#prescribing-the-scale-and-excluding-all-short-relations). First fix the unit. For all $q\le 2A L/H$ there are only finitely many powers to consider. At the unit, the [count with bounded sum of absolute digits (4)](../2026-12-20/the-longest-geometric-progression-in-a-set-of-small-doubling.md#counting-words-with-a-bound-on-the-sum-of-the-absolute-digits) for $\alpha^q$ with budget $n^2$ gives a log count at least $wqH-O_{\alpha,q}(1)$ for large $n$. These words are allowed in (7). Nonzero differences have absolute norm at most $(2n^3)^d e^{nH}<p$ eventually. Take the bit length sufficiently large for each fixed unit before letting $H$ decrease. The prefix condition follows from the embedding upper bound, so $a\sim H$ along the sequence and (7) holds throughout the requested range.
