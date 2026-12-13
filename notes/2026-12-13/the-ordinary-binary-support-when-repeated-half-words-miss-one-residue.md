# The ordinary binary support when repeated half words miss one residue

Let $p$ be a prime, $m=\lceil\log_2p\rceil$, $s=\lfloor m/2\rfloor$, and let $x\in\mathbb F_p^\times$ have order greater than $2m^2$. Write $S_j(x)$ for the set of sums of subsets of $1,x,\ldots,x^{j-1}$, including zero. For an integer $K\ge1$, write $K S_s$ for the sum of $K$ copies of this set. The conclusions below concern the number of endpoints of the original $m$-bit word.

Fix any integer sequence $K_m\ge m^3$ with $\log K_m=o(m)$. Let $g_2(\alpha)$ be the limit of $j^{-1}\log_2|S_j(\alpha)|$ in characteristic zero and let $\sigma$ be its infimum over nontorsion algebraic units. Submultiplicativity gives the limit as the infimum over positive $j$. Then for **every sufficiently large prime** and every eligible $x$,
```math
       K_m S_s(x)\ne\mathbb F_p\quad\Longrightarrow\quad
                       |S_m(x)|\ge 2^{m\sigma}.                           \tag{1}
```
For every $\epsilon>0$ there is a positive density of primes with an eligible $x$ satisfying the premise and $|S_m(x)|\le 2^{m(\sigma+\epsilon)}$. Thus the greatest uniform exponent, in the limit, equals $\sigma$ even after restricting to these multipliers. Lehmer's conjecture is equivalent to a fixed positive exponent for (1). The same equivalence holds if the bound is required only on a density-one set of primes.

In graph terms take the undirected Cayley graph of the additive group with generating set $S_s(x)-S_s(x)$. Its ball of radius $k$ is a translate of $(2k)S_s(x)$, since complementing the half word gives $-S_s=S_s-\sum_{j<s}x^j$. The premise with $K_m=2k_m$ is exactly that this graph has diameter greater than $k_m$. One can impose **any prescribed subexponential diameter threshold** $k_m\ge m^3$. The task is to prove a uniform positive exponent for the full binary word on this class.

In fact the same extremal exponent occurs in the single diameter interval (5) below. On that interval the largest asymptotic ratio of the log diameters at the full and half widths is exactly $`(\ln2-H_*)/(\ln2-H_*/2)`$, with $`H_*`$ the infimum of the positive logarithmic unit measures. This gives the diameter-only test (9).

A stronger repetition count gives an explicit sharp result. Write $\rho=1.324717957\ldots$ for the real root of $X^3-X-1$ and $\varphi=(1+\sqrt5)/2$. Set
```math
       t_\rho=(1-\tfrac12\log_2\rho)/3,\qquad
       t_\varphi=(1-\tfrac12\log_2\varphi)/2 .
```
For fixed $t$ put $K=\lceil 2^{tm}\rceil$. When $K S_s(x)$ misses a residue, the following implications hold at every sufficiently large prime.

| Repetition exponent | Consequence for the ordinary binary word |
|---|---|
| $1/5\le t\le t_\rho$ | $`\#S_m(x)\ge\rho^m`$ |
| $t_\rho<t\le t_\varphi$ | $`\#S_m(x)\ge\varphi^m`$ |
| $t_\varphi<t\le1/2$ | $S_m(x)=\mathbb F_p$ |
| $t>1/2$ | Every eligible half-word sumset already covers the field after $K$ repetitions. |

In the interiors of the first two ranges the exponents are optimal on positive-density sets of primes. Sharpness in the first range includes $t=1/5$. In the third range the premise occurs at arbitrarily large primes, including at $t=1/2$. The sharp exponents exactly at $t_\rho,t_\varphi$ need not be decided for these implications.

## A single missed residue supplies the polynomial

First use $L=m^3$. At each of the $s$ sites add $q=m$ independent uniforms on the integers from zero to $\lfloor L/q\rfloor$. The sum law is supported on $L S_s$. Since the sets of sums grow with $L$, a missing residue for $K_m$ is also missing here. Fourier inversion at that residue gives a nonzero $k$ for which the absolute Fourier coefficient is at least $1/(p-1)$. Every individual uniform factor occurs to power $q$, hence has modulus at least $(p-1)^{-1/q}\ge1/2$. The finite geometric series bounds its modulus by $`1/(2(\lfloor L/q\rfloor+1)\|kx^j/p\|_{\mathbb R/\mathbb Z})`$. Consequently all the centered phases on the prefix have absolute value $O(m^{-2})$.

Use $u=\lceil2m/\log_2m\rceil$ positions with digits from zero through $m$. The number of words exceeds $p$, since their base-two log is greater than $2m$. A collision gives, after trimming its initial zeros and dividing its content, a nonzero integral relation at $x$ with nonzero end coefficients and one-norm at most $u m$. Its content before division is less than $p$. Every shifted evaluation on the centered phases is an integer of magnitude $O(u/m)<1$. This gives an exact rational recurrence on the full prefix. Extend it bilaterally using its end coefficients. Its primitive minimal recurrence $R$ has degree $1\le r<u$ and $R(x)=0\bmod p$ by reduction of its first recurrence. If $S$ bounds the integer representatives of the $s$ phases before division by $p$, the determinant pencil gives
```math
          M(R)^{s-2r+1}\le p(2\sqrt r\,S/p)^r.                          \tag{2}
```
Here consecutive Hankel matrices of the integer sequence are rank one modulo $p$. In the determinant pencil all mixed determinants are divisible by $p^{r-1}$. The Mahler measure of its primitive part is $M(R)^{s-2r+1}$ via the companion shift. Applying Hadamard on the unit circle gives (2). [Full determinant and primitivity proof](the-sharp-count-of-almost-invariant-characters-at-exponential-tolerance.md#one-nontrivial-character-forces-a-bounded-degree-unit)

Some primitive irreducible factor $P$ vanishes at $x$. Put $h=\log_2 M(P)$ and $D=d\log_2m/m$ for $d=\deg P$. First (2) gives $\log_2 M(R)\le2+o(1)$, since $S/p=O(m^{-2})$ and $r=o(m)$. Keeping the degree term, $`2\sqrt r\,S/p\le C m^{-3/2}`$, so (2) also gives
```math
                           h/2+(3/2)D\le1+o(1).
```
The errors are uniform because $r=O(m/\log m)$, $M(P)\le M(R)$ and $d\le r$. If $P$ were cyclotomic of order $j$, the bound $\varphi(j)\ge\sqrt{j/2}$ would give $j\le2d^2$, and the order of its reduction divides $j$. This contradicts the order hypothesis.

## Returning to the original single word

For a signed difference polynomial $D$ of width $w$, a nonzero integer resultant satisfies
```math
       |\mathop{\mathrm{Res}}(P,D)|\le w^d M(P)^{w-1}.
```
This includes nonmonic $P$ by the leading coefficient in the resultant. At width $w=\lfloor qm\rfloor$ the base-two log of the right side, divided by $m$, is at most
```math
                 D+qh\le2/3+(q-1/3)h+o(1).
```
Whenever this bound stays strictly below one, every binary equality through width $w$ holds at $x$ exactly when it holds at a complex root $\alpha$ of $P$. Choose $q=1$ for $h\le0.45$, $q=0.7$ for $0.45<h\le0.8$, and $q=0.45$ for $h>0.8$. The respective upper bounds before $o(1)$ are $0.967$, $0.96$, and $0.90+o(1)$, using $h\le2+o(1)$ in the last case. If $\alpha$ is a nonunit or is not integral, all $2^w$ words are distinct since trimming a nonzero signed difference yields a monic unit polynomial up to sign.

For a nontorsion unit put $H=h\ln2$. The finite ordinary binary atom bound gives $\ln|S_w(\alpha)|\ge w I(H)$, where
```math
         I(H)=v\,\mathop{\mathrm{arctanh}}v-H,\qquad
                         v=\sqrt{1-e^{-2H}}.
```
It is increasing and positive for $H>0$. The upper conjugate box at Lehmer's Salem number $\tau$ gives $\sigma\le\log_2\tau<0.235$. The middle and upper measure ranges give exponents per original site of at least $0.7I(0.45\ln2)/\ln2-o(1)>0.256$ and $0.45I(0.8\ln2)/\ln2-o(1)>0.252$, respectively. The nonunit and these two larger-measure cases all give the required lower bound. In the low-measure case the whole word transfers. By definition $|S_m(x)|=|S_m(\alpha)|\ge2^{m\sigma}$. This proves (1). [Finite binary atom bound](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Lehmer's number and finite-degree bounds](the-sharp-count-of-almost-invariant-characters-at-exponential-tolerance.md#the-two-explicit-powers)

At each fixed unit $g_2(\alpha)\le H/\ln2$ by counting in its conjugate box. Together with $g_2(\alpha)\ge I(H)/\ln2$, this proves the claimed equivalence with the Mahler gap. Sources approximating $\sigma$ can be taken with $H<(4/5)\ln2$, by the same estimates. For each such fixed unit and every sufficiently large scalar reduction, full-width ordinary comparisons transfer since $m^d e^{mH}<p$. The native count of half words with digits through $K_m$ is at most $O_\alpha((1+K_m s)^d M(P)^s)=2^{mH/(2\ln2)+o(m)}<p$. This follows by counting integer points in the fixed Minkowski lattice in the box of conjugate evaluations, with a real interval per real conjugate and a disk per complex pair. Hence the premise holds, while $m^{-1}\log_2|S_m(x)|\to g_2(\alpha)$. Complete splitting gives primes of positive density. Those giving order at most $2m^2$ have density zero by multiplying the nonzero norms of $\alpha^i-1$ up to this cutoff on each dyadic interval. This proves the sharpness and density assertions. The published finite-field criterion uses its own order cutoff and exceptional-prime quantifiers. [Published finite-field equivalences, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)

There is an unconditional numerical lower bound that tracks the actual repetition count. Set $J=m/\log_2 K_m$. At each eligible mark satisfying the premise,
```math
          \frac{\ln |S_m(x)|}{m}\gg
              \left(\frac{\ln\ln(4+J)}{\ln(4+J)}\right)^3.             \tag{4}
```
Indeed one can use a nonzero frequency from the law with $L=K_m$ throughout the same proof, giving $S/p\ll m/K_m$. The $m^3$-scale pigeonhole relation still unwraps. Since $M(R)\ge1$, (2) implies $r(\log_2 K_m-\tfrac32\log_2m-O(1))\le\log_2p$. Hence $d\le3J$ for large $m$. Only the low-measure unit case needs another estimate. There the whole word transfers, $I(H)\gg H$ in this range, and Dobrowolski's lower bound on $H$ gives (4). One may choose $J$ tending to infinity arbitrarily slowly. The right side still tends to zero. [Degree-dependent Mahler lower bound](../../solved-conjectures/research/lehmer-mahler-measure/the-degree-forced-by-the-entropy-of-binary-differences.md)

## Sharp lower bounds from an exponential repetition count

With $L=\lceil2^{tm}\rceil$, first take $0<t<1$. The same Fourier argument yields centered prefix phases of size $O(m/L)$. Pigeonhole on $u=\lfloor1/t\rfloor+1$ sites with digits through $\lfloor L/m^2\rfloor$. There are more than $p$ words for all large $m$. Their relation unwraps since its one-norm times the phase bound is $O(u/m)$. Formula (2) bounds the degree and the measure independently of $p$ and yields
```math
             rt+\tfrac12\log_2 M(R)\le1+O_t(\log m/m).
```
Bounded degree and measure bound every coefficient of the primitive recurrence. Thus only finitely many $R$ are possible and the limiting inequality holds without the error for all sufficiently large primes. Every irreducible marked factor $P$ then satisfies
```math
                    dt+\tfrac12\log_2 M(P)\le1.                         \tag{3}
```
The order hypothesis again excludes all cyclotomic factors. For $t\ge1$, the first site alone covers the field.

Suppose $t\ge1/5$. Degree at least five contradicts (3) since $M(P)>1$. Degree four would require $M(P)\le2^{2/5}<\rho$. A nonunit irreducible has measure at least two. A nonreciprocal unit has measure at least $\rho$ by Smyth. A primitive reciprocal quartic has measure greater than $4/3$ by the finite-degree table, and a reciprocal quartic obtained by a nontrivial power substitution has measure at least $\varphi$ if nontorsion. Indeed a substituted unit of degree two has this lower bound and a degree-one unit is torsion. Thus $d\le3$. [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169) · [Finite-degree table and substitutions](the-sharp-count-of-almost-invariant-characters-at-exponential-tolerance.md#the-two-explicit-powers)

If $M(P)\ge2$, every native binary word is distinct in these degrees. A nonunit cannot divide a trimmed signed difference. For a quadratic or cubic unit, either the unit or its inverse has a real conjugate of modulus $M(P)$. Indeed there is no conjugate on the circle for a nontorsion unit in these degrees, and one side of the circle must contain a single, real conjugate. Its modulus is the product on that side after inversion if necessary. At a real base of modulus at least two the largest term of a signed difference dominates the preceding terms. Reversing words handles inversion. Since (3) gives $M(P)<4$, the entire half word transfers for all large primes by the resultant test and the finite list. Hence $|S_m(x)|\ge2^s>\rho^m$ eventually in these cases.

If $M(P)<2$, a quadratic or cubic nontorsion unit has all full-width equalities preserved by the resultant test. At a real base $1<b<2$, the interval $[0,1/(b-1)]$ is the union of its two images under $y\mapsto(y+e)/b$, $`e\in\{0,1\}`$. Its level-$`m`$ cover by intervals of relative length $b^{-m}$ gives at least $b^m$ distinct word endpoints. Odd-position complementation handles a negative sign, and reversal handles inversion. Thus $|S_m(x)|\ge M(P)^m$. The least nontorsion quadratic unit measure is $\varphi$ by the quadratic formula. A nontorsion cubic is nonreciprocal and has measure at least $\rho$. A degree-one marked polynomial has integer measure. This proves the first range.

For $t>t_\rho$, (3) rules out every cubic and imposes $M(P)<2$ in degree two. For $t>t_\varphi$, it also rules out every quadratic. Throughout $t>t_\rho$ the degree-one inequality gives $M(P)<3$; a primitive nontorsion linear polynomial can then only mark one of $2,-2,1/2,-1/2$. Each has full ordinary support by base-two expansion, complementation and reversal. For $t>1/2$ even measure two is excluded. These prove the other ranges.

At the plastic and golden roots the native count $|L S_s|$ is $O_\alpha((1+L s)^d M(P)^s)$. In their respective strict cost ranges in (3) this is $o(p)$. Their original binary cardinalities have exponent $\log_2\rho$ and $\log_2\varphi$ by the interval lower bound and the conjugate box upper bound. They have eligible scalar reductions on a positive density of primes as above. For $t<1/2$ the half word at $2$ repeats to a set of size at most $1+L(2^s-1)=o(p)$. At $t=1/2$ take odd $m$ and primes between $0.8 B$ and $0.9 B$ with $B=2^m$. The same interval has size asymptotic to $B/\sqrt2<p$, while high-order reductions exist throughout these intervals after excluding polynomially many primes. This also verifies that the last transition is strict.

The explicit bounds handle primes where sufficiently many half words still miss a residue. Under the subexponential hypothesis in (1) the possible degrees grow. Establishing a positive lower bound for $\sigma$ in that range remains open.

## One prescribed diameter range retains the worst ordinary exponent

Write $\Delta(p,x)$ for the diameter of the undirected Cayley graph defined above. The criterion (1) can be confined to the single explicit range
```math
       \frac{\exp((\ln m)^2)}{m\ln m}\ \le\ \Delta(p,x)\ \le
                          \ m\ln m\,\exp((\ln m)^2).                      \tag{5}
```
For each $\epsilon>0$, a positive proportion of the primes in every sufficiently large dyadic interval admit a multiplier of order greater than $p^{1/3}$ in (5) whose original exponent $m^{-1}\log_2 |S_m(x)|$ is at most $\sigma+\epsilon$. The proportion may depend on $\epsilon$. Conversely the lower bound (1) applies to every eligible multiplier in (5), because its diameter exceeds $m^3$ eventually. Thus Lehmer is equivalent to a positive uniform exponent for the unmodified binary word on this range alone. Both the range and the word are defined entirely in the prime cycle.

More generally take any prescribed real $T_m$ with $\ln m=o(\ln T_m)$ and $\ln T_m=o(m)$. For each fixed unit $\beta$ of measure less than two and positive logarithmic measure $H$, there are high-order marks on a positive proportion of each sufficiently large dyadic interval with
```math
     \frac{\ln\Delta(p,x)}{\ln T_m}\longrightarrow1,\qquad
     \frac{\log_2|S_m(x)|}{m}\longrightarrow g_2(\beta).               \tag{6}
```
To see this put $d=[\mathbb Q(\beta):\mathbb Q]$ and choose a prime $q$ asymptotic to $y=(m\ln2-sH)/(d\ln T_m)$. Then $q\to\infty$ and $dq\ln m=o(m)$. For all sufficiently large $q$, a root $\gamma$ of $Z^q-\beta$ has relative degree $q$ over $\mathbb Q(\beta)$. Indeed the fixed nontorsion element in the finitely generated unit group is not a $`q`$th power there. Taking its relative norm in the equation forces $q$ to divide the extension degree, which is at most $q$. Thus if $P$ is the minimal polynomial of $\beta$, the minimal polynomial of $\gamma$ is $Q(Z)=P(Z^q)$ of degree $r=dq$. Its Mahler measure is $e^H$ and its coefficient one-norm is independent of $q$. The $q$ residue classes of binary sites have independent readings over $\mathbb Q(\beta)$ in the basis $1,\gamma,\ldots,\gamma^{q-1}$. Each length is $\lfloor m/q\rfloor$ or $\lceil m/q\rceil$, tending to infinity. Multiplying their support sizes yields the second limit in (6) natively. At each scalar root of $Q$ every ordinary comparison transfers because $m^r e^{mH}<p$.

There are enough scalar roots with the asserted order. Start with primes splitting completely in the fixed normal closure of $\mathbb Q(\beta)$ and omit primes with $q\mid p-1$. The latter have relative proportion $O(1/q)$ in the dyad by Brun–Titchmarsh, since $q=O(m)$. At the remaining primes the $`q`$th power map of the multiplicative group is invertible, so a reduction of $\beta$ has a unique $`q`$th root with the same order. Divisors of the norms of $\beta^i-1$ for $i\le2^{m/3}$ eliminate $O_\beta(2^{2m/3})$ primes, negligible compared to the number in the dyad. [Prime selection and lane decomposition](when-repeated-binary-words-fill-a-prime-cycle-at-growing-radical-degree.md#ordinary-binary-growth-without-nontrivial-peaks)

At **every** scalar root of $Q$ in this construction put $R=(\ln p-sH)/r$. Then
```math
          R-\ln m-O(1)\le\ln\Delta(p,x)\le R+\ln m+O_\beta(1).         \tag{7}
```
For the lower bound, all sums of $j$ signed half words have at most $(C j s)^r e^{sH}$ native values by the same fixed-side grid and integral norm test used in (5) of the one-end note. Indeed each conjugate has modulus at most $js\max(1,|\gamma_i|)^s$. At $j=\Delta$ the prime image contains $p$ residues. [Grid bound for distinct algebraic integers](which-conjugate-moduli-can-be-read-from-one-end-of-a-binary-word.md#how-much-the-ordinary-binary-tail-can-cost-in-any-signature)

For the upper bound let $\Gamma$ be the index-$`p`$ lattice of integral digit vectors on $s$ sites whose prime sum is zero. Shortest lifts of nonintegral cosets in $`\Gamma^*/\mathbb Z^s`$ are precisely centered nontrivial phase orbits $u$. If $`\|u\|_2`$ is below $`1/(2\|P\|_1)`$, each shift of $Q$ annihilates it exactly by the integral no-wrap argument. Since $Q$ is irreducible, the nonzero sequence extends with this minimal recurrence. For $s\ge3r$, the two segments used in each Hankel pencil column are disjoint. Their combined squared norms are at most $`p^2\|u\|_2^2`$. Hadamard in (2) then yields $`e^{(s-2r+1)H}\le p(\sqrt2\|u\|_2)^r`$. This proves $`\|u\|_2\gg_\beta e^{-R}`$, also for the orbits outside the small-norm range. The nonzero integral vectors have length at least one. Euclidean lattice transference bounds the covering radius of $\Gamma$ by $O_\beta(s e^R)$. Each integral coset has a representative in the coordinate box of that radius, so every residue occurs in the corresponding number of signed half words. This gives (7). [Euclidean lattice transference](https://arxiv.org/abs/1907.09020) · [Disjoint-column determinant estimate](when-repeated-binary-words-fill-a-prime-cycle-at-growing-radical-degree.md#ordinary-binary-growth-without-nontrivial-peaks)

Now $R/\ln T_m\to1$, so (7) implies the first limit in (6). To obtain (5), take $\ln T_m=(\ln m)^2$ and choose $q$ between $y$ and $y(1+O(1/\ln^2y))$, possible by the prime interval estimate. Since $\ln y\sim\ln m$ and $|\ln p-m\ln2|\le\ln2$, this makes $R=(\ln m)^2+O_\beta(1)$. Formula (7) puts the diameter in (5) for all large $m$, absorbing the fixed constants with $\ln\ln m$. Taking $\beta$ approaching the infimum proves the assertion. [Dusart, Proposition 6.8](https://arxiv.org/pdf/1002.0442#page=8)

## The exact diameter change when the word doubles in length

For $w=s,m$ write $\Delta_w$ for the diameter with generators $S_w(x)-S_w(x)$. Define $`H_* = \inf_\alpha \ln M(\alpha)`$ over nontorsion algebraic units. On the range (5) the sharp asymptotic upper value of the ratio is
```math
     \limsup_{p,x}\frac{\ln\Delta_m}{\ln\Delta_s}
               =\frac{\ln2-H_*}{\ln2-H_*/2}.                           \tag{8}
```
The limsup is taken as $p\to\infty$ over all eligible pairs in that range. For every fixed tolerance from below there are attaining examples on a positive proportion of the primes in every sufficiently large dyadic interval. In particular Lehmer's conjecture is equivalent to the existence of an absolute $c>0$ such that, for every sufficiently large prime and every eligible $x$ in (5),
```math
                           \Delta_m\le\Delta_s^{\,1-c}.                   \tag{9}
```
One may restrict even to even widths $m=2s$. In that case there is a simple graph operation. With $A=S_s(x)-S_s(x)$, the new step set is exactly $A+x^s A$. Each step can make one old move and one independently chosen old move multiplied by $x^s$. The remaining open question is a uniform power decrease in its diameter.

Here is the upper bound directly at the prime. The same proof works along any sequence with $\ln\Delta_s/\ln m\to\infty$. It suffices to consider $\ln\Delta_m\ge (\ln\Delta_s)/2$, since $`H_*\le\ln\tau`$ makes the claimed right side greater than one half. Put $L=2(\Delta_m-1)$. The set $L S_m(x)$ misses a residue by the exact translate-of-a-ball identity. The Fourier argument and the $m^3$-scale short relation above now apply on the full width. The centered phases have size $O(m/\Delta_m)$, and a primitive minimal recurrence $R$ of degree $r=O(m/\ln m)$ satisfies the full-width pencil inequality. Write $H_R=\ln M(R)$. It gives first $H_R\le\ln2+o(1)$ and then, retaining the rank term,
```math
        r(\ln\Delta_m-O(\ln m))\le\ln p-mH_R.                           \tag{10}
```
Indeed the lost $2r-1$ sites in the determinant exponent cost at most $2r H_R=O(r)$. The left side of (10) is positive for large $m$. Thus $M(R)<2$, using $p<2^m$. An irreducible marked factor $P$ of degree $d\le r$ is a nontorsion unit as before. Put $H=\ln M(P)$. Reducing both the positive rank factor and the measure gives
```math
           d(\ln\Delta_m-O(\ln m))\le\ln p-mH .
```
In particular $d\ln m=o(m)$. The same inequality implies $m^d e^{(m-1)H}<p$ eventually since $\ln\Delta_m/\ln m\to\infty$. This specific $P$ therefore reproduces the complete partition of the **ordinary full binary word** at $x$.

At the shorter width, all $p$ residues occur with signed digits through $\Delta_s$. Each native conjugate lies in a disk or interval of radius at most $s\Delta_s\max(1,|\alpha_i|)^s$. The integral norm grid gives $p\le(C s\Delta_s)^d e^{sH}$ with an absolute $C$. Consequently
```math
      \frac{\ln\Delta_m}{\ln\Delta_s}
         \le \frac{\ln p-mH+O(d\ln m)}{\ln p-sH-O(d\ln m)}
         \le \frac{\ln2-H_*}{\ln2-H_*/2}
                       +O\!\left(\frac{\ln m}{\ln\Delta_s}+\frac1m\right).
```
The denominator is bounded below by a positive multiple of $m$ since $s\le m/2$ and $H<\ln2$. Also $d\ll m/\ln\Delta_s$ from (10) and the assumed ratio. The fraction with the $O$ terms removed decreases with $H$. This proves the upper half of (8).

For sharpness use (7) for the same prime, multiplier and radical at both widths. Its proof at $w=m$ gives $\ln\Delta_m=(\ln p-mH)/(dq)+O_\beta(\ln m)$, while at $w=s$ it gives the corresponding expression with $sH$. Here $\ln\Delta_s\sim(\ln m)^2$, so the two errors vanish upon division by $\ln\Delta_s$. The ratio tends to $(\ln2-H)/(\ln2-H/2)$ for every fixed nontorsion unit $\beta$ of logarithmic measure $H<\ln2$. Taking units approaching $`H_*`$ proves the reverse inequality. Restricting to even $m$ preserves these examples since they occur in each sufficiently large dyad.

There is a quantitative drop short of (9). On any sequence with $\ln\Delta_s\asymp(\ln m)^4$,
```math
          1-\frac{\ln\Delta_m}{\ln\Delta_s}
                 \gg \left(\frac{\ln\ln m}{\ln m}\right)^3.             \tag{11}
```
If the ratio is below one half the claim holds directly. Otherwise the proved ratio bound with the actual $H$ applies, with error $O((\ln m)^{-3})$. The difference between one and its main term is $H/(2\ln2-H)$. The degree $d\ll m/\ln\Delta_s$ and Dobrowolski's lower bound give (11). The upper calculation and the sharp examples (6) give the same limiting constant (8) at this alternative scale. Estimate (11) gives a decrease whose exponent may tend to zero.

## A small rational dilation cannot account for the large diameter

For every eligible mark and every coprime pair of nonzero integers $a,b$ with $p\nmid b$ and $x^s=a/b\bmod p$, one has the absolute estimate
```math
                      \Delta_s\ll m^3(|a|+|b|).                          \tag{12}
```
Thus on (5) the dilation $x^s$ has superpolynomial rational height. This excludes an elementary obstruction: for an arbitrary symmetric step set $A$, the diameter for $`A+\{2a:a\in A\}`$, can decrease by at most a factor three, since each new move is a sum of at most three old moves.

It suffices to treat $\Delta_s\ge 2m^3$. Use the half-width inverse with $L=2(\Delta_s-1)$ and the same $m^3$-scale modular relation. It gives an irreducible marked $P$ with $d\le r=O(m/\ln m)$, $H=\ln M(P)\le2\ln2+o(1)$. The pencil at length $s$ gives, keeping its degree term and using $S/p\ll m/\Delta_s$,
```math
       d(\ln\Delta_s-\tfrac32\ln m-O(1))\le\ln p-sH .
```
Indeed $\sqrt r\le\sqrt m$, and the missing $2r-1$ sites cost $O(r)$ before passing to the factor. If the resultant of $P$ and $bT^s-a$ is nonzero, it is divisible by $p$ and has magnitude at most $(|a|+|b|)^d e^{sH}$. Combining gives (12).

If the resultant vanishes then $\alpha^s=a/b$ for a root of $P$. Here $M(P)^s=\max(|a|,|b|)^d$: the primitive polynomial $\mathop{\mathrm{Res}}_T(P(T),Y-T^s)$ has only the root $a/b$, with multiplicity $d$, and has measure $M(P)^s$. Primitivity follows by reducing $P$ modulo each prime against the monic polynomial $T^s-Y$, as in the Hankel proof. This $P$ cannot be a unit polynomial since a rational algebraic unit is $\pm1$, which would make $\alpha$ torsion. Hence $H\ge\ln2$, so $\ln p-sH\le sH+\ln2$ for both parities of $m$. The same pencil now gives (12) using $sH=d\ln\max(|a|,|b|)$. The open contraction in (9) concerns dilations surviving this bound.
